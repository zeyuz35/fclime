#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "parametric_core.h"

/* --------------------------------------------------------------------------
 * Status names, atomic floor, and R list helpers
 * -------------------------------------------------------------------------- */

const char *fc_status_name(int status) {
    static const char *const names[] = {"ok",      "max_steps", "floor_abort",
                                        "max_nnz", "stall",     "infeasible"};
    if (status >= 0 && status <= FC_STATUS_INFEASIBLE) {
        return names[status];
    }
    return "unknown";
}

#if defined(__GNUC__) || defined(__clang__)
static inline uint64_t fc_double_to_bits(double v) {
    uint64_t bits = 0;
    memcpy(&bits, &v, sizeof(double));
    return bits;
}

static inline double fc_bits_to_double(uint64_t bits) {
    double v = 0.0;
    memcpy(&v, &bits, sizeof(double));
    return v;
}
#endif

void fc_floor_init(fc_atomic_floor_t *f, double init_val) {
#if defined(__GNUC__) || defined(__clang__)
    __atomic_store_n(&f->bits, fc_double_to_bits(init_val), __ATOMIC_RELAXED);
#else
    f->val = init_val;
#ifdef FC_USE_PTHREADS
    pthread_mutex_init(&f->lock, NULL);
#endif
#endif
}

void fc_floor_destroy(fc_atomic_floor_t *f) {
#if !defined(__GNUC__) && !defined(__clang__) && defined(FC_USE_PTHREADS)
    pthread_mutex_destroy(&f->lock);
#else
    (void)f;
#endif
}

double fc_floor_load(const fc_atomic_floor_t *f) {
#if defined(__GNUC__) || defined(__clang__)
    return fc_bits_to_double(__atomic_load_n(&f->bits, __ATOMIC_RELAXED));
#elif defined(_OPENMP)
    double v;
#pragma omp critical(fc_floor_crit)
    { v = f->val; }
    return v;
#elif defined(FC_USE_PTHREADS)
    double v;
    pthread_mutex_lock((pthread_mutex_t *)&f->lock);
    v = f->val;
    pthread_mutex_unlock((pthread_mutex_t *)&f->lock);
    return v;
#else
    return f->val;
#endif
}

void fc_floor_raise_max(fc_atomic_floor_t *f, double cand) {
#if defined(__GNUC__) || defined(__clang__)
    uint64_t old_bits = __atomic_load_n(&f->bits, __ATOMIC_RELAXED);
    for (;;) {
        if (!(cand > fc_bits_to_double(old_bits))) {
            return;
        }
        uint64_t new_bits = fc_double_to_bits(cand);
        if (__atomic_compare_exchange_n(&f->bits, &old_bits, new_bits, 1,
                                        __ATOMIC_RELAXED, __ATOMIC_RELAXED)) {
            return;
        }
    }
#elif defined(_OPENMP)
#pragma omp critical(fc_floor_crit)
    {
        if (cand > f->val) {
            f->val = cand;
        }
    }
#elif defined(FC_USE_PTHREADS)
    pthread_mutex_lock(&f->lock);
    if (cand > f->val) {
        f->val = cand;
    }
    pthread_mutex_unlock(&f->lock);
#else
    if (cand > f->val) {
        f->val = cand;
    }
#endif
}

SEXP fc_make_named_list(int n, const char *const *names, const SEXP *vals) {
    SEXP s_res = PROTECT(Rf_allocVector(VECSXP, n));
    SEXP s_names = PROTECT(Rf_allocVector(STRSXP, n));
    for (int i = 0; i < n; i++) {
        SET_STRING_ELT(s_names, i, Rf_mkChar(names[i]));
        SET_VECTOR_ELT(s_res, i, vals[i]);
    }
    Rf_setAttrib(s_res, R_NamesSymbol, s_names);
    UNPROTECT(2);
    return s_res;
}

/* --------------------------------------------------------------------------
 * Generic column-parallel dispatcher (OpenMP / pthreads / serial)
 * -------------------------------------------------------------------------- */

#ifdef FC_USE_PTHREADS
typedef struct {
    fc_col_fn_t fn;
    void *ctx;
    int n_cols;
    int next_col;
    int oom_flag;
    pthread_mutex_t lock;
} fc_pthread_pool_t;

static void *fc_pthread_worker(void *arg) {
    fc_pthread_pool_t *pool = (fc_pthread_pool_t *)arg;
    for (;;) {
        int col_idx, aborted;
        pthread_mutex_lock(&pool->lock);
        aborted = pool->oom_flag;
        col_idx = pool->next_col;
        if (!aborted && col_idx < pool->n_cols) {
            pool->next_col++;
        }
        pthread_mutex_unlock(&pool->lock);

        if (aborted || col_idx >= pool->n_cols) {
            break;
        }
        if (pool->fn(pool->ctx, col_idx, 1) != 0) {
            pthread_mutex_lock(&pool->lock);
            pool->oom_flag = 1;
            pthread_mutex_unlock(&pool->lock);
            break;
        }
    }
    return NULL;
}
#endif

int fc_parallel_for_cols(int n_cols, int nthreads, fc_col_fn_t fn, void *ctx) {
    if (nthreads == 1 || n_cols == 1) {
        for (int col = 0; col < n_cols; col++) {
            fn(ctx, col, 0);
        }
        return 0;
    }

#ifdef _OPENMP
    volatile int oom_flag = 0;
#pragma omp parallel for schedule(dynamic, 1)                                  \
    num_threads(nthreads < n_cols ? nthreads : n_cols)
    for (int col = 0; col < n_cols; col++) {
        int aborted;
#pragma omp atomic read
        aborted = oom_flag;
        if (!aborted && fn(ctx, col, 1) != 0) {
#pragma omp atomic write
            oom_flag = 1;
        }
    }
    return oom_flag;
#elif defined(FC_USE_PTHREADS)
    int eff_threads = nthreads < n_cols ? nthreads : n_cols;
    int n_spawn = eff_threads - 1;
    fc_pthread_pool_t pool = {fn, ctx, n_cols, 0, 0, PTHREAD_MUTEX_INITIALIZER};
    pthread_mutex_init(&pool.lock, NULL);

    pthread_t *threads =
        (pthread_t *)FC_CALLOC((size_t)n_spawn, sizeof(pthread_t));
    int spawned = 0;
    for (int t = 0; t < n_spawn; t++) {
        if (pthread_create(&threads[spawned], NULL, fc_pthread_worker, &pool) ==
            0) {
            spawned++;
        }
    }
    fc_pthread_worker(&pool);
    for (int t = 0; t < spawned; t++) {
        pthread_join(threads[t], NULL);
    }
    FC_FREE(threads);
    pthread_mutex_destroy(&pool.lock);
    return pool.oom_flag;
#else
    for (int col = 0; col < n_cols; col++) {
        fn(ctx, col, 0);
    }
    return 0;
#endif
}

/* --------------------------------------------------------------------------
 * Shared CLIME CSC matrix, column cursor, guards, and symmetrization
 * -------------------------------------------------------------------------- */

void fc_clime_matrix_free(fc_clime_matrix_t *cmat) {
    FC_FREE(cmat->a);
    FC_FREE(cmat->ia);
    FC_FREE(cmat->ka);
    FC_FREE(cmat->at);
    FC_FREE(cmat->iat);
    FC_FREE(cmat->kat);
    FC_FREE(cmat->c);
}

void fc_clime_matrix_build(fc_clime_matrix_t *cmat, const double *SigmaInput,
                           int m0) {
    int m = 2 * m0;
    int n = m;
    int N_val = m + n;
    int nz = 0;

    cmat->m0 = m0;
    cmat->m = m;
    cmat->n = n;
    cmat->N_val = N_val;

    for (int i = 0; i < m0; i++) {
        for (int j = 0; j < m0; j++) {
            if (SigmaInput[(size_t)i * (size_t)m0 + (size_t)j] != 0.0) {
                nz += 4;
            }
        }
    }

    cmat->a = (double *)FC_CALLOC((size_t)(nz + m), sizeof(double));
    cmat->ia = (int *)FC_CALLOC((size_t)(nz + m), sizeof(int));
    cmat->ka = (int *)FC_CALLOC((size_t)(n + m + 1), sizeof(int));
    cmat->c = (double *)FC_CALLOC((size_t)(n + m), sizeof(double));

    for (int i = 0; i < n; i++) {
        cmat->c[i] = -1.0;
    }

    /* Populate CSC columns of [Sigma, -Sigma; -Sigma, Sigma] directly */
    int k = 0;
    for (int block = 0; block < 2; block++) {
        double top_sgn = block == 0 ? 1.0 : -1.0;
        int col_base = block * m0;
        for (int j = 0; j < m0; j++) {
            cmat->ka[col_base + j] = k;
            for (int i = 0; i < m0; i++) {
                double v = SigmaInput[(size_t)i * (size_t)m0 + (size_t)j];
                if (v != 0.0) {
                    cmat->a[k] = top_sgn * v;
                    cmat->ia[k] = i;
                    k++;
                }
            }
            for (int i = 0; i < m0; i++) {
                double v = SigmaInput[(size_t)i * (size_t)m0 + (size_t)j];
                if (v != 0.0) {
                    cmat->a[k] = -top_sgn * v;
                    cmat->ia[k] = i + m0;
                    k++;
                }
            }
        }
    }
    cmat->ka[n] = k;

    /* Add slack identity columns */
    for (int i = 0, j = n; j < N_val; i++, j++) {
        cmat->a[k] = 1.0;
        cmat->ia[k] = i;
        k++;
        cmat->ka[j + 1] = k;
    }
    cmat->nz = k;

    /* Precompute shared read-only transpose once for all columns */
    cmat->at = (double *)FC_CALLOC((size_t)(cmat->nz + m), sizeof(double));
    cmat->iat = (int *)FC_CALLOC((size_t)(cmat->nz + m), sizeof(int));
    cmat->kat = (int *)FC_CALLOC((size_t)(m + 1), sizeof(int));
    fc_atnum(m, N_val, cmat->ka, cmat->ia, cmat->a, cmat->kat, cmat->iat,
             cmat->at);
}

void fc_col_state_destroy_borrowed(fc_solver_state_t *state) {
    if (state != NULL) {
        state->a = NULL;
        state->ia = NULL;
        state->ka = NULL;
        state->at = NULL;
        state->iat = NULL;
        state->kat = NULL;
        fc_solver_state_destroy(state);
    }
}

void fc_cursor_init(fc_col_cursor_t *cur, const fc_clime_matrix_t *cmat,
                    int col_idx) {
    int m = cmat->m;
    int n = cmat->n;
    int m0 = cmat->m0;

    /* Assign cur->state before fc_lufac so an OOM longjmp frees it cleanly. */
    fc_solver_state_t *state =
        fc_solver_state_create_with_transpose(m, n, cmat->nz, 0);
    cur->state = state;
    FC_FREE(state->dual_N_bar);

    state->a = cmat->a;
    state->ia = cmat->ia;
    state->ka = cmat->ka;
    state->at = cmat->at;
    state->iat = cmat->iat;
    state->kat = cmat->kat;

    for (int j = 0; j < n; j++) {
        state->nonbasics[j] = j;
        state->basicflag[j] = -j - 1;
        state->dual_N[j] = -cmat->c[j];
    }
    for (int i = 0; i < m; i++) {
        state->basics[i] = n + i;
        state->basicflag[n + i] = i;
        state->primal_B[i] = 0.0;
        state->primal_B_bar[i] = 1.0;
    }
    state->primal_B[col_idx] = 1.0;
    state->primal_B[col_idx + m0] = -1.0;

    fc_lufac(state->lu_ctx, m, state->ka, state->ia, state->a, state->basics,
             0);
    fc_simplex_find_mu_primal_only(state, &cur->mu, &cur->col_out);
    cur->steps = 1;
    cur->best_mu = cur->mu;
    cur->stall_count = 0;
}

void fc_write_col_solution(const fc_solver_state_t *state, int m0,
                           double eval_lam, double *col_dst) {
    int m = state->m;
    int n = state->n;
    memset(col_dst, 0, (size_t)m0 * sizeof(double));
    for (int i = 0; i < m; i++) {
        int b = state->basics[i];
        if (b < n) {
            double val = state->primal_B[i] + eval_lam * state->primal_B_bar[i];
            if (b < m0) {
                col_dst[b] += val;
            } else {
                col_dst[b - m0] -= val;
            }
        }
    }
    for (int i = 0; i < m0; i++) {
        if (fabs(col_dst[i]) <= FC_EPS3) {
            col_dst[i] = 0.0;
        }
    }
}

static int fc_count_col_nnz(const fc_solver_state_t *state, double eval_lam) {
    int m = state->m;
    int n = state->n;
    int nnz = 0;
    for (int i = 0; i < m; i++) {
        if (state->basics[i] < n) {
            double val = state->primal_B[i] + eval_lam * state->primal_B_bar[i];
            if (fabs(val) > FC_EPS3) {
                nnz++;
            }
        }
    }
    return nnz;
}

static int fc_do_one_pivot(fc_solver_state_t *state, double mu, int col_out) {
    fc_simplex_compute_dy(state, col_out);
    int col_in = fc_simplex_ratio_test(state->dual_dy, state->dual_idy,
                                       state->dual_ndy, state->dual_N,
                                       state->dual_N_bar, mu);
    if (col_in == -1) {
        return 0;
    }
    fc_simplex_compute_dx(state, col_in);
    fc_simplex_update_vars(state, col_in, col_out);
    fc_simplex_update_basis(state, col_in, col_out);
    fc_refactor(state->lu_ctx, state->m, state->ka, state->ia, state->a,
                state->basics, col_out, 0);
    return 1;
}

int fc_check_guards_and_pivot(fc_col_cursor_t *cur, const fc_guards_t *g,
                              int *out_status) {
    double eval_mu = cur->mu > 0.0 ? cur->mu : 0.0;

    if (cur->mu <= FC_EPS3 || cur->col_out < 0) {
        *out_status = FC_STATUS_OK;
        return 0;
    }
    if (g->use_shared_floor && cur->mu <= fc_floor_load(g->effective_floor)) {
        *out_status = FC_STATUS_FLOOR_ABORT;
        return 0;
    }

    int clip_status = -1;
    if (g->stall_max > 0 && cur->stall_count >= g->stall_max) {
        clip_status = FC_STATUS_STALL;
    } else if (g->max_nnz_per_col > 0 &&
               fc_count_col_nnz(cur->state, eval_mu) >= g->max_nnz_per_col) {
        clip_status = FC_STATUS_MAX_NNZ;
    } else if (cur->steps >= g->max_steps) {
        clip_status = FC_STATUS_MAX_STEPS;
    } else if (!fc_do_one_pivot(cur->state, cur->mu, cur->col_out)) {
        clip_status = FC_STATUS_INFEASIBLE;
    }

    if (clip_status >= 0) {
        *out_status = clip_status;
        if (g->use_shared_floor) {
            fc_floor_raise_max(g->effective_floor, eval_mu);
        }
        return 0;
    }

    fc_simplex_find_mu_primal_only(cur->state, &cur->mu, &cur->col_out);
    cur->steps++;
    if (cur->best_mu - cur->mu >= g->stall_eps) {
        cur->best_mu = cur->mu;
        cur->stall_count = 0;
    } else {
        cur->stall_count++;
    }
    return 1;
}

int fc_symmetrize_icov(double *mat, int m0) {
    int offdiag_nz = 0;
    for (int j = 0; j < m0; j++) {
        size_t col_j = (size_t)j * (size_t)m0;
        for (int i = 0; i < j; i++) {
            double upper = mat[(size_t)i + col_j];
            double lower = mat[(size_t)j + (size_t)i * (size_t)m0];
            double chosen = (fabs(lower) < fabs(upper)) ? lower : upper;
            mat[(size_t)i + col_j] = chosen;
            mat[(size_t)j + (size_t)i * (size_t)m0] = chosen;
            if (fabs(chosen) > FC_EPS3) {
                offdiag_nz += 2;
            }
        }
    }
    return offdiag_nz;
}

int fc_count_offdiag_nz(const double *mat, int m0) {
    int offdiag_nz = 0;
    for (int j = 0; j < m0; j++) {
        const double *col = mat + (size_t)j * (size_t)m0;
        for (int i = 0; i < m0; i++) {
            if (i != j && fabs(col[i]) > FC_EPS3) {
                offdiag_nz++;
            }
        }
    }
    return offdiag_nz;
}
