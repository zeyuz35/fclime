#include <limits.h>
#include <setjmp.h>
#include <string.h>

#include "parametric_core.h"

typedef struct {
    int n_steps;
    int step_cap;
    double *mu;
    int *step_off;
    int nnz;
    int nnz_cap;
    int *idx;
    double *val;
} fc_col_path_t;

typedef struct {
    const fc_clime_matrix_t *cmat;
    double target_floor;
    int n_grid;
    const double *lambda_grid;
    double **grid_mats;
    fc_col_path_t *paths;
    double *col_min_lambda;
    int *col_status;
    fc_atomic_floor_t effective_floor;
    fc_guards_t guards;
} fc_param_ctx_t;

static void fc_col_path_free(fc_col_path_t *p) {
    FC_FREE(p->mu);
    FC_FREE(p->step_off);
    FC_FREE(p->idx);
    FC_FREE(p->val);
    memset(p, 0, sizeof(*p));
}

static void fc_col_path_init(fc_col_path_t *p, int max_steps) {
    int init_steps = max_steps < 32 ? max_steps : 32;
    int init_nnz = init_steps * 8;
    p->n_steps = 0;
    p->step_cap = init_steps;
    p->nnz = 0;
    p->nnz_cap = init_nnz;
    p->mu = (double *)FC_MALLOC((size_t)init_steps, sizeof(double));
    p->step_off = (int *)FC_MALLOC((size_t)(init_steps + 1), sizeof(int));
    p->idx = (int *)FC_MALLOC((size_t)init_nnz, sizeof(int));
    p->val = (double *)FC_MALLOC((size_t)init_nnz, sizeof(double));
    p->step_off[0] = 0;
}

static void fc_col_path_record(fc_col_path_t *p, int max_steps, int step_idx,
                               double eval_mu, const double *col_buf, int m0) {
    if (step_idx >= p->step_cap) {
        int new_cap = p->step_cap <= max_steps / 2 ? p->step_cap * 2 : max_steps;
        p->mu = (double *)FC_REALLOC(p->mu, (size_t)new_cap, sizeof(double));
        p->step_off =
            (int *)FC_REALLOC(p->step_off, (size_t)(new_cap + 1), sizeof(int));
        p->step_cap = new_cap;
    }
    p->mu[step_idx] = eval_mu;
    for (int i = 0; i < m0; i++) {
        if (col_buf[i] != 0.0) {
            if (p->nnz >= p->nnz_cap) {
                if (p->nnz_cap > INT_MAX / 2) {
                    fc_oom_fail("Path buffer overflow");
                }
                int new_cap = p->nnz_cap * 2;
                p->idx =
                    (int *)FC_REALLOC(p->idx, (size_t)new_cap, sizeof(int));
                p->val = (double *)FC_REALLOC(p->val, (size_t)new_cap,
                                              sizeof(double));
                p->nnz_cap = new_cap;
            }
            p->idx[p->nnz] = i;
            p->val[p->nnz] = col_buf[i];
            p->nnz++;
        }
    }
    p->n_steps = step_idx + 1;
    p->step_off[p->n_steps] = p->nnz;
}

static int solve_one_column(void *arg, int col_idx, int use_oom_trap) {
    fc_param_ctx_t *ctx = (fc_param_ctx_t *)arg;
    fc_col_cursor_t cur;
    memset(&cur, 0, sizeof(cur));
    double *col_buf = NULL;

    int is_grid = ctx->n_grid > 0;
    fc_col_path_t *path = is_grid ? NULL : &ctx->paths[col_idx];
    jmp_buf oom_env;

    if (use_oom_trap) {
        if (setjmp(oom_env) != 0) {
            fc_oom_jmp_buf = NULL;
            FC_FREE(col_buf);
            fc_col_state_destroy_borrowed(cur.state);
            if (path != NULL) {
                fc_col_path_free(path);
            }
            return -1;
        }
        fc_oom_jmp_buf = &oom_env;
    }

    int m0 = ctx->cmat->m0;
    int n_grid = ctx->n_grid;
    const double *lambda_grid = ctx->lambda_grid;
    size_t col_off = (size_t)col_idx * (size_t)m0;

    if (!is_grid) {
        fc_col_path_init(path, ctx->guards.max_steps);
        col_buf = (double *)FC_CALLOC((size_t)m0, sizeof(double));
    }

    fc_cursor_init(&cur, ctx->cmat, col_idx);

    int g = 0;
    int status = FC_STATUS_OK;
    for (;;) {
        double eval_mu = cur.mu > 0.0 ? cur.mu : 0.0;

        if (is_grid) {
            while (g < n_grid && cur.mu <= lambda_grid[g]) {
                double eval_lam = lambda_grid[g] > 0.0 ? lambda_grid[g] : 0.0;
                fc_write_col_solution(cur.state, m0, eval_lam,
                                      ctx->grid_mats[g] + col_off);
                g++;
            }
            if (g >= n_grid) {
                status = FC_STATUS_OK;
                break;
            }
        } else {
            fc_write_col_solution(cur.state, m0, eval_mu, col_buf);
            fc_col_path_record(path, ctx->guards.max_steps, cur.steps - 1,
                               eval_mu, col_buf, m0);
        }

        if (cur.mu <= ctx->target_floor) {
            status = FC_STATUS_OK;
            break;
        }
        if (!fc_check_guards_and_pivot(&cur, &ctx->guards, &status)) {
            break;
        }
    }

    double last_mu = cur.mu > 0.0 ? cur.mu : 0.0;
    if (is_grid && g < n_grid) {
        double *first_dst = ctx->grid_mats[g] + col_off;
        fc_write_col_solution(cur.state, m0, last_mu, first_dst);
        for (int gg = g + 1; gg < n_grid; gg++) {
            memcpy(ctx->grid_mats[gg] + col_off, first_dst,
                   (size_t)m0 * sizeof(double));
        }
    }

    ctx->col_min_lambda[col_idx] = last_mu;
    ctx->col_status[col_idx] = status;

    FC_FREE(col_buf);
    fc_col_state_destroy_borrowed(cur.state);
    if (use_oom_trap) {
        fc_oom_jmp_buf = NULL;
    }
    return 0;
}

/* Unpack sparse per-column raw paths into dense R matrices and free paths.
 * Pushes 2 (or 3 with sparsity) protected SEXPs onto the R protect stack. */
static int fc_pack_raw_paths(fc_col_path_t *paths, int m0, int symmetrize,
                             int compute_sparsity, int *out_maxnlambda,
                             SEXP *out_lambdamtx, SEXP *out_icovlist,
                             SEXP *out_sparsity) {
    int maxnlambda = 1;
    for (int col = 0; col < m0; col++) {
        if (paths[col].n_steps > maxnlambda) {
            maxnlambda = paths[col].n_steps;
        }
    }

    int n_protect = 0;
    SEXP s_lambdamtx = PROTECT(Rf_allocMatrix(REALSXP, maxnlambda, m0));
    n_protect++;
    double *lam_ptr = REAL(s_lambdamtx);
    memset(lam_ptr, 0, (size_t)maxnlambda * (size_t)m0 * sizeof(double));

    SEXP s_icovlist = PROTECT(Rf_allocVector(VECSXP, maxnlambda));
    n_protect++;
    size_t mat_bytes = (size_t)m0 * (size_t)m0 * sizeof(double);
    for (int s = 0; s < maxnlambda; s++) {
        SEXP mat = Rf_allocMatrix(REALSXP, m0, m0);
        memset(REAL(mat), 0, mat_bytes);
        SET_VECTOR_ELT(s_icovlist, s, mat);
    }

    SEXP s_sparsity = R_NilValue;
    double *sp_ptr = NULL;
    if (compute_sparsity) {
        s_sparsity = PROTECT(Rf_allocVector(REALSXP, maxnlambda));
        n_protect++;
        sp_ptr = REAL(s_sparsity);
        memset(sp_ptr, 0, (size_t)maxnlambda * sizeof(double));
    }

    for (int col = 0; col < m0; col++) {
        fc_col_path_t *p = &paths[col];
        int n_steps = p->n_steps;
        size_t col_off = (size_t)col * (size_t)m0;

        memcpy(lam_ptr + (size_t)col * (size_t)maxnlambda, p->mu,
               (size_t)n_steps * sizeof(double));

        for (int s = 0; s < n_steps; s++) {
            double *col_dst = REAL(VECTOR_ELT(s_icovlist, s)) + col_off;
            int offdiag_nz = 0;
            for (int k = p->step_off[s]; k < p->step_off[s + 1]; k++) {
                int row = p->idx[k];
                col_dst[row] = p->val[k];
                offdiag_nz += (row != col);
            }
            if (compute_sparsity && !symmetrize) {
                sp_ptr[s] += (double)offdiag_nz;
            }
        }

        if (n_steps < maxnlambda) {
            int start = p->step_off[n_steps - 1];
            int end = p->step_off[n_steps];
            int last_offdiag_nz = 0;
            for (int k = start; k < end; k++) {
                last_offdiag_nz += (p->idx[k] != col);
            }
            for (int s = n_steps; s < maxnlambda; s++) {
                double *col_dst = REAL(VECTOR_ELT(s_icovlist, s)) + col_off;
                for (int k = start; k < end; k++) {
                    col_dst[p->idx[k]] = p->val[k];
                }
                if (compute_sparsity && !symmetrize) {
                    sp_ptr[s] += (double)last_offdiag_nz;
                }
            }
        }
        fc_col_path_free(p);
    }

    double denom = m0 > 1 ? (double)m0 * (double)(m0 - 1) : 1.0;
    if (symmetrize) {
        for (int s = 0; s < maxnlambda; s++) {
            int nz = fc_symmetrize_icov(REAL(VECTOR_ELT(s_icovlist, s)), m0);
            if (compute_sparsity) {
                sp_ptr[s] = m0 > 1 ? (double)nz / denom : 0.0;
            }
        }
    } else if (compute_sparsity) {
        for (int s = 0; s < maxnlambda; s++) {
            sp_ptr[s] = m0 > 1 ? sp_ptr[s] / denom : 0.0;
        }
    }

    *out_maxnlambda = maxnlambda;
    *out_lambdamtx = s_lambdamtx;
    *out_icovlist = s_icovlist;
    *out_sparsity = s_sparsity;
    return n_protect;
}

/* Preconditions (enforced by R/fastclime.R):
 * SigmaInput_ is a finite d x d numeric matrix (d >= 1), lambdamin_ >= 0,
 * nlambda_ >= 1, compute_sparsity_ is scalar logical, nthreads_ >= 1,
 * lambda_grid_ is R_NilValue or decreasing nonnegative finite numeric vector,
 * symmetrize_ and shared_floor_ are scalar logical, max_nnz_per_col_ >= 0,
 * stall_max_ >= 0, stall_eps_ >= 0. */
SEXP C_parametric(SEXP SigmaInput_, SEXP lambdamin_, SEXP nlambda_,
                  SEXP compute_sparsity_, SEXP nthreads_, SEXP lambda_grid_,
                  SEXP symmetrize_, SEXP shared_floor_, SEXP max_nnz_per_col_,
                  SEXP stall_max_, SEXP stall_eps_) {
    int n_protect = 0;

    SEXP sigma_sexp = SigmaInput_;
    if (!Rf_isReal(sigma_sexp)) {
        sigma_sexp = PROTECT(Rf_coerceVector(sigma_sexp, REALSXP));
        n_protect++;
    }
    int m0 = Rf_ncols(sigma_sexp);
    int compute_sparsity = Rf_asLogical(compute_sparsity_) == TRUE;
    int nthreads = Rf_asInteger(nthreads_);
    int symmetrize = Rf_asLogical(symmetrize_) == TRUE;

    int n_grid = 0;
    const double *lambda_grid = NULL;
    if (lambda_grid_ != R_NilValue) {
        SEXP grid_sexp = lambda_grid_;
        if (!Rf_isReal(grid_sexp)) {
            grid_sexp = PROTECT(Rf_coerceVector(grid_sexp, REALSXP));
            n_protect++;
        }
        n_grid = Rf_length(grid_sexp);
        lambda_grid = REAL(grid_sexp);
    }

    int is_grid = n_grid > 0;
    double target_floor =
        is_grid ? lambda_grid[n_grid - 1] : Rf_asReal(lambdamin_);

    SEXP s_icovlist = R_NilValue;
    double **grid_mats = NULL;
    if (is_grid) {
        s_icovlist = PROTECT(Rf_allocVector(VECSXP, n_grid));
        n_protect++;
        grid_mats = (double **)FC_CALLOC((size_t)n_grid, sizeof(double *));
        size_t mat_bytes = (size_t)m0 * (size_t)m0 * sizeof(double);
        for (int g = 0; g < n_grid; g++) {
            SEXP mat = Rf_allocMatrix(REALSXP, m0, m0);
            grid_mats[g] = REAL(mat);
            memset(grid_mats[g], 0, mat_bytes);
            SET_VECTOR_ELT(s_icovlist, g, mat);
        }
    }

    fc_clime_matrix_t cmat;
    memset(&cmat, 0, sizeof(cmat));
    fc_clime_matrix_build(&cmat, REAL(sigma_sexp), m0);

    fc_col_path_t *paths =
        is_grid ? NULL
                : (fc_col_path_t *)FC_CALLOC((size_t)m0, sizeof(fc_col_path_t));
    double *col_min_lambda = (double *)FC_CALLOC((size_t)m0, sizeof(double));
    int *col_status = (int *)FC_CALLOC((size_t)m0, sizeof(int));

    fc_param_ctx_t ctx;
    memset(&ctx, 0, sizeof(ctx));
    ctx.cmat = &cmat;
    ctx.target_floor = target_floor;
    ctx.n_grid = n_grid;
    ctx.lambda_grid = lambda_grid;
    ctx.grid_mats = grid_mats;
    ctx.paths = paths;
    ctx.col_min_lambda = col_min_lambda;
    ctx.col_status = col_status;
    fc_floor_init(&ctx.effective_floor, target_floor);
    ctx.guards.max_steps = Rf_asInteger(nlambda_);
    ctx.guards.use_shared_floor = Rf_asLogical(shared_floor_) == TRUE;
    ctx.guards.effective_floor = &ctx.effective_floor;
    ctx.guards.max_nnz_per_col = Rf_asInteger(max_nnz_per_col_);
    ctx.guards.stall_max = Rf_asInteger(stall_max_);
    ctx.guards.stall_eps = Rf_asReal(stall_eps_);

    int oom = fc_parallel_for_cols(m0, nthreads, solve_one_column, &ctx);

    double final_floor = fc_floor_load(&ctx.effective_floor);
    fc_floor_destroy(&ctx.effective_floor);
    fc_clime_matrix_free(&cmat);

    if (oom) {
        if (paths != NULL) {
            for (int col = 0; col < m0; col++) {
                fc_col_path_free(&paths[col]);
            }
            FC_FREE(paths);
        }
        FC_FREE(grid_mats);
        FC_FREE(col_min_lambda);
        FC_FREE(col_status);
        Rf_error("Memory allocation failed during parametric simplex solve");
    }

    int maxnlambda = n_grid;
    SEXP s_lambdamtx = R_NilValue;
    SEXP s_sparsity = R_NilValue;

    if (is_grid) {
        s_lambdamtx = PROTECT(Rf_allocMatrix(REALSXP, n_grid, m0));
        n_protect++;
        double *lam_ptr = REAL(s_lambdamtx);
        for (int col = 0; col < m0; col++) {
            double col_floor = col_min_lambda[col];
            double *col_lam = lam_ptr + (size_t)col * (size_t)n_grid;
            for (int g = 0; g < n_grid; g++) {
                col_lam[g] =
                    lambda_grid[g] >= col_floor ? lambda_grid[g] : col_floor;
            }
        }

        double *sp_ptr = NULL;
        if (compute_sparsity) {
            s_sparsity = PROTECT(Rf_allocVector(REALSXP, n_grid));
            n_protect++;
            sp_ptr = REAL(s_sparsity);
        }
        double denom = m0 > 1 ? (double)m0 * (double)(m0 - 1) : 1.0;
        for (int g = 0; g < n_grid; g++) {
            int nz = symmetrize ? fc_symmetrize_icov(grid_mats[g], m0)
                                : (compute_sparsity
                                       ? fc_count_offdiag_nz(grid_mats[g], m0)
                                       : 0);
            if (compute_sparsity) {
                sp_ptr[g] = m0 > 1 ? (double)nz / denom : 0.0;
            }
        }
        FC_FREE(grid_mats);
    } else {
        n_protect += fc_pack_raw_paths(paths, m0, symmetrize, compute_sparsity,
                                       &maxnlambda, &s_lambdamtx, &s_icovlist,
                                       &s_sparsity);
        FC_FREE(paths);
    }

    SEXP s_min_lambda = PROTECT(Rf_allocVector(REALSXP, m0));
    memcpy(REAL(s_min_lambda), col_min_lambda, (size_t)m0 * sizeof(double));
    FC_FREE(col_min_lambda);

    SEXP s_status = PROTECT(Rf_allocVector(STRSXP, m0));
    for (int col = 0; col < m0; col++) {
        SET_STRING_ELT(s_status, col, Rf_mkChar(fc_status_name(col_status[col])));
    }
    FC_FREE(col_status);

    SEXP s_maxnlambda = PROTECT(Rf_ScalarInteger(maxnlambda));
    SEXP s_eff_floor = PROTECT(Rf_ScalarReal(final_floor));
    n_protect += 4;

    static const char *const out_names[] = {
        "maxnlambda", "lambdamtx", "icovlist",       "sparsity",
        "min_lambda", "status",    "effective_floor"};
    const SEXP out_vals[] = {s_maxnlambda, s_lambdamtx, s_icovlist, s_sparsity,
                             s_min_lambda, s_status,    s_eff_floor};
    SEXP s_res = fc_make_named_list(7, out_names, out_vals);

    UNPROTECT(n_protect);
    return s_res;
}
