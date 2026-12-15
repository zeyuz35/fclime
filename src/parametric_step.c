#include <setjmp.h>
#include <string.h>

#include "parametric_core.h"

typedef struct {
    fc_col_cursor_t cur;
    double *terminal_col; /* length m0; populated only when done == 1 */
    int status;
    int done;
} fc_col_handle_t;

typedef struct {
    fc_clime_matrix_t cmat;
    int nthreads;
    double last_target_lambda;
    fc_atomic_floor_t effective_floor;
    fc_guards_t guards;
    fc_col_handle_t *cols;
} fc_path_handle_t;

static void fc_path_handle_destroy(fc_path_handle_t *h) {
    if (h == NULL) {
        return;
    }
    if (h->cols != NULL) {
        for (int col = 0; col < h->cmat.m0; col++) {
            fc_col_state_destroy_borrowed(h->cols[col].cur.state);
            h->cols[col].cur.state = NULL;
            FC_FREE(h->cols[col].terminal_col);
        }
        FC_FREE(h->cols);
    }
    fc_floor_destroy(&h->effective_floor);
    fc_clime_matrix_free(&h->cmat);
    FC_FREE(h);
}

static void fc_path_handle_finalizer(SEXP ptr) {
    fc_path_handle_t *h = (fc_path_handle_t *)R_ExternalPtrAddr(ptr);
    if (h != NULL) {
        fc_path_handle_destroy(h);
        R_ClearExternalPtr(ptr);
    }
}

static fc_path_handle_t *fc_get_handle_or_error(SEXP ptr) {
    if (TYPEOF(ptr) != EXTPTRSXP) {
        Rf_error("fastclime state handle is invalid");
    }
    fc_path_handle_t *h = (fc_path_handle_t *)R_ExternalPtrAddr(ptr);
    if (h == NULL) {
        Rf_error("fastclime state handle is invalid or has been freed");
    }
    return h;
}

static void fc_col_handle_freeze(fc_col_handle_t *col, int m0, double eval_mu,
                                 double *col_dst) {
    if (col->terminal_col == NULL) {
        col->terminal_col = (double *)FC_MALLOC((size_t)m0, sizeof(double));
    }
    fc_write_col_solution(col->cur.state, m0, eval_mu, col->terminal_col);
    memcpy(col_dst, col->terminal_col, (size_t)m0 * sizeof(double));
    fc_col_state_destroy_borrowed(col->cur.state);
    col->cur.state = NULL;
    col->done = 1;
}

typedef struct {
    fc_path_handle_t *handle;
    double target_lambda;
    double *icov_mat;
} fc_step_ctx_t;

static int step_one_column(void *arg, int col_idx, int use_oom_trap) {
    fc_step_ctx_t *sctx = (fc_step_ctx_t *)arg;
    fc_path_handle_t *h = sctx->handle;
    fc_col_handle_t *col = &h->cols[col_idx];
    int m0 = h->cmat.m0;
    double target_lambda = sctx->target_lambda;
    double *col_dst = sctx->icov_mat + (size_t)col_idx * (size_t)m0;

    if (col->done) {
        memcpy(col_dst, col->terminal_col, (size_t)m0 * sizeof(double));
        return 0;
    }
    if (col->cur.state == NULL && target_lambda >= 1.0) {
        memset(col_dst, 0, (size_t)m0 * sizeof(double));
        col->cur.mu = 1.0;
        col->status = FC_STATUS_OK;
        return 0;
    }

    jmp_buf oom_env;
    volatile int lazy_init_active = 0;
    if (use_oom_trap) {
        if (setjmp(oom_env) != 0) {
            fc_oom_jmp_buf = NULL;
            if (lazy_init_active && col->cur.state != NULL) {
                fc_col_state_destroy_borrowed(col->cur.state);
                col->cur.state = NULL;
            }
            return -1;
        }
        fc_oom_jmp_buf = &oom_env;
    }

    if (col->cur.state == NULL) {
        lazy_init_active = 1;
        fc_cursor_init(&col->cur, &h->cmat, col_idx);
        lazy_init_active = 0;
        col->status = FC_STATUS_OK;
    }

    for (;;) {
        if (col->cur.mu <= target_lambda) {
            double eval_lam = target_lambda > 0.0 ? target_lambda : 0.0;
            fc_write_col_solution(col->cur.state, m0, eval_lam, col_dst);
            col->status = FC_STATUS_OK;
            break;
        }
        if (!fc_check_guards_and_pivot(&col->cur, &h->guards, &col->status)) {
            double eval_mu = col->cur.mu > 0.0 ? col->cur.mu : 0.0;
            fc_col_handle_freeze(col, m0, eval_mu, col_dst);
            break;
        }
    }

    if (use_oom_trap) {
        fc_oom_jmp_buf = NULL;
    }
    return 0;
}

SEXP C_parametric_init(SEXP SigmaInput_, SEXP max_steps_, SEXP nthreads_,
                       SEXP shared_floor_, SEXP max_nnz_per_col_,
                       SEXP stall_max_, SEXP stall_eps_) {
    int n_protect = 0;
    SEXP sigma_sexp = SigmaInput_;
    if (!Rf_isReal(sigma_sexp)) {
        sigma_sexp = PROTECT(Rf_coerceVector(sigma_sexp, REALSXP));
        n_protect++;
    }
    int m0 = Rf_ncols(sigma_sexp);

    /* Register external pointer and finalizer before inner allocations so OOM
     * during matrix construction cannot leak memory. */
    fc_path_handle_t *h =
        (fc_path_handle_t *)FC_CALLOC(1, sizeof(fc_path_handle_t));
    h->nthreads = Rf_asInteger(nthreads_);
    h->last_target_lambda = R_PosInf;
    fc_floor_init(&h->effective_floor, 0.0);
    h->guards.max_steps = Rf_asInteger(max_steps_);
    h->guards.use_shared_floor = Rf_asLogical(shared_floor_) == TRUE;
    h->guards.effective_floor = &h->effective_floor;
    h->guards.max_nnz_per_col = Rf_asInteger(max_nnz_per_col_);
    h->guards.stall_max = Rf_asInteger(stall_max_);
    h->guards.stall_eps = Rf_asReal(stall_eps_);

    SEXP s_ptr =
        PROTECT(R_MakeExternalPtr(h, Rf_install("fastclime_state"), R_NilValue));
    n_protect++;
    R_RegisterCFinalizerEx(s_ptr, fc_path_handle_finalizer, TRUE);

    fc_clime_matrix_build(&h->cmat, REAL(sigma_sexp), m0);

    h->cols = (fc_col_handle_t *)FC_CALLOC((size_t)m0, sizeof(fc_col_handle_t));
    for (int col = 0; col < m0; col++) {
        h->cols[col].cur.mu = 1.0;
        h->cols[col].cur.col_out = -1;
        h->cols[col].cur.best_mu = 1.0;
        h->cols[col].status = FC_STATUS_OK;
    }

    UNPROTECT(n_protect);
    return s_ptr;
}

SEXP C_parametric_step(SEXP handle_ptr_, SEXP target_lambda_, SEXP symmetrize_,
                       SEXP compute_sparsity_, SEXP nthreads_) {
    fc_path_handle_t *h = fc_get_handle_or_error(handle_ptr_);
    double target_lambda = Rf_asReal(target_lambda_);
    int symmetrize = Rf_asLogical(symmetrize_) == TRUE;
    int compute_sparsity = Rf_asLogical(compute_sparsity_) == TRUE;
    int nthreads =
        nthreads_ == R_NilValue ? h->nthreads : Rf_asInteger(nthreads_);

    if (target_lambda > h->last_target_lambda) {
        Rf_error("target_lambda (%.6g) must be non-increasing across "
                 "successive fastclime_step() calls (previous %.6g)",
                 target_lambda, h->last_target_lambda);
    }

    int m0 = h->cmat.m0;
    SEXP s_icov = PROTECT(Rf_allocMatrix(REALSXP, m0, m0));
    double *icov_mat = REAL(s_icov);
    memset(icov_mat, 0, (size_t)m0 * (size_t)m0 * sizeof(double));

    fc_step_ctx_t sctx = {h, target_lambda, icov_mat};
    if (fc_parallel_for_cols(m0, nthreads, step_one_column, &sctx)) {
        Rf_error("Memory allocation failed during parametric simplex step");
    }

    h->last_target_lambda = target_lambda;

    int offdiag_nz =
        symmetrize ? fc_symmetrize_icov(icov_mat, m0)
                   : (compute_sparsity ? fc_count_offdiag_nz(icov_mat, m0) : 0);

    int n_protect = 1; /* s_icov */
    SEXP s_sparsity = R_NilValue;
    if (compute_sparsity) {
        double sp =
            m0 > 1 ? (double)offdiag_nz / ((double)m0 * (double)(m0 - 1)) : 0.0;
        s_sparsity = PROTECT(Rf_ScalarReal(sp));
        n_protect++;
    }

    SEXP s_min_lambda = PROTECT(Rf_allocVector(REALSXP, m0));
    SEXP s_status = PROTECT(Rf_allocVector(STRSXP, m0));
    SEXP s_steps = PROTECT(Rf_allocVector(INTSXP, m0));
    double *min_lam_ptr = REAL(s_min_lambda);
    int *steps_ptr = INTEGER(s_steps);
    int all_reached = 1;
    for (int col = 0; col < m0; col++) {
        double cm = h->cols[col].cur.mu > 0.0 ? h->cols[col].cur.mu : 0.0;
        int st = h->cols[col].status;
        min_lam_ptr[col] = cm;
        SET_STRING_ELT(s_status, col, Rf_mkChar(fc_status_name(st)));
        steps_ptr[col] = h->cols[col].cur.steps;
        if (st != FC_STATUS_OK) {
            all_reached = 0;
        }
    }

    SEXP s_lambda = PROTECT(Rf_ScalarReal(target_lambda));
    SEXP s_eff_floor =
        PROTECT(Rf_ScalarReal(fc_floor_load(&h->effective_floor)));
    SEXP s_all_reached = PROTECT(Rf_ScalarLogical(all_reached));
    n_protect += 6;

    static const char *const out_names[] = {
        "icov",  "lambda",          "min_lambda",  "status",
        "steps", "effective_floor", "all_reached", "sparsity"};
    const SEXP out_vals[] = {s_icov,  s_lambda,    s_min_lambda,  s_status,
                             s_steps, s_eff_floor, s_all_reached, s_sparsity};
    SEXP s_res = fc_make_named_list(8, out_names, out_vals);

    UNPROTECT(n_protect);
    return s_res;
}

SEXP C_parametric_state_info(SEXP handle_ptr_) {
    int is_valid = 0, m0 = 0, n_done = 0, n_active = 0, max_steps_used = 0;
    double last_lambda = NA_REAL, eff_floor = NA_REAL;

    if (TYPEOF(handle_ptr_) == EXTPTRSXP) {
        fc_path_handle_t *h = (fc_path_handle_t *)R_ExternalPtrAddr(handle_ptr_);
        if (h != NULL) {
            is_valid = 1;
            m0 = h->cmat.m0;
            last_lambda = h->last_target_lambda;
            eff_floor = fc_floor_load(&h->effective_floor);
            for (int col = 0; col < m0; col++) {
                if (h->cols[col].done) {
                    n_done++;
                } else if (h->cols[col].cur.state != NULL) {
                    n_active++;
                }
                if (h->cols[col].cur.steps > max_steps_used) {
                    max_steps_used = h->cols[col].cur.steps;
                }
            }
        }
    }

    SEXP s_valid = PROTECT(Rf_ScalarLogical(is_valid));
    SEXP s_d = PROTECT(Rf_ScalarInteger(m0));
    SEXP s_last = PROTECT(Rf_ScalarReal(last_lambda));
    SEXP s_floor = PROTECT(Rf_ScalarReal(eff_floor));
    SEXP s_done = PROTECT(Rf_ScalarInteger(n_done));
    SEXP s_active = PROTECT(Rf_ScalarInteger(n_active));
    SEXP s_steps = PROTECT(Rf_ScalarInteger(max_steps_used));

    static const char *const out_names[] = {
        "is_valid", "d",        "last_lambda",   "effective_floor",
        "n_done",   "n_active", "max_steps_used"};
    const SEXP out_vals[] = {s_valid, s_d,      s_last, s_floor,
                             s_done,  s_active, s_steps};
    SEXP s_res = fc_make_named_list(7, out_names, out_vals);

    UNPROTECT(7);
    return s_res;
}

SEXP C_parametric_free(SEXP handle_ptr_) {
    if (TYPEOF(handle_ptr_) == EXTPTRSXP) {
        fc_path_handle_finalizer(handle_ptr_);
    }
    return R_NilValue;
}
