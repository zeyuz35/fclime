#ifndef FASTCLIME_PARAMETRIC_CORE_H
#define FASTCLIME_PARAMETRIC_CORE_H

#include <stdint.h>
#include <string.h>

#ifdef _OPENMP
#include <omp.h>
#elif defined(__unix__) || defined(__APPLE__)
#include <pthread.h>
#define FC_USE_PTHREADS 1
#endif

#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>

#include "solver_core.h"

/* Per-column termination status codes */
typedef enum {
    FC_STATUS_OK = 0,
    FC_STATUS_MAX_STEPS = 1,
    FC_STATUS_FLOOR_ABORT = 2,
    FC_STATUS_MAX_NNZ = 3,
    FC_STATUS_STALL = 4,
    FC_STATUS_INFEASIBLE = 5
} fc_col_status_t;

const char *fc_status_name(int status);

/* Lock-free monotonic-max double on GCC/Clang; mutex/critical fallback. */
typedef struct {
#if defined(__GNUC__) || defined(__clang__)
    uint64_t bits;
#else
    double val;
#ifdef FC_USE_PTHREADS
    pthread_mutex_t lock;
#endif
#endif
} fc_atomic_floor_t;

void fc_floor_init(fc_atomic_floor_t *f, double init_val);
void fc_floor_destroy(fc_atomic_floor_t *f);
double fc_floor_load(const fc_atomic_floor_t *f);
void fc_floor_raise_max(fc_atomic_floor_t *f, double cand);

SEXP fc_make_named_list(int n, const char *const *names, const SEXP *vals);

/* Generic column-parallel dispatcher (OpenMP / pthreads / serial) */
typedef int (*fc_col_fn_t)(void *ctx, int col_idx, int use_oom_trap);
int fc_parallel_for_cols(int n_cols, int nthreads, fc_col_fn_t fn, void *ctx);

/* Shared read-only CLIME LP constraint matrix A, transpose At, and objective */
typedef struct {
    int m0, m, n, N_val, nz;
    int *ia, *ka;
    double *a;
    int *iat, *kat;
    double *at;
    double *c;
} fc_clime_matrix_t;

void fc_clime_matrix_build(fc_clime_matrix_t *cmat, const double *SigmaInput,
                           int m0);
void fc_clime_matrix_free(fc_clime_matrix_t *cmat);

/* Per-column active simplex cursor and shared guard configuration */
typedef struct {
    fc_solver_state_t *state;
    double mu;
    int col_out;
    int steps;
    double best_mu;
    int stall_count;
} fc_col_cursor_t;

typedef struct {
    int max_steps;
    int use_shared_floor;
    fc_atomic_floor_t *effective_floor;
    int max_nnz_per_col;
    int stall_max;
    double stall_eps;
} fc_guards_t;

void fc_col_state_destroy_borrowed(fc_solver_state_t *state);
void fc_cursor_init(fc_col_cursor_t *cur, const fc_clime_matrix_t *cmat,
                    int col_idx);
void fc_write_col_solution(const fc_solver_state_t *state, int m0,
                           double eval_lam, double *col_dst);
int fc_check_guards_and_pivot(fc_col_cursor_t *cur, const fc_guards_t *g,
                              int *out_status);

/* Symmetrization and off-diagonal sparsity counters */
int fc_symmetrize_icov(double *mat, int m0);
int fc_count_offdiag_nz(const double *mat, int m0);

#endif /* FASTCLIME_PARAMETRIC_CORE_H */
