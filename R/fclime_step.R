#' Initialize an incremental parametric CLIME solver state
#'
#' Creates a stateful C handle holding the CLIME constraint matrix and
#' per-column simplex bases and LU factors so [fclime_step()] can advance
#' along decreasing regularization values without restarting from \eqn{\mu = 1}.
#'
#' @param x Finite numeric matrix or data frame (`nrow >= 2`, `ncol >= 1`),
#'   either \eqn{n \times d} data or symmetric \eqn{d \times d} covariance.
#' @param max_steps Positive integer cumulative simplex pivot cap per column
#'   across all [fclime_step()] calls (default `500L`).
#' @param nthreads Positive integer default thread count for [fclime_step()]
#'   (default `1L`).
#' @param shared_floor Logical flag enabling the cross-thread atomic floor
#'   (default `TRUE`).
#' @param max_nnz_per_col Per-column nonzero cap (`|val| > 1e-5`): `"auto"`
#'   (default, caps at `nrow(x)` when `n < d`), `NULL` (disabled), or a
#'   positive integer.
#' @param stall_max Nonnegative integer zero-progress pivot limit (default
#'   `50L`, `0L` disables).
#' @param stall_eps Nonnegative finite numeric stall threshold (default
#'   `1e-12`).
#'
#' @return Object of S3 class `"fclime_state"`:
#' \item{ptr}{External pointer to the C solver handle (freed on GC or via
#'   [fclime_free()]).}
#' \item{d}{Integer dimension.}
#' \item{n}{Integer sample size, or `NA_integer_` for covariance input.}
#' \item{cov_input}{Logical indicating covariance input.}
#' \item{sigmahat}{Symmetric \eqn{d \times d} empirical covariance matrix.}
#' \item{lambda_max}{Scalar numeric off-diagonal activation threshold
#'   \eqn{\lambda_{\max}}.}
#'
#' @seealso [fclime_step()], [fclime_free()], [print.fclime_state()],
#'   [fclime()]
#' @examples
#' set.seed(123)
#' sim_obj <- fclime.generator(n = 60, d = 10, graph = "band")
#' state_obj <- fclime_init(sim_obj$data, max_steps = 200L)
#' step1 <- fclime_step(state_obj, state_obj$lambda_max * 0.8)
#' step2 <- fclime_step(state_obj, state_obj$lambda_max * 0.5)
#' print(state_obj)
#' fclime_free(state_obj)
#' @export
fclime_init <- function(
  x,
  max_steps = 500L,
  nthreads = 1L,
  shared_floor = TRUE,
  max_nnz_per_col = "auto",
  stall_max = 50L,
  stall_eps = 1e-12
) {
  prepared <- prepare_CLIME_input(x)
  assert_int(max_steps, lower = 1L)

  max_nnz_val <- validate_CLIME_controls(
    nthreads = nthreads,
    shared_floor = shared_floor,
    max_nnz_per_col = max_nnz_per_col,
    stall_max = stall_max,
    stall_eps = stall_eps,
    cov_input = prepared$cov_input,
    n_obs = prepared$n,
    n_dim = prepared$d
  )

  handle_ptr <- .Call(
    "C_parametric_init",
    prepared$sigma_input,
    max_steps,
    nthreads,
    shared_floor,
    max_nnz_val,
    stall_max,
    stall_eps,
    PACKAGE = "fclime"
  )

  state_obj <- list(
    ptr = handle_ptr,
    d = prepared$d,
    n = prepared$n,
    cov_input = prepared$cov_input,
    sigmahat = prepared$sigma_input,
    lambda_max = compute_CLIME_lambda_max(prepared$sigma_input)
  )
  class(state_obj) <- "fclime_state"
  return(state_obj)
}

#' Advance an incremental fclime solver state to a target lambda
#'
#' Resumes each column's parametric simplex solver from its saved basis until
#' `mu <= target_lambda` (or a guard triggers) and returns the precision matrix
#' evaluated at `target_lambda`.
#'
#' @param state Active `"fclime_state"` handle from [fclime_init()].
#' @param target_lambda Nonnegative finite numeric scalar target.
#' @param symmetrize Logical flag for in-place min-magnitude symmetrization
#'   (default `TRUE`).
#' @param sparsity Logical flag to return off-diagonal sparsity (default
#'   `FALSE`).
#' @param nthreads Optional positive integer overriding the handle's thread
#'   count for this step (default `NULL`).
#'
#' @section Requirements:
#' `state` must not have been freed via [fclime_free()], and `target_lambda`
#' must be non-increasing across successive calls on the same `state`.
#'
#' @return A list with:
#' \item{icov}{Numeric \eqn{d \times d} precision matrix at `target_lambda`.}
#' \item{lambda}{Scalar numeric `target_lambda`.}
#' \item{min_lambda}{Length-`d` numeric vector of smallest `mu` reached per
#'   column.}
#' \item{status}{Length-`d` character vector of per-column statuses (`"ok"`,
#'   `"max_steps"`, `"floor_abort"`, `"max_nnz"`, `"stall"`, or
#'   `"infeasible"`).}
#' \item{steps}{Length-`d` integer vector of cumulative simplex steps per
#'   column.}
#' \item{effective_floor}{Scalar numeric current shared floor.}
#' \item{all_reached}{Logical indicating whether all columns reached
#'   `target_lambda`.}
#' \item{sparsity}{Scalar numeric off-diagonal sparsity when `sparsity = TRUE`,
#'   or `NULL`.}
#'
#' @seealso [fclime_init()], [fclime_free()], [fclime()]
#' @examples
#' set.seed(123)
#' sim_obj <- fclime.generator(n = 60, d = 10, graph = "band")
#' state_obj <- fclime_init(sim_obj$data, max_steps = 200L)
#' step_out <- fclime_step(
#'   state_obj,
#'   target_lambda = state_obj$lambda_max * 0.6,
#'   sparsity = TRUE
#' )
#' step_out$all_reached
#' fclime_free(state_obj)
#' @export
fclime_step <- function(
  state,
  target_lambda,
  symmetrize = TRUE,
  sparsity = FALSE,
  nthreads = NULL
) {
  assert_class(state, "fclime_state")
  assert_number(target_lambda, lower = 0, finite = TRUE)
  assert_flag(symmetrize)
  assert_flag(sparsity)
  assert_int(nthreads, lower = 1L, null.ok = TRUE)

  step_out <- .Call(
    "C_parametric_step",
    state$ptr,
    target_lambda,
    symmetrize,
    sparsity,
    nthreads,
    PACKAGE = "fclime"
  )
  return(step_out)
}

#' Release native memory held by a fclime_state handle
#'
#' Explicitly frees all C solver states and LU factorizations owned by a
#' `"fclime_state"` handle prior to garbage collection. Safe to call
#' multiple times.
#'
#' @param state A `"fclime_state"` object created by [fclime_init()].
#'
#' @return Invisibly returns `NULL`.
#' @seealso [fclime_init()], [fclime_step()]
#' @examples
#' set.seed(123)
#' sim_obj <- fclime.generator(n = 60, d = 10, graph = "band")
#' state_obj <- fclime_init(sim_obj$data)
#' fclime_free(state_obj)
#' @export
fclime_free <- function(state) {
  assert_class(state, "fclime_state")
  .Call("C_parametric_free", state$ptr, PACKAGE = "fclime")
  return(invisible(NULL))
}

#' Print a fclime_state handle
#'
#' Displays live solver diagnostics (dimension, `lambda_max`, last target
#' lambda, effective floor, active/stopped columns, and max steps used), or a
#' freed/invalid notice after [fclime_free()].
#'
#' @param x A `"fclime_state"` object returned by [fclime_init()].
#' @param ... Unused additional arguments.
#' @return Invisibly returns `x`.
#' @seealso [fclime_init()], [fclime_step()], [fclime_free()]
#' @method print fclime_state
#' @export
print.fclime_state <- function(x, ...) {
  info <- .Call("C_parametric_state_info", x$ptr, PACKAGE = "fclime")
  if (!isTRUE(info$is_valid)) {
    cat("fclime_state (freed / invalid)\n")
    return(invisible(x))
  }
  cat("fclime_state\n")
  cat("  Graph dimension: ", info$d, "\n", sep = "")
  cat("  Off-diagonal lambda_max: ", signif(x$lambda_max, 5), "\n", sep = "")
  if (is.finite(info$last_lambda)) {
    cat("  Last target lambda: ", signif(info$last_lambda, 5), "\n", sep = "")
  } else {
    cat("  Last target lambda: (not stepped)\n")
  }
  cat(
    "  Effective floor: ",
    signif(info$effective_floor, 5),
    "\n",
    sep = ""
  )
  cat(
    "  Columns active / stopped: ",
    info$n_active,
    " / ",
    info$n_done,
    " (of ",
    info$d,
    ")\n",
    sep = ""
  )
  cat("  Max steps used: ", info$max_steps_used, "\n", sep = "")
  return(invisible(x))
}
