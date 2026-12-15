#' Initialize an incremental parametric CLIME solver state
#'
#' Creates a stateful C handle holding the shared CLIME constraint matrix and
#' per-column simplex bases and LU factorizations behind an external pointer.
#' Advance the handle along a decreasing sequence of regularization values with
#' \code{\link{fastclime_step}} without restarting from \eqn{\mu = 1}.
#'
#' @param x Either an \code{n} by \code{d} data matrix or a \code{d} by \code{d}
#'   sample covariance matrix.
#' @param max_steps Positive integer specifying the cumulative maximum simplex
#'   steps allowed per column across all \code{\link{fastclime_step}} calls.
#'   Defaults to \code{500L}.
#' @param nthreads Positive integer specifying the default number of threads for
#'   column-level parallelization during \code{\link{fastclime_step}}. Defaults
#'   to \code{1L}.
#' @param shared_floor Logical flag enabling the cross-thread atomic floor.
#'   Defaults to \code{TRUE}.
#' @param max_nnz_per_col Optional positive integer capping nonzero entries
#'   (\code{|val| > 1e-5}) per column. Defaults to \code{NULL} (disabled).
#' @param stall_max Nonnegative integer zero-progress pivot limit. Defaults to
#'   \code{50L}. Set to \code{0L} to disable.
#' @param stall_eps Nonnegative numeric zero-progress threshold. Defaults to
#'   \code{1e-12}.
#'
#' @return An object with S3 class \code{"fastclime_state"} containing:
#' \item{ptr}{External pointer to the C solver handle (automatically freed on
#'   garbage collection, or explicitly via \code{\link{fastclime_free}}).}
#' \item{d}{Graph dimension.}
#' \item{cov.input}{Indicator of whether the input was a covariance matrix.}
#' \item{sigmahat}{Empirical \code{d} by \code{d} covariance matrix.}
#'
#' @seealso \code{\link{fastclime_step}}, \code{\link{fastclime_free}},
#'   \code{\link{fastclime}}.
#' @examples
#' \dontrun{
#' sim_obj <- fastclime.generator(n = 100, d = 20, vis = FALSE, verbose = FALSE)
#' state_obj <- fastclime_init(sim_obj$data, max_steps = 200L)
#' step1 <- fastclime_step(state_obj, 0.4)
#' step2 <- fastclime_step(state_obj, 0.2)
#' fastclime_free(state_obj)
#' }
#' @export
fastclime_init <- function(
  x,
  max_steps = 500L,
  nthreads = 1L,
  shared_floor = TRUE,
  max_nnz_per_col = NULL,
  stall_max = 50L,
  stall_eps = 1e-12
) {
  prepared <- prepare_CLIME_input(x)

  if (
    !is.numeric(max_steps) ||
      length(max_steps) != 1L ||
      !is.finite(max_steps) ||
      max_steps < 1 ||
      max_steps %% 1 != 0
  ) {
    stop("max_steps must be a single positive integer")
  }

  max_nnz_val <- validate_CLIME_controls(
    nthreads = nthreads,
    shared_floor = shared_floor,
    max_nnz_per_col = max_nnz_per_col,
    stall_max = stall_max,
    stall_eps = stall_eps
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
    PACKAGE = "fastclime"
  )

  state_obj <- list(
    ptr = handle_ptr,
    d = ncol(prepared$sigma_input),
    cov.input = prepared$cov.input,
    sigmahat = prepared$sigma_input
  )
  class(state_obj) <- "fastclime_state"
  return(state_obj)
}

#' Advance an incremental fastclime solver state to a target lambda
#'
#' Resumes each column's parametric simplex solver from its saved basis and LU
#' factorization until \code{mu <= target_lambda} (or a guard triggers), and
#' returns the precision matrix evaluated at \code{target_lambda}.
#'
#' @param state A \code{"fastclime_state"} object created by
#'   \code{\link{fastclime_init}}.
#' @param target_lambda Nonnegative scalar numeric regularization parameter.
#'   Must be non-increasing across successive calls on the same \code{state}.
#' @param symmetrize Logical flag controlling in-place Cai-Liu-Luo
#'   min-magnitude symmetrization (with upper-triangle tie break). Defaults to
#'   \code{TRUE}.
#' @param sparsity Logical flag indicating whether to return off-diagonal
#'   sparsity. Defaults to \code{FALSE}.
#' @param nthreads Optional positive integer overriding the handle's default
#'   thread count for this step. Defaults to \code{NULL}.
#'
#' @return A list with elements:
#' \item{icov}{A \code{d} by \code{d} numeric precision matrix at
#'   \code{target_lambda}.}
#' \item{lambda}{Scalar numeric \code{target_lambda}.}
#' \item{min_lambda}{Numeric vector of length \code{d} giving the smallest
#'   \code{mu} achieved per column so far.}
#' \item{status}{Character vector of length \code{d} giving per-column status.}
#' \item{steps}{Integer vector of length \code{d} giving cumulative simplex
#'   steps used per column.}
#' \item{effective_floor}{Scalar numeric giving the current shared floor.}
#' \item{all_reached}{Scalar logical indicating whether every column reached
#'   \code{target_lambda} without hitting a cap or guard.}
#' \item{sparsity}{Scalar numeric off-diagonal sparsity when
#'   \code{sparsity = TRUE}, or \code{NULL} otherwise.}
#'
#' @seealso \code{\link{fastclime_init}}, \code{\link{fastclime_free}},
#'   \code{\link{fastclime}}.
#' @export
fastclime_step <- function(
  state,
  target_lambda,
  symmetrize = TRUE,
  sparsity = FALSE,
  nthreads = NULL
) {
  if (!inherits(state, "fastclime_state")) {
    stop("state must be a 'fastclime_state' object created by fastclime_init()")
  }
  if (
    !is.numeric(target_lambda) ||
      length(target_lambda) != 1L ||
      !is.finite(target_lambda) ||
      target_lambda < 0
  ) {
    stop("target_lambda must be a single nonnegative finite numeric value")
  }
  if (
    !is.logical(symmetrize) ||
      length(symmetrize) != 1L ||
      is.na(symmetrize)
  ) {
    stop("symmetrize must be a single logical value (TRUE or FALSE)")
  }
  if (!is.logical(sparsity) || length(sparsity) != 1L || is.na(sparsity)) {
    stop("sparsity must be a single logical value (TRUE or FALSE)")
  }
  if (!is.null(nthreads)) {
    if (
      !is.numeric(nthreads) ||
        length(nthreads) != 1L ||
        !is.finite(nthreads) ||
        nthreads < 1 ||
        nthreads %% 1 != 0
    ) {
      stop("nthreads must be NULL or a single positive integer")
    }
  }

  step_out <- .Call(
    "C_parametric_step",
    state$ptr,
    target_lambda,
    symmetrize,
    sparsity,
    nthreads,
    PACKAGE = "fastclime"
  )
  return(step_out)
}

#' Release native memory held by a fastclime_state handle
#'
#' Explicitly frees all C solver states and LU factorizations owned by a
#' \code{"fastclime_state"} handle prior to garbage collection. Safe to call
#' multiple times.
#'
#' @param state A \code{"fastclime_state"} object created by
#'   \code{\link{fastclime_init}}.
#'
#' @return Invisibly returns \code{NULL}.
#' @seealso \code{\link{fastclime_init}}, \code{\link{fastclime_step}}.
#' @export
fastclime_free <- function(state) {
  if (!inherits(state, "fastclime_state")) {
    stop("state must be a 'fastclime_state' object created by fastclime_init()")
  }
  .Call("C_parametric_free", state$ptr, PACKAGE = "fastclime")
  return(invisible(NULL))
}

#' Print a fastclime_state handle
#'
#' @param x A \code{"fastclime_state"} object.
#' @param ... Unused additional arguments.
#' @return Invisibly returns \code{x}.
#' @method print fastclime_state
#' @export
print.fastclime_state <- function(x, ...) {
  info <- .Call("C_parametric_state_info", x$ptr, PACKAGE = "fastclime")
  if (!isTRUE(info$is_valid)) {
    cat("fastclime_state (freed / invalid)\n")
    return(invisible(x))
  }
  cat("fastclime_state\n")
  cat("  Graph dimension: ", info$d, "\n", sep = "")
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
