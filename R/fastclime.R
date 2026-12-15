# Package: fastclime
# fastclime(): Main Function
# Authors: Haotian Pang, Di Qi, Han Liu and Robert Vanderbei
# Emails: <hpang@princeton.edu>, <dqi@princeton.edu>, <hanliu@princeton.edu>
# and <rvdb@princeton.edu>
# Date: April 22nd 2016
# Version: 1.4.1

#' Validate and prepare data or covariance input for CLIME solvers
#'
#' Validates matrix or data frame input and converts a raw data matrix into its
#' centered maximum-likelihood sample covariance matrix.
#'
#' @param x Numeric matrix or data frame (`n x d` data or symmetric `d x d`
#'   covariance matrix).
#'
#' @return A list with `data`, `sigma_input`, and `cov.input` (`1` for
#'   covariance input, `0` for data input).
#' @keywords internal
prepare_CLIME_input <- function(x) {
  input_mat <- if (is.data.frame(x)) data.matrix(x) else x
  if (!is.matrix(input_mat) || !is.numeric(input_mat)) {
    stop("x must be a numeric matrix or data frame")
  }
  if (any(!is.finite(input_mat))) {
    stop("x must not contain NA, NaN, or Inf values")
  }
  if (nrow(input_mat) < 2L || ncol(input_mat) < 1L) {
    stop("x must have at least 2 rows and 1 column")
  }

  cov.input <- 1
  sigma_input <- input_mat

  if (!isSymmetric(input_mat)) {
    n_obs <- nrow(sigma_input)
    sigma_input <- cov(input_mat) * (1 - 1 / n_obs)
    cov.input <- 0
  }

  return(list(
    data = input_mat,
    sigma_input = sigma_input,
    cov.input = cov.input
  ))
}

#' Validate shared parametric solver control arguments
#'
#' Checks scalar flags, thread count, and degeneracy guard parameters shared by
#' \code{\link{fastclime}} and \code{\link{fastclime_init}}.
#'
#' @param nthreads Positive integer thread count.
#' @param shared_floor Scalar logical flag.
#' @param max_nnz_per_col \code{NULL} or positive integer per-column nonzero
#'   cap.
#' @param stall_max Nonnegative integer zero-progress pivot limit.
#' @param stall_eps Nonnegative numeric zero-progress threshold.
#'
#' @return Validated integer `max_nnz_per_col` (`0L` when disabled).
#' @keywords internal
validate_CLIME_controls <- function(
  nthreads,
  shared_floor,
  max_nnz_per_col,
  stall_max,
  stall_eps
) {
  if (
    !is.numeric(nthreads) ||
      length(nthreads) != 1L ||
      !is.finite(nthreads) ||
      nthreads < 1 ||
      nthreads %% 1 != 0
  ) {
    stop("nthreads must be a single positive integer")
  }
  if (
    !is.logical(shared_floor) ||
      length(shared_floor) != 1L ||
      is.na(shared_floor)
  ) {
    stop("shared_floor must be a single logical value (TRUE or FALSE)")
  }

  max_nnz_val <- 0L
  if (!is.null(max_nnz_per_col)) {
    if (
      !is.numeric(max_nnz_per_col) ||
        length(max_nnz_per_col) != 1L ||
        !is.finite(max_nnz_per_col) ||
        max_nnz_per_col < 1 ||
        max_nnz_per_col %% 1 != 0
    ) {
      stop("max_nnz_per_col must be NULL or a single positive integer")
    }
    max_nnz_val <- max_nnz_per_col
  }

  if (
    !is.numeric(stall_max) ||
      length(stall_max) != 1L ||
      !is.finite(stall_max) ||
      stall_max < 0 ||
      stall_max %% 1 != 0
  ) {
    stop("stall_max must be a single nonnegative integer")
  }
  if (
    !is.numeric(stall_eps) ||
      length(stall_eps) != 1L ||
      !is.finite(stall_eps) ||
      stall_eps < 0
  ) {
    stop("stall_eps must be a single nonnegative numeric value")
  }

  return(max_nnz_val)
}

#' The main solver for fastclime package
#'
#' A fast parametric simplex solver for constrained l1 minimization approach to
#' sparse precision matrix estimation.
#'
#' @param x Either an \code{n} by \code{d} data matrix or a \code{d} by \code{d}
#'   sample covariance matrix. Symmetry is checked automatically to distinguish
#'   the two (\code{n} is the sample size and \code{d} is the dimension).
#' @param lambda.min Smallest value of lambda to explore when
#'   \code{lambda_grid} is \code{NULL}. Defaults to \code{0.1}. Ignored when
#'   \code{lambda_grid} is supplied, in which case the solver targets
#'   \code{min(lambda_grid)}.
#' @param nlambda Maximum simplex pivot steps per column. Defaults to
#'   \code{50}. In raw-pivot mode (\code{lambda_grid = NULL}), this also caps
#'   the returned path length.
#' @param sparsity Logical flag indicating whether to compute per-step
#'   off-diagonal sparsity along the path. Defaults to \code{TRUE}. Set to
#'   \code{FALSE} to omit \code{sparsity} (returned as \code{NULL}).
#' @param nthreads Positive integer specifying the number of threads for
#'   column-level parallelization in the C solver. Defaults to \code{1L} (serial
#'   execution). Uses OpenMP when compiled with OpenMP support, or POSIX threads
#'   on Unix/macOS builds without OpenMP.
#' @param lambda_grid Optional decreasing (non-increasing) numeric vector of
#'   nonnegative regularization values. When supplied, each column snapshots its
#'   exact LP solution only when \code{mu} crosses \code{lambda_grid[g]},
#'   allocating \code{length(lambda_grid)} matrices instead of one matrix per
#'   simplex pivot and removing \code{\link{fastclime.selector}} overhead.
#' @param symmetrize Logical flag controlling in-place Cai-Liu-Luo
#'   min-magnitude symmetrization (with upper-triangle tie break, matching
#'   \code{\link{fastclime.selector}}) inside C. Defaults to \code{TRUE} when
#'   \code{lambda_grid} is supplied and \code{FALSE} in raw-pivot mode.
#' @param shared_floor Logical flag enabling a cross-thread atomic floor. When
#'   \code{TRUE} (the default), if any column terminates early at
#'   \code{mu_clip} above the target floor (due to \code{nlambda},
#'   \code{max_nnz_per_col}, \code{stall_max}, or infeasibility), the shared
#'   floor is raised to \code{max(effective_floor, mu_clip)} so remaining
#'   columns abort once \code{mu <= effective_floor}.
#' @param max_nnz_per_col Optional positive integer capping the number of
#'   nonzero entries (\code{|val| > 1e-5}) permitted per column, useful in
#'   rank-deficient regimes (\code{n < d}) to bound support size. Defaults to
#'   \code{NULL} (disabled).
#' @param stall_max Nonnegative integer specifying the zero-progress pivot
#'   limit \code{M}. A column terminates with status \code{"stall"} after
#'   \code{M} consecutive pivots that fail to reduce its smallest achieved
#'   \code{mu} by at least \code{stall_eps}. Defaults to \code{50L}. Set to
#'   \code{0L} to disable.
#' @param stall_eps Nonnegative numeric threshold for the zero-progress pivot
#'   detector. Defaults to \code{1e-12}.
#'
#' @details
#' This program uses the parametric simplex linear programming method to solve
#' the CLIME (Constrained \eqn{\ell_1} Minimization Sparse Precision Matrix
#' Estimation) problem:
#' \deqn{\min ||\Omega||_1 \quad \mathrm{subject\ to} \quad
#'   ||\hat{\Sigma} \Omega - I||_\infty \le \lambda}
#' where \eqn{\hat{\Sigma}} is the empirical covariance matrix and \eqn{\Omega}
#' is the precision matrix. For incremental, zero-restart stepping across a
#' regularization path (e.g., cross-validation with early stopping), see
#' \code{\link{fastclime_init}} and \code{\link{fastclime_step}}. For
#' fixed-tolerance CLIME variants with additional design constraints used in
#' high-dimensional quantile regression inference, see
#' \code{\link{fastclime.BK17}} (Bradic and Kolar, 2017) and
#' \code{\link{fastclime.ZKL15}} (Zhao, Kolar and Liu, 2015).
#'
#' @note
#' In raw-pivot mode (\code{lambda_grid = NULL}), the solver stops when either
#' \code{nlambda} iterations, \code{lambda.min}, the shared floor, or a
#' degeneracy guard is reached for each column. \code{lambdamtx} and
#' \code{icovlist} are used by \code{\link{fastclime.selector}}.
#'
#' @return An object with S3 class \code{"fastclime"}:
#' \item{data}{Input \code{n} by \code{d} data matrix or \code{d} by \code{d}
#'   sample covariance matrix.}
#' \item{cov.input}{Indicator of whether the input was a covariance matrix.}
#' \item{sigmahat}{Empirical covariance matrix (equals \code{data} when
#'   \code{cov.input} is 1).}
#' \item{maxnlambda}{Actual path length across all columns (at most
#'   \code{nlambda} in raw-pivot mode, or \code{length(lambda_grid)} in grid
#'   mode).}
#' \item{lambdamtx}{A \code{maxnlambda} by \code{d} matrix of regularization
#'   parameters per column.}
#' \item{icovlist}{A \code{maxnlambda}-element list of \code{d} by \code{d}
#'   precision matrices along the path.}
#' \item{sparsity}{Numeric vector of length \code{maxnlambda} giving
#'   off-diagonal sparsity at each path step when \code{sparsity = TRUE}, or
#'   \code{NULL} when \code{sparsity = FALSE}.}
#' \item{lambda_grid}{The evaluated grid vector in grid mode, or \code{NULL} in
#'   raw-pivot mode.}
#' \item{min_lambda}{Numeric vector of length \code{d} giving the smallest
#'   \code{mu} achieved by each column.}
#' \item{status}{Character vector of length \code{d} reporting per-column
#'   termination status (\code{"ok"}, \code{"max_steps"}, \code{"floor_abort"},
#'   \code{"max_nnz"}, \code{"stall"}, or \code{"infeasible"}).}
#' \item{effective_floor}{Scalar numeric giving the final shared floor across
#'   columns.}
#'
#' @author
#' Haotian Pang, Han Liu and Robert Vanderbei \cr
#' Maintainer: Haotian Pang<hpang@princeton.edu>
#'
#' @references
#' Cai, T., Liu, W., & Luo, X. (2011). A constrained \eqn{\ell_1} minimization
#' approach to sparse precision matrix estimation. \emph{Journal of the American
#' Statistical Association}, 106(494), 594-607. \cr
#' Cai, T., and Liu, W. (2011). A Dantzig selector-type estimator for
#' statistical estimation. \emph{Annals of Statistics}, 39(5). \cr
#' Pang, H., Liu, H., & Vanderbei, R. (2014). The fastclime package for linear
#' programming and large-scale precision matrix estimation in R. \emph{Journal
#' of Machine Learning Research}, 15, 489-493.
#'
#' @seealso \code{\link{fastclime_init}}, \code{\link{fastclime_step}},
#'   \code{\link{fastclime.BK17}}, \code{\link{fastclime.ZKL15}},
#'   \code{\link{fastclime.generator}}, \code{\link{fastclime.plot}},
#'   \code{\link{fastclime.selector}} and \code{\link{fastclime-package}}.
#' @examples
#' \dontrun{
#' sim_obj <- fastclime.generator(n = 100, d = 20)
#' fastclime_obj <- fastclime(sim_obj$data, 0.1)
#' selector_obj <- fastclime.selector(
#'   fastclime_obj$lambdamtx,
#'   fastclime_obj$icovlist,
#'   0.2
#' )
#' fastclime.plot(selector_obj$adaj)
#'
#' grid_vec <- seq(0.6, 0.1, length.out = 10)
#' grid_obj <- fastclime(sim_obj$data, nlambda = 200, lambda_grid = grid_vec)
#' }
#' @export
fastclime <- function(
  x,
  lambda.min = 0.1,
  nlambda = 50,
  sparsity = TRUE,
  nthreads = 1L,
  lambda_grid = NULL,
  symmetrize = !is.null(lambda_grid),
  shared_floor = TRUE,
  max_nnz_per_col = NULL,
  stall_max = 50L,
  stall_eps = 1e-12
) {
  prepared <- prepare_CLIME_input(x)

  if (
    !is.numeric(lambda.min) ||
      length(lambda.min) != 1L ||
      !is.finite(lambda.min) ||
      lambda.min < 0
  ) {
    stop("lambda.min must be a single nonnegative numeric value")
  }
  if (
    !is.numeric(nlambda) ||
      length(nlambda) != 1L ||
      !is.finite(nlambda) ||
      nlambda < 1
  ) {
    stop("nlambda must be a single positive integer")
  }
  if (!is.logical(sparsity) || length(sparsity) != 1L || is.na(sparsity)) {
    stop("sparsity must be a single logical value (TRUE or FALSE)")
  }
  if (
    !is.logical(symmetrize) ||
      length(symmetrize) != 1L ||
      is.na(symmetrize)
  ) {
    stop("symmetrize must be a single logical value (TRUE or FALSE)")
  }

  if (!is.null(lambda_grid)) {
    if (
      !is.numeric(lambda_grid) ||
        length(lambda_grid) < 1L ||
        any(!is.finite(lambda_grid)) ||
        any(lambda_grid < 0) ||
        (length(lambda_grid) > 1L && any(diff(lambda_grid) > 0))
    ) {
      stop(
        "lambda_grid must be a decreasing numeric vector of nonnegative values"
      )
    }
  }

  max_nnz_val <- validate_CLIME_controls(
    nthreads = nthreads,
    shared_floor = shared_floor,
    max_nnz_per_col = max_nnz_per_col,
    stall_max = stall_max,
    stall_eps = stall_eps
  )

  param_out <- .Call(
    "C_parametric",
    prepared$sigma_input,
    lambda.min,
    nlambda,
    sparsity,
    nthreads,
    lambda_grid,
    symmetrize,
    shared_floor,
    max_nnz_val,
    stall_max,
    stall_eps,
    PACKAGE = "fastclime"
  )

  result <- list(
    "data" = prepared$data,
    "cov.input" = prepared$cov.input,
    "sigmahat" = prepared$sigma_input,
    "maxnlambda" = param_out$maxnlambda,
    "lambdamtx" = param_out$lambdamtx,
    "icovlist" = param_out$icovlist,
    "sparsity" = param_out$sparsity,
    "lambda_grid" = if (is.null(lambda_grid)) NULL else as.double(lambda_grid),
    "min_lambda" = param_out$min_lambda,
    "status" = param_out$status,
    "effective_floor" = param_out$effective_floor
  )

  class(result) <- "fastclime"
  message("Done!                     \n", appendLF = FALSE)
  flush.console()
  return(result)
}

#' Print a fastclime object
#'
#' @param x A \code{"fastclime"} object.
#' @param ... Unused additional arguments.
#' @return Invisibly returns \code{x}.
#' @export
print.fastclime <- function(x, ...) {
  if (x$cov.input) {
    cat("Input: The Covariance Matrix\n")
  } else {
    cat("Input: The Data Matrix\n")
  }
  cat("Path length: ", x$maxnlambda, "\n", sep = "")
  cat("Graph dimension: ", ncol(x$data), "\n", sep = "")
  if (!is.null(x$sparsity)) {
    cat(
      "Sparsity range: ",
      round(min(x$sparsity), 4),
      " -----> ",
      round(max(x$sparsity), 4),
      "\n",
      sep = ""
    )
  } else {
    cat("Sparsity: not computed\n")
  }
  return(invisible(x))
}

#' Plot sparsity along a fastclime regularization path
#'
#' @param x A \code{"fastclime"} object.
#' @param ... Unused additional arguments.
#' @return Invisibly returns \code{NULL}.
#' @export
plot.fastclime <- function(x, ...) {
  # Use the first column of lambdamtx for the x-axis, as lambdas are
  # mostly synchronized in the parametric path.
  lambda_seq <- x$lambdamtx[, 1]
  valid <- lambda_seq > 0

  if (!any(valid)) {
    stop("No positive lambda values found to plot.")
  }

  sp_valid <- if (is.null(x$sparsity)) {
    n_dim <- ncol(x$icovlist[[1L]])
    denom <- n_dim * (n_dim - 1)
    if (denom == 0) {
      numeric(sum(valid))
    } else {
      vapply(
        x$icovlist[valid],
        function(icov_mat) {
          diag(icov_mat) <- 0
          return(sum(abs(icov_mat) > 1e-5) / denom)
        },
        numeric(1L)
      )
    }
  } else {
    x$sparsity[valid]
  }

  plot(
    lambda_seq[valid],
    sp_valid,
    log = "x",
    xlab = "Regularization Parameter (Lambda)",
    ylab = "Sparsity Level",
    type = "l",
    main = "Sparsity vs. Regularization Path",
    panel.first = grid()
  )
  return(invisible(NULL))
}
