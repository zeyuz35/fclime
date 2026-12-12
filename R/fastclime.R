# Package: fastclime
# fastclime(): Main Function
# Authors: Haotian Pang, Di Qi, Han Liu and Robert Vanderbei
# Emails: <hpang@princeton.edu>, <dqi@princeton.edu>, <hanliu@princeton.edu>
# and <rvdb@princeton.edu>
# Date: April 22nd 2016
# Version: 1.4.1

#' The main solver for fastclime package
#'
#' A fast parametric simplex solver for constrained l1 minimization approach to
#' sparse precision matrix estimation.
#'
#' @param x Either an \code{n} by \code{d} data matrix or a \code{d} by \code{d}
#'   sample covariance matrix. Symmetry is checked automatically to distinguish
#'   the two (\code{n} is the sample size and \code{d} is the dimension).
#' @param lambda.min Smallest value of lambda to explore. Defaults to
#'   \code{0.1}. If \code{nlambda} is large enough,
#'   \code{\link{fastclime.selector}} can recover solutions across all lambda
#'   values from \code{1} down to \code{lambda.min}.
#' @param nlambda Maximum path length to compute. Defaults to \code{50}.
#' @param sparsity Logical flag indicating whether to compute per-step
#'   off-diagonal sparsity along the path. Defaults to \code{TRUE}. Set to
#'   \code{FALSE} to omit \code{sparsity} (returned as \code{NULL}).
#' @param nthreads Positive integer specifying the number of threads for
#'   column-level parallelization in the C solver. Defaults to \code{1L} (serial
#'   execution). Uses OpenMP when compiled with OpenMP support, or POSIX threads
#'   on Unix/macOS builds without OpenMP.
#'
#' @details
#' This program uses the parametric simplex linear programming method to solve
#' the CLIME (Constrained \eqn{\ell_1} Minimization Sparse Precision Matrix
#' Estimation) problem:
#' \deqn{\min ||\Omega||_1 \quad \mathrm{subject\ to} \quad
#'   ||\hat{\Sigma} \Omega - I||_\infty \le \lambda}
#' where \eqn{\hat{\Sigma}} is the empirical covariance matrix and \eqn{\Omega}
#' is the precision matrix. For fixed-tolerance CLIME variants with additional
#' design constraints used in high-dimensional quantile regression inference,
#' see \code{\link{fastclime.BK17}} (Bradic and Kolar, 2017) and
#' \code{\link{fastclime.ZKL15}} (Zhao, Kolar and Liu, 2015).
#'
#' @note
#' The solver stops when either \code{nlambda} iterations or \code{lambda.min}
#' is reached for each column. \code{lambdamtx} and \code{icovlist} are used by
#' \code{\link{fastclime.selector}}.
#'
#' @return An object with S3 class \code{"fastclime"}:
#' \item{data}{Input \code{n} by \code{d} data matrix or \code{d} by \code{d}
#'   sample covariance matrix.}
#' \item{cov.input}{Indicator of whether the input was a covariance matrix.}
#' \item{sigmahat}{Empirical covariance matrix (equals \code{data} when
#'   \code{cov.input} is 1).}
#' \item{maxnlambda}{Actual path length across all columns (at most
#'   \code{nlambda}).}
#' \item{lambdamtx}{A \code{maxnlambda} by \code{d} matrix of regularization
#'   parameters per column, zero-padded after a column reaches
#'   \code{lambda.min}.}
#' \item{icovlist}{A \code{maxnlambda}-element list of \code{d} by \code{d}
#'   precision matrices along the path.}
#' \item{sparsity}{Numeric vector of length \code{maxnlambda} giving
#'   off-diagonal sparsity at each path step when \code{sparsity = TRUE}, or
#'   \code{NULL} when \code{sparsity = FALSE}.}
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
#' @seealso \code{\link{fastclime.BK17}}, \code{\link{fastclime.ZKL15}},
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
#' }
#' @export
fastclime <- function(
  x,
  lambda.min = 0.1,
  nlambda = 50,
  sparsity = TRUE,
  nthreads = 1L
) {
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
    !is.numeric(nthreads) ||
      length(nthreads) != 1L ||
      !is.finite(nthreads) ||
      nthreads < 1 ||
      nthreads %% 1 != 0
  ) {
    stop("nthreads must be a single positive integer")
  }

  cov.input <- 1
  sigma_input <- input_mat

  if (!isSymmetric(input_mat)) {
    n_obs <- nrow(sigma_input)
    sigma_input <- cov(input_mat) * (1 - 1 / n_obs)
    cov.input <- 0
  }

  param_out <- .Call(
    "C_parametric",
    sigma_input,
    lambda.min,
    nlambda,
    sparsity,
    nthreads,
    PACKAGE = "fastclime"
  )

  result <- list(
    "data" = input_mat,
    "cov.input" = cov.input,
    "sigmahat" = sigma_input,
    "maxnlambda" = param_out$maxnlambda,
    "lambdamtx" = param_out$lambdamtx,
    "icovlist" = param_out$icovlist,
    "sparsity" = param_out$sparsity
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
