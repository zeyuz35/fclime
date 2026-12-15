#' Parametric simplex solver for the Dantzig selector
#'
#' Traces the Dantzig selector regularization path for sparse linear regression
#' using the primal-dual parametric simplex method.
#'
#' @param X Finite numeric \eqn{n \times d} design matrix.
#' @param y Finite numeric response vector of length `nrow(X)` (or `n x 1`
#'   matrix, dropped to a vector).
#' @param lambda Nonnegative finite numeric stopping floor (default `0.01`).
#' @param nlambda Positive integer maximum simplex breakpoints to store
#'   (default `50L`).
#' @param verbose Logical flag for completion messages (default `FALSE`).
#'
#' @details
#' Solves the linear program
#' \deqn{
#'   \hat{\beta}(\lambda) = \arg\min_{\beta \in \mathbb{R}^d} \|\beta\|_1
#'   \quad \mathrm{subject\ to} \quad
#'   \|X^\top (y - X \beta)\|_\infty \le \lambda,
#' }
#' with unscaled \eqn{X^\top X} and \eqn{X^\top y}, stopping when
#' \eqn{\mu \le \lambda} or after `nlambda` pivots. Extract solutions at a
#' target `lambda` via [dantzig.selector()] or [coef.dantzig()].
#'
#' @return Object of S3 class `"dantzig"`:
#' \item{X}{Numeric \eqn{n \times d} design matrix.}
#' \item{y}{Numeric length-`n` response vector.}
#' \item{BETA0}{Numeric \eqn{d \times \mathrm{validn}} path matrix of
#'   coefficient columns.}
#' \item{n0}{Integer `nrow(X)`.}
#' \item{d0}{Integer `ncol(X)`.}
#' \item{validn}{Integer number of recorded breakpoints (`1..nlambda`).}
#' \item{lambdalist}{Decreasing length-`validn` numeric breakpoint vector.}
#'
#' @references
#' Candes, E., & Tao, T. (2007). The Dantzig selector: Statistical estimation
#' when p is much larger than n. *Annals of Statistics*, 35(6), 2313-2351.
#'
#' Pang, H., Liu, H., & Vanderbei, R. (2014). The fastclime package for linear
#' programming and large-scale precision matrix estimation in R. *Journal of
#' Machine Learning Research*, 15, 489-493.
#'
#' @seealso [dantzig.selector()], [coef.dantzig()], [print.dantzig()],
#'   [dantzig.generator()], [fclime-package]
#' @examples
#' set.seed(123)
#' sim_obj <- dantzig.generator(n = 60, d = 20, sparsity = 0.2)
#' dantzig_obj <- dantzig(sim_obj$X0, sim_obj$y, lambda = 0.1, nlambda = 40L)
#' print(dantzig_obj)
#' beta_hat <- coef(dantzig_obj, lambda = 5)
#' length(beta_hat)
#' @export
dantzig <- function(X, y, lambda = 0.01, nlambda = 50L, verbose = FALSE) {
  assert_matrix(X, mode = "numeric", any.missing = FALSE)
  assert_numeric(X, finite = TRUE)
  y_vec <- if (is.matrix(y) && ncol(y) == 1L) drop(y) else y
  assert_numeric(
    y_vec,
    len = nrow(X),
    finite = TRUE,
    any.missing = FALSE,
    .var.name = "y"
  )
  assert_number(lambda, lower = 0, finite = TRUE)
  assert_int(nlambda, lower = 1L)
  assert_flag(verbose)

  n0 <- nrow(X)
  d0 <- ncol(X)
  X2 <- crossprod(X)
  Xy <- crossprod(X, y_vec)

  dantzig_out <- .C(
    "dantzig",
    as.double(X2),
    as.double(Xy),
    double(d0 * nlambda),
    as.integer(d0),
    as.double(lambda),
    as.integer(nlambda),
    double(nlambda),
    integer(1L),
    PACKAGE = "fclime"
  )

  validn <- dantzig_out[[8L]]
  BETA0 <- matrix(dantzig_out[[3L]], d0, nlambda)[,
    seq_len(validn),
    drop = FALSE
  ]
  lambdalist <- dantzig_out[[7L]][seq_len(validn)]

  result <- list(
    X = X,
    y = y_vec,
    BETA0 = BETA0,
    n0 = n0,
    d0 = d0,
    validn = validn,
    lambdalist = lambdalist
  )

  class(result) <- "dantzig"
  if (verbose) {
    message("Done!")
    flush.console()
  }
  return(result)
}

#' Print a dantzig object
#'
#' Prints the sample size, dimension, and recorded regularization path length
#' of a `"dantzig"` object.
#'
#' @param x A `"dantzig"` object returned by [dantzig()].
#' @param ... Unused additional arguments.
#' @return Invisibly returns `x`.
#' @seealso [dantzig()], [coef.dantzig()], [dantzig.selector()]
#' @method print dantzig
#' @export
print.dantzig <- function(x, ...) {
  cat("Dantzig selector path\n")
  cat("  Sample size: n =", x$n0, "\n")
  cat("  Dimension: d =", x$d0, "\n")
  cat("  Path length:", x$validn, "\n")
  return(invisible(x))
}

#' Extract coefficient vector at a target lambda from a dantzig object
#'
#' Selects the estimated regression coefficient vector at `lambda` from a
#' `"dantzig"` path object by delegating to [dantzig.selector()].
#'
#' @param object A `"dantzig"` object returned by [dantzig()].
#' @param lambda Nonnegative finite scalar numeric regularization parameter.
#' @param ... Unused additional arguments.
#'
#' @return Numeric regression coefficient vector of length `object$d0`.
#' @seealso [dantzig()], [dantzig.selector()]
#' @examples
#' set.seed(123)
#' sim_obj <- dantzig.generator(n = 60, d = 20, sparsity = 0.2)
#' dantzig_obj <- dantzig(sim_obj$X0, sim_obj$y, lambda = 0.1, nlambda = 40L)
#' coef(dantzig_obj, lambda = 5)
#' @method coef dantzig
#' @export
coef.dantzig <- function(object, lambda, ...) {
  return(dantzig.selector(object, lambda = lambda))
}
