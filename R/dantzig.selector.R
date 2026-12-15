#' Select Dantzig selector regression coefficients at a target lambda
#'
#' Returns the first column of `object$BETA0` where
#' `object$lambdalist <= lambda`, or the last column if all stored breakpoints
#' exceed `lambda`.
#'
#' @param object A `"dantzig"` object returned by [dantzig()].
#' @param lambda Nonnegative finite numeric scalar target parameter.
#'
#' @return Numeric coefficient vector of length `object$d0`.
#' @seealso [dantzig()], [coef.dantzig()], [dantzig.generator()]
#' @examples
#' set.seed(123)
#' sim_obj <- dantzig.generator(n = 60, d = 20, sparsity = 0.2)
#' dantzig_obj <- dantzig(sim_obj$X0, sim_obj$y, lambda = 0.1, nlambda = 40L)
#' beta_hat <- dantzig.selector(dantzig_obj, lambda = 5)
#' length(beta_hat)
#' @export
dantzig.selector <- function(object, lambda) {
  assert_class(object, "dantzig")
  assert_number(lambda, lower = 0, finite = TRUE)

  BETA0 <- object$BETA0
  lambdalist <- object$lambdalist
  assert_matrix(BETA0, mode = "numeric", min.cols = 1L, any.missing = FALSE)
  assert_numeric(
    lambdalist,
    len = ncol(BETA0),
    finite = TRUE,
    any.missing = FALSE
  )

  n_steps <- length(lambdalist)
  col_idx <- if (lambdalist[n_steps] > lambda) {
    n_steps
  } else {
    which.max(lambdalist <= lambda)
  }
  return(BETA0[, col_idx])
}
