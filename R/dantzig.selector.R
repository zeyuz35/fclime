#' @title Select Dantzig Selector Solution
#' @description Selects the regression coefficient vector at a target
#'   \code{lambda} from a \code{"dantzig"} path object.
#' @param object A \code{"dantzig"} object returned by \code{\link{dantzig}}.
#' @param lambda Nonnegative scalar numeric target regularization parameter.
#' @return Numeric regression coefficient vector.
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
