#' @title Select Dantzig Selector Solution
#' @description Selects the appropriate solution from the Dantzig selector path
#' @export
dantzig.selector <- function(lambdalist, BETA0, lambda) {
  assert_matrix(BETA0, mode = "numeric", min.cols = 1L, any.missing = FALSE)
  assert_numeric(
    lambdalist,
    len = ncol(BETA0),
    finite = TRUE,
    any.missing = FALSE
  )
  assert_number(lambda, lower = 0, finite = TRUE)

  n_steps <- length(lambdalist)
  col_idx <- if (lambdalist[n_steps] > lambda) {
    n_steps
  } else {
    which.max(lambdalist <= lambda)
  }
  return(BETA0[, col_idx])
}
