#' @title Fast Linear Programming Solver
#' @description Solves linear programming problems using the simplex method
#' @export
fastlp <- function(obj, mat, rhs, lambda = 0, verbose = FALSE) {
  assert_matrix(mat, mode = "numeric", any.missing = FALSE)
  assert_numeric(mat, finite = TRUE)
  n_rows <- nrow(mat)
  n_cols <- ncol(mat)

  assert_numeric(obj, len = n_cols, finite = TRUE, any.missing = FALSE)
  assert_numeric(rhs, len = n_rows, finite = TRUE, any.missing = FALSE)
  assert_number(lambda, finite = TRUE)
  assert_flag(verbose)

  LP_out <- .C(
    "fastlp",
    as.double(obj),
    as.double(t(mat)),
    as.double(rhs),
    as.integer(n_rows),
    as.integer(n_cols),
    double(n_cols),
    integer(1L),
    as.double(lambda),
    PACKAGE = "fastclime"
  )

  opt_vec <- LP_out[[6L]]
  status <- LP_out[[7L]]

  switch(
    as.character(status),
    "0" = if (verbose) {
      message("optimal solution found!")
      flush.console()
    },
    "1" = stop("The problem is infeasible!"),
    "2" = stop("The problem is unbounded!"),
    stop("Unexpected solver status: ", status)
  )
  return(opt_vec)
}
