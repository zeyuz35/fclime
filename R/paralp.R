#' Parameterized linear programming solver via the parametric simplex method
#'
#' Solves a linearly perturbed standard-form linear program at `lambda` using
#' the parametric simplex algorithm.
#'
#' @param obj Length-`ncol(mat)` finite numeric base objective vector.
#' @param mat Finite numeric \eqn{m \times n} constraint matrix (must be a
#'   matrix even when `m = 1` or `n = 1`).
#' @param rhs Length-`nrow(mat)` finite numeric base right-hand side vector.
#' @param obj_bar Length-`ncol(mat)` nonnegative finite numeric objective
#'   perturbation vector.
#' @param rhs_bar Length-`nrow(mat)` nonnegative finite numeric right-hand side
#'   perturbation vector.
#' @param lambda Finite numeric target parameter (default `0`, stopping
#'   tolerance floored internally at `1e-8`).
#' @param verbose Logical flag for completion messages (default `FALSE`).
#'
#' @details
#' Solves
#' \deqn{
#'   \max_{x \in \mathbb{R}^n}
#'     (\mathrm{obj} - \lambda\,\mathrm{obj\_bar})^\top x
#'   \quad \mathrm{subject\ to} \quad
#'   \mathrm{mat}\, x \le \mathrm{rhs} + \lambda\,\mathrm{rhs\_bar}, \quad
#'   x \ge 0,
#' }
#' pivoting until \eqn{\mu \le \max(\lambda, 10^{-8})} (capped at 1,000,000
#' pivots) and evaluating \eqn{x_B(\lambda_+) = b_B + \lambda_+ \bar{b}_B} at
#' \eqn{\lambda_+ = \max(\lambda, 0)}. Errors if infeasible or unbounded.
#'
#' @return Numeric length-`ncol(mat)` optimal primal solution vector at
#'   `lambda`.
#'
#' @references
#' Vanderbei, R. J. (2014). *Linear Programming: Foundations and Extensions*
#' (4th ed.). Springer.
#'
#' Pang, H., Liu, H., & Vanderbei, R. (2014). The fastclime package for linear
#' programming and large-scale precision matrix estimation in R. *Journal of
#' Machine Learning Research*, 15, 489-493.
#'
#' @seealso [fastlp()], [fclime()], [fclime-package]
#' @examples
#' mat <- matrix(c(-1, -1, 0, 1, -2, 1), nrow = 3)
#' rhs <- c(-1, -2, 1)
#' obj <- c(-2, 3)
#' obj_bar <- c(1, 1)
#' rhs_bar <- c(1, 1, 1)
#' paralp(obj, mat, rhs, obj_bar, rhs_bar, lambda = 0)
#' @export
paralp <- function(
  obj,
  mat,
  rhs,
  obj_bar,
  rhs_bar,
  lambda = 0,
  verbose = FALSE
) {
  assert_matrix(mat, mode = "numeric", any.missing = FALSE)
  assert_numeric(mat, finite = TRUE)
  n_rows <- nrow(mat)
  n_cols <- ncol(mat)

  assert_numeric(obj, len = n_cols, finite = TRUE, any.missing = FALSE)
  assert_numeric(rhs, len = n_rows, finite = TRUE, any.missing = FALSE)
  assert_numeric(
    obj_bar,
    len = n_cols,
    lower = 0,
    finite = TRUE,
    any.missing = FALSE
  )
  assert_numeric(
    rhs_bar,
    len = n_rows,
    lower = 0,
    finite = TRUE,
    any.missing = FALSE
  )
  assert_number(lambda, finite = TRUE)
  assert_flag(verbose)

  LP_out <- .C(
    "paralp",
    as.double(obj),
    as.double(t(mat)),
    as.double(rhs),
    as.integer(n_rows),
    as.integer(n_cols),
    double(n_cols),
    integer(1L),
    as.double(lambda),
    as.double(rhs_bar),
    as.double(obj_bar),
    PACKAGE = "fclime"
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
