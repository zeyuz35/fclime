#' Generic linear programming solver via the parametric simplex method
#'
#' Solves a standard-form linear program using the self-dual parametric simplex
#' algorithm.
#'
#' @param obj Length-`ncol(mat)` finite numeric objective vector.
#' @param mat Finite numeric \eqn{m \times n} constraint matrix (must be a
#'   matrix even when `m = 1` or `n = 1`).
#' @param rhs Length-`nrow(mat)` finite numeric right-hand side vector.
#' @param lambda Finite numeric stopping threshold on \eqn{\mu} (default `0`,
#'   floored internally at `1e-8`).
#' @param verbose Logical flag for completion messages (default `FALSE`).
#'
#' @details
#' Solves
#' \deqn{
#'   \max_{x \in \mathbb{R}^n} \mathrm{obj}^\top x
#'   \quad \mathrm{subject\ to} \quad
#'   \mathrm{mat}\, x \le \mathrm{rhs}, \quad x \ge 0,
#' }
#' pivoting with unit perturbations until \eqn{\mu \le \max(\lambda, 10^{-8})}
#' (capped at 1,000,000 pivots) and returning the unperturbed basic primal
#' solution. Errors if infeasible or unbounded.
#'
#' @section Requirements:
#' Problems must be in standard maximization inequality form: negate `obj` to
#' minimize, split equalities into two opposite inequalities, and split free
#' variables as \eqn{x = x^+ - x^-} with \eqn{x^+, x^- \ge 0}.
#'
#' @return Numeric length-`ncol(mat)` optimal primal solution vector.
#'
#' @references
#' Vanderbei, R. J. (2014). *Linear Programming: Foundations and Extensions*
#' (4th ed.). Springer.
#'
#' Pang, H., Liu, H., & Vanderbei, R. (2014). The fastclime package for linear
#' programming and large-scale precision matrix estimation in R. *Journal of
#' Machine Learning Research*, 15, 489-493.
#'
#' @seealso [paralp()], [fclime()], [fclime.BK17()], [fclime.ZKL15()],
#'   [fclime-package]
#' @examples
#' mat <- matrix(c(-1, -1, 0, 1, -2, 1), nrow = 3)
#' rhs <- c(-1, -2, 1)
#' obj <- c(-2, 3)
#' fastlp(obj, mat, rhs)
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
