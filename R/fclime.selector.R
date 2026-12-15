#' Select precision matrix and graph structure for a target lambda
#'
#' Extracts and min-magnitude symmetrizes the precision matrix at `lambda` from
#' a `"fclime"` path object, optionally constructing the sparse adjacency
#' matrix and edge density.
#'
#' @param object A `"fclime"` object returned by [fclime()].
#' @param lambda Nonnegative finite numeric scalar target parameter.
#' @param adj Logical flag to construct sparse `adj` and compute `sparsity`
#'   (default `TRUE`). Set `FALSE` to return `NULL` for both.
#'
#' @details
#' For each column \eqn{j}, selects the first path step \eqn{k_j} with
#' `object$lambdamtx[k_j, j] <= lambda` (falling back to the last step with a
#' warning if unreached), then applies Cai-Liu-Luo min-magnitude symmetrization
#' with upper-triangle tie breaking:
#' \eqn{\tilde{\Omega}_{ij} = \tilde{\Omega}_{ji} = \hat{\Omega}_{ij}} if
#' \eqn{|\hat{\Omega}_{ij}| \le |\hat{\Omega}_{ji}|} and
#' \eqn{\hat{\Omega}_{ji}} otherwise. When `adj = TRUE`, off-diagonal entries
#' with \eqn{|\tilde{\Omega}_{ij}| > 10^{-5}} form `adj` and `sparsity` equals
#' \eqn{\sum_{i \ne j} \mathrm{adj}_{ij} / (d(d - 1))}.
#'
#' @return Object of S3 class `"fclime.selector"`:
#' \item{icov}{Symmetric \eqn{d \times d} numeric precision matrix.}
#' \item{adj}{Sparse \eqn{d \times d} binary `Matrix` (zero diagonal), or
#'   `NULL` when `adj = FALSE`.}
#' \item{sparsity}{Scalar numeric off-diagonal edge density in `[0, 1]`, or
#'   `NULL` when `adj = FALSE`.}
#'
#' @references
#' Cai, T., Liu, W., & Luo, X. (2011). A constrained \eqn{\ell_1} minimization
#' approach to sparse precision matrix estimation. *Journal of the American
#' Statistical Association*, 106(494), 594-607.
#'
#' Pang, H., Liu, H., & Vanderbei, R. (2014). The fastclime package for linear
#' programming and large-scale precision matrix estimation in R. *Journal of
#' Machine Learning Research*, 15, 489-493.
#'
#' @seealso [fclime()], [coef.fclime()], [plot.fclime.selector()],
#'   [fclime-package]
#' @examples
#' set.seed(123)
#' sim_obj <- fclime.generator(n = 60, d = 10, graph = "band")
#' fclime_obj <- fclime(sim_obj$data, nlambda = 15L)
#' sel_obj <- fclime.selector(
#'   fclime_obj,
#'   lambda = fclime_obj$lambda_grid[10L]
#' )
#' sel_obj$sparsity
#' @export
fclime.selector <- function(object, lambda, adj = TRUE) {
  assert_class(object, "fclime")
  assert_number(lambda, lower = 0, finite = TRUE)
  assert_flag(adj)

  lambda_mat <- object$lambdamtx
  icovlist <- object$icovlist
  assert_matrix(
    lambda_mat,
    mode = "numeric",
    min.rows = 1L,
    min.cols = 1L,
    any.missing = FALSE
  )

  n_path <- nrow(lambda_mat)
  n_dim <- ncol(lambda_mat)
  icov <- matrix(0, n_dim, n_dim)
  threshold <- 1e-5

  seq_idx <- colSums(lambda_mat > lambda)
  step_idx <- pmin(seq_idx + 1L, n_path)

  for (col_idx in seq_len(n_dim)) {
    icov[, col_idx] <- icovlist[[step_idx[col_idx]]][, col_idx]
  }

  icov <- symmetrize_CLIME_min(icov)

  if (adj) {
    icov_offdiag <- icov
    diag(icov_offdiag) <- 0
    adj_mat <- Matrix(abs(icov_offdiag) > threshold, sparse = TRUE) * 1
    sparsity <- sum(adj_mat) / (n_dim^2 - n_dim)
  } else {
    adj_mat <- NULL
    sparsity <- NULL
  }

  if (any(seq_idx >= n_path)) {
    warning(
      paste0(
        "Some columns do not reach the required lambda!\n",
        "You may want to decrease lambda_min or use a larger max_steps."
      )
    )
  }

  result <- list("icov" = icov, "adj" = adj_mat, "sparsity" = sparsity)
  class(result) <- "fclime.selector"

  return(result)
}

#' Plot the selected precision graph from a fclime.selector object
#'
#' Renders the undirected graph defined by `x$adj` (or nonzero off-diagonal
#' entries of `x$icov` when `adj = FALSE`) using `igraph` with a
#' Fruchterman-Reingold layout.
#'
#' @param x A `"fclime.selector"` object returned by [fclime.selector()].
#' @param ... Unused additional arguments.
#' @return Invisibly returns `NULL`.
#' @seealso [fclime.selector()], [plot.fclime()]
#' @method plot fclime.selector
#' @export
plot.fclime.selector <- function(x, ...) {
  prec_mat <- if (!is.null(x$adj)) x$adj else x$icov
  return(plot_precision_graph(prec_mat))
}
