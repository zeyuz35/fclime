# fastclime.selector(): Solution path selector for a given lambda
# Authors: Haotian Pang, Han Liu and Robert Vanderbei
# Emails: <hpang@princeton.edu>, <hanliu@princeton.edu> and <rvdb@princeton.edu>
# Date: April 22nd 2016
# Version: 1.4.1

#' @title Select Solution Path for Given Lambda
#' @description Selects the precision matrix and optional sparse adjacency
#'   matrix at a target regularization value \code{lambda} from a
#'   \code{"fastclime"} path object.
#' @param object A \code{"fastclime"} object returned by
#'   \code{\link{fastclime}}.
#' @param lambda Nonnegative scalar numeric target regularization parameter.
#' @param adj Logical flag indicating whether to construct the sparse adjacency
#'   matrix \code{adj} and compute \code{sparsity}. Defaults to \code{TRUE}.
#'   Set to \code{FALSE} to skip sparse matrix construction (returning
#'   \code{adj = NULL} and \code{sparsity = NULL}).
#' @return An object with S3 class \code{"fastclime.selector"} containing
#'   \code{icov}, \code{adj}, and \code{sparsity}.
#' @export
fastclime.selector <- function(object, lambda, adj = TRUE) {
  assert_class(object, "fastclime")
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
  class(result) <- "fastclime.selector"

  return(result)
}

#' Plot the selected precision graph from a fastclime.selector object
#'
#' @param x A \code{"fastclime.selector"} object.
#' @param ... Unused additional arguments.
#' @return Invisibly returns \code{NULL}.
#' @method plot fastclime.selector
#' @export
plot.fastclime.selector <- function(x, ...) {
  prec_mat <- if (!is.null(x$adj)) x$adj else x$icov
  return(plot_precision_graph(prec_mat))
}
