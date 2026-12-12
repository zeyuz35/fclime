# CVXR ground-truth reference implementation of column-wise CLIME.
# Used by test-CVXR-parity.R to verify the fastclime C solver.

CLIME_CVXR <- function(X, Sigma = NULL, lambda, solver = "SCS") {
  sigma_mat <- if (is.null(Sigma)) {
    cov(X) * (1 - 1 / nrow(X))
  } else {
    Sigma
  }
  n_dim <- ncol(sigma_mat)
  ident_mat <- diag(n_dim)

  col_estimates <- lapply(seq_len(n_dim), function(col_idx) {
    beta_col <- CVXR::Variable(n_dim)
    problem <- CVXR::Problem(
      CVXR::Minimize(CVXR::norm1(beta_col)),
      list(
        CVXR::norm_inf(sigma_mat %*% beta_col - ident_mat[col_idx, ]) <= lambda
      )
    )
    CVXR::psolve(problem, solver = solver, verbose = FALSE)
    return(CVXR::value(beta_col))
  })

  Omega <- do.call(cbind, col_estimates)
  # Symmetrize column-wise CLIME solutions.
  Omega <- (Omega + t(Omega)) / 2
  result <- list(Omega = Omega)
  class(result) <- c("CLIME_CVXR", "list")
  return(result)
}
