# Verify fclime C implementation matches CVXR ground truth (setup.R).
# Tolerances: Frobenius relative error < 0.15, correlation > 0.95.

test_that("fclime matches CVXR ground truth", {
  skip_if_not_installed("CVXR")

  withr::local_seed(27935248)
  n_obs <- 100L
  n_dim <- 10L
  rho <- 0.5

  idx <- seq_len(n_dim)
  Sigma_true <- rho^abs(outer(idx, idx, "-"))
  X <- mvrnorm(n_obs, mu = rep(0, n_dim), Sigma = Sigma_true)
  # Use identical centered ML covariance in both CVXR and fclime.
  Sigma <- cov(X) * (1 - 1 / n_obs)

  CVXR_obj <- CLIME_CVXR(X = X, Sigma = Sigma, lambda = 0.1, solver = "SCS")
  fclime_obj <- fclime(Sigma, lambda_min = 0.05, nlambda = 50L)
  fclime_selector_obj <- fclime.selector(fclime_obj, lambda = 0.1)

  Omega_CVXR <- CVXR_obj$Omega
  Omega_fclime <- fclime_selector_obj$icov

  frob_error <- sqrt(sum((Omega_CVXR - Omega_fclime)^2)) /
    sqrt(sum(Omega_CVXR^2))
  correlation <- cor(c(Omega_CVXR), c(Omega_fclime))

  expect_lt(frob_error, 0.15)
  expect_gt(correlation, 0.95)
})
