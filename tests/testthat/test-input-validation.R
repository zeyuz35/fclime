test_that("dantzig.selector selects exact columns and guards dimensions", {
  lambdalist <- c(0.5, 0.4, 0.3, 0.2, 0.1)
  BETA0 <- matrix(1:20, nrow = 4, ncol = 5)
  mock_dantzig <- structure(
    list(lambdalist = lambdalist, BETA0 = BETA0),
    class = "dantzig"
  )

  expect_error(
    dantzig.selector(list(lambdalist = lambdalist, BETA0 = BETA0), 0.2),
    "Assertion on 'object' failed"
  )
  bad_dantzig <- structure(
    list(lambdalist = lambdalist, BETA0 = matrix(1:16, 4, 4)),
    class = "dantzig"
  )
  expect_error(
    dantzig.selector(bad_dantzig, 0.2),
    "Assertion on 'lambdalist' failed"
  )

  # Above max lambda returns sparsest column (index 1).
  expect_equal(dantzig.selector(mock_dantzig, 0.6), BETA0[, 1])
  # Exact match returns matching column.
  expect_equal(dantzig.selector(mock_dantzig, 0.3), BETA0[, 3])
  # Between grid values returns first column with lambda <= target.
  expect_equal(dantzig.selector(mock_dantzig, 0.35), BETA0[, 3])
  # Below min lambda returns densest column (index 5).
  expect_equal(dantzig.selector(mock_dantzig, 0.05), BETA0[, 5])
})

test_that("dantzig validates dimensions and non-finite inputs", {
  X <- diag(4)
  expect_error(dantzig(X, c(1, 2, 3)), "Assertion on 'y' failed")

  X_na <- X
  X_na[1, 1] <- NA
  expect_error(dantzig(X_na, rep(1, 4)), "Assertion on 'X' failed")
})

test_that("fastlp and paralp validate finiteness, dimensions, and signs", {
  A <- matrix(c(-1, -1, 0, 1, -2, 1), nrow = 3)
  b_LP <- c(-1, -2, 1)
  c_LP <- c(-2, 3)

  expect_error(fastlp(c(NA, 3), A, b_LP), "Assertion on 'obj' failed")
  A_inf <- A
  A_inf[1, 1] <- Inf
  expect_error(
    paralp(c_LP, A_inf, b_LP, c(1, 1), c(1, 1, 1)),
    "Assertion on 'mat' failed"
  )

  expect_error(fastlp(c_LP, A, c(-1, -2)), "Assertion on 'rhs' failed")
  expect_error(
    paralp(c_LP, A, b_LP, c(1, 1), c(1, 1)),
    "Assertion on 'rhs_bar' failed"
  )

  # Isolate obj_bar < 0 and rhs_bar < 0 guards independently.
  expect_error(
    paralp(c_LP, A, b_LP, c(-1, 1), c(1, 1, 1)),
    "Assertion on 'obj_bar' failed"
  )
  expect_error(
    paralp(c_LP, A, b_LP, c(1, 1), c(-1, 1, 1)),
    "Assertion on 'rhs_bar' failed"
  )
})

test_that("fastclime, selectors, and variants validate inputs and warn", {
  Sigma <- diag(4)
  Sigma_na <- Sigma
  Sigma_na[1, 1] <- NA

  expect_error(fastclime(Sigma_na), "Assertion on 'x' failed")
  expect_error(
    fastclime(Sigma, sparsity = NA),
    "Assertion on 'sparsity' failed"
  )
  expect_error(fastclime(Sigma, nthreads = 0), "Assertion on 'nthreads' failed")
  expect_error(
    fastclime(Sigma, nthreads = 1.5),
    "Assertion on 'nthreads' failed"
  )
  expect_error(
    fastclime(Sigma, lambda_grid = c(0.1, 0.5)),
    'lambda_grid must be "auto", "pivot", or a decreasing numeric vector'
  )
  expect_error(
    fastclime(Sigma, lambda_grid = c(0.5, -0.1)),
    'lambda_grid must be "auto", "pivot", or a decreasing numeric vector'
  )
  expect_error(
    fastclime(Sigma, lambda_grid = "invalid"),
    'lambda_grid must be "auto", "pivot", or a decreasing numeric vector'
  )
  expect_error(
    fastclime(Sigma, lambda_grid = NULL),
    'lambda_grid must be "auto", "pivot", or a decreasing numeric vector'
  )
  expect_error(
    fastclime(Sigma, max_steps = 0),
    "Assertion on 'max_steps' failed"
  )
  expect_error(
    fastclime(Sigma, symmetrize = NA),
    "Assertion on 'symmetrize' failed"
  )
  expect_error(
    fastclime(Sigma, shared_floor = NA),
    "Assertion on 'shared_floor' failed"
  )
  expect_error(
    fastclime(Sigma, max_nnz_per_col = 0),
    'max_nnz_per_col must be "auto", NULL, or a single positive integer'
  )
  expect_error(
    fastclime(Sigma, stall_max = -1),
    "Assertion on 'stall_max' failed"
  )
  expect_error(
    fastclime(Sigma, stall_eps = -1e-6),
    "Assertion on 'stall_eps' failed"
  )
  expect_error(fastclime(Sigma, verbose = NA), "Assertion on 'verbose' failed")

  # Ignored path arguments warn explicitly instead of failing silently.
  expect_warning(
    fastclime(Sigma, lambda_grid = "pivot", nlambda = 10L),
    "nlambda is ignored"
  )
  expect_warning(
    fastclime(Sigma, lambda_grid = c(0.5, 0.2), nlambda = 10L),
    "nlambda is ignored"
  )
  expect_warning(
    fastclime(Sigma, lambda_grid = c(0.5, 0.2), lambda_min = 0.1),
    "lambda_min is ignored"
  )

  # Default solvers are silent; verbose = TRUE emits completion messages.
  expect_no_message(fastclime(Sigma, nlambda = 5L))
  expect_message(fastclime(Sigma, nlambda = 5L, verbose = TRUE), "Done!")

  expect_error(
    fastclime_init(Sigma, max_steps = 0),
    "Assertion on 'max_steps' failed"
  )
  expect_error(
    fastclime_step(list(), 0.2),
    "Assertion on 'state' failed"
  )
  state_val <- fastclime_init(Sigma)
  expect_error(
    fastclime_step(state_val, -0.1),
    "Assertion on 'target_lambda' failed"
  )
  expect_error(
    fastclime_step(state_val, 0.2, nthreads = 0),
    "Assertion on 'nthreads' failed"
  )
  fastclime_free(state_val)
  expect_error(
    fastclime_free(list()),
    "Assertion on 'state' failed"
  )

  expect_error(
    fastclime.selector(list(), 0.2),
    "Assertion on 'object' failed"
  )
  mock_fastclime_obj <- structure(
    list(lambdamtx = matrix(0.5, nrow = 1, ncol = 2), icovlist = list(diag(2))),
    class = "fastclime"
  )
  expect_error(
    fastclime.selector(mock_fastclime_obj, 0.2, adj = NA),
    "Assertion on 'adj' failed"
  )

  # BK17 and ZKL15 validate lambda vectors and nthreads.
  X_small <- diag(4)
  expect_error(
    fastclime.BK17(X_small, lambda_1 = -0.1, lambda_2 = 2),
    "Assertion on 'lambda_1' failed"
  )
  expect_error(
    fastclime.BK17(X_small, lambda_1 = c(0.1, 0.2), lambda_2 = 2),
    "lambda_1 must be NULL, a scalar, or a numeric vector of length 4"
  )
  expect_error(
    fastclime.BK17(X_small, lambda_1 = 0.1, lambda_2 = 2, nthreads = 0),
    "Assertion on 'nthreads' failed"
  )
  expect_error(
    fastclime.ZKL15(X_small, lambda_1 = 0.1, lambda_2 = 2, lambda_3 = c(1, 2)),
    "lambda_3 must be NULL, a scalar, or a numeric vector of length 4"
  )
})
