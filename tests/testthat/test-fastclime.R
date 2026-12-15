test_that("generators satisfy topology, inverse, support, and noiseless laws", {
  withr::local_seed(27935248)

  # dantzig.generator fractional/integer sparsity and noiseless y = X beta.
  dantzig_frac <- dantzig.generator(
    n = 30,
    d = 20,
    sparsity = 0.25,
    sigma0 = 0
  )
  expect_equal(dantzig_frac$s, 5L)
  expect_length(dantzig_frac$pos, 5L)
  expect_equal(
    which(dantzig_frac$BETA0 != 0),
    sort(unique(dantzig_frac$pos))
  )
  expect_gt(sum(abs(dantzig_frac$BETA0)), 0)
  expect_equal(
    drop(dantzig_frac$y),
    drop(dantzig_frac$X0 %*% dantzig_frac$BETA0),
    tolerance = 1e-12
  )

  dantzig_int <- dantzig.generator(n = 20, d = 15, sparsity = 4)
  expect_equal(dantzig_int$s, 4L)
  expect_length(dantzig_int$pos, 4L)

  # Band topology: bandwidth g == 2, precision-covariance inverse, support.
  band_obj <- fastclime.generator(
    n = 40,
    d = 8,
    graph = "band",
    g = 2,
    vis = FALSE,
    verbose = FALSE
  )
  idx <- seq_len(8L)
  dist_mat <- abs(outer(idx, idx, "-"))
  expected_band <- ifelse(dist_mat >= 1L & dist_mat <= 2L, 1, 0)
  expect_equal(band_obj$theta, Matrix(expected_band, sparse = TRUE))
  expect_equal(diag(band_obj$sigma), rep(1, 8), tolerance = 1e-12)
  expect_equal(band_obj$sigma %*% band_obj$omega, diag(8), tolerance = 1e-8)
  expect_equal(
    band_obj$sparsity,
    sum(expected_band) / (8 * 7),
    tolerance = 1e-12
  )
  omega_offdiag <- band_obj$omega
  diag(omega_offdiag) <- 0
  expect_equal(abs(omega_offdiag) > 1e-10, expected_band == 1)

  # Hub topology: 2 equal 4-node stars rooted at nodes 1 and 5.
  hub_obj <- fastclime.generator(
    n = 40,
    d = 8,
    graph = "hub",
    g = 2,
    vis = FALSE,
    verbose = FALSE
  )
  expected_hub <- matrix(0, 8, 8)
  expected_hub[1, 2:4] <- 1
  expected_hub[2:4, 1] <- 1
  expected_hub[5, 6:8] <- 1
  expected_hub[6:8, 5] <- 1
  expect_equal(hub_obj$theta, Matrix(expected_hub, sparse = TRUE))

  # Cluster topology: zero cross-block edges between clusters 1:4 and 5:8.
  cluster_obj <- fastclime.generator(
    n = 40,
    d = 8,
    graph = "cluster",
    g = 2,
    vis = FALSE,
    verbose = FALSE
  )
  expect_equal(sum(abs(cluster_obj$theta[1:4, 5:8])), 0)
  expect_gt(sum(cluster_obj$theta[1:4, 1:4]), 0)
  expect_gt(sum(cluster_obj$theta[5:8, 5:8]), 0)

  # Random topology: symmetric zero-diagonal graph with interior sparsity.
  random_obj <- fastclime.generator(
    n = 40,
    d = 12,
    graph = "random",
    prob = 0.3,
    vis = FALSE,
    verbose = FALSE
  )
  expect_equal(diag(random_obj$theta), rep(0, 12))
  expect_true(isSymmetric(random_obj$theta))
  expect_true(random_obj$sparsity > 0 && random_obj$sparsity < 1)
})

test_that("dantzig recovers orthogonal path including mu = 0 and 1-step", {
  X <- diag(3)
  y_vec <- c(2.0, -0.5, 1.2)

  dantzig_obj <- suppressMessages(
    dantzig(X, y_vec, lambda = 0.1, nlambda = 20)
  )

  # Exact breakpoints at |y| = 2.0, 1.2, 0.5, and unconstrained 0.0.
  expect_equal(dantzig_obj$lambdalist, c(2.0, 1.2, 0.5, 0.0), tolerance = 1e-6)
  expected_beta <- cbind(
    c(0.0, 0.0, 0.0),
    c(0.8, 0.0, 0.0),
    c(1.5, 0.0, 0.7),
    c(2.0, -0.5, 1.2)
  )
  expect_equal(dantzig_obj$BETA0, expected_beta, tolerance = 1e-6)
  expect_equal(
    dantzig.selector(dantzig_obj$lambdalist, dantzig_obj$BETA0, 0.1),
    y_vec,
    tolerance = 1e-6
  )

  # Single-step cap preserves d x 1 matrix dimensions for BETA0.
  dantzig_1_obj <- suppressMessages(
    dantzig(X, y_vec, lambda = 0.1, nlambda = 1L)
  )
  expect_equal(dim(dantzig_1_obj$BETA0), c(3L, 1L))

  # Coupled 2-variable oracle: X^T X = [[1, 0.5], [0.5, 1]], X^T y = [1, 0].
  # Exact breakpoints (1, 1/3, 0) and vertices (0,0), (2/3,0), (4/3,-2/3).
  X_coupled <- chol(matrix(c(1, 0.5, 0.5, 1), nrow = 2))
  y_coupled <- solve(t(X_coupled), c(1, 0))
  dantzig_coupled_obj <- suppressMessages(
    dantzig(X_coupled, y_coupled, lambda = 0, nlambda = 20)
  )
  expect_equal(
    dantzig_coupled_obj$lambdalist,
    c(1, 1 / 3, 0),
    tolerance = 1e-6
  )
  expected_coupled <- cbind(c(0, 0), c(2 / 3, 0), c(4 / 3, -2 / 3))
  expect_equal(
    dantzig_coupled_obj$BETA0,
    expected_coupled,
    tolerance = 1e-6
  )
  expect_equal(
    dantzig.selector(
      dantzig_coupled_obj$lambdalist,
      dantzig_coupled_obj$BETA0,
      0.2
    ),
    c(4 / 3, -2 / 3),
    tolerance = 1e-6
  )
})

test_that("dantzig and dantzig.selector satisfy LP feasibility", {
  withr::local_seed(27935248)
  sim_obj <- dantzig.generator(n = 200, d = 100, sparsity = 0.1)

  dantzig_obj <- suppressMessages(
    dantzig(sim_obj$X0, sim_obj$y, lambda = 0.1, nlambda = 100)
  )

  # Step 1 starts at zero with lambda equal to ||X^T y||_inf.
  expect_equal(sum(abs(dantzig_obj$BETA0[, 1])), 0)
  xty <- drop(crossprod(sim_obj$X0, sim_obj$y))
  expect_equal(dantzig_obj$lambdalist[1], max(abs(xty)), tolerance = 1e-6)

  # Step 2 activates one entry and satisfies ||X^T(X b - y)||_inf <= lambda.
  beta_step2 <- dantzig_obj$BETA0[, 2]
  expect_equal(sum(abs(beta_step2) > 1e-6), 1L)
  resid_step2 <- drop(crossprod(
    sim_obj$X0,
    sim_obj$X0 %*% beta_step2 - sim_obj$y
  ))
  expect_lte(max(abs(resid_step2)), dantzig_obj$lambdalist[2] + 1e-4)

  # Selected vector satisfies Dantzig constraint at requested lambda.
  lambda_target <- 15
  beta_sel <- dantzig.selector(
    dantzig_obj$lambdalist,
    dantzig_obj$BETA0,
    lambda_target
  )
  resid_sel <- drop(crossprod(sim_obj$X0, sim_obj$X0 %*% beta_sel - sim_obj$y))
  expect_lte(max(abs(resid_sel)), lambda_target + 1e-4)
  expect_gt(sum(abs(beta_sel)), 0)

  # High-dimensional rank-deficient regime (n < d).
  sim_hd <- dantzig.generator(n = 25, d = 40, sparsity = 0.1)
  dantzig_hd <- suppressMessages(
    dantzig(sim_hd$X0, sim_hd$y, lambda = 0.5, nlambda = 40)
  )
  last_idx <- length(dantzig_hd$lambdalist)
  beta_hd <- dantzig_hd$BETA0[, last_idx]
  expect_gt(last_idx, 1L)
  expect_gt(sum(abs(beta_hd)), 0)
  resid_hd <- drop(crossprod(sim_hd$X0, sim_hd$X0 %*% beta_hd - sim_hd$y))
  expect_lte(max(abs(resid_hd)), dantzig_hd$lambdalist[last_idx] + 1e-4)
})

test_that("fastclime recovers 2x2 coupled CLIME path and negative edges", {
  Sigma <- matrix(c(1, 0.5, 0.5, 1), nrow = 2)
  fastclime_obj <- suppressMessages(
    fastclime(Sigma, lambda.min = 0, nlambda = 20, lambda_grid = "pivot")
  )

  # Closed-form breakpoints 1, 1/3, 0 with vertices 0, diag(2/3), Sigma^-1.
  expect_equal(fastclime_obj$maxnlambda, 3L)
  expect_equal(
    fastclime_obj$lambdamtx,
    matrix(rep(c(1, 1 / 3, 0), 2), nrow = 3, ncol = 2),
    tolerance = 1e-6
  )
  expect_equal(fastclime_obj$icovlist[[1]], matrix(0, 2, 2), tolerance = 1e-6)
  expect_equal(fastclime_obj$icovlist[[2]], diag(2 / 3, 2), tolerance = 1e-6)
  expected_inv <- matrix(c(4 / 3, -2 / 3, -2 / 3, 4 / 3), nrow = 2)
  expect_equal(fastclime_obj$icovlist[[3]], expected_inv, tolerance = 1e-6)
  expect_equal(fastclime_obj$sparsity, c(0, 0, 1), tolerance = 1e-12)

  # Negative off-diagonals (-2/3) must appear in selector adaj and sparsity.
  fastclime_selector_obj <- fastclime.selector(
    fastclime_obj$lambdamtx,
    fastclime_obj$icovlist,
    lambda = 0.2
  )
  expect_equal(fastclime_selector_obj$icov, expected_inv, tolerance = 1e-6)
  expect_equal(
    fastclime_selector_obj$adaj,
    Matrix(matrix(c(0, 1, 1, 0), nrow = 2), sparse = TRUE)
  )
  expect_equal(fastclime_selector_obj$sparsity, 1, tolerance = 1e-12)
})

test_that("fastclime satisfies path-wide CLIME feasibility", {
  withr::local_seed(27935248)
  sim_obj <- fastclime.generator(n = 100, d = 20, vis = FALSE, verbose = FALSE)

  fastclime_obj <- suppressMessages(
    fastclime(sim_obj$data, 0.1, lambda_grid = "pivot")
  )
  expect_equal(sum(abs(fastclime_obj$icovlist[[1]])), 0)

  # Active steps satisfy ||Sigma_hat Omega_.j - e_j||_inf <= lambda per column.
  sigma_hat <- fastclime_obj$sigmahat
  ident_mat <- diag(ncol(sigma_hat))
  max_excess <- max(vapply(
    seq_len(fastclime_obj$maxnlambda),
    function(step_idx) {
      icov_step <- fastclime_obj$icovlist[[step_idx]]
      active_cols <- fastclime_obj$lambdamtx[step_idx, ] > 0
      if (!any(active_cols)) {
        return(0)
      }
      resid_mat <- abs(sigma_hat %*% icov_step - ident_mat)
      col_max <- apply(resid_mat[, active_cols, drop = FALSE], 2, max)
      return(max(col_max - fastclime_obj$lambdamtx[step_idx, active_cols]))
    },
    numeric(1L)
  ))
  expect_lte(max_excess, 1e-3)
  expect_gt(fastclime_obj$sparsity[fastclime_obj$maxnlambda], 0)

  fastclime_selector_obj <- fastclime.selector(
    fastclime_obj$lambdamtx,
    fastclime_obj$icovlist,
    0.2
  )
  expect_equal(
    fastclime_selector_obj$icov,
    t(fastclime_selector_obj$icov),
    tolerance = 1e-12
  )
  expect_true(all(diag(fastclime_selector_obj$icov) > 0))

  # High-dimensional rank-deficient regime (n < d).
  sim_hd <- fastclime.generator(n = 25, d = 40, vis = FALSE, verbose = FALSE)
  fastclime_hd <- suppressMessages(
    fastclime(
      sim_hd$data,
      lambda.min = 0.2,
      nlambda = 40,
      lambda_grid = "pivot",
      max_nnz_per_col = NULL
    )
  )
  sigma_hd <- fastclime_hd$sigmahat
  ident_hd <- diag(ncol(sigma_hd))
  last_step <- fastclime_hd$maxnlambda
  active_hd <- fastclime_hd$lambdamtx[last_step, ] > 0
  expect_gt(last_step, 1L)
  expect_true(any(active_hd))
  expect_gt(sum(abs(fastclime_hd$icovlist[[last_step]])), 0)
  resid_hd <- abs(sigma_hd %*% fastclime_hd$icovlist[[last_step]] - ident_hd)
  col_max_hd <- apply(resid_hd[, active_hd, drop = FALSE], 2, max)
  expect_lte(
    max(col_max_hd - fastclime_hd$lambdamtx[last_step, active_hd]),
    1e-3
  )
})

test_that("fastclime.selector picks columns, symmetrizes, and builds adaj", {
  # Columns cross lambda = 0.25 at rows 1, 2, and 3 respectively.
  lambdamtx <- matrix(
    c(
      0.20,
      0.10,
      0.00,
      0.50,
      0.20,
      0.00,
      0.60,
      0.40,
      0.10
    ),
    nrow = 3,
    ncol = 3
  )
  step1 <- matrix(c(1.0, 0.8, -0.5, 0, 0, 0, 0, 0, 0), nrow = 3)
  step2 <- matrix(c(0, 0, 0, -0.3, 2.0, 0.4, 0, 0, 0), nrow = 3)
  step3 <- matrix(c(0, 0, 0, 0, 0, 0, 0.5, 1e-6, 3.0), nrow = 3)

  fastclime_selector_obj <- fastclime.selector(
    lambdamtx,
    list(step1, step2, step3),
    lambda = 0.25
  )

  # Assembled columns: (1.0, 0.8, -0.5), (-0.3, 2.0, 0.4), (0.5, 1e-6, 3.0).
  # Min-magnitude symmetrization with upper-triangle tie-break:
  #   (1,2): |-0.3| < |0.8| -> -0.3 (above threshold -> edge)
  #   (1,3): |0.5| == |-0.5| -> tie resolves to upper entry 0.5 (edge)
  #   (2,3): |1e-6| < |0.4| -> 1e-6 (below 1e-5 threshold -> excluded)
  expected_icov <- matrix(
    c(
      1.0,
      -0.3,
      0.5,
      -0.3,
      2.0,
      1e-6,
      0.5,
      1e-6,
      3.0
    ),
    nrow = 3
  )
  expect_equal(fastclime_selector_obj$icov, expected_icov, tolerance = 1e-12)

  # Entry (2,3) is 1e-6 <= 1e-5 so 4 of 6 off-diagonals are active in adaj.
  expected_adaj <- Matrix(
    matrix(c(0, 1, 1, 1, 0, 0, 1, 0, 0), nrow = 3),
    sparse = TRUE
  )
  expect_equal(fastclime_selector_obj$adaj, expected_adaj)
  expect_equal(fastclime_selector_obj$sparsity, 4 / 6, tolerance = 1e-12)
})

test_that("fastlp recovers exact vertex and detects infeasible/unbounded LPs", {
  A <- matrix(c(-1, -1, 0, 1, -2, 1), nrow = 3)
  b_LP <- c(-1, -2, 1)
  c_LP <- c(-2, 3)

  expect_equal(
    suppressMessages(fastlp(c_LP, A, b_LP)),
    c(2, 1),
    tolerance = 1e-6
  )

  # x <= -1, x >= 0 is infeasible.
  expect_error(
    fastlp(-1, matrix(1, nrow = 1, ncol = 1), -1),
    "The problem is infeasible!"
  )

  # max x subject to -x <= 0, x >= 0 is unbounded.
  expect_error(
    fastlp(1, matrix(-1, nrow = 1, ncol = 1), 0),
    "The problem is unbounded!"
  )
})

test_that("paralp solves dual-infeasible, parametric, and terminal LPs", {
  # Dual-infeasible LP with obj_bar > 0: unique optimum at lambda = 0 is (2, 1).
  A_dual <- matrix(c(-1, -1, 0, 1, -2, 1), nrow = 3)
  expect_equal(
    suppressMessages(
      paralp(c(-2, 3), A_dual, c(-1, -2, 1), c(1, 1), c(1, 1, 1), lambda = 0)
    ),
    c(2, 1),
    tolerance = 1e-6
  )

  # Parametric objective LP: max (3 - 2*lambda)*x1 + (2 - lambda)*x2
  # s.t. x1 + x2 <= 1, x >= 0. Exact vertex shifts: (1,0) -> (0,1) -> (0,0).
  A_obj <- matrix(c(1, 1), nrow = 1)
  expect_equal(
    suppressMessages(paralp(c(3, 2), A_obj, 1, c(2, 1), 0, lambda = 0)),
    c(1, 0),
    tolerance = 1e-6
  )
  expect_equal(
    suppressMessages(paralp(c(3, 2), A_obj, 1, c(2, 1), 0, lambda = 1.5)),
    c(0, 1),
    tolerance = 1e-6
  )
  expect_equal(
    suppressMessages(paralp(c(3, 2), A_obj, 1, c(2, 1), 0, lambda = 2.5)),
    c(0, 0),
    tolerance = 1e-6
  )

  # Parametric RHS LP: max -x1 - 2*x2 s.t. x1 + x2 >= 2 - lambda,
  # x1 >= 1 - lambda, x >= 0. Exact optimum is (max(0, 2 - lambda), 0).
  A_rhs <- matrix(c(-1, -1, -1, 0), nrow = 2)
  obj_vec <- c(-1, -2)
  rhs_vec <- c(-2, -1)
  expect_equal(
    suppressMessages(
      paralp(obj_vec, A_rhs, rhs_vec, c(0, 0), c(1, 1), lambda = 0)
    ),
    c(2, 0),
    tolerance = 1e-6
  )
  expect_equal(
    suppressMessages(
      paralp(obj_vec, A_rhs, rhs_vec, c(0, 0), c(1, 1), lambda = 1.5)
    ),
    c(0.5, 0),
    tolerance = 1e-6
  )
  expect_equal(
    suppressMessages(
      paralp(obj_vec, A_rhs, rhs_vec, c(0, 0), c(1, 1), lambda = 2.5)
    ),
    c(0, 0),
    tolerance = 1e-6
  )

  # Infeasible and unbounded status codes.
  expect_error(
    paralp(-1, matrix(1, 1, 1), -1, 1, 1),
    "The problem is infeasible!"
  )
  expect_error(
    paralp(1, matrix(-1, 1, 1), 0, 1, 1),
    "The problem is unbounded!"
  )
})
