test_that("grid mode recovers exact closed-form diagonal and 2x2 CLIME paths", {
  diag_vals <- c(1, 2, 4, 5)
  Sigma_diag <- diag(diag_vals)
  grid_diag <- c(1.2, 1.0, 0.5, 0.2, 0.0)

  grid_diag_obj <- suppressMessages(
    fastclime(
      Sigma_diag,
      nlambda = 50L,
      lambda_grid = grid_diag,
      symmetrize = TRUE
    )
  )

  expect_equal(grid_diag_obj$maxnlambda, length(grid_diag))
  expect_length(grid_diag_obj$icovlist, length(grid_diag))
  expect_equal(grid_diag_obj$lambda_grid, grid_diag, tolerance = 1e-12)
  expect_equal(grid_diag_obj$min_lambda, rep(0, 4L), tolerance = 1e-12)
  expect_equal(grid_diag_obj$status, rep("ok", 4L))
  expect_equal(grid_diag_obj$effective_floor, 0, tolerance = 1e-12)
  expect_equal(grid_diag_obj$sparsity, rep(0, length(grid_diag)))

  # Exact diagonal CLIME optimum is diag(max(0, 1 - lambda) / diag_vals).
  for (idx_g in seq_along(grid_diag)) {
    expected_mat <- diag(pmax(0, 1 - grid_diag[idx_g]) / diag_vals)
    expect_equal(
      grid_diag_obj$icovlist[[idx_g]],
      expected_mat,
      tolerance = 1e-12
    )
  }

  # Coupled 2x2 exact piecewise-linear path across breakpoints 1, 1/3, 0.
  Sigma_2 <- matrix(c(1, 0.5, 0.5, 1), nrow = 2)
  grid_2 <- c(1.0, 0.5, 1 / 3, 0.2, 0.1, 0.0)
  grid_2_obj <- suppressMessages(
    fastclime(Sigma_2, nlambda = 50L, lambda_grid = grid_2)
  )

  expect_equal(grid_2_obj$icovlist[[1L]], matrix(0, 2, 2), tolerance = 1e-6)
  expect_equal(grid_2_obj$icovlist[[2L]], diag(0.5, 2), tolerance = 1e-6)
  expect_equal(grid_2_obj$icovlist[[3L]], diag(2 / 3, 2), tolerance = 1e-6)
  expect_equal(
    grid_2_obj$icovlist[[4L]],
    matrix(c(14 / 15, -4 / 15, -4 / 15, 14 / 15), nrow = 2),
    tolerance = 1e-6
  )
  expect_equal(
    grid_2_obj$icovlist[[5L]],
    matrix(c(17 / 15, -7 / 15, -7 / 15, 17 / 15), nrow = 2),
    tolerance = 1e-6
  )
  expect_equal(
    grid_2_obj$icovlist[[6L]],
    matrix(c(4 / 3, -2 / 3, -2 / 3, 4 / 3), nrow = 2),
    tolerance = 1e-6
  )
  expect_equal(grid_2_obj$sparsity, c(0, 0, 0, 1, 1, 1), tolerance = 1e-12)
})

test_that("grid mode satisfies feasibility, symmetrization, memory, threads", {
  withr::local_seed(27935248)
  sim_obj <- fastclime.generator(
    n = 120,
    d = 25,
    graph = "cluster",
    g = 3,
    vis = FALSE,
    verbose = FALSE
  )
  grid_vec <- seq(0.8, 0.15, length.out = 6L)

  grid_raw_obj <- suppressMessages(
    fastclime(
      sim_obj$data,
      nlambda = 200L,
      lambda_grid = grid_vec,
      symmetrize = FALSE,
      sparsity = TRUE,
      nthreads = 1L
    )
  )
  grid_sym_1t <- suppressMessages(
    fastclime(
      sim_obj$data,
      nlambda = 200L,
      lambda_grid = grid_vec,
      symmetrize = TRUE,
      sparsity = TRUE,
      nthreads = 1L
    )
  )
  grid_sym_4t <- suppressMessages(
    fastclime(
      sim_obj$data,
      nlambda = 200L,
      lambda_grid = grid_vec,
      symmetrize = TRUE,
      sparsity = TRUE,
      nthreads = 4L
    )
  )

  expect_equal(grid_raw_obj$status, rep("ok", 25L))
  expect_equal(grid_sym_1t$status, rep("ok", 25L))
  expect_true(all(grid_raw_obj$min_lambda <= min(grid_vec) + 1e-12))

  # Raw asymmetric columns satisfy exact LP constraint at every grid point.
  sigma_hat <- grid_raw_obj$sigmahat
  ident_mat <- diag(25L)
  for (idx_g in seq_along(grid_vec)) {
    icov_raw <- grid_raw_obj$icovlist[[idx_g]]
    max_resid <- max(abs(sigma_hat %*% icov_raw - ident_mat))
    expect_lte(max_resid, grid_vec[idx_g] + 1e-4)

    # C in-place symmetrization matches Cai-Liu-Luo upper-triangle tie-break.
    t_icov <- t(icov_raw)
    abs_icov <- abs(icov_raw)
    abs_t <- abs(t_icov)
    swap_idx <- abs_icov > abs_t | (abs_icov == abs_t & lower.tri(icov_raw))
    expected_sym <- icov_raw
    expected_sym[swap_idx] <- t_icov[swap_idx]
    expect_equal(grid_sym_1t$icovlist[[idx_g]], expected_sym, tolerance = 1e-12)
  }

  # Serial vs multi-threaded parity in grid mode.
  expect_equal(grid_sym_4t$icovlist, grid_sym_1t$icovlist, tolerance = 1e-12)
  expect_equal(
    grid_sym_4t$min_lambda,
    grid_sym_1t$min_lambda,
    tolerance = 1e-12
  )
  expect_equal(grid_sym_4t$status, grid_sym_1t$status)
  expect_equal(grid_sym_4t$sparsity, grid_sym_1t$sparsity, tolerance = 1e-12)

  # Grid mode allocates only G matrices even when raw pivot path is much longer.
  raw_full_obj <- suppressMessages(
    fastclime(
      sim_obj$data,
      lambda.min = 0.15,
      nlambda = 200L,
      lambda_grid = "pivot"
    )
  )
  expect_gt(raw_full_obj$maxnlambda, length(grid_vec))
  expect_equal(grid_sym_1t$maxnlambda, length(grid_vec))
  expect_lt(object.size(grid_sym_1t), object.size(raw_full_obj))

  # Single grid point, integer grid, sparsity = FALSE, and S3 print/plot work.
  grid_single_obj <- suppressMessages(
    fastclime(
      sim_obj$data,
      nlambda = 200L,
      lambda_grid = 1L,
      sparsity = FALSE
    )
  )
  expect_equal(grid_single_obj$maxnlambda, 1L)
  expect_null(grid_single_obj$sparsity)
  expect_equal(grid_single_obj$icovlist[[1L]], matrix(0, 25, 25))
  withr::local_pdf(NULL)
  expect_null(plot(grid_sym_1t))
})

test_that("grid mode matches CVXR ground truth closely", {
  skip_if_not_installed("CVXR")

  withr::local_seed(27935248)
  n_obs <- 100L
  n_dim <- 10L
  idx_seq <- seq_len(n_dim)
  Sigma_true <- 0.5^abs(outer(idx_seq, idx_seq, "-"))
  X <- mvrnorm(n_obs, mu = rep(0, n_dim), Sigma = Sigma_true)
  Sigma <- cov(X) * (1 - 1 / n_obs)

  CVXR_obj <- CLIME_CVXR(X = X, Sigma = Sigma, lambda = 0.1, solver = "SCS")
  grid_obj <- suppressMessages(
    fastclime(
      Sigma,
      nlambda = 200L,
      lambda_grid = c(0.4, 0.2, 0.1),
      symmetrize = TRUE
    )
  )

  grid_raw_obj <- suppressMessages(
    fastclime(
      Sigma,
      nlambda = 200L,
      lambda_grid = c(0.4, 0.2, 0.1),
      symmetrize = FALSE
    )
  )

  Omega_CVXR <- CVXR_obj$Omega
  Omega_grid <- grid_obj$icovlist[[3L]]
  frob_error <- sqrt(sum((Omega_CVXR - Omega_grid)^2)) /
    sqrt(sum(Omega_CVXR^2))
  corr_val <- cor(c(Omega_CVXR), c(Omega_grid))

  # Min-magnitude symmetrized grid matches CLIME_CVXR within package tolerance.
  expect_lt(frob_error, 0.10)
  expect_gt(corr_val, 0.99)

  # Using CLIME_CVXR's average symmetrization matches to SCS solver precision.
  Omega_avg <- (grid_raw_obj$icovlist[[3L]] + t(grid_raw_obj$icovlist[[3L]])) /
    2
  frob_avg <- sqrt(sum((Omega_CVXR - Omega_avg)^2)) / sqrt(sum(Omega_CVXR^2))
  expect_lt(frob_avg, 0.01)
})

test_that("incremental fastclime_step matches grid mode with zero restarts", {
  withr::local_seed(27935249)
  sim_obj <- fastclime.generator(
    n = 100,
    d = 20,
    graph = "random",
    vis = FALSE,
    verbose = FALSE
  )
  grid_vec <- c(1.2, 1.0, 0.6, 0.4, 0.25, 0.15)

  grid_obj <- suppressMessages(
    fastclime(
      sim_obj$data,
      nlambda = 200L,
      lambda_grid = grid_vec,
      symmetrize = TRUE,
      sparsity = TRUE,
      nthreads = 1L
    )
  )

  state_1t <- fastclime_init(sim_obj$data, max_steps = 200L, nthreads = 1L)
  state_4t <- fastclime_init(sim_obj$data, max_steps = 200L, nthreads = 4L)
  state_direct <- fastclime_init(sim_obj$data, max_steps = 200L, nthreads = 1L)

  expect_output(
    printed_init <- print(state_1t),
    "Last target lambda: \\(not stepped\\)"
  )
  expect_identical(printed_init, state_1t)

  prev_steps <- integer(20L)
  for (idx_g in seq_along(grid_vec)) {
    target_lam <- grid_vec[idx_g]
    step_1t <- fastclime_step(
      state_1t,
      target_lam,
      symmetrize = TRUE,
      sparsity = TRUE
    )
    step_4t <- fastclime_step(
      state_4t,
      target_lam,
      symmetrize = TRUE,
      sparsity = TRUE
    )

    expect_true(step_1t$all_reached)
    expect_equal(step_1t$lambda, target_lam, tolerance = 1e-12)
    expect_equal(step_1t$icov, grid_obj$icovlist[[idx_g]], tolerance = 1e-12)
    expect_equal(step_1t$sparsity, grid_obj$sparsity[idx_g], tolerance = 1e-12)
    expect_equal(step_4t$icov, step_1t$icov, tolerance = 1e-12)
    expect_equal(step_4t$steps, step_1t$steps)
    expect_true(all(step_1t$steps >= prev_steps))
    prev_steps <- step_1t$steps

    if (target_lam >= 1.0) {
      # Lazy init skips LU factorization when target_lambda >= 1.
      expect_equal(step_1t$steps, integer(20L))
    }
  }

  # Zero restarts: total cumulative steps match a direct jump to min(grid_vec).
  direct_step <- fastclime_step(
    state_direct,
    min(grid_vec),
    symmetrize = TRUE,
    sparsity = TRUE
  )
  expect_equal(prev_steps, direct_step$steps)
  expect_equal(
    direct_step$icov,
    grid_obj$icovlist[[length(grid_vec)]],
    tolerance = 1e-12
  )

  # Re-querying the same lambda performs zero additional pivots.
  repeat_step <- fastclime_step(state_1t, min(grid_vec), symmetrize = TRUE)
  expect_equal(repeat_step$steps, prev_steps)
  expect_equal(repeat_step$icov, direct_step$icov, tolerance = 1e-12)

  # Stepping upward to a larger lambda fails fast.
  expect_error(
    fastclime_step(state_1t, 0.5),
    "must be non-increasing"
  )

  expect_output(print(state_1t), "Last target lambda: 0.15")

  # Explicit free is idempotent and invalidates subsequent steps.
  expect_null(fastclime_free(state_1t))
  expect_null(fastclime_free(state_1t))
  expect_output(print(state_1t), "freed / invalid")
  expect_error(
    fastclime_step(state_1t, 0.1),
    "invalid or has been freed"
  )
  fastclime_free(state_4t)
  fastclime_free(state_direct)
})

test_that("shared atomic floor aborts remaining columns above target floor", {
  withr::local_seed(27935250)
  n_dim <- 24L
  # Block 1 (cols 1..10) is an empirical sample covariance whose inverse is
  # dense (> 10 pivots); Block 2 (cols 11..24) is lightly coupled 2x2 blocks
  # that converge in 3 pivots.
  Sigma_blk <- diag(n_dim)
  idx_dense <- 1:10
  X_dense <- matrix(rnorm(30L * length(idx_dense)), nrow = 30L)
  Sigma_blk[idx_dense, idx_dense] <- stats::cor(X_dense)
  for (col_idx in seq(11L, n_dim - 1L, by = 2L)) {
    Sigma_blk[col_idx, col_idx + 1L] <- 0.35
    Sigma_blk[col_idx + 1L, col_idx] <- 0.35
  }

  # Tight step cap causes dense block to hit max_steps well above lambda = 0.01.
  grid_vec <- c(0.8, 0.6, 0.4, 0.1, 0.01)
  obj_shared <- suppressMessages(
    fastclime(
      Sigma_blk,
      max_steps = 5L,
      lambda_grid = grid_vec,
      shared_floor = TRUE,
      nthreads = 1L
    )
  )
  obj_unshared <- suppressMessages(
    fastclime(
      Sigma_blk,
      max_steps = 5L,
      lambda_grid = grid_vec,
      shared_floor = FALSE,
      nthreads = 1L
    )
  )
  obj_shared_4t <- suppressMessages(
    fastclime(
      Sigma_blk,
      max_steps = 5L,
      lambda_grid = grid_vec,
      shared_floor = TRUE,
      nthreads = 4L
    )
  )

  expect_gt(obj_shared$effective_floor, min(grid_vec))
  expect_equal(obj_unshared$effective_floor, min(grid_vec), tolerance = 1e-12)
  expect_true(any(obj_shared$status == "max_steps"))
  expect_true(any(obj_shared$status == "floor_abort"))
  expect_false(any(obj_unshared$status == "floor_abort"))
  expect_true(all(obj_unshared$status[11:n_dim] == "ok"))

  # Threaded shared floor also raises effective_floor above target.
  expect_gt(obj_shared_4t$effective_floor, min(grid_vec))
  expect_true(any(obj_shared_4t$status == "max_steps"))

  # Grid points above effective_floor remain identical to unshared solutions.
  valid_grid <- which(
    grid_vec >=
      max(
        obj_shared$effective_floor,
        obj_shared_4t$effective_floor
      )
  )
  expect_gt(length(valid_grid), 0L)
  for (idx_g in valid_grid) {
    expect_equal(
      obj_shared$icovlist[[idx_g]],
      obj_unshared$icovlist[[idx_g]],
      tolerance = 1e-12
    )
    expect_equal(
      obj_shared_4t$icovlist[[idx_g]],
      obj_unshared$icovlist[[idx_g]],
      tolerance = 1e-12
    )
  }

  # Incremental handle also propagates shared_floor and saves steps.
  state_sh <- fastclime_init(Sigma_blk, max_steps = 5L, shared_floor = TRUE)
  state_un <- fastclime_init(Sigma_blk, max_steps = 5L, shared_floor = FALSE)
  step_sh <- fastclime_step(state_sh, 0.01)
  step_un <- fastclime_step(state_un, 0.01)

  expect_false(step_sh$all_reached)
  expect_gt(step_sh$effective_floor, 0.01)
  expect_true(any(step_sh$status == "floor_abort"))
  expect_lt(sum(step_sh$steps), sum(step_un$steps))
  fastclime_free(state_sh)
  fastclime_free(state_un)
})

test_that("max_nnz, stall, and infeasible guards handle singular n < p", {
  withr::local_seed(27935251)
  # Rank-deficient n < p data matrix.
  n_obs <- 12L
  n_dim <- 25L
  X_lowrank <- matrix(rnorm(n_obs * n_dim), nrow = n_obs, ncol = n_dim)

  # max_nnz_per_col strictly bounds column support size.
  nnz_cap <- 4L
  cap_obj <- suppressMessages(
    fastclime(
      X_lowrank,
      nlambda = 150L,
      lambda_grid = c(0.6, 0.3, 0.1),
      symmetrize = FALSE,
      shared_floor = FALSE,
      max_nnz_per_col = nnz_cap
    )
  )
  expect_true(any(cap_obj$status == "max_nnz"))
  for (idx_g in seq_along(cap_obj$icovlist)) {
    col_nnz <- colSums(abs(cap_obj$icovlist[[idx_g]]) > 1e-5)
    expect_true(all(col_nnz <= nnz_cap))
  }

  # Incremental handle enforces the same max_nnz_per_col cap.
  state_cap <- fastclime_init(
    X_lowrank,
    max_steps = 150L,
    shared_floor = FALSE,
    max_nnz_per_col = nnz_cap
  )
  step_cap <- fastclime_step(state_cap, 0.1, symmetrize = FALSE)
  expect_true(any(step_cap$status == "max_nnz"))
  expect_true(all(colSums(abs(step_cap$icov) > 1e-5) <= nnz_cap))
  fastclime_free(state_cap)

  # Exact duplicate columns are infeasible below lambda = 0.5.
  base_cols <- matrix(rnorm(n_obs * 4L), nrow = n_obs, ncol = 4L)
  X_dup <- cbind(base_cols, base_cols, base_cols)
  Sigma_dup <- cov(X_dup) * (1 - 1 / n_obs)
  infeas_obj <- suppressMessages(
    fastclime(
      Sigma_dup,
      nlambda = 50L,
      lambda_grid = c(0.6, 0.1),
      shared_floor = FALSE
    )
  )
  expect_equal(infeas_obj$status, rep("infeasible", 12L))
  expect_equal(infeas_obj$min_lambda, rep(0.5, 12L), tolerance = 1e-6)

  # Zero-progress pivot detector triggers "stall" on tiny-step pivots and
  # propagates to shared effective_floor; stall_max = 0L disables it.
  stall_obj <- suppressMessages(
    fastclime(
      X_lowrank,
      max_steps = 200L,
      lambda_grid = c(0.6, 0.05),
      shared_floor = TRUE,
      max_nnz_per_col = NULL,
      stall_max = 2L,
      stall_eps = 0.05
    )
  )
  expect_true(any(stall_obj$status == "stall"))
  expect_gt(stall_obj$effective_floor, 0.05)

  state_stall <- fastclime_init(
    X_lowrank,
    max_steps = 200L,
    shared_floor = FALSE,
    max_nnz_per_col = NULL,
    stall_max = 2L,
    stall_eps = 0.05
  )
  step_stall <- fastclime_step(state_stall, 0.05)
  expect_true(any(step_stall$status == "stall"))
  expect_false(step_stall$all_reached)
  fastclime_free(state_stall)

  nostall_obj <- suppressMessages(
    fastclime(
      X_lowrank,
      max_steps = 200L,
      lambda_grid = c(0.6, 0.05),
      shared_floor = FALSE,
      max_nnz_per_col = NULL,
      stall_max = 0L,
      stall_eps = 0.05
    )
  )
  expect_false(any(nostall_obj$status == "stall"))
})

test_that("default auto grid computes exact lambda_max and n < d rank cap", {
  # Exact closed-form off-diagonal threshold for [[1, 0.5], [0.5, 1]] is 1/3.
  Sigma_2 <- matrix(c(1, 0.5, 0.5, 1), nrow = 2)
  auto_2_obj <- suppressMessages(fastclime(Sigma_2, nlambda = 10L))
  expect_equal(auto_2_obj$maxnlambda, 10L)
  expect_equal(auto_2_obj$lambda_grid[1L], 1 / 3, tolerance = 1e-12)
  expect_equal(auto_2_obj$sparsity[1L], 0, tolerance = 1e-12)
  expect_equal(auto_2_obj$sparsity[10L], 1, tolerance = 1e-12)
  expect_equal(
    auto_2_obj$icovlist[[10L]],
    t(auto_2_obj$icovlist[[10L]]),
    tolerance = 1e-12
  )

  # State handle exposes the same closed-form lambda_max.
  state_2 <- fastclime_init(Sigma_2)
  expect_equal(state_2$lambda_max, 1 / 3, tolerance = 1e-12)
  fastclime_free(state_2)

  # Default auto grid on n < d data automatically caps column support at n.
  withr::local_seed(27935252)
  n_obs <- 8L
  n_dim <- 20L
  X_hd <- matrix(rnorm(n_obs * n_dim), nrow = n_obs, ncol = n_dim)

  auto_hd_obj <- suppressMessages(
    fastclime(X_hd, nlambda = 8L, symmetrize = FALSE, shared_floor = FALSE)
  )
  expect_equal(auto_hd_obj$maxnlambda, 8L)
  expect_true(all(diff(auto_hd_obj$lambda_grid) < 0))
  expect_equal(auto_hd_obj$sparsity[1L], 0, tolerance = 1e-12)
  for (idx_g in seq_along(auto_hd_obj$icovlist)) {
    expect_true(all(
      colSums(abs(auto_hd_obj$icovlist[[idx_g]]) > 1e-5) <= n_obs
    ))
  }

  # lambda.min = 0 in auto mode includes exact 0 as the final grid point.
  auto_zero_obj <- suppressMessages(
    fastclime(Sigma_2, lambda.min = 0, nlambda = 5L)
  )
  expect_equal(auto_zero_obj$lambda_grid[5L], 0, tolerance = 1e-12)
  expect_equal(
    auto_zero_obj$icovlist[[5L]],
    matrix(c(4 / 3, -2 / 3, -2 / 3, 4 / 3), nrow = 2),
    tolerance = 1e-6
  )
})
