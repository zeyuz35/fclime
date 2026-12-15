test_that("fclime recovers closed-form diagonal inverse and stops early", {
  diag_vals <- c(1, 2, 4, 5)
  n_dim <- length(diag_vals)
  Sigma <- diag(diag_vals)

  fclime_obj <- fclime(
    Sigma,
    lambda_grid = "pivot",
    lambda_min = 0.1,
    max_steps = 1000L
  )

  expect_equal(fclime_obj$nlambda, 2L)
  expect_equal(dim(fclime_obj$lambdamtx), c(2L, n_dim))
  expect_length(fclime_obj$icovlist, 2L)
  expect_equal(fclime_obj$lambdamtx[1, ], rep(1, n_dim), tolerance = 1e-12)
  expect_equal(fclime_obj$lambdamtx[2, ], rep(0, n_dim), tolerance = 1e-12)
  expect_equal(
    fclime_obj$icovlist[[1]],
    matrix(0, n_dim, n_dim),
    tolerance = 1e-12
  )
  expect_equal(
    fclime_obj$icovlist[[2]],
    diag(1 / diag_vals),
    tolerance = 1e-12
  )
  expect_equal(fclime_obj$sparsity, c(0, 0), tolerance = 1e-12)

  fclime_selector_obj <- fclime.selector(fclime_obj, lambda = 0.2)
  expect_equal(
    fclime_selector_obj$icov,
    diag(1 / diag_vals),
    tolerance = 1e-12
  )
})

test_that("fclime handles carry-forward, 1-step, data.frame, and integers", {
  withr::local_seed(27935248)
  sim_obj <- fclime.generator(n = 80, d = 12, graph = "cluster", g = 3)

  fclime_obj <- fclime(
    sim_obj$data,
    lambda_grid = "pivot",
    lambda_min = 0.1,
    max_steps = 100L
  )
  expect_equal(nrow(fclime_obj$lambdamtx), fclime_obj$nlambda)
  expect_length(fclime_obj$icovlist, fclime_obj$nlambda)

  # Columns terminating before nlambda zero-pad lambdamtx and carry forward.
  n_checked <- 0L
  for (col_idx in seq_len(ncol(fclime_obj$lambdamtx))) {
    zero_rows <- which(fclime_obj$lambdamtx[, col_idx] == 0)
    if (length(zero_rows) > 0L) {
      first_zero <- zero_rows[1L]
      if (first_zero > 1L && first_zero < fclime_obj$nlambda) {
        last_active <- if (
          fclime_obj$lambdamtx[first_zero - 1L, col_idx] <= 0.1
        ) {
          first_zero - 1L
        } else {
          first_zero
        }
        base_col <- fclime_obj$icovlist[[last_active]][, col_idx]
        expect_gt(base_col[col_idx], 0)
        tail_steps <- seq(last_active + 1L, fclime_obj$nlambda)
        expect_equal(
          fclime_obj$lambdamtx[tail_steps, col_idx],
          rep(0, length(tail_steps))
        )
        tail_cols <- lapply(
          fclime_obj$icovlist[tail_steps],
          function(icov_mat) return(icov_mat[, col_idx])
        )
        expect_equal(
          tail_cols,
          rep(list(base_col), length(tail_steps)),
          tolerance = 1e-12
        )
        n_checked <- n_checked + 1L
      }
    }
  }
  expect_gt(n_checked, 0L)

  # Single-step cap preserves 1 x d matrix shape for lambdamtx.
  fclime_obj_1 <- fclime(
    sim_obj$data,
    lambda_grid = "pivot",
    lambda_min = 0.1,
    max_steps = 1L
  )
  expect_equal(fclime_obj_1$nlambda, 1L)
  expect_equal(dim(fclime_obj_1$lambdamtx), c(1L, 12L))
  expect_length(fclime_obj_1$icovlist, 1L)

  # Data frame input and precomputed covariance matrix produce identical paths.
  sigma_ml <- cov(sim_obj$data) * (1 - 1 / nrow(sim_obj$data))
  fclime_df_obj <- fclime(
    as.data.frame(sim_obj$data),
    lambda_min = 0.1,
    nlambda = 100L
  )
  fclime_cov_obj <- fclime(sigma_ml, lambda_min = 0.1, nlambda = 100L)
  expect_false(fclime_df_obj$cov_input)
  expect_true(fclime_cov_obj$cov_input)
  expect_equal(fclime_df_obj$n, nrow(sim_obj$data))
  expect_true(is.na(fclime_cov_obj$n))
  expect_equal(fclime_df_obj$d, ncol(sim_obj$data))
  expect_null(fclime_df_obj$data)
  expect_equal(
    fclime_df_obj$icovlist,
    fclime_cov_obj$icovlist,
    tolerance = 1e-12
  )

  # Integer symmetric matrix input is handled safely in C.
  Sigma_int <- diag(c(2L, 4L, 5L))
  fclime_obj_int <- fclime(
    Sigma_int,
    lambda_grid = "pivot",
    lambda_min = 0.1,
    max_steps = 10L
  )
  expect_equal(
    fclime_obj_int$icovlist[[2]],
    diag(c(0.5, 0.25, 0.2)),
    tolerance = 1e-12
  )
})

test_that("fclime sparsity matches formula and sparsity = FALSE skips", {
  withr::local_seed(27935248)
  sim_obj <- fclime.generator(n = 100, d = 15, graph = "random")

  fclime_obj_on <- fclime(
    sim_obj$data,
    lambda_min = 0.1,
    nlambda = 60L,
    sparsity = TRUE
  )
  fclime_obj_off <- fclime(
    sim_obj$data,
    lambda_min = 0.1,
    nlambda = 60L,
    sparsity = FALSE
  )

  n_dim <- ncol(sim_obj$data)
  expected_sparsity <- vapply(
    fclime_obj_on$icovlist,
    function(icov_mat) {
      diag(icov_mat) <- 0
      return(sum(abs(icov_mat) > 1e-5) / (n_dim * (n_dim - 1)))
    },
    numeric(1L)
  )
  expect_equal(fclime_obj_on$sparsity, expected_sparsity, tolerance = 1e-12)

  expect_null(fclime_obj_off$sparsity)
  expect_equal(fclime_obj_off$nlambda, fclime_obj_on$nlambda)
  expect_equal(
    fclime_obj_off$lambdamtx,
    fclime_obj_on$lambdamtx,
    tolerance = 1e-12
  )
  expect_equal(
    fclime_obj_off$icovlist,
    fclime_obj_on$icovlist,
    tolerance = 1e-12
  )

  expect_output(print(fclime_obj_off), "Sparsity: not computed")

  withr::local_pdf(NULL)
  expect_null(plot(fclime_obj_on))
  usr_on <- graphics::par("usr") # nolint: undesirable_function_linter.
  expect_null(plot(fclime_obj_off))
  expect_equal(
    graphics::par("usr"), # nolint: undesirable_function_linter.
    usr_on,
    tolerance = 1e-12
  )
})

test_that("fclime.selector adj = FALSE and single-row paths work", {
  withr::local_seed(27935248)
  sim_obj <- fclime.generator(n = 100, d = 15, graph = "band", g = 2)
  fclime_obj <- fclime(sim_obj$data, lambda_min = 0.1, nlambda = 50L)

  fclime_selector_obj_on <- fclime.selector(
    fclime_obj,
    lambda = 0.2,
    adj = TRUE
  )
  fclime_selector_obj_off <- fclime.selector(
    fclime_obj,
    lambda = 0.2,
    adj = FALSE
  )

  expect_equal(
    fclime_selector_obj_off$icov,
    fclime_selector_obj_on$icov,
    tolerance = 0
  )
  expect_null(fclime_selector_obj_off$adj)
  expect_null(fclime_selector_obj_off$sparsity)
  expect_true(
    all(c("icov", "adj", "sparsity") %in% names(fclime_selector_obj_off))
  )

  # Single-row lambdamtx regression guard with unreached-lambda warning SSOT.
  n_dim <- 5L
  mock_single_obj <- structure(
    list(
      lambdamtx = matrix(0.5, nrow = 1, ncol = n_dim),
      icovlist = list(matrix(1, n_dim, n_dim), matrix(2, n_dim, n_dim))
    ),
    class = "fclime"
  )
  expect_warning(
    selector_single_obj <- fclime.selector(
      mock_single_obj,
      lambda = 0.3,
      adj = FALSE
    ),
    "Some columns do not reach the required lambda!"
  )
  expect_equal(selector_single_obj$icov, matrix(1, n_dim, n_dim))
  expect_null(selector_single_obj$adj)
})

test_that("fclime multi-threaded execution matches serial results", {
  withr::local_seed(27935248)
  sim_obj <- fclime.generator(n = 150, d = 30, graph = "random")

  fclime_obj_1t <- fclime(
    sim_obj$data,
    lambda_min = 0.1,
    nlambda = 100L,
    nthreads = 1L
  )
  fclime_obj_4t <- fclime(
    sim_obj$data,
    lambda_min = 0.1,
    nlambda = 100L,
    nthreads = 4L
  )

  expect_equal(fclime_obj_4t$nlambda, fclime_obj_1t$nlambda)
  expect_equal(
    fclime_obj_4t$lambdamtx,
    fclime_obj_1t$lambdamtx,
    tolerance = 1e-12
  )
  expect_equal(
    fclime_obj_4t$sparsity,
    fclime_obj_1t$sparsity,
    tolerance = 1e-12
  )
  expect_equal(
    fclime_obj_4t$icovlist,
    fclime_obj_1t$icovlist,
    tolerance = 1e-12
  )
})

test_that("fclime avoids max_steps * d^2 allocation when stopping early", {
  n_dim <- 100L
  Sigma <- diag(seq_len(n_dim))

  fclime_obj <- fclime(
    Sigma,
    lambda_grid = "pivot",
    lambda_min = 0.1,
    max_steps = 1000L,
    sparsity = FALSE
  )

  expect_equal(fclime_obj$nlambda, 2L)
  # Upfront max_steps * d^2 * 8 bytes would be 80 MB; object must stay < 2 MB.
  expect_lt(object.size(fclime_obj), 2 * 1024 * 1024)
})
