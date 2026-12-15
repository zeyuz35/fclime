test_that("fastclime recovers closed-form diagonal inverse and stops early", {
  diag_vals <- c(1, 2, 4, 5)
  n_dim <- length(diag_vals)
  Sigma <- diag(diag_vals)

  fastclime_obj <- suppressMessages(
    fastclime(Sigma, lambda.min = 0.1, nlambda = 1000, lambda_grid = "pivot")
  )

  expect_equal(fastclime_obj$maxnlambda, 2L)
  expect_equal(dim(fastclime_obj$lambdamtx), c(2L, n_dim))
  expect_length(fastclime_obj$icovlist, 2L)
  expect_equal(fastclime_obj$lambdamtx[1, ], rep(1, n_dim), tolerance = 1e-12)
  expect_equal(fastclime_obj$lambdamtx[2, ], rep(0, n_dim), tolerance = 1e-12)
  expect_equal(
    fastclime_obj$icovlist[[1]],
    matrix(0, n_dim, n_dim),
    tolerance = 1e-12
  )
  expect_equal(
    fastclime_obj$icovlist[[2]],
    diag(1 / diag_vals),
    tolerance = 1e-12
  )
  expect_equal(fastclime_obj$sparsity, c(0, 0), tolerance = 1e-12)

  fastclime_selector_obj <- fastclime.selector(
    fastclime_obj$lambdamtx,
    fastclime_obj$icovlist,
    lambda = 0.2
  )
  expect_equal(
    fastclime_selector_obj$icov,
    diag(1 / diag_vals),
    tolerance = 1e-12
  )
})

test_that("fastclime handles carry-forward, 1-step, data.frame, and integers", {
  withr::local_seed(27935248)
  sim_obj <- fastclime.generator(
    n = 80,
    d = 12,
    graph = "cluster",
    g = 3,
    vis = FALSE,
    verbose = FALSE
  )

  fastclime_obj <- suppressMessages(
    fastclime(
      sim_obj$data,
      lambda.min = 0.1,
      nlambda = 100,
      lambda_grid = "pivot"
    )
  )
  expect_equal(nrow(fastclime_obj$lambdamtx), fastclime_obj$maxnlambda)
  expect_length(fastclime_obj$icovlist, fastclime_obj$maxnlambda)

  # Columns terminating before maxnlambda zero-pad lambdamtx and carry forward.
  n_checked <- 0L
  for (col_idx in seq_len(ncol(fastclime_obj$lambdamtx))) {
    zero_rows <- which(fastclime_obj$lambdamtx[, col_idx] == 0)
    if (length(zero_rows) > 0L) {
      first_zero <- zero_rows[1L]
      if (first_zero > 1L && first_zero < fastclime_obj$maxnlambda) {
        last_active <- if (
          fastclime_obj$lambdamtx[first_zero - 1L, col_idx] <= 0.1
        ) {
          first_zero - 1L
        } else {
          first_zero
        }
        base_col <- fastclime_obj$icovlist[[last_active]][, col_idx]
        expect_gt(base_col[col_idx], 0)
        tail_steps <- seq(last_active + 1L, fastclime_obj$maxnlambda)
        expect_equal(
          fastclime_obj$lambdamtx[tail_steps, col_idx],
          rep(0, length(tail_steps))
        )
        tail_cols <- lapply(
          fastclime_obj$icovlist[tail_steps],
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
  fastclime_obj_1 <- suppressMessages(
    fastclime(
      sim_obj$data,
      lambda.min = 0.1,
      nlambda = 1L,
      lambda_grid = "pivot"
    )
  )
  expect_equal(fastclime_obj_1$maxnlambda, 1L)
  expect_equal(dim(fastclime_obj_1$lambdamtx), c(1L, 12L))
  expect_length(fastclime_obj_1$icovlist, 1L)

  # Data frame input and precomputed covariance matrix produce identical paths.
  sigma_ml <- cov(sim_obj$data) * (1 - 1 / nrow(sim_obj$data))
  fastclime_df_obj <- suppressMessages(
    fastclime(as.data.frame(sim_obj$data), lambda.min = 0.1, nlambda = 100)
  )
  fastclime_cov_obj <- suppressMessages(
    fastclime(sigma_ml, lambda.min = 0.1, nlambda = 100)
  )
  expect_equal(fastclime_df_obj$cov.input, 0)
  expect_equal(fastclime_cov_obj$cov.input, 1)
  expect_equal(
    fastclime_df_obj$icovlist,
    fastclime_cov_obj$icovlist,
    tolerance = 1e-12
  )

  # Integer symmetric matrix input is handled safely in C.
  Sigma_int <- diag(c(2L, 4L, 5L))
  fastclime_obj_int <- suppressMessages(
    fastclime(
      Sigma_int,
      lambda.min = 0.1,
      nlambda = 10L,
      lambda_grid = "pivot"
    )
  )
  expect_equal(
    fastclime_obj_int$icovlist[[2]],
    diag(c(0.5, 0.25, 0.2)),
    tolerance = 1e-12
  )
})

test_that("fastclime sparsity matches formula and sparsity = FALSE skips", {
  withr::local_seed(27935248)
  sim_obj <- fastclime.generator(
    n = 100,
    d = 15,
    graph = "random",
    vis = FALSE,
    verbose = FALSE
  )

  fastclime_obj_on <- suppressMessages(
    fastclime(sim_obj$data, lambda.min = 0.1, nlambda = 60, sparsity = TRUE)
  )
  fastclime_obj_off <- suppressMessages(
    fastclime(sim_obj$data, lambda.min = 0.1, nlambda = 60, sparsity = FALSE)
  )

  n_dim <- ncol(sim_obj$data)
  expected_sparsity <- vapply(
    fastclime_obj_on$icovlist,
    function(icov_mat) {
      diag(icov_mat) <- 0
      return(sum(abs(icov_mat) > 1e-5) / (n_dim * (n_dim - 1)))
    },
    numeric(1L)
  )
  expect_equal(fastclime_obj_on$sparsity, expected_sparsity, tolerance = 1e-12)

  expect_null(fastclime_obj_off$sparsity)
  expect_equal(fastclime_obj_off$maxnlambda, fastclime_obj_on$maxnlambda)
  expect_equal(
    fastclime_obj_off$lambdamtx,
    fastclime_obj_on$lambdamtx,
    tolerance = 1e-12
  )
  expect_equal(
    fastclime_obj_off$icovlist,
    fastclime_obj_on$icovlist,
    tolerance = 1e-12
  )

  expect_output(print(fastclime_obj_off), "Sparsity: not computed")

  withr::local_pdf(NULL)
  expect_null(plot(fastclime_obj_on))
  usr_on <- graphics::par("usr") # nolint: undesirable_function_linter.
  expect_null(plot(fastclime_obj_off))
  expect_equal(
    graphics::par("usr"), # nolint: undesirable_function_linter.
    usr_on,
    tolerance = 1e-12
  )
})

test_that("fastclime.selector adaj = FALSE and single-row paths work", {
  withr::local_seed(27935248)
  sim_obj <- fastclime.generator(
    n = 100,
    d = 15,
    graph = "band",
    g = 2,
    vis = FALSE,
    verbose = FALSE
  )
  fastclime_obj <- suppressMessages(
    fastclime(sim_obj$data, lambda.min = 0.1, nlambda = 50)
  )

  fastclime_selector_obj_on <- fastclime.selector(
    fastclime_obj$lambdamtx,
    fastclime_obj$icovlist,
    lambda = 0.2,
    adaj = TRUE
  )
  fastclime_selector_obj_off <- fastclime.selector(
    fastclime_obj$lambdamtx,
    fastclime_obj$icovlist,
    lambda = 0.2,
    adaj = FALSE
  )

  expect_equal(
    fastclime_selector_obj_off$icov,
    fastclime_selector_obj_on$icov,
    tolerance = 0
  )
  expect_null(fastclime_selector_obj_off$adaj)
  expect_null(fastclime_selector_obj_off$sparsity)
  expect_true(
    all(c("icov", "adaj", "sparsity") %in% names(fastclime_selector_obj_off))
  )

  # Single-row lambdamtx regression guard with unreached-lambda warning SSOT.
  n_dim <- 5L
  icovlist_single <- list(matrix(1, n_dim, n_dim), matrix(2, n_dim, n_dim))
  lambdamtx_single <- matrix(0.5, nrow = 1, ncol = n_dim)
  expect_warning(
    selector_single_obj <- fastclime.selector(
      lambdamtx_single,
      icovlist_single,
      lambda = 0.3,
      adaj = FALSE
    ),
    "Some columns do not reach the required lambda!"
  )
  expect_equal(selector_single_obj$icov, matrix(1, n_dim, n_dim))
  expect_null(selector_single_obj$adaj)
})

test_that("fastclime multi-threaded execution matches serial results", {
  withr::local_seed(27935248)
  sim_obj <- fastclime.generator(
    n = 150,
    d = 30,
    graph = "random",
    vis = FALSE,
    verbose = FALSE
  )

  fastclime_obj_1t <- suppressMessages(
    fastclime(sim_obj$data, lambda.min = 0.1, nlambda = 100, nthreads = 1L)
  )
  fastclime_obj_4t <- suppressMessages(
    fastclime(sim_obj$data, lambda.min = 0.1, nlambda = 100, nthreads = 4L)
  )

  expect_equal(fastclime_obj_4t$maxnlambda, fastclime_obj_1t$maxnlambda)
  expect_equal(
    fastclime_obj_4t$lambdamtx,
    fastclime_obj_1t$lambdamtx,
    tolerance = 1e-12
  )
  expect_equal(
    fastclime_obj_4t$sparsity,
    fastclime_obj_1t$sparsity,
    tolerance = 1e-12
  )
  expect_equal(
    fastclime_obj_4t$icovlist,
    fastclime_obj_1t$icovlist,
    tolerance = 1e-12
  )
})

test_that("fastclime avoids nlambda * d^2 allocation on early-stopping paths", {
  n_dim <- 100L
  nlambda <- 1000L
  Sigma <- diag(seq_len(n_dim))

  fastclime_obj <- suppressMessages(
    fastclime(
      Sigma,
      lambda.min = 0.1,
      nlambda = nlambda,
      sparsity = FALSE,
      lambda_grid = "pivot"
    )
  )

  expect_equal(fastclime_obj$maxnlambda, 2L)
  # Upfront nlambda * d^2 * 8 bytes would be 80 MB; object must stay < 2 MB.
  expect_lt(object.size(fastclime_obj), 2 * 1024 * 1024)
})
