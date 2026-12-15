# Benchmark: fclime vs HiGHS vs Gurobi vs MOSEK vs COPT vs flare vs CVXR
#
# Produces the cached results shown in vignette("benchmarks", "fclime").
#
# Uses flare's documented example data cases (sugm, sugm.generator topologies,
# and bundled eyedata) plus a band-graph dimension sweep (d = 50 to 400) on
# identical perturbed sample covariance matrices and log-spaced lambda grids so
# runtime, R memory allocation, primal feasibility, L1 objective, and accuracy
# are directly comparable across all solvers.
#
# Requirements:
# - Open source (CRAN): fclime, highs, flare, CVXR, Matrix, bench.
# - Commercial (licence required, not on CRAN): gurobi (Gurobi Optimization),
#   Rmosek (MOSEK ApS), coptr (Cardinal Operations). Academic licences are
#   available free of charge from each vendor.
# - Runtime: roughly 10 to 20 minutes on a modern desktop CPU.
#
# Usage (from the package source root, so results land in inst/extdata/):
#   Rscript inst/benchmarks/benchmark_CLIME.R
# Then reinstall the package and re-render the vignette.
#
# Notes:
# - Native HiGHS reuses a single persistent dual-simplex solver object per case
#   (d ranged constraints, 2d split variables) and warm-starts across columns
#   and lambda values via cbounds().
# - Native Gurobi (ranged-slack d-row formulation, Method = 1) and Rmosek (d
#   ranged constraints, OPTIMIZER_DUAL_SIMPLEX) both solve column-wise in 1
#   thread and warm-start the simplex basis along the lambda grid per column.
# - Native COPT (coptr, ranged-slack d-row formulation, LpMethod = 1) solves
#   column-wise in 1 thread without basis warm-starting (stateless API).
# - CLIME's column-wise LPs are separable, so CVXR is formulated as a single
#   matrix LP per lambda value (giving CVXR its fastest exact formulation rather
#   than repeating S7 canonicalization d times per lambda). CVXR runs only for
#   d <= CVXR_max_dim; larger cases use HiGHS as the exact reference.

# Libraries --------------------------------------------------------------------

library(fclime)
library(highs)
library(Matrix)
library(flare)
library(bench)

# Commercial solvers are optional: each is probed with a one-variable LP, and a
# missing package or invalid licence drops that solver instead of aborting.
has_solver <- c(
  gurobi = requireNamespace("gurobi", quietly = TRUE) &&
    isTRUE(tryCatch(
      gurobi::gurobi(
        list(A = matrix(1), obj = 1, rhs = 1, sense = "="),
        list(OutputFlag = 0L)
      )$status ==
        "OPTIMAL",
      error = function(e) FALSE
    )),
  MOSEK = requireNamespace("Rmosek", quietly = TRUE) &&
    isTRUE(tryCatch(
      Rmosek::mosek(
        list(
          sense = "min",
          c = 1,
          A = sparseMatrix(1L, 1L, x = 1),
          bc = rbind(1, 1),
          bx = rbind(0, Inf)
        ),
        list(verbose = 0L)
      )$sol$bas$solsta ==
        "OPTIMAL",
      error = function(e) FALSE
    )),
  COPT = requireNamespace("coptr", quietly = TRUE) &&
    isTRUE(tryCatch(
      coptr::copt(
        coptr::copt.model(
          variables = coptr::copt.variable.scalar(count = 1L, lb = 0, ub = Inf),
          objectives = coptr::copt.objective(obj = 1, sense = "min"),
          constraints = coptr::copt.constraint.linear(
            A = matrix(1),
            rhs = 1,
            sense = "="
          )
        ),
        control = coptr::copt.control(Logging = 0L, LogToConsole = 0L)
      )$result$status ==
        "OPTIMAL",
      error = function(e) FALSE
    ))
)
for (pkg in c(gurobi = "gurobi", MOSEK = "Rmosek", COPT = "coptr")[
  has_solver
]) {
  library(pkg, character.only = TRUE)
}
if (!all(has_solver)) {
  message(
    "Skipping unavailable or unlicensed solvers: ",
    paste(names(has_solver)[!has_solver], collapse = ", ")
  )
}

# Configuration ----------------------------------------------------------------

base_seed <- 27935248L
n_lambda_grid <- 5L
lambda_min_ratio <- 0.4
fclime_max_steps <- 500L
bench_iterations <- 3L
n_threads_parallel <- 4L
CVXR_solver <- intersect(
  c("ECOS", "CLARABEL", "SCS"),
  CVXR::installed_solvers()
)[1L]
CVXR_max_dim <- 100L
output_rds <- file.path("inst", "extdata", "benchmark_CLIME.rds")

# Data cases (flare examples) --------------------------------------------------

data(eyedata, package = "flare")

cases <- list(
  sugm_band_g1 = list(
    sim = sugm.generator(
      n = 50,
      d = 50,
      graph = "band",
      g = 1,
      seed = base_seed,
      verbose = FALSE
    )
  ),
  band_g3 = list(
    sim = sugm.generator(
      n = 200,
      d = 50,
      graph = "band",
      g = 3,
      seed = base_seed + 1L,
      verbose = FALSE
    )
  ),
  hub_g6 = list(
    sim = sugm.generator(
      n = 200,
      d = 50,
      graph = "hub",
      g = 6,
      seed = base_seed + 2L,
      verbose = FALSE
    )
  ),
  cluster_g8 = list(
    sim = sugm.generator(
      n = 200,
      d = 50,
      graph = "cluster",
      g = 8,
      seed = base_seed + 3L,
      verbose = FALSE
    )
  ),
  scale_free = list(
    sim = sugm.generator(
      n = 200,
      d = 50,
      graph = "scale-free",
      seed = base_seed + 4L,
      verbose = FALSE
    )
  ),
  band_d100 = list(
    sim = sugm.generator(
      n = 200,
      d = 100,
      graph = "band",
      g = 3,
      seed = base_seed + 5L,
      verbose = FALSE
    )
  ),
  band_d200 = list(
    sim = sugm.generator(
      n = 200,
      d = 200,
      graph = "band",
      g = 3,
      seed = base_seed + 6L,
      verbose = FALSE
    )
  ),
  band_d400 = list(
    sim = sugm.generator(
      n = 200,
      d = 400,
      graph = "band",
      g = 3,
      seed = base_seed + 7L,
      verbose = FALSE
    )
  ),
  eyedata = list(
    data = x,
    omega_true = NULL
  )
)

# Benchmark loop ---------------------------------------------------------------

rows <- list()

for (case_name in names(cases)) {
  spec <- cases[[case_name]]
  X_mat <- if (!is.null(spec$sim)) spec$sim$data else spec$data
  omega_true <- if (!is.null(spec$sim)) spec$sim$omega else NULL
  n_obs <- nrow(X_mat)
  n_dim <- ncol(X_mat)
  ident_mat <- diag(n_dim)

  # Match flare::sugm()'s default perturbed sample covariance so all solvers
  # optimize the exact same well-conditioned problem.
  sigma_raw <- cov(X_mat)
  sigma_pert <- sigma_raw + ident_mat / sqrt(n_obs)

  # Match flare::sugm()'s default log-spaced lambda grid.
  sigma_offdiag <- sigma_pert - diag(diag(sigma_pert))
  lambda_max <- max(abs(sigma_offdiag))
  lambda_min <- lambda_min_ratio * lambda_max
  lambda_grid <- exp(seq(
    log(lambda_max),
    log(lambda_min),
    length.out = n_lambda_grid
  ))
  lambda_target <- lambda_grid[n_lambda_grid]

  message(sprintf(
    "Benchmarking %-13s (n=%3d, d=%3d, lambda_min=%.4f)...",
    case_name,
    n_obs,
    n_dim,
    lambda_target
  ))

  ## fclime (1 thread, full path + selection over lambda_grid) -----------------

  bm_fc1 <- mark(
    {
      fclime_1t_obj <- suppressMessages(fclime(
        sigma_pert,
        lambda.min = lambda_min,
        nlambda = fclime_max_steps,
        sparsity = FALSE,
        nthreads = 1L
      ))
      fc1_path <- lapply(lambda_grid, function(lam) {
        return(
          fclime.selector(
            fclime_1t_obj$lambdamtx,
            fclime_1t_obj$icovlist,
            lambda = lam,
            adaj = FALSE
          )$icov
        )
      })
    },
    iterations = bench_iterations,
    check = FALSE
  )
  omega_fc1 <- fc1_path[[n_lambda_grid]]

  ## fclime (parallel, full path + selection over lambda_grid) -----------------

  bm_fc_par <- mark(
    {
      fclime_par_obj <- suppressMessages(fclime(
        sigma_pert,
        lambda.min = lambda_min,
        nlambda = fclime_max_steps,
        sparsity = FALSE,
        nthreads = n_threads_parallel
      ))
      fc_par_path <- lapply(lambda_grid, function(lam) {
        return(
          fclime.selector(
            fclime_par_obj$lambdamtx,
            fclime_par_obj$icovlist,
            lambda = lam,
            adaj = FALSE
          )$icov
        )
      })
    },
    iterations = bench_iterations,
    check = FALSE
  )
  omega_fc_par <- fc_par_path[[n_lambda_grid]]

  ## highs (native persistent dual simplex across lambda_grid) -----------------

  LP_iters <- if (n_dim >= 150L) 1L else bench_iterations
  bm_highs <- mark(
    {
      row_idx <- seq_len(n_dim)
      highs_model_obj <- highs_model(
        L = rep(1, 2L * n_dim),
        lower = rep(0, 2L * n_dim),
        upper = rep(Inf, 2L * n_dim),
        A = cbind(sigma_pert, -sigma_pert),
        lhs = rep(-1, n_dim),
        rhs = rep(1, n_dim)
      )
      highs_solver_obj <- highs_solver(
        highs_model_obj,
        control = highs_control(presolve = "off", log_to_console = FALSE)
      )
      highs_path <- replicate(
        n_lambda_grid,
        matrix(0, n_dim, n_dim),
        simplify = FALSE
      )
      for (col_idx in row_idx) {
        ej <- numeric(n_dim)
        ej[col_idx] <- 1
        for (lam_idx in seq_len(n_lambda_grid)) {
          lam <- lambda_grid[lam_idx]
          highs_solver_obj$cbounds(row_idx, ej - lam, ej + lam)
          highs_solver_obj$solve()
          sol_vec <- highs_solver_obj$solution()$col_value
          highs_path[[lam_idx]][, col_idx] <- sol_vec[row_idx] -
            sol_vec[n_dim + row_idx]
        }
      }
      for (lam_idx in seq_len(n_lambda_grid)) {
        omega_raw <- highs_path[[lam_idx]]
        t_raw <- t(omega_raw)
        swap_idx <- abs(omega_raw) > abs(t_raw) |
          (abs(omega_raw) == abs(t_raw) & lower.tri(omega_raw))
        omega_raw[swap_idx] <- t_raw[swap_idx]
        highs_path[[lam_idx]] <- omega_raw
      }
    },
    iterations = LP_iters,
    check = FALSE
  )
  omega_highs <- highs_path[[n_lambda_grid]]

  ## gurobi (native dual simplex, d-row ranged slack, warm-started) ------------

  bm_gurobi <- NULL
  omega_gurobi <- NULL
  if (has_solver[["gurobi"]]) {
    bm_gurobi <- mark(
      {
        row_idx <- seq_len(n_dim)
        sigma_sp <- as(sigma_pert, "dgCMatrix")
        A_gurobi <- cbind(sigma_sp, -sigma_sp, -Diagonal(n_dim))
        obj_gurobi <- c(rep(1, 2L * n_dim), rep(0, n_dim))
        rhs_gurobi <- numeric(n_dim)
        sense_gurobi <- rep("=", n_dim)
        lb_base <- rep(0, 2L * n_dim)
        ub_base <- rep(Inf, 2L * n_dim)
        gurobi_params <- list(
          OutputFlag = 0L,
          Method = 1L,
          Presolve = 0L,
          Threads = 1L
        )
        gurobi_path <- replicate(
          n_lambda_grid,
          matrix(0, n_dim, n_dim),
          simplify = FALSE
        )
        for (col_idx in row_idx) {
          ej <- numeric(n_dim)
          ej[col_idx] <- 1
          vbasis_prev <- NULL
          cbasis_prev <- NULL
          for (lam_idx in seq_len(n_lambda_grid)) {
            lam <- lambda_grid[lam_idx]
            gurobi_model_obj <- list(
              A = A_gurobi,
              obj = obj_gurobi,
              rhs = rhs_gurobi,
              sense = sense_gurobi,
              lb = c(lb_base, ej - lam),
              ub = c(ub_base, ej + lam)
            )
            if (!is.null(vbasis_prev)) {
              gurobi_model_obj$vbasis <- vbasis_prev
              gurobi_model_obj$cbasis <- cbasis_prev
            }
            gurobi_res <- gurobi(gurobi_model_obj, gurobi_params)
            vbasis_prev <- gurobi_res$vbasis
            cbasis_prev <- gurobi_res$cbasis
            sol_vec <- gurobi_res$x
            gurobi_path[[lam_idx]][, col_idx] <- sol_vec[row_idx] -
              sol_vec[n_dim + row_idx]
          }
        }
        for (lam_idx in seq_len(n_lambda_grid)) {
          omega_raw <- gurobi_path[[lam_idx]]
          t_raw <- t(omega_raw)
          swap_idx <- abs(omega_raw) > abs(t_raw) |
            (abs(omega_raw) == abs(t_raw) & lower.tri(omega_raw))
          omega_raw[swap_idx] <- t_raw[swap_idx]
          gurobi_path[[lam_idx]] <- omega_raw
        }
      },
      iterations = LP_iters,
      check = FALSE
    )
    omega_gurobi <- gurobi_path[[n_lambda_grid]]
  }

  ## MOSEK (native dual simplex, d ranged constraints, warm-started) -----------

  bm_MOSEK <- NULL
  omega_MOSEK <- NULL
  if (has_solver[["MOSEK"]]) {
    bm_MOSEK <- mark(
      {
        row_idx <- seq_len(n_dim)
        sigma_sp <- as(sigma_pert, "dgCMatrix")
        A_MOSEK <- cbind(sigma_sp, -sigma_sp)
        c_MOSEK <- rep(1, 2L * n_dim)
        bx_MOSEK <- rbind(rep(0, 2L * n_dim), rep(Inf, 2L * n_dim))
        MOSEK_iparam <- list(
          OPTIMIZER = "OPTIMIZER_DUAL_SIMPLEX",
          NUM_THREADS = 1L,
          PRESOLVE_USE = "PRESOLVE_MODE_OFF"
        )
        MOSEK_opts <- list(verbose = 0L)
        MOSEK_path <- replicate(
          n_lambda_grid,
          matrix(0, n_dim, n_dim),
          simplify = FALSE
        )
        for (col_idx in row_idx) {
          ej <- numeric(n_dim)
          ej[col_idx] <- 1
          sol_prev <- NULL
          for (lam_idx in seq_len(n_lambda_grid)) {
            lam <- lambda_grid[lam_idx]
            MOSEK_prob_obj <- list(
              sense = "min",
              c = c_MOSEK,
              A = A_MOSEK,
              bc = rbind(ej - lam, ej + lam),
              bx = bx_MOSEK,
              iparam = MOSEK_iparam
            )
            if (!is.null(sol_prev)) {
              MOSEK_prob_obj$sol <- list(bas = sol_prev)
            }
            MOSEK_res <- mosek(MOSEK_prob_obj, MOSEK_opts)
            sol_prev <- MOSEK_res$sol$bas
            sol_vec <- sol_prev$xx
            MOSEK_path[[lam_idx]][, col_idx] <- sol_vec[row_idx] -
              sol_vec[n_dim + row_idx]
          }
        }
        for (lam_idx in seq_len(n_lambda_grid)) {
          omega_raw <- MOSEK_path[[lam_idx]]
          t_raw <- t(omega_raw)
          swap_idx <- abs(omega_raw) > abs(t_raw) |
            (abs(omega_raw) == abs(t_raw) & lower.tri(omega_raw))
          omega_raw[swap_idx] <- t_raw[swap_idx]
          MOSEK_path[[lam_idx]] <- omega_raw
        }
      },
      iterations = LP_iters,
      check = FALSE
    )
    omega_MOSEK <- MOSEK_path[[n_lambda_grid]]
  }

  ## coptr (native COPT dual simplex, d-row ranged slack) ----------------------

  bm_coptr <- NULL
  omega_coptr <- NULL
  if (has_solver[["COPT"]]) {
    bm_coptr <- mark(
      {
        row_idx <- seq_len(n_dim)
        sigma_sp <- as(sigma_pert, "dgCMatrix")
        A_coptr <- cbind(sigma_sp, -sigma_sp, -Diagonal(n_dim))
        obj_coptr <- copt.objective(
          obj = c(rep(1, 2L * n_dim), rep(0, n_dim)),
          sense = "min"
        )
        lin_coptr <- copt.constraint.linear(
          A = A_coptr,
          rhs = numeric(n_dim),
          sense = "="
        )
        lb_base <- rep(0, 2L * n_dim)
        ub_base <- rep(Inf, 2L * n_dim)
        coptr_ctrl <- copt.control(
          Logging = 0L,
          LogToConsole = 0L,
          LpMethod = 1L,
          Presolve = 0L,
          Threads = 1L
        )
        coptr_path <- replicate(
          n_lambda_grid,
          matrix(0, n_dim, n_dim),
          simplify = FALSE
        )
        for (col_idx in row_idx) {
          ej <- numeric(n_dim)
          ej[col_idx] <- 1
          for (lam_idx in seq_len(n_lambda_grid)) {
            lam <- lambda_grid[lam_idx]
            var_coptr <- copt.variable.scalar(
              count = 3L * n_dim,
              lb = c(lb_base, ej - lam),
              ub = c(ub_base, ej + lam)
            )
            coptr_model_obj <- copt.model(
              variables = var_coptr,
              objectives = obj_coptr,
              constraints = lin_coptr
            )
            coptr_res <- copt(coptr_model_obj, control = coptr_ctrl)
            sol_vec <- coptr_res$result$x
            coptr_path[[lam_idx]][, col_idx] <- sol_vec[row_idx] -
              sol_vec[n_dim + row_idx]
          }
        }
        for (lam_idx in seq_len(n_lambda_grid)) {
          omega_raw <- coptr_path[[lam_idx]]
          t_raw <- t(omega_raw)
          swap_idx <- abs(omega_raw) > abs(t_raw) |
            (abs(omega_raw) == abs(t_raw) & lower.tri(omega_raw))
          omega_raw[swap_idx] <- t_raw[swap_idx]
          coptr_path[[lam_idx]] <- omega_raw
        }
      },
      iterations = LP_iters,
      check = FALSE
    )
    omega_coptr <- coptr_path[[n_lambda_grid]]
  }

  ## flare::sugm (ADMM CLIME across lambda_grid) -------------------------------

  flare_iters <- if (n_dim >= 150L) 1L else bench_iterations
  bm_flare <- mark(
    {
      sugm_obj <- sugm(
        sigma_pert,
        lambda = lambda_grid,
        method = "clime",
        perturb = FALSE,
        verbose = FALSE
      )
    },
    iterations = flare_iters,
    check = FALSE
  )
  omega_flare <- sugm_obj$icov[[n_lambda_grid]]

  ## CVXR (separable matrix LP across lambda_grid) -----------------------------

  run_CVXR <- n_dim <= CVXR_max_dim
  omega_CVXR <- NULL
  bm_CVXR <- NULL

  if (run_CVXR) {
    bm_CVXR <- mark(
      {
        CVXR_path <- lapply(lambda_grid, function(lam) {
          omega_var <- CVXR::Variable(c(n_dim, n_dim))
          problem <- CVXR::Problem(
            CVXR::Minimize(CVXR::sum_entries(abs(omega_var))),
            list(
              sigma_pert %*% omega_var - ident_mat <= lam,
              -(sigma_pert %*% omega_var - ident_mat) <= lam
            )
          )
          CVXR::psolve(problem, solver = CVXR_solver, verbose = FALSE)
          omega_raw <- CVXR::value(omega_var)
          t_raw <- t(omega_raw)
          swap_idx <- abs(omega_raw) > abs(t_raw) |
            (abs(omega_raw) == abs(t_raw) & lower.tri(omega_raw))
          omega_raw[swap_idx] <- t_raw[swap_idx]
          return(omega_raw)
        })
      },
      iterations = 1L,
      check = FALSE
    )
    omega_CVXR <- CVXR_path[[n_lambda_grid]]
  }

  ## Collect metrics (evaluated at lambda_target = lambda_grid[n_lambda_grid]) -

  omega_exact <- if (!is.null(omega_CVXR)) omega_CVXR else omega_highs

  solvers <- list(
    list(name = "fclime_1t", bm = bm_fc1, omega = omega_fc1),
    list(
      name = paste0("fclime_", n_threads_parallel, "t"),
      bm = bm_fc_par,
      omega = omega_fc_par
    ),
    list(name = "highs_native", bm = bm_highs, omega = omega_highs),
    list(name = "gurobi_native", bm = bm_gurobi, omega = omega_gurobi),
    list(name = "MOSEK_native", bm = bm_MOSEK, omega = omega_MOSEK),
    list(name = "coptr_native", bm = bm_coptr, omega = omega_coptr),
    list(name = "flare_CLIME", bm = bm_flare, omega = omega_flare)
  )
  if (run_CVXR) {
    solvers[[length(solvers) + 1L]] <- list(
      name = paste0("CVXR_", CVXR_solver),
      bm = bm_CVXR,
      omega = omega_CVXR
    )
  }

  for (entry in solvers) {
    if (is.null(entry$bm)) {
      next
    }
    est_mat <- entry$omega
    max_viol <- max(abs(sigma_pert %*% est_mat - ident_mat)) - lambda_target
    l1_norm <- sum(abs(est_mat))
    frob_exact <- sqrt(sum((est_mat - omega_exact)^2)) /
      sqrt(sum(omega_exact^2))
    cor_exact <- cor(c(est_mat), c(omega_exact))
    frob_true <- if (!is.null(omega_true)) {
      sqrt(sum((est_mat - omega_true)^2)) / sqrt(sum(omega_true^2))
    } else {
      NA_real_
    }

    rows[[length(rows) + 1L]] <- data.frame(
      case = case_name,
      n = n_obs,
      d = n_dim,
      path_len = fclime_1t_obj$maxnlambda,
      lambda = round(lambda_target, 4),
      solver = entry$name,
      reference = if (run_CVXR) "CVXR" else "highs",
      median_ms = round(c(entry$bm$median) * 1000, 2),
      mem_alloc_mb = round(c(entry$bm$mem_alloc) / 1024^2, 2),
      max_viol = round(max_viol, 4),
      l1_norm = round(l1_norm, 2),
      frob_vs_exact = round(frob_exact, 4),
      cor_vs_exact = round(cor_exact, 4),
      frob_vs_true = round(frob_true, 4),
      stringsAsFactors = FALSE
    )
  }
}

# Summary output ---------------------------------------------------------------

benchmark_tbl <- do.call(rbind, rows)
rownames(benchmark_tbl) <- NULL
print(benchmark_tbl, row.names = FALSE)

# Run metadata -----------------------------------------------------------------

cpu_model <- switch(
  Sys.info()[["sysname"]],
  Linux = sub(
    "^model name\\s*:\\s*",
    "",
    grep("^model name", readLines("/proc/cpuinfo"), value = TRUE)[1L]
  ),
  Darwin = system("sysctl -n machdep.cpu.brand_string", intern = TRUE),
  NA_character_
)
solver_pkgs <- c(
  "fclime",
  "highs",
  unname(c(gurobi = "gurobi", MOSEK = "Rmosek", COPT = "coptr")[has_solver]),
  "flare",
  "CVXR",
  "bench"
)
run_meta <- list(
  date = Sys.Date(),
  r_version = R.version.string,
  platform = R.version$platform,
  cpu = cpu_model,
  blas = sessionInfo()$BLAS,
  packages = vapply(
    solver_pkgs,
    function(pkg) {
      return(format(packageVersion(pkg)))
    },
    character(1L)
  ),
  CVXR_solver = CVXR_solver,
  CVXR_max_dim = CVXR_max_dim,
  n_threads_parallel = n_threads_parallel,
  bench_iterations = bench_iterations,
  n_lambda_grid = n_lambda_grid,
  lambda_min_ratio = lambda_min_ratio,
  fclime_max_steps = fclime_max_steps,
  base_seed = base_seed
)

saveRDS(list(results = benchmark_tbl, meta = run_meta), output_rds)
