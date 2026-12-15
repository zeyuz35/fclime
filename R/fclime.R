#' Prepare data or covariance input for CLIME solvers
#'
#' Validates a numeric matrix or data frame and converts raw data into its
#' centered MLE covariance \eqn{\hat{\Sigma} = (1 - 1/n)\,\mathrm{Cov}(x)}.
#' Symmetric inputs are used directly as covariance matrices.
#'
#' @param x Finite numeric matrix or data frame (`nrow >= 2`, `ncol >= 1`),
#'   either \eqn{n \times d} data or symmetric \eqn{d \times d} covariance.
#'
#' @return List with `sigma_input` (symmetric \eqn{d \times d} numeric matrix),
#'   `cov_input` (logical), `n` (integer sample size or `NA_integer_`), and `d`
#'   (integer dimension).
#' @keywords internal
prepare_CLIME_input <- function(x) {
  input_mat <- if (is.data.frame(x)) data.matrix(x) else x
  assert_matrix(
    input_mat,
    mode = "numeric",
    min.rows = 2L,
    min.cols = 1L,
    any.missing = FALSE,
    .var.name = "x"
  )
  assert_numeric(input_mat, finite = TRUE, .var.name = "x")

  cov_input <- isSymmetric(input_mat)
  if (cov_input) {
    sigma_input <- input_mat
    n_obs <- NA_integer_
  } else {
    n_obs <- nrow(input_mat)
    sigma_input <- cov(input_mat) * (1 - 1 / n_obs)
  }

  return(list(
    sigma_input = sigma_input,
    cov_input = cov_input,
    n = n_obs,
    d = ncol(sigma_input)
  ))
}

#' Compute the off-diagonal CLIME activation threshold
#'
#' Computes \eqn{\lambda_{\max} = \max_j \rho_j / (1 + \rho_j)} where
#' \eqn{\rho_j = \max_{i \ne j} |\hat{\Sigma}_{ij}| / \hat{\Sigma}_{jj}} when
#' \eqn{\max_j \rho_j \le 1}, returning `1.0` otherwise (or when diagonal,
#' non-positive on the diagonal, or \eqn{1 \times 1}). Solutions are purely
#' diagonal for all \eqn{\lambda \ge \lambda_{\max}}.
#'
#' @param sigma_mat Finite symmetric \eqn{d \times d} numeric covariance matrix
#'   (\eqn{d \ge 1}).
#'
#' @return Scalar numeric in `(0, 1]`.
#' @keywords internal
compute_CLIME_lambda_max <- function(sigma_mat) {
  n_dim <- ncol(sigma_mat)
  if (n_dim <= 1L) {
    return(1.0)
  }
  diag_vals <- diag(sigma_mat)
  pos_diag <- diag_vals > 0
  if (!any(pos_diag)) {
    return(1.0)
  }
  offdiag <- abs(sigma_mat)
  diag(offdiag) <- 0
  col_max <- apply(offdiag[, pos_diag, drop = FALSE], 2L, max)
  rho_max <- max(col_max / diag_vals[pos_diag])
  if (!is.finite(rho_max) || rho_max <= 0 || rho_max > 1) {
    return(1.0)
  }
  return(rho_max / (1 + rho_max))
}

#' Build an automatic log-spaced regularization grid for CLIME
#'
#' Builds a decreasing grid of length `nlambda` from
#' [compute_CLIME_lambda_max()] down to `lambda_min` (or a data-aware floor
#' when `lambda_min` is `NULL`).
#'
#' @param sigma_mat Finite symmetric \eqn{d \times d} numeric covariance matrix.
#' @param cov_input Scalar logical (`TRUE` for covariance input, `FALSE` for
#'   data input).
#' @param n_obs Positive integer sample size, or `NA_integer_` for covariance
#'   input.
#' @param lambda_min `NULL` or nonnegative finite numeric scalar floor.
#' @param nlambda Positive integer grid length (`>= 1L`).
#'
#' @details
#' When `lambda_min` is `NULL`, the floor is
#' \eqn{\max(\min(0.5 \lambda_{\max}, \max(r \lambda_{\max}, c)), 10^{-4})}
#' for data input (with \eqn{r = 0.2} if \eqn{n < d} else \eqn{0.05}, and
#' \eqn{c = 0.25 \sqrt{\log(d) / n}} for \eqn{d > 1} or \eqn{0.05} for
#' \eqn{d = 1}), and \eqn{\max(0.1 \lambda_{\max}, 10^{-4})} for covariance
#' input. If `lambda_min == 0` and `nlambda > 1L`, `nlambda - 1L` positive
#' log-spaced points are followed by `0`.
#'
#' @return Decreasing nonnegative numeric vector of length `nlambda`.
#' @keywords internal
build_CLIME_auto_grid <- function(
  sigma_mat,
  cov_input,
  n_obs,
  lambda_min,
  nlambda
) {
  n_dim <- ncol(sigma_mat)
  lam_max <- compute_CLIME_lambda_max(sigma_mat)

  if (is.null(lambda_min)) {
    if (!cov_input) {
      min_ratio <- if (n_obs < n_dim) 0.2 else 0.05
      rate_floor <- if (n_dim > 1L) 0.25 * sqrt(log(n_dim) / n_obs) else 0.05
      lam_min <- min(lam_max * 0.5, max(lam_max * min_ratio, rate_floor))
      lam_min <- max(lam_min, 1e-4)
    } else {
      lam_min <- max(lam_max * 0.1, 1e-4)
    }
  } else {
    lam_min <- lambda_min
  }

  if (nlambda == 1L) {
    return(lam_min)
  }
  if (lam_min == 0) {
    low_pos <- min(lam_max * 0.5, max(lam_max * 1e-4, 1e-6))
    if (nlambda == 2L) {
      return(c(lam_max, 0))
    }
    grid_pos <- exp(seq(log(lam_max), log(low_pos), length.out = nlambda - 1L))
    return(c(grid_pos, 0))
  }
  lam_hi <- if (lam_min >= lam_max) max(1.0, lam_min) else lam_max
  if (lam_hi == lam_min) {
    return(rep(lam_min, nlambda))
  }
  return(exp(seq(log(lam_hi), log(lam_min), length.out = nlambda)))
}

#' Validate shared parametric solver control arguments
#'
#' Validates control parameters shared by [fclime()] and [fclime_init()],
#' resolving `max_nnz_per_col` to an integer cap for C.
#'
#' @param nthreads Positive integer thread count.
#' @param shared_floor Scalar logical enabling the cross-thread atomic floor.
#' @param max_nnz_per_col `"auto"`, `NULL`, or positive integer per-column
#'   nonzero cap.
#' @param stall_max Nonnegative integer zero-progress pivot limit (`0L`
#'   disables).
#' @param stall_eps Nonnegative finite numeric stall threshold.
#' @param cov_input Scalar logical (`TRUE` for covariance input).
#' @param n_obs Positive integer sample size, or `NA_integer_` for covariance
#'   input.
#' @param n_dim Positive integer column count.
#'
#' @return Nonnegative integer cap (`0L` when disabled, `n_obs` for `"auto"`
#'   with `n_obs < n_dim`).
#' @keywords internal
validate_CLIME_controls <- function(
  nthreads,
  shared_floor,
  max_nnz_per_col,
  stall_max,
  stall_eps,
  cov_input,
  n_obs,
  n_dim
) {
  assert_int(nthreads, lower = 1L)
  assert_flag(shared_floor)
  assert_int(stall_max, lower = 0L)
  assert_number(stall_eps, lower = 0, finite = TRUE)

  if (identical(max_nnz_per_col, "auto")) {
    max_nnz_val <- if (!cov_input && n_obs < n_dim) n_obs else 0L
  } else if (is.null(max_nnz_per_col)) {
    max_nnz_val <- 0L
  } else if (test_int(max_nnz_per_col, lower = 1L)) {
    max_nnz_val <- max_nnz_per_col
  } else {
    stop('max_nnz_per_col must be "auto", NULL, or a single positive integer')
  }

  return(max_nnz_val)
}

#' Fast parametric simplex solver for CLIME precision matrix estimation
#'
#' Traces the CLIME (constrained \eqn{\ell_1} minimization) regularization path
#' for sparse precision matrix estimation using the parametric simplex method.
#'
#' @param x Finite numeric matrix or data frame (`nrow >= 2`, `ncol >= 1`):
#'   either an \eqn{n \times d} data matrix or a symmetric \eqn{d \times d}
#'   covariance matrix (detected via `isSymmetric()`).
#' @param lambda_grid `"auto"` (default) builds a log-spaced grid of length
#'   `nlambda` from \eqn{\lambda_{\max}} down to `lambda_min`. A decreasing
#'   nonnegative finite numeric vector evaluates those exact values. `"pivot"`
#'   stores every raw simplex breakpoint visited across columns.
#' @param lambda_min Optional nonnegative finite scalar floor for `"auto"` or
#'   `"pivot"` mode. `NULL` (default) chooses a data-aware floor from
#'   \eqn{\lambda_{\max}} and \eqn{\sqrt{\log(d) / n}} (or
#'   \eqn{\max(0.1 \lambda_{\max}, 10^{-4})} for covariance input). Ignored
#'   with a warning when a numeric `lambda_grid` is supplied.
#' @param nlambda Positive integer grid length for `lambda_grid = "auto"`
#'   (default `50L`). Ignored with a warning in `"pivot"` or explicit-grid
#'   mode.
#' @param max_steps Positive integer pivot cap per column, or `NULL` (default:
#'   `max(500L, 10L * length(lambda_grid))` in grid mode, `500L` in `"pivot"`
#'   mode).
#' @param sparsity Logical flag to compute per-step off-diagonal sparsity
#'   (default `TRUE`). Set `FALSE` to return `sparsity = NULL`.
#' @param symmetrize Logical flag for in-place Cai-Liu-Luo min-magnitude
#'   symmetrization in C (upper-triangle tie break). Defaults to `TRUE` in grid
#'   mode and `FALSE` in `"pivot"` mode.
#' @param shared_floor Logical flag enabling a cross-thread atomic floor
#'   (default `TRUE`). When any column stops early above the target floor,
#'   remaining columns abort once `mu <= effective_floor`.
#' @param max_nnz_per_col Per-column nonzero cap (`|val| > 1e-5`): `"auto"`
#'   (default) caps at `nrow(x)` for rank-deficient data (`n < d`) and disables
#'   otherwise, `NULL` disables unconditionally, or pass a positive integer.
#' @param stall_max Nonnegative integer consecutive zero-progress pivot limit
#'   (default `50L`, `0L` disables).
#' @param stall_eps Nonnegative finite numeric progress threshold for the stall
#'   detector (default `1e-12`).
#' @param nthreads Positive integer thread count for column-level C
#'   parallelization via OpenMP or pthreads (default `1L`).
#' @param verbose Logical flag for completion messages (default `FALSE`).
#'
#' @details
#' Given \eqn{\hat{\Sigma} = (1 - 1/n)\,\mathrm{Cov}(x)} (or a symmetric
#' covariance input), CLIME solves
#' \deqn{
#'   \hat{\Omega} = \arg\min_{\Omega \in \mathbb{R}^{d \times d}}
#'     \|\Omega\|_1
#'   \quad \mathrm{subject\ to} \quad
#'   \|\hat{\Sigma} \Omega - I_d\|_\infty \le \lambda,
#' }
#' decoupling into \eqn{d} column linear programs solved via the parametric
#' simplex method. In grid mode, each column evaluates
#' \eqn{x_B(\lambda_g) = b_B + \lambda_g \bar{b}_B} only when \eqn{\mu} crosses
#' \eqn{\lambda_g}, bounding memory to `length(lambda_grid)` matrices.
#'
#' See [fclime_init()] and [fclime_step()] for incremental zero-restart
#' stepping, and [fclime.BK17()] / [fclime.ZKL15()] for fixed-tolerance
#' design-constrained CLIME variants.
#'
#' @return Object of S3 class `"fclime"`:
#' \item{cov_input}{Logical indicating whether `x` was treated as a covariance
#'   matrix.}
#' \item{d}{Integer dimension.}
#' \item{n}{Integer sample size, or `NA_integer_` for covariance input.}
#' \item{sigmahat}{Symmetric \eqn{d \times d} empirical covariance matrix.}
#' \item{nlambda}{Integer path length.}
#' \item{lambdamtx}{Numeric \eqn{\mathrm{nlambda} \times d} per-column
#'   regularization matrix.}
#' \item{icovlist}{Length-`nlambda` list of \eqn{d \times d} numeric precision
#'   matrices.}
#' \item{sparsity}{Length-`nlambda` numeric off-diagonal sparsity vector, or
#'   `NULL` when `sparsity = FALSE`.}
#' \item{lambda_grid}{Evaluated numeric grid vector, or `NULL` in `"pivot"`
#'   mode.}
#' \item{min_lambda}{Length-`d` numeric vector of smallest `mu` reached per
#'   column.}
#' \item{status}{Length-`d` character vector of per-column termination statuses
#'   (`"ok"`, `"max_steps"`, `"floor_abort"`, `"max_nnz"`, `"stall"`, or
#'   `"infeasible"`).}
#' \item{effective_floor}{Scalar numeric final shared floor.}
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
#' @seealso [fclime.selector()], [coef.fclime()], [plot.fclime()],
#'   [print.fclime()], [fclime_init()], [fclime_step()],
#'   [fclime.BK17()], [fclime.ZKL15()], [fclime.generator()],
#'   [fclime-package]
#' @examples
#' set.seed(123)
#' sim_obj <- fclime.generator(n = 60, d = 10, graph = "band")
#' fclime_obj <- fclime(sim_obj$data, nlambda = 15L)
#' print(fclime_obj)
#' omega_hat <- coef(fclime_obj, lambda = fclime_obj$lambda_grid[10L])
#' dim(omega_hat)
#' @export
fclime <- function(
  x,
  lambda_grid = "auto",
  lambda_min = NULL,
  nlambda = 50L,
  max_steps = NULL,
  sparsity = TRUE,
  symmetrize = !identical(lambda_grid, "pivot"),
  shared_floor = TRUE,
  max_nnz_per_col = "auto",
  stall_max = 50L,
  stall_eps = 1e-12,
  nthreads = 1L,
  verbose = FALSE
) {
  prepared <- prepare_CLIME_input(x)
  assert_number(lambda_min, lower = 0, finite = TRUE, null.ok = TRUE)
  assert_int(nlambda, lower = 1L)
  assert_int(max_steps, lower = 1L, null.ok = TRUE)
  assert_flag(sparsity)
  assert_flag(symmetrize)
  assert_flag(verbose)

  is_pivot <- identical(lambda_grid, "pivot")
  if (identical(lambda_grid, "auto")) {
    resolved_grid <- build_CLIME_auto_grid(
      sigma_mat = prepared$sigma_input,
      cov_input = prepared$cov_input,
      n_obs = prepared$n,
      lambda_min = lambda_min,
      nlambda = nlambda
    )
    resolved_lambda_min <- min(resolved_grid)
    resolved_max_steps <- if (is.null(max_steps)) {
      max(500L, 10L * length(resolved_grid))
    } else {
      max_steps
    }
  } else if (is_pivot) {
    if (!missing(nlambda)) {
      warning(
        'nlambda is ignored when lambda_grid = "pivot"; ',
        "use max_steps to cap simplex pivots"
      )
    }
    resolved_grid <- NULL
    resolved_lambda_min <- if (is.null(lambda_min)) {
      build_CLIME_auto_grid(
        sigma_mat = prepared$sigma_input,
        cov_input = prepared$cov_input,
        n_obs = prepared$n,
        lambda_min = NULL,
        nlambda = 1L
      )
    } else {
      lambda_min
    }
    resolved_max_steps <- if (is.null(max_steps)) 500L else max_steps
  } else if (
    test_numeric(
      lambda_grid,
      lower = 0,
      finite = TRUE,
      any.missing = FALSE,
      min.len = 1L
    ) &&
      !is.unsorted(-lambda_grid)
  ) {
    if (!missing(nlambda)) {
      warning("nlambda is ignored when a numeric lambda_grid is supplied")
    }
    if (!is.null(lambda_min)) {
      warning("lambda_min is ignored when a numeric lambda_grid is supplied")
    }
    resolved_grid <- as.double(lambda_grid)
    resolved_lambda_min <- min(resolved_grid)
    resolved_max_steps <- if (is.null(max_steps)) {
      max(500L, 10L * length(resolved_grid))
    } else {
      max_steps
    }
  } else {
    stop(
      paste(
        'lambda_grid must be "auto", "pivot", or a decreasing numeric vector',
        "of nonnegative values"
      )
    )
  }

  max_nnz_val <- validate_CLIME_controls(
    nthreads = nthreads,
    shared_floor = shared_floor,
    max_nnz_per_col = max_nnz_per_col,
    stall_max = stall_max,
    stall_eps = stall_eps,
    cov_input = prepared$cov_input,
    n_obs = prepared$n,
    n_dim = prepared$d
  )

  param_out <- .Call(
    "C_parametric",
    prepared$sigma_input,
    resolved_lambda_min,
    resolved_max_steps,
    sparsity,
    nthreads,
    resolved_grid,
    symmetrize,
    shared_floor,
    max_nnz_val,
    stall_max,
    stall_eps,
    PACKAGE = "fclime"
  )

  result <- list(
    "cov_input" = prepared$cov_input,
    "d" = prepared$d,
    "n" = prepared$n,
    "sigmahat" = prepared$sigma_input,
    "nlambda" = param_out$maxnlambda,
    "lambdamtx" = param_out$lambdamtx,
    "icovlist" = param_out$icovlist,
    "sparsity" = param_out$sparsity,
    "lambda_grid" = resolved_grid,
    "min_lambda" = param_out$min_lambda,
    "status" = param_out$status,
    "effective_floor" = param_out$effective_floor
  )

  class(result) <- "fclime"
  if (verbose) {
    message("Done!")
    flush.console()
  }
  return(result)
}

#' Print a fclime object
#'
#' Displays the input mode (data or covariance matrix), regularization path
#' length, graph dimension, and off-diagonal sparsity range of a `"fclime"`
#' object.
#'
#' @param x A `"fclime"` object returned by [fclime()].
#' @param ... Unused additional arguments.
#' @return Invisibly returns `x`.
#' @seealso [fclime()], [plot.fclime()], [coef.fclime()]
#' @method print fclime
#' @export
print.fclime <- function(x, ...) {
  if (x$cov_input) {
    cat("Input: The Covariance Matrix\n")
  } else {
    cat("Input: The Data Matrix\n")
  }
  cat("Path length: ", x$nlambda, "\n", sep = "")
  cat("Graph dimension: ", x$d, "\n", sep = "")
  if (!is.null(x$sparsity)) {
    cat(
      "Sparsity range: ",
      round(min(x$sparsity), 4),
      " -----> ",
      round(max(x$sparsity), 4),
      "\n",
      sep = ""
    )
  } else {
    cat("Sparsity: not computed\n")
  }
  return(invisible(x))
}

#' Element-wise min-magnitude symmetrization for CLIME matrices
#'
#' Applies Cai-Liu-Luo min-magnitude symmetrization, setting
#' \eqn{\tilde{\Omega}_{ij} = \tilde{\Omega}_{ji} = \Omega_{ij}} when
#' \eqn{|\Omega_{ij}| \le |\Omega_{ji}|} (upper-triangle tie break for
#' \eqn{i < j}) and \eqn{\Omega_{ji}} otherwise. `NA` propagates symmetrically.
#'
#' @param omega_mat Square \eqn{d \times d} numeric matrix.
#'
#' @return Symmetrized \eqn{d \times d} numeric matrix.
#' @keywords internal
symmetrize_CLIME_min <- function(omega_mat) {
  t_omega <- t(omega_mat)
  abs_omega <- abs(omega_mat)
  abs_t <- abs(t_omega)
  swap_idx <- !is.na(abs_omega) &
    !is.na(abs_t) &
    (abs_omega > abs_t | (abs_omega == abs_t & lower.tri(omega_mat)))
  omega_mat[swap_idx] <- t_omega[swap_idx]
  omega_mat[is.na(omega_mat) | is.na(t_omega)] <- NA_real_
  return(omega_mat)
}

#' Print summary for fixed-tolerance CLIME variant objects
#'
#' @param variant_obj `"fclime.BK17"` or `"fclime.ZKL15"` object with
#'   `Omega`, `results`, and `lambda` fields.
#' @param label Scalar character display name.
#'
#' @return Invisibly returns `variant_obj`.
#' @keywords internal
print_CLIME_variant <- function(variant_obj, label) {
  n_dim <- ncol(variant_obj$Omega)
  statuses <- vapply(variant_obj$results, `[[`, character(1L), "status")
  n_ok <- sum(statuses == "success")
  cat(label, " precision matrix estimate\n", sep = "")
  cat("  Dimension: ", n_dim, "\n", sep = "")
  cat("  Solved columns: ", n_ok, " / ", n_dim, "\n", sep = "")
  cat(
    "  Tolerances: ",
    paste(names(variant_obj$lambda), collapse = ", "),
    "\n",
    sep = ""
  )
  return(invisible(variant_obj))
}

#' Extract precision matrix from a fixed-tolerance CLIME variant object
#'
#' @param variant_obj `"fclime.BK17"` or `"fclime.ZKL15"` object with a
#'   square numeric `Omega` matrix.
#' @param symmetrize Scalar logical controlling min-magnitude symmetrization
#'   (default `TRUE`).
#'
#' @return Numeric \eqn{N \times N} precision matrix.
#' @keywords internal
coef_CLIME_variant <- function(variant_obj, symmetrize = TRUE) {
  assert_flag(symmetrize)
  if (symmetrize) {
    return(symmetrize_CLIME_min(variant_obj$Omega))
  }
  return(variant_obj$Omega)
}

#' Plot an undirected precision graph via igraph
#'
#' Renders nonzero off-diagonal entries of `prec_mat` as an undirected graph
#' using the Fruchterman-Reingold layout while restoring graphics parameters on
#' exit.
#'
#' @param prec_mat Square numeric or sparse `Matrix` without `NA` values.
#'
#' @return Invisibly returns `NULL`.
#' @keywords internal
plot_precision_graph <- function(prec_mat) {
  diag(prec_mat) <- 0
  adj_mat <- matrix(0, nrow(prec_mat), ncol(prec_mat))
  adj_mat[] <- prec_mat != 0
  igraph_obj <- graph_from_adjacency_matrix(
    adj_mat,
    mode = "undirected",
    diag = FALSE
  )
  layout_grid <- layout_with_fr(igraph_obj)
  # nolint start: undesirable_function_linter.
  old_par <- par(mfrow = c(1, 1))
  on.exit(par(old_par), add = TRUE)
  # nolint end
  plot(
    igraph_obj,
    layout = layout_grid,
    edge.color = "gray50",
    vertex.color = "red",
    vertex.size = 2,
    vertex.label = NA
  )
  return(invisible(NULL))
}

#' Resolve a column-wise tolerance vector for CLIME variants
#'
#' @param lam_input `NULL`, nonnegative finite numeric scalar, or length-`n_dim`
#'   nonnegative finite numeric vector.
#' @param default_vec Length-`n_dim` nonnegative numeric fallback when
#'   `lam_input` is `NULL`.
#' @param n_dim Positive integer column count.
#' @param var_name Scalar character argument name for error messages.
#'
#' @return Nonnegative numeric vector of length `n_dim`.
#' @keywords internal
resolve_variant_lambda <- function(lam_input, default_vec, n_dim, var_name) {
  if (is.null(lam_input)) {
    return(default_vec)
  }
  assert_numeric(
    lam_input,
    lower = 0,
    finite = TRUE,
    any.missing = FALSE,
    .var.name = var_name
  )
  if (length(lam_input) == 1L) {
    return(rep(lam_input, n_dim))
  }
  if (length(lam_input) == n_dim) {
    return(lam_input)
  }
  stop(
    var_name,
    " must be NULL, a scalar, or a numeric vector of length ",
    n_dim
  )
}

#' Execute column-wise LP solves serially or via forked threads
#'
#' Applies `solve_col` over `seq_len(n_dim)` via `parallel::mclapply()` when
#' `nthreads > 1L` on Unix/macOS, or `lapply()` otherwise.
#'
#' @param n_dim Positive integer column count (`>= 1L`).
#' @param solve_col Function taking a column index `1..n_dim` and returning a
#'   result list.
#' @param nthreads Positive integer worker count (`>= 1L`).
#'
#' @return Length-`n_dim` list of column results.
#' @keywords internal
map_CLIME_variant_cols <- function(n_dim, solve_col, nthreads) {
  if (
    nthreads > 1L &&
      .Platform$OS.type != "windows" &&
      requireNamespace("parallel", quietly = TRUE)
  ) {
    return(parallel::mclapply(
      seq_len(n_dim),
      solve_col,
      mc.cores = min(nthreads, n_dim)
    ))
  }
  return(lapply(seq_len(n_dim), solve_col))
}

#' Extract precision matrix at a target lambda from a fclime object
#'
#' Selects and min-magnitude symmetrizes the precision matrix estimate at
#' `lambda` from a `"fclime"` path object by delegating to
#' `fclime.selector(object, lambda = lambda, adj = FALSE)`.
#'
#' @param object A `"fclime"` object returned by [fclime()].
#' @param lambda Nonnegative finite scalar numeric regularization parameter.
#' @param ... Unused additional arguments.
#'
#' @return Symmetric \eqn{d \times d} numeric precision matrix.
#' @seealso [fclime()], [fclime.selector()]
#' @examples
#' set.seed(123)
#' sim_obj <- fclime.generator(n = 60, d = 10, graph = "band")
#' fclime_obj <- fclime(sim_obj$data, nlambda = 15L)
#' omega_hat <- coef(fclime_obj, lambda = fclime_obj$lambda_grid[10L])
#' isSymmetric(omega_hat)
#' @method coef fclime
#' @export
coef.fclime <- function(object, lambda, ...) {
  sel_obj <- fclime.selector(object, lambda = lambda, adj = FALSE)
  return(sel_obj$icov)
}

#' Plot a fclime regularization path or precision graph
#'
#' Plots off-diagonal sparsity against positive values of `x$lambdamtx[, 1]` on
#' a log x-axis (`type = "sparsity"`), or the undirected precision graph at
#' step `index` (`type = "graph"`). Recomputes sparsity at threshold `1e-5` if
#' `x$sparsity` is `NULL`, and errors if no positive lambda values exist.
#'
#' @param x A `"fclime"` object returned by [fclime()].
#' @param type `"sparsity"` (default) or `"graph"`.
#' @param index Positive integer in `1..x$nlambda` for `type = "graph"`
#'   (ignored otherwise, defaults to `x$nlambda`).
#' @param ... Unused additional arguments.
#'
#' @return Invisibly returns `NULL`.
#' @seealso [fclime()], [plot.fclime.selector()]
#' @examples
#' set.seed(123)
#' sim_obj <- fclime.generator(n = 60, d = 10, graph = "band")
#' fclime_obj <- fclime(sim_obj$data, nlambda = 15L)
#' plot(fclime_obj, type = "sparsity")
#' @method plot fclime
#' @export
plot.fclime <- function(
  x,
  type = c("sparsity", "graph"),
  index = x$nlambda,
  ...
) {
  type <- match.arg(type)
  if (type == "graph") {
    assert_int(index, lower = 1L, upper = x$nlambda)
    return(plot_precision_graph(x$icovlist[[index]]))
  }

  # Use the first column of lambdamtx for the x-axis, as lambdas are
  # mostly synchronized in the parametric path.
  lambda_seq <- x$lambdamtx[, 1]
  valid <- lambda_seq > 0

  if (!any(valid)) {
    stop("No positive lambda values found to plot.")
  }

  sp_valid <- if (is.null(x$sparsity)) {
    n_dim <- ncol(x$icovlist[[1L]])
    denom <- n_dim * (n_dim - 1)
    if (denom == 0) {
      numeric(sum(valid))
    } else {
      vapply(
        x$icovlist[valid],
        function(icov_mat) {
          diag(icov_mat) <- 0
          return(sum(abs(icov_mat) > 1e-5) / denom)
        },
        numeric(1L)
      )
    }
  } else {
    x$sparsity[valid]
  }

  plot(
    lambda_seq[valid],
    sp_valid,
    log = "x",
    xlab = "Regularization Parameter (Lambda)",
    ylab = "Sparsity Level",
    type = "l",
    main = "Sparsity vs. Regularization Path",
    panel.first = grid()
  )
  return(invisible(NULL))
}
