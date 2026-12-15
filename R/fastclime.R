# Package: fastclime
# fastclime(): Main Function
# Authors: Haotian Pang, Di Qi, Han Liu and Robert Vanderbei
# Emails: <hpang@princeton.edu>, <dqi@princeton.edu>, <hanliu@princeton.edu>
# and <rvdb@princeton.edu>
# Date: April 22nd 2016
# Version: 1.4.1

#' Validate and prepare data or covariance input for CLIME solvers
#'
#' Validates matrix or data frame input and converts a raw data matrix into its
#' centered maximum-likelihood sample covariance matrix.
#'
#' @param x Numeric matrix or data frame (`n x d` data or symmetric `d x d`
#'   covariance matrix).
#'
#' @return A list with `data`, `sigma_input`, and `cov.input` (`1` for
#'   covariance input, `0` for data input).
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

  cov.input <- 1
  sigma_input <- input_mat

  if (!isSymmetric(input_mat)) {
    n_obs <- nrow(sigma_input)
    sigma_input <- cov(input_mat) * (1 - 1 / n_obs)
    cov.input <- 0
  }

  return(list(
    data = input_mat,
    sigma_input = sigma_input,
    cov.input = cov.input
  ))
}

#' Compute the closed-form off-diagonal CLIME activation threshold
#'
#' Computes \eqn{\lambda_{\max} = \max_j \rho_j / (1 + \rho_j)} where
#' \eqn{\rho_j = \max_{i \ne j} |\hat{\Sigma}_{ij}| / \hat{\Sigma}_{jj}} when
#' \eqn{\max_j \rho_j \le 1} (e.g., correlation or diagonally maximal
#' covariance matrices). Returns `1.0` when \eqn{\max_j \rho_j > 1} (an
#' off-diagonal entry activates immediately below `1.0`) or when the matrix is
#' diagonal or 1x1. For any \eqn{\lambda \ge \lambda_{\max}}, the CLIME
#' solution has zero off-diagonal entries.
#'
#' @param sigma_mat Symmetric `d x d` covariance matrix.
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
#' Computes a decreasing grid of length `nlambda` from `lambda_max` down to
#' `lambda_min` (or a data-aware floor when `lambda_min` is `NULL`).
#'
#' @param sigma_mat Symmetric `d x d` covariance matrix.
#' @param cov_input Indicator (`1` for covariance input, `0` for data input).
#' @param n_obs Number of rows in the original input matrix.
#' @param lambda_min `NULL` or nonnegative scalar floor.
#' @param nlambda Positive integer grid length.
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
    if (cov_input == 0) {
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
#' Checks scalar flags, thread count, and degeneracy guard parameters shared by
#' \code{\link{fastclime}} and \code{\link{fastclime_init}}.
#'
#' @param nthreads Positive integer thread count.
#' @param shared_floor Scalar logical flag.
#' @param max_nnz_per_col `"auto"`, `NULL`, or positive integer per-column
#'   nonzero cap.
#' @param stall_max Nonnegative integer zero-progress pivot limit.
#' @param stall_eps Nonnegative numeric zero-progress threshold.
#' @param cov_input Indicator (`1` for covariance input, `0` for data input).
#' @param n_obs Number of rows in input matrix.
#' @param n_dim Number of columns in input matrix.
#'
#' @return Validated integer `max_nnz_per_col` (`0L` when disabled).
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
    max_nnz_val <- if (cov_input == 0 && n_obs < n_dim) n_obs else 0L
  } else if (is.null(max_nnz_per_col)) {
    max_nnz_val <- 0L
  } else if (test_int(max_nnz_per_col, lower = 1L)) {
    max_nnz_val <- max_nnz_per_col
  } else {
    stop('max_nnz_per_col must be "auto", NULL, or a single positive integer')
  }

  return(max_nnz_val)
}

#' The main solver for fastclime package
#'
#' A fast parametric simplex solver for constrained l1 minimization approach to
#' sparse precision matrix estimation.
#'
#' @param x Either an \code{n} by \code{d} data matrix or a \code{d} by \code{d}
#'   sample covariance matrix. Symmetry is checked automatically to distinguish
#'   the two (\code{n} is the sample size and \code{d} is the dimension).
#' @param lambda.min Optional smallest value of lambda to explore when
#'   \code{lambda_grid} is \code{"auto"} or \code{"pivot"}. Defaults to
#'   \code{NULL}, which selects a data-aware floor scaled to the off-diagonal
#'   activation threshold \eqn{\lambda_{\max}} and \eqn{\sqrt{\log d / n}} for
#'   data matrices. Ignored when a numeric \code{lambda_grid} is supplied.
#' @param nlambda Number of grid points in \code{lambda_grid = "auto"} mode, or
#'   default per-column simplex pivot cap in \code{lambda_grid = "pivot"} mode.
#'   Defaults to \code{50}.
#' @param sparsity Logical flag indicating whether to compute per-step
#'   off-diagonal sparsity along the path. Defaults to \code{TRUE}. Set to
#'   \code{FALSE} to omit \code{sparsity} (returned as \code{NULL}).
#' @param nthreads Positive integer specifying the number of threads for
#'   column-level parallelization in the C solver. Defaults to \code{1L} (serial
#'   execution). Uses OpenMP when compiled with OpenMP support, or POSIX threads
#'   on Unix/macOS builds without OpenMP.
#' @param lambda_grid Path evaluation mode or explicit grid: \code{"auto"} (the
#'   default) builds a log-spaced grid of length \code{nlambda} from the exact
#'   off-diagonal activation threshold \eqn{\lambda_{\max}} down to
#'   \code{lambda.min}; a decreasing nonnegative numeric vector evaluates at
#'   those exact regularization values; \code{"pivot"} stores every raw simplex
#'   breakpoint visited across columns.
#' @param symmetrize Logical flag controlling in-place Cai-Liu-Luo
#'   min-magnitude symmetrization (with upper-triangle tie break, matching
#'   \code{\link{fastclime.selector}}) inside C. Defaults to \code{TRUE} in
#'   grid mode (\code{"auto"} or numeric \code{lambda_grid}) and \code{FALSE}
#'   in \code{"pivot"} mode.
#' @param shared_floor Logical flag enabling a cross-thread atomic floor. When
#'   \code{TRUE} (the default), if any column terminates early at
#'   \code{mu_clip} above the target floor (due to \code{max_steps},
#'   \code{max_nnz_per_col}, \code{stall_max}, or infeasibility), the shared
#'   floor is raised to \code{max(effective_floor, mu_clip)} so remaining
#'   columns abort once \code{mu <= effective_floor}.
#' @param max_steps Optional positive integer capping simplex pivots per column.
#'   Defaults to \code{NULL}, which uses \code{max(500L, 10L * G)} in grid mode
#'   (where \code{G = length(lambda_grid)}) and \code{nlambda} in
#'   \code{"pivot"} mode.
#' @param max_nnz_per_col Per-column nonzero support cap (\code{|val| > 1e-5}):
#'   \code{"auto"} (the default) caps at \code{nrow(x)} when \code{x} is a
#'   rank-deficient data matrix (\code{n < d}) and disables the cap otherwise;
#'   \code{NULL} disables the cap unconditionally; a positive integer enforces
#'   an explicit limit.
#' @param stall_max Nonnegative integer specifying the zero-progress pivot
#'   limit \code{M}. A column terminates with status \code{"stall"} after
#'   \code{M} consecutive pivots that fail to reduce its smallest achieved
#'   \code{mu} by at least \code{stall_eps}. Defaults to \code{50L}. Set to
#'   \code{0L} to disable.
#' @param stall_eps Nonnegative numeric threshold for the zero-progress pivot
#'   detector. Defaults to \code{1e-12}.
#'
#' @details
#' This program uses the parametric simplex linear programming method to solve
#' the CLIME (Constrained \eqn{\ell_1} Minimization Sparse Precision Matrix
#' Estimation) problem:
#' \deqn{\min ||\Omega||_1 \quad \mathrm{subject\ to} \quad
#'   ||\hat{\Sigma} \Omega - I||_\infty \le \lambda}
#' where \eqn{\hat{\Sigma}} is the empirical covariance matrix and \eqn{\Omega}
#' is the precision matrix. In default \code{lambda_grid = "auto"} mode, each
#' column evaluates the exact LP optimum
#' \eqn{x_B(\lambda_g) = b_B + \lambda_g \bar{b}_B} only when \eqn{\mu} crosses
#' \eqn{\lambda_g}, bounding memory to \code{length(lambda_grid)} matrices and
#' symmetrizing in-place in C. For incremental, zero-restart stepping across a
#' regularization path (e.g., domain-specific cross-validation), see
#' \code{\link{fastclime_init}} and \code{\link{fastclime_step}}. For
#' fixed-tolerance CLIME variants with additional design constraints used in
#' high-dimensional quantile regression inference, see
#' \code{\link{fastclime.BK17}} (Bradic and Kolar, 2017) and
#' \code{\link{fastclime.ZKL15}} (Zhao, Kolar and Liu, 2015).
#'
#' @return An object with S3 class \code{"fastclime"}:
#' \item{data}{Input \code{n} by \code{d} data matrix or \code{d} by \code{d}
#'   sample covariance matrix.}
#' \item{cov.input}{Indicator of whether the input was a covariance matrix.}
#' \item{sigmahat}{Empirical covariance matrix (equals \code{data} when
#'   \code{cov.input} is 1).}
#' \item{maxnlambda}{Actual path length across all columns
#'   (\code{length(lambda_grid)} in grid mode, or at most \code{max_steps} in
#'   \code{"pivot"} mode).}
#' \item{lambdamtx}{A \code{maxnlambda} by \code{d} matrix of regularization
#'   parameters per column.}
#' \item{icovlist}{A \code{maxnlambda}-element list of \code{d} by \code{d}
#'   precision matrices along the path.}
#' \item{sparsity}{Numeric vector of length \code{maxnlambda} giving
#'   off-diagonal sparsity at each path step when \code{sparsity = TRUE}, or
#'   \code{NULL} when \code{sparsity = FALSE}.}
#' \item{lambda_grid}{The evaluated numeric grid vector in grid mode, or
#'   \code{NULL} in \code{"pivot"} mode.}
#' \item{min_lambda}{Numeric vector of length \code{d} giving the smallest
#'   \code{mu} achieved by each column.}
#' \item{status}{Character vector of length \code{d} reporting per-column
#'   termination status (\code{"ok"}, \code{"max_steps"}, \code{"floor_abort"},
#'   \code{"max_nnz"}, \code{"stall"}, or \code{"infeasible"}).}
#' \item{effective_floor}{Scalar numeric giving the final shared floor across
#'   columns.}
#'
#' @author
#' Haotian Pang, Han Liu and Robert Vanderbei \cr
#' Maintainer: Haotian Pang<hpang@princeton.edu>
#'
#' @references
#' Cai, T., Liu, W., & Luo, X. (2011). A constrained \eqn{\ell_1} minimization
#' approach to sparse precision matrix estimation. \emph{Journal of the American
#' Statistical Association}, 106(494), 594-607. \cr
#' Cai, T., and Liu, W. (2011). A Dantzig selector-type estimator for
#' statistical estimation. \emph{Annals of Statistics}, 39(5). \cr
#' Pang, H., Liu, H., & Vanderbei, R. (2014). The fastclime package for linear
#' programming and large-scale precision matrix estimation in R. \emph{Journal
#' of Machine Learning Research}, 15, 489-493.
#'
#' @seealso \code{\link{fastclime_init}}, \code{\link{fastclime_step}},
#'   \code{\link{fastclime.BK17}}, \code{\link{fastclime.ZKL15}},
#'   \code{\link{fastclime.generator}}, \code{\link{fastclime.selector}} and
#'   \code{\link{fastclime-package}}.
#' @examples
#' \dontrun{
#' sim_obj <- fastclime.generator(n = 100, d = 20)
#' # Default automatic log-spaced grid starting at exact lambda_max
#' fastclime_obj <- fastclime(sim_obj$data)
#' plot(fastclime_obj, type = "graph")
#'
#' # Raw simplex pivot path with coef() / fastclime.selector()
#' pivot_obj <- fastclime(sim_obj$data, 0.1, lambda_grid = "pivot")
#' omega_hat <- coef(pivot_obj, lambda = 0.2)
#' }
#' @export
fastclime <- function(
  x,
  lambda.min = NULL,
  nlambda = 50,
  sparsity = TRUE,
  nthreads = 1L,
  lambda_grid = "auto",
  symmetrize = !identical(lambda_grid, "pivot"),
  shared_floor = TRUE,
  max_steps = NULL,
  max_nnz_per_col = "auto",
  stall_max = 50L,
  stall_eps = 1e-12
) {
  prepared <- prepare_CLIME_input(x)
  assert_number(lambda.min, lower = 0, finite = TRUE, null.ok = TRUE)
  assert_int(nlambda, lower = 1L)
  assert_flag(sparsity)
  assert_flag(symmetrize)
  assert_int(max_steps, lower = 1L, null.ok = TRUE)

  is_pivot <- identical(lambda_grid, "pivot")
  if (identical(lambda_grid, "auto")) {
    resolved_grid <- build_CLIME_auto_grid(
      sigma_mat = prepared$sigma_input,
      cov_input = prepared$cov.input,
      n_obs = nrow(prepared$data),
      lambda_min = lambda.min,
      nlambda = nlambda
    )
    resolved_lambda_min <- min(resolved_grid)
  } else if (is_pivot) {
    resolved_grid <- NULL
    resolved_lambda_min <- if (is.null(lambda.min)) {
      build_CLIME_auto_grid(
        sigma_mat = prepared$sigma_input,
        cov_input = prepared$cov.input,
        n_obs = nrow(prepared$data),
        lambda_min = NULL,
        nlambda = 1L
      )
    } else {
      lambda.min
    }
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
    resolved_grid <- as.double(lambda_grid)
    resolved_lambda_min <- min(resolved_grid)
  } else {
    stop(
      paste(
        'lambda_grid must be "auto", "pivot", or a decreasing numeric vector',
        "of nonnegative values"
      )
    )
  }

  resolved_max_steps <- if (!is.null(max_steps)) {
    max_steps
  } else if (is_pivot) {
    nlambda
  } else {
    max(500L, 10L * length(resolved_grid))
  }

  max_nnz_val <- validate_CLIME_controls(
    nthreads = nthreads,
    shared_floor = shared_floor,
    max_nnz_per_col = max_nnz_per_col,
    stall_max = stall_max,
    stall_eps = stall_eps,
    cov_input = prepared$cov.input,
    n_obs = nrow(prepared$data),
    n_dim = ncol(prepared$data)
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
    PACKAGE = "fastclime"
  )

  result <- list(
    "data" = prepared$data,
    "cov.input" = prepared$cov.input,
    "sigmahat" = prepared$sigma_input,
    "maxnlambda" = param_out$maxnlambda,
    "lambdamtx" = param_out$lambdamtx,
    "icovlist" = param_out$icovlist,
    "sparsity" = param_out$sparsity,
    "lambda_grid" = resolved_grid,
    "min_lambda" = param_out$min_lambda,
    "status" = param_out$status,
    "effective_floor" = param_out$effective_floor
  )

  class(result) <- "fastclime"
  message("Done!                     \n", appendLF = FALSE)
  flush.console()
  return(result)
}

#' Print a fastclime object
#'
#' @param x A \code{"fastclime"} object.
#' @param ... Unused additional arguments.
#' @return Invisibly returns \code{x}.
#' @export
print.fastclime <- function(x, ...) {
  if (x$cov.input) {
    cat("Input: The Covariance Matrix\n")
  } else {
    cat("Input: The Data Matrix\n")
  }
  cat("Path length: ", x$maxnlambda, "\n", sep = "")
  cat("Graph dimension: ", ncol(x$data), "\n", sep = "")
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
#' Applies Cai-Liu-Luo min-magnitude symmetrization with upper-triangle tie
#' breaking. Entries where either side is `NA` remain `NA`.
#'
#' @param omega_mat Square numeric precision matrix.
#'
#' @return Symmetrized numeric matrix of the same dimensions.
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
#' @param variant_obj A `"fastclime.BK17"` or `"fastclime.ZKL15"` object.
#' @param label Display name for the variant.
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
#' @param variant_obj A `"fastclime.BK17"` or `"fastclime.ZKL15"` object.
#' @param symmetrize Scalar logical controlling min-magnitude symmetrization.
#'
#' @return Numeric `N x N` precision matrix.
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
#' Renders the nonzero off-diagonal sparsity pattern of a precision or
#' adjacency matrix as an undirected graph.
#'
#' @param prec_mat Numeric or sparse square precision/adjacency matrix.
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

#' Extract precision matrix at a target lambda from a fastclime object
#'
#' Selects and min-magnitude symmetrizes the precision matrix estimate at
#' \code{lambda} from a \code{"fastclime"} path object.
#'
#' @param object A \code{"fastclime"} object.
#' @param lambda Nonnegative scalar numeric regularization parameter.
#' @param ... Unused additional arguments.
#'
#' @return A symmetric \code{d} by \code{d} numeric precision matrix.
#' @method coef fastclime
#' @export
coef.fastclime <- function(object, lambda, ...) {
  sel_obj <- fastclime.selector(
    object$lambdamtx,
    object$icovlist,
    lambda = lambda,
    adaj = FALSE
  )
  return(sel_obj$icov)
}

#' Plot a fastclime regularization path or precision graph
#'
#' Plots either the sparsity curve along the regularization path
#' (\code{type = "sparsity"}) or the estimated precision graph at step
#' \code{index} (\code{type = "graph"}).
#'
#' @param x A \code{"fastclime"} object.
#' @param type Plot type: \code{"sparsity"} (default) or \code{"graph"}.
#' @param index Positive integer path step index used when
#'   \code{type = "graph"}. Defaults to \code{x$maxnlambda}.
#' @param ... Unused additional arguments.
#' @return Invisibly returns \code{NULL}.
#' @method plot fastclime
#' @export
plot.fastclime <- function(
  x,
  type = c("sparsity", "graph"),
  index = x$maxnlambda,
  ...
) {
  type <- match.arg(type)
  if (type == "graph") {
    assert_int(index, lower = 1L, upper = x$maxnlambda)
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
