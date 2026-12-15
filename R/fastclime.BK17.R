# Package: fastclime
# fastclime.BK17(): BK17 CLIME variant

#' CLIME precision matrix estimator with design bound (Bradic and Kolar, 2017)
#'
#' Estimates a sparse precision matrix by solving the constrained \eqn{\ell_1}
#' minimization problem of Bradic and Kolar (2017, Eq. 2.4). The problem
#' extends vanilla CLIME (\code{\link{fastclime}}) with an observation-level
#' design bound \eqn{\|X \beta_j\|_\infty \le \lambda_{2,j}} that controls
#' empirical-process remainders in uniform inference for high-dimensional
#' quantile regression.
#'
#' @param X Numeric \eqn{T \times N} design matrix (\eqn{T} observations by
#'   \eqn{N} variables) with finite entries.
#' @param Sigma Optional numeric \eqn{N \times N} symmetric second-moment or
#'   covariance matrix. When \code{NULL} (default), computed as the uncentered
#'   second-moment matrix \eqn{\hat{\Sigma} = T^{-1} X^\top X}.
#' @param lambda_1 Nonnegative numeric scalar or length-\eqn{N} vector giving
#'   the column-wise tolerance \eqn{\lambda_{1,j}} on the covariance-inversion
#'   constraint \eqn{\|\hat{\Sigma} \beta_j - e_j\|_\infty \le \lambda_{1,j}}.
#'   Defaults to \code{0.1}. A scalar value is recycled across all \eqn{N}
#'   columns. When \code{NULL}, computed per column from the theoretical
#'   sub-Gaussian formula in Details, which can be conservative in finite
#'   samples.
#' @param lambda_2 Nonnegative numeric scalar or length-\eqn{N} vector giving
#'   the column-wise tolerance \eqn{\lambda_{2,j}} on the uniform design
#'   constraint \eqn{\|X \beta_j\|_\infty \le \lambda_{2,j}}. A scalar value
#'   is recycled across all \eqn{N} columns. When \code{NULL} (default),
#'   computed per column as \eqn{a_{2,j} \sqrt{\log(\max(N, T))}} (see
#'   Details).
#' @param solver Character scalar naming the linear programming solver.
#'   Defaults to \code{"fastlp"}. Currently reserved for future solver
#'   backends and ignored internally because all columns are solved with
#'   \code{\link{fastlp}}.
#' @param parallel Logical scalar. When \code{TRUE} and the \pkg{parallel}
#'   package is available, solves the \eqn{N} column linear programs in
#'   parallel using \code{parallel::mclapply()}. Defaults to \code{FALSE}.
#' @param ... Additional arguments (currently unused).
#'
#' @details
#' For each column \eqn{j = 1, \dots, N}, \code{fastclime.BK17} solves the
#' fixed-tolerance linear program
#' \deqn{
#'   \hat{\beta}_j = \arg\min_{\beta \in \mathbb{R}^N} \|\beta\|_1
#'   \quad \mathrm{subject\ to} \quad
#'   \|\hat{\Sigma} \beta - e_j\|_\infty \le \lambda_{1,j}, \quad
#'   \|X \beta\|_\infty \le \lambda_{2,j},
#' }
#' where \eqn{X \in \mathbb{R}^{T \times N}} has rows \eqn{x_t^\top},
#' \eqn{\hat{\Sigma} \in \mathbb{R}^{N \times N}} is \code{Sigma}, and
#' \eqn{e_j \in \mathbb{R}^N} is the \eqn{j}-th standard basis vector. The
#' second constraint bounds \eqn{\max_{1 \le t \le T} |x_t^\top \beta_j|}
#' uniformly across observations, which Bradic and Kolar (2017) use to control
#' remainder terms in the uniform Bahadur representation of debiased quantile
#' regression estimators.
#'
#' Each column problem is reformulated in standard inequality form by
#' splitting \eqn{\beta = \beta^+ - \beta^-} with \eqn{\beta^+, \beta^- \ge 0}
#' (\eqn{2N} variables and \eqn{2N + 2T} inequality constraints) and solved
#' independently via \code{\link{fastlp}}. Unlike \code{\link{fastclime}},
#' this function solves at a single fixed tolerance pair
#' \eqn{(\lambda_{1,j}, \lambda_{2,j})} per column and computes
#' \eqn{\hat{\Sigma} = T^{-1} X^\top X} without mean-centering \code{X} when
#' \code{Sigma = NULL}.
#'
#' When \code{lambda_1} or \code{lambda_2} is \code{NULL}, column-specific
#' penalties are computed from the column standard deviations
#' \eqn{\hat{\sigma}_{x,j}} of \code{X} and the floored smallest eigenvalue
#' \eqn{\hat{\rho}_{\min} = \max(\lambda_{\min}(\hat{\Sigma}), 0.01)} with
#' \eqn{R = 1 / \hat{\rho}_{\min}}:
#' \deqn{
#'   a_{1,j} = 2 \max(16, 36 \hat{\sigma}_{x,j}^4)
#'     \bigl(5 + 4 e^2 \max(4, 6 \hat{\sigma}_{x,j}^2)\bigr)^2, \qquad
#'   a_{2,j} = \frac{\sqrt{3} \, \hat{\sigma}_{x,j}}{\hat{\rho}_{\min}},
#' }
#' yielding \eqn{\lambda_{1,j} = a_{1,j} R \sqrt{\log(N) / T}} and
#' \eqn{\lambda_{2,j} = a_{2,j} \sqrt{\log(\max(N, T))}}. These constants
#' follow the sub-Gaussian feasibility bounds in Zhao, Kolar and Liu (2015,
#' Proposition 3.7 and Theorem 3.13) and match the asymptotic rates in Bradic
#' and Kolar (2017, Theorem 3.1).
#'
#' The returned \code{Omega} matrix stores the raw unsymmetrized column
#' solutions \eqn{[\hat{\beta}_1, \dots, \hat{\beta}_N]}. To obtain the
#' symmetric estimator in Bradic and Kolar (2017, Section 2), apply
#' min-magnitude symmetrization to \code{Omega}. If a column linear program is
#' infeasible or raises a solver error, that column is filled with \code{NA}
#' and the failure message is recorded in \code{results[[j]]}.
#'
#' @return An object with S3 class \code{"fastclime.BK17"} (a list with three
#'   components):
#' \describe{
#'   \item{Omega}{Numeric \eqn{N \times N} unsymmetrized precision matrix
#'     estimate whose \eqn{j}-th column is \eqn{\hat{\beta}_j} (or \code{NA}
#'     when column \eqn{j} fails to solve).}
#'   \item{lambda}{A \code{data.frame} with \eqn{N} rows and numeric columns
#'     \code{lambda_1} and \code{lambda_2} recording the per-column tolerances
#'     used.}
#'   \item{results}{A length-\eqn{N} list of per-column solver outcomes. Each
#'     element is a list containing \code{beta_i} (length-\eqn{N} numeric
#'     solution vector), \code{status} (\code{"success"} or \code{"error"}),
#'     and \code{message} (character error message, present only when
#'     \code{status == "error"}).}
#' }
#'
#' @references
#' Bradic, J., & Kolar, M. (2017). Uniform inference for high-dimensional
#' quantile regression: Linear functionals and regression rank scores.
#' \emph{arXiv preprint arXiv:1702.06209}. \doi{10.48550/arXiv.1702.06209} \cr
#' Cai, T., Liu, W., & Luo, X. (2011). A constrained \eqn{\ell_1} minimization
#' approach to sparse precision matrix estimation. \emph{Journal of the
#' American Statistical Association}, 106(494), 594-607. \cr
#' Zhao, T., Kolar, M., & Liu, H. (2015). A general framework for robust
#' testing and confidence regions in high-dimensional quantile regression.
#' \emph{arXiv preprint arXiv:1412.8724}. \doi{10.48550/arXiv.1412.8724}
#'
#' @seealso \code{\link{fastclime}}, \code{\link{fastclime.ZKL15}},
#'   \code{\link{fastlp}}
#'
#' @examples
#' set.seed(123)
#' sim <- fastclime.generator(n = 60, d = 6, graph = "band", verbose = FALSE)
#' BK17_obj <- suppressMessages(
#'   fastclime.BK17(sim$data, lambda_1 = 0.2, lambda_2 = 2.5)
#' )
#' dim(BK17_obj$Omega)
#' max(abs(sim$data %*% BK17_obj$Omega))
#' @export
fastclime.BK17 <- function(
  X,
  Sigma = NULL,
  lambda_1 = 0.1,
  lambda_2 = NULL,
  solver = "fastlp",
  parallel = FALSE,
  ...
) {
  assert_matrix(
    X,
    mode = "numeric",
    min.rows = 2L,
    min.cols = 1L,
    any.missing = FALSE
  )
  assert_numeric(X, finite = TRUE)
  assert_flag(parallel)

  bigT <- nrow(X)
  bigN <- ncol(X)

  if (is.null(Sigma)) {
    Sigma <- crossprod(X) / bigT
  } else {
    assert_matrix(
      Sigma,
      mode = "numeric",
      nrows = bigN,
      ncols = bigN,
      any.missing = FALSE
    )
    assert_numeric(Sigma, finite = TRUE)
  }

  diag_N <- diag(bigN)

  # Calculate penalty parameters if not provided
  sigma_x <- apply(X, 2, sd)
  Rho <- eigen(Sigma, only.values = TRUE)$values
  rho_min <- max(min(Rho), 0.01)
  R <- 1 / rho_min

  a1 <- 2 *
    pmax(16, 36 * sigma_x^4) *
    (5 + 4 * exp(2) * pmax(4, 6 * sigma_x^2))^2

  a2 <- sqrt(3) * sigma_x / rho_min

  if (is.null(lambda_1)) {
    lambda_1 <- a1 * R * sqrt(log(bigN) / bigT)
  }
  if (length(lambda_1) == 1L) {
    lambda_1 <- rep(lambda_1, bigN)
  }

  if (is.null(lambda_2)) {
    lambda_2 <- a2 * sqrt(log(max(bigN, bigT)))
  }
  if (length(lambda_2) == 1L) {
    lambda_2 <- rep(lambda_2, bigN)
  }

  # fastlp is a MAXIMIZER, so to minimize L1 norm sum(beta_pos + beta_neg),
  # we maximize its negation: max -sum(beta_pos + beta_neg).
  obj_vec <- rep(-1, 2 * bigN)

  A_top <- rbind(Sigma, -Sigma)
  A_mid <- rbind(X, -X)
  A <- rbind(
    cbind(A_top, -A_top),
    cbind(A_mid, -A_mid)
  )

  solve_col <- function(col_idx) {
    rhs <- c(
      diag_N[col_idx, ] + lambda_1[col_idx],
      -diag_N[col_idx, ] + lambda_1[col_idx],
      rep(lambda_2[col_idx], 2 * bigT)
    )
    col_res <- tryCatch(
      {
        opt <- fastlp(obj_vec, A, rhs)
        beta_i <- opt[seq_len(bigN)] - opt[(bigN + 1L):(2L * bigN)]
        list(beta_i = beta_i, status = "success")
      },
      error = function(err) {
        return(list(
          beta_i = rep(NA_real_, bigN),
          status = "error",
          message = err$message
        ))
      }
    )
    return(col_res)
  }

  map_fn <- if (parallel && requireNamespace("parallel", quietly = TRUE)) {
    parallel::mclapply
  } else {
    lapply
  }
  results <- map_fn(seq_len(bigN), solve_col)

  Omega <- do.call(cbind, lapply(results, `[[`, "beta_i"))

  ret_list <- list(
    Omega = Omega,
    lambda = data.frame(
      lambda_1 = lambda_1,
      lambda_2 = lambda_2
    ),
    results = results
  )
  class(ret_list) <- "fastclime.BK17"
  return(ret_list)
}

#' Print a fastclime.BK17 object
#'
#' @param x A \code{"fastclime.BK17"} object.
#' @param ... Unused additional arguments.
#' @return Invisibly returns \code{x}.
#' @method print fastclime.BK17
#' @export
print.fastclime.BK17 <- function(x, ...) {
  return(print_CLIME_variant(x, "fastclime.BK17"))
}

#' Extract precision matrix from a fastclime.BK17 object
#'
#' @param object A \code{"fastclime.BK17"} object.
#' @param symmetrize Logical flag controlling Cai-Liu-Luo min-magnitude
#'   symmetrization. Defaults to \code{TRUE}.
#' @param ... Unused additional arguments.
#' @return Numeric \eqn{N \times N} precision matrix.
#' @method coef fastclime.BK17
#' @export
coef.fastclime.BK17 <- function(object, symmetrize = TRUE, ...) {
  return(coef_CLIME_variant(object, symmetrize = symmetrize))
}

#' Plot the precision graph of a fastclime.BK17 object
#'
#' @param x A \code{"fastclime.BK17"} object.
#' @param symmetrize Logical flag controlling min-magnitude symmetrization
#'   before extracting edges. Defaults to \code{TRUE}.
#' @param ... Unused additional arguments.
#' @return Invisibly returns \code{NULL}.
#' @method plot fastclime.BK17
#' @export
plot.fastclime.BK17 <- function(x, symmetrize = TRUE, ...) {
  prec_mat <- coef_CLIME_variant(x, symmetrize = symmetrize)
  prec_mat[is.na(prec_mat)] <- 0
  return(plot_precision_graph(prec_mat))
}
