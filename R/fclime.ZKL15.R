#' CLIME estimator with design and mean bounds (Zhao, Kolar and Liu, 2015)
#'
#' Estimates a sparse precision matrix via Zhao, Kolar and Liu (2015, Eq. 3.17),
#' extending [fclime.BK17()] with a normalized sample-mean bound
#' \eqn{|T^{-1/2} \sum_{t=1}^T x_t^\top \beta_j| \le \lambda_{3,j}}.
#'
#' @param X Finite numeric \eqn{T \times N} design matrix (`T >= 2`, `N >= 1`).
#' @param Sigma Optional finite numeric \eqn{N \times N} symmetric
#'   second-moment or covariance matrix. Defaults to `NULL`, computing
#'   uncentered \eqn{\hat{\Sigma} = T^{-1} X^\top X}.
#' @param lambda_1 Nonnegative finite numeric scalar (recycled) or length-`N`
#'   vector for \eqn{\|\hat{\Sigma} \beta_j - e_j\|_\infty \le \lambda_{1,j}}
#'   (default `0.1`). `NULL` uses the theoretical formula in Details.
#' @param lambda_2 Nonnegative finite numeric scalar (recycled) or length-`N`
#'   vector for \eqn{\|X \beta_j\|_\infty \le \lambda_{2,j}}. `NULL` (default)
#'   uses \eqn{a_{2,j} \sqrt{\log(\max(N, T))}} (see Details).
#' @param lambda_3 Nonnegative finite numeric scalar (recycled) or length-`N`
#'   vector for \eqn{|T^{-1/2} \sum_{t=1}^T x_t^\top \beta_j| \le
#'   \lambda_{3,j}}. `NULL` (default) uses
#'   \eqn{a_{3,j} \sqrt{\log(\max(N, T))}} (see Details).
#' @param nthreads Positive integer worker count for `parallel::mclapply()` on
#'   Unix/macOS (default `1L`).
#'
#' @details
#' For each column \eqn{j = 1, \dots, N}, solves the fixed-tolerance LP
#' \deqn{
#'   \hat{\beta}_j = \arg\min_{\beta \in \mathbb{R}^N} \|\beta\|_1
#' }
#' subject to
#' \deqn{
#'   \|\hat{\Sigma} \beta - e_j\|_\infty \le \lambda_{1,j}, \quad
#'   \|X \beta\|_\infty \le \lambda_{2,j}, \quad
#'   \left|\frac{1}{\sqrt{T}} \sum_{t=1}^T x_t^\top \beta\right| \le
#'     \lambda_{3,j},
#' }
#' via [fastlp()] after splitting \eqn{\beta = \beta^+ - \beta^-} (\eqn{2N}
#' variables, \eqn{2N + 2T + 2} inequalities).
#'
#' When any tolerance is `NULL`, column defaults use column SDs
#' \eqn{\hat{\sigma}_{x,j}} of `X`,
#' \eqn{\hat{\rho}_{\min} = \max(\lambda_{\min}(\hat{\Sigma}), 0.01)}, and
#' \eqn{R = 1 / \hat{\rho}_{\min}}:
#' \deqn{
#'   a_{1,j} = 2 \max(16, 36 \hat{\sigma}_{x,j}^4)
#'     \bigl(5 + 4 e^2 \max(4, 6 \hat{\sigma}_{x,j}^2)\bigr)^2, \quad
#'   a_{2,j} = \frac{\sqrt{3} \, \hat{\sigma}_{x,j}}{\hat{\rho}_{\min}}, \quad
#'   a_{3,j} = \frac{\sqrt{2} \, \hat{\sigma}_{x,j}}{\hat{\rho}_{\min}},
#' }
#' giving \eqn{\lambda_{1,j} = a_{1,j} R \sqrt{\log(N) / T}},
#' \eqn{\lambda_{2,j} = a_{2,j} \sqrt{\log(\max(N, T))}}, and
#' \eqn{\lambda_{3,j} = a_{3,j} \sqrt{\log(\max(N, T))}}.
#'
#' `Omega` stores raw unsymmetrized columns (`t(Omega)` corresponds to
#' \eqn{M'} in Zhao, Kolar and Liu, 2015); call [coef.fclime.ZKL15()] for
#' min-magnitude symmetrization. Failed columns are filled with `NA` and logged
#' in `results[[j]]`.
#'
#' @return Object of S3 class `"fclime.ZKL15"`:
#' \item{Omega}{Numeric \eqn{N \times N} unsymmetrized precision matrix (`NA`
#'   in failed columns).}
#' \item{lambda}{`data.frame` with `N` rows and columns `lambda_1`, `lambda_2`,
#'   `lambda_3`.}
#' \item{results}{Length-`N` list of per-column lists containing `beta_i`,
#'   `status` (`"success"` or `"error"`), and `message` on error.}
#'
#' @references
#' Zhao, T., Kolar, M., & Liu, H. (2015). A general framework for robust
#' testing and confidence regions in high-dimensional quantile regression.
#' *arXiv preprint arXiv:1412.8724*. \doi{10.48550/arXiv.1412.8724}
#'
#' Cai, T., Liu, W., & Luo, X. (2011). A constrained \eqn{\ell_1} minimization
#' approach to sparse precision matrix estimation. *Journal of the American
#' Statistical Association*, 106(494), 594-607.
#'
#' Bradic, J., & Kolar, M. (2017). Uniform inference for high-dimensional
#' quantile regression: Linear functionals and regression rank scores.
#' *arXiv preprint arXiv:1702.06209*. \doi{10.48550/arXiv.1702.06209}
#'
#' @seealso [fclime()], [fclime.BK17()], [fastlp()],
#'   [coef.fclime.ZKL15()], [plot.fclime.ZKL15()],
#'   [print.fclime.ZKL15()]
#'
#' @examples
#' set.seed(123)
#' sim <- fclime.generator(n = 60, d = 6, graph = "band")
#' ZKL15_obj <- fclime.ZKL15(
#'   sim$data,
#'   lambda_1 = 0.2,
#'   lambda_2 = 2.5,
#'   lambda_3 = 1.0
#' )
#' dim(ZKL15_obj$Omega)
#' max(abs(colSums(sim$data %*% ZKL15_obj$Omega)) / sqrt(nrow(sim$data)))
#' @export
fclime.ZKL15 <- function(
  X,
  Sigma = NULL,
  lambda_1 = 0.1,
  lambda_2 = NULL,
  lambda_3 = NULL,
  nthreads = 1L
) {
  assert_matrix(
    X,
    mode = "numeric",
    min.rows = 2L,
    min.cols = 1L,
    any.missing = FALSE
  )
  assert_numeric(X, finite = TRUE)
  assert_int(nthreads, lower = 1L)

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

  # Compute theoretical defaults only when at least one tolerance is NULL.
  if (is.null(lambda_1) || is.null(lambda_2) || is.null(lambda_3)) {
    sigma_x <- apply(X, 2, sd)
    Rho <- eigen(Sigma, only.values = TRUE)$values
    rho_min <- max(min(Rho), 0.01)
    R <- 1 / rho_min

    a1 <- 2 *
      pmax(16, 36 * sigma_x^4) *
      (5 + 4 * exp(2) * pmax(4, 6 * sigma_x^2))^2
    a2 <- sqrt(3) * sigma_x / rho_min
    a3 <- sqrt(2) * sigma_x / rho_min

    default_lam1 <- a1 * R * sqrt(log(bigN) / bigT)
    default_lam2 <- a2 * sqrt(log(max(bigN, bigT)))
    default_lam3 <- a3 * sqrt(log(max(bigN, bigT)))
  } else {
    default_lam1 <- NULL
    default_lam2 <- NULL
    default_lam3 <- NULL
  }

  lambda_1 <- resolve_variant_lambda(lambda_1, default_lam1, bigN, "lambda_1")
  lambda_2 <- resolve_variant_lambda(lambda_2, default_lam2, bigN, "lambda_2")
  lambda_3 <- resolve_variant_lambda(lambda_3, default_lam3, bigN, "lambda_3")

  # fastlp is a MAXIMIZER, so to minimize L1 norm sum(beta_pos + beta_neg),
  # we maximize its negation: max -sum(beta_pos + beta_neg).
  obj_vec <- rep(-1, 2 * bigN)

  sumX_sqrtT <- colSums(X) / sqrt(bigT)

  A_top <- rbind(Sigma, -Sigma)
  A_mid <- rbind(X, -X)
  A_bot <- rbind(sumX_sqrtT, -sumX_sqrtT)
  A <- rbind(
    cbind(A_top, -A_top),
    cbind(A_mid, -A_mid),
    cbind(A_bot, -A_bot)
  )

  solve_col <- function(col_idx) {
    rhs <- c(
      diag_N[col_idx, ] + lambda_1[col_idx],
      -diag_N[col_idx, ] + lambda_1[col_idx],
      rep(lambda_2[col_idx], 2 * bigT),
      rep(lambda_3[col_idx], 2)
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

  results <- map_CLIME_variant_cols(bigN, solve_col, nthreads)

  Omega <- do.call(cbind, lapply(results, `[[`, "beta_i"))

  ret_list <- list(
    Omega = Omega,
    lambda = data.frame(
      lambda_1 = lambda_1,
      lambda_2 = lambda_2,
      lambda_3 = lambda_3
    ),
    results = results
  )
  class(ret_list) <- "fclime.ZKL15"
  return(ret_list)
}

#' Print a fclime.ZKL15 object
#'
#' Displays the matrix dimension, number of successfully solved columns, and
#' tolerance column names of a `"fclime.ZKL15"` object.
#'
#' @param x A `"fclime.ZKL15"` object returned by [fclime.ZKL15()].
#' @param ... Unused additional arguments.
#' @return Invisibly returns `x`.
#' @seealso [fclime.ZKL15()], [coef.fclime.ZKL15()],
#'   [plot.fclime.ZKL15()]
#' @method print fclime.ZKL15
#' @export
print.fclime.ZKL15 <- function(x, ...) {
  return(print_CLIME_variant(x, "fclime.ZKL15"))
}

#' Extract precision matrix from a fclime.ZKL15 object
#'
#' Returns the \eqn{N \times N} estimated precision matrix from a
#' `"fclime.ZKL15"` object, applying Cai-Liu-Luo min-magnitude
#' symmetrization by default.
#'
#' @param object A `"fclime.ZKL15"` object returned by [fclime.ZKL15()].
#' @param symmetrize Logical flag controlling Cai-Liu-Luo min-magnitude
#'   symmetrization. Defaults to `TRUE`. Set to `FALSE` to return the raw
#'   column-wise matrix `object$Omega`.
#' @param ... Unused additional arguments.
#' @return Numeric \eqn{N \times N} precision matrix.
#' @seealso [fclime.ZKL15()], [plot.fclime.ZKL15()]
#' @method coef fclime.ZKL15
#' @export
coef.fclime.ZKL15 <- function(object, symmetrize = TRUE, ...) {
  return(coef_CLIME_variant(object, symmetrize = symmetrize))
}

#' Plot the precision graph of a fclime.ZKL15 object
#'
#' Renders the undirected precision graph defined by nonzero off-diagonal
#' entries of the estimated precision matrix (`NA` entries from failed columns
#' are treated as zero).
#'
#' @param x A `"fclime.ZKL15"` object returned by [fclime.ZKL15()].
#' @param symmetrize Logical flag controlling min-magnitude symmetrization
#'   before extracting edges. Defaults to `TRUE`.
#' @param ... Unused additional arguments.
#' @return Invisibly returns `NULL`.
#' @seealso [fclime.ZKL15()], [coef.fclime.ZKL15()]
#' @method plot fclime.ZKL15
#' @export
plot.fclime.ZKL15 <- function(x, symmetrize = TRUE, ...) {
  prec_mat <- coef_CLIME_variant(x, symmetrize = symmetrize)
  prec_mat[is.na(prec_mat)] <- 0
  return(plot_precision_graph(prec_mat))
}
