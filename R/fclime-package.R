#' @details
#' The `fclime` package provides parametric simplex solvers for constrained
#' \eqn{\ell_1} minimization and linear programming:
#' \itemize{
#'   \item **CLIME precision matrix estimation:** [fclime()] traces the
#'     CLIME regularization path, [fclime.selector()] and [coef.fclime()]
#'     extract symmetrized estimates at a target \eqn{\lambda}, and
#'     [fclime_init()] / [fclime_step()] / [fclime_free()] provide
#'     incremental zero-restart stepping.
#'   \item **Design-constrained CLIME variants:** [fclime.BK17()] and
#'     [fclime.ZKL15()] solve fixed-tolerance CLIME problems with additional
#'     design and sample-mean constraints for high-dimensional quantile
#'     regression inference.
#'   \item **Dantzig selector:** [dantzig()] computes the parametric simplex
#'     path for sparse linear regression, with [dantzig.selector()] and
#'     [coef.dantzig()] for solution extraction.
#'   \item **Linear programming:** [fastlp()] solves standard-form linear
#'     programs and [paralp()] solves parameterized linear programs.
#'   \item **Synthetic data and bundled data:** [fclime.generator()],
#'     [dantzig.generator()], and [stockdata].
#' }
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
#' @seealso [fclime()], [fclime_init()], [fclime.selector()],
#'   [fclime.BK17()], [fclime.ZKL15()], [fclime.generator()],
#'   [dantzig()], [dantzig.selector()], [dantzig.generator()],
#'   [fastlp()], [paralp()], [stockdata]
#'
#' @keywords internal
#' @useDynLib fclime
#' @import Matrix igraph MASS
#' @importFrom checkmate assert_class assert_flag assert_int assert_matrix
#'   assert_number assert_numeric test_int test_numeric
#' @importFrom grDevices gray.colors
#' @importFrom graphics grid par plot
#' @importFrom stats cov rbinom rnorm runif sd
#' @importFrom utils flush.console
"_PACKAGE"

#' S&P 500 stock prices and company metadata (2003-2008)
#'
#' Daily closing stock prices and company classification metadata for 452
#' S&P 500 companies over 1,258 trading days from 2003 to 2008. Suitable for
#' high-dimensional precision matrix and graphical model estimation with
#' [fclime()].
#'
#' @format A list with two matrices:
#' \describe{
#'   \item{data}{Numeric \eqn{1258 \times 452} matrix of daily closing prices
#'     for 452 stocks across 1,258 trading days.}
#'   \item{info}{Character \eqn{452 \times 3} matrix of company metadata:
#'     column 1 gives the ticker symbol, column 2 gives the sector/category,
#'     and column 3 gives the full company name.}
#' }
#'
#' @source Originally collected from Yahoo Finance
#'   (`http://ichart.finance.yahoo.com`).
#' @seealso [fclime()]
#' @examples
#' data(stockdata)
#' dim(stockdata$data)
#' head(stockdata$info)
"stockdata"
