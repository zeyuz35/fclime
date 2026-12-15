#' @title Dantzig Selector
#' @description Computes the Dantzig selector for sparse regression
#' @export
dantzig <- function(X, y, lambda = 0.01, nlambda = 50L, verbose = FALSE) {
  assert_matrix(X, mode = "numeric", any.missing = FALSE)
  assert_numeric(X, finite = TRUE)
  y_vec <- if (is.matrix(y) && ncol(y) == 1L) drop(y) else y
  assert_numeric(
    y_vec,
    len = nrow(X),
    finite = TRUE,
    any.missing = FALSE,
    .var.name = "y"
  )
  assert_number(lambda, lower = 0, finite = TRUE)
  assert_int(nlambda, lower = 1L)
  assert_flag(verbose)

  n0 <- nrow(X)
  d0 <- ncol(X)
  X2 <- crossprod(X)
  Xy <- crossprod(X, y_vec)

  dantzig_out <- .C(
    "dantzig",
    as.double(X2),
    as.double(Xy),
    double(d0 * nlambda),
    as.integer(d0),
    as.double(lambda),
    as.integer(nlambda),
    double(nlambda),
    integer(1L),
    PACKAGE = "fastclime"
  )

  validn <- dantzig_out[[8L]]
  BETA0 <- matrix(dantzig_out[[3L]], d0, nlambda)[,
    seq_len(validn),
    drop = FALSE
  ]
  lambdalist <- dantzig_out[[7L]][seq_len(validn)]

  result <- list(
    X = X,
    y = y_vec,
    BETA0 = BETA0,
    n0 = n0,
    d0 = d0,
    validn = validn,
    lambdalist = lambdalist
  )

  class(result) <- "dantzig"
  if (verbose) {
    message("Done!")
    flush.console()
  }
  return(result)
}

#' Print a dantzig object
#'
#' @param x A \code{"dantzig"} object.
#' @param ... Unused additional arguments.
#' @return Invisibly returns \code{x}.
#' @method print dantzig
#' @export
print.dantzig <- function(x, ...) {
  cat("Dantzig selector path\n")
  cat("  Sample size: n =", x$n0, "\n")
  cat("  Dimension: d =", x$d0, "\n")
  cat("  Path length:", x$validn, "\n")
  return(invisible(x))
}

#' Extract coefficient vector at a target lambda from a dantzig object
#'
#' @param object A \code{"dantzig"} object.
#' @param lambda Nonnegative scalar numeric regularization parameter.
#' @param ... Unused additional arguments.
#'
#' @return Numeric coefficient vector of length \code{object$d0}.
#' @method coef dantzig
#' @export
coef.dantzig <- function(object, lambda, ...) {
  return(dantzig.selector(object, lambda = lambda))
}
