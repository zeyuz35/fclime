#' Generate synthetic multivariate normal data with structured precision graphs
#'
#' Simulates zero-mean multivariate normal observations whose true precision
#' matrix follows a `"random"`, `"hub"`, `"cluster"`, or `"band"` topology.
#'
#' @param n Integer sample size (`>= 2L`, default `200`).
#' @param d Integer variable dimension (`>= 2L`, default `50`).
#' @param graph Precision graph topology: `"random"` (default), `"hub"`,
#'   `"cluster"`, or `"band"`.
#' @param v Finite numeric scalar multiplying off-diagonal entries of `theta`
#'   (default `0.3`).
#' @param u Finite numeric scalar added to the diagonal shift (default `0.1`).
#' @param g Positive integer group count for `"hub"` / `"cluster"` (default
#'   `ceiling(d / 20)` if `d > 40` else `2L`) or bandwidth for `"band"`
#'   (default `1L`). Ignored for `"random"`.
#' @param prob Edge probability in `[0, 1]` for `"random"` (default
#'   `min(1, 3 / d)`) or within-cluster edges for `"cluster"` (default `0.3` if
#'   `d / g > 30` else `min(1, 6 * g / d)`). Ignored for `"hub"` and `"band"`.
#' @param verbose Logical flag for progress messages (default `FALSE`).
#'
#' @details
#' Builds symmetric zero-diagonal adjacency \eqn{\Theta \in \{0, 1\}^{d \times
#' d}}, shifts \eqn{\Omega_0 = v \Theta + (|\lambda_{\min}(v \Theta)| + 0.1 +
#' u) I_d} to ensure positive definiteness, standardizes
#' \eqn{\Sigma = \mathrm{cov2cor}(\Omega_0^{-1})} and
#' \eqn{\Omega = \Sigma^{-1}}, draws \eqn{n} rows from
#' \eqn{\mathcal{N}_d(0, \Sigma)}, and computes MLE covariance
#' \eqn{\hat{\Sigma} = (1 - 1/n)\,\mathrm{Cov}(X)}.
#'
#' @return Object of S3 class `"fclime.generator"`:
#' \item{data}{Numeric \eqn{n \times d} simulated data matrix.}
#' \item{sigma}{Symmetric \eqn{d \times d} true correlation/covariance matrix.}
#' \item{sigmahat}{Symmetric \eqn{d \times d} empirical MLE covariance matrix.}
#' \item{omega}{Symmetric \eqn{d \times d} true precision matrix.}
#' \item{theta}{Sparse \eqn{d \times d} binary `Matrix` adjacency matrix.}
#' \item{sparsity}{Scalar numeric true edge density
#'   \eqn{\sum_{i \ne j} \Theta_{ij} / (d(d - 1))}.}
#' \item{graph.type}{Character scalar recording `graph`.}
#'
#' @seealso [fclime()], [print.fclime.generator()],
#'   [plot.fclime.generator()], [fclime-package]
#' @examples
#' set.seed(123)
#' sim_band <- fclime.generator(n = 60, d = 10, graph = "band", g = 2L)
#' print(sim_band)
#' sim_hub <- fclime.generator(n = 60, d = 10, graph = "hub", g = 2L)
#' sim_hub$sparsity
#' @export
fclime.generator <- function(
  n = 200,
  d = 50,
  graph = "random",
  v = 0.3,
  u = 0.1,
  g = NULL,
  prob = NULL,
  verbose = FALSE
) {
  graph <- match.arg(graph, c("random", "hub", "cluster", "band"))
  assert_int(n, lower = 2L)
  assert_int(d, lower = 2L)
  assert_number(v, finite = TRUE)
  assert_number(u, finite = TRUE)
  assert_int(g, lower = 1L, null.ok = TRUE)
  assert_number(prob, lower = 0, upper = 1, finite = TRUE, null.ok = TRUE)
  assert_flag(verbose)

  if (verbose) {
    message(
      "Generating data from the multivariate normal distribution with the ",
      graph,
      " graph structure...."
    )
  }

  n_groups <- if (!is.null(g)) {
    g
  } else if (graph %in% c("hub", "cluster")) {
    if (d > 40L) ceiling(d / 20) else 2L
  } else {
    1L
  }

  # Partition variables into balanced groups for hub/cluster topologies.
  g_large <- d %% n_groups
  g_small <- n_groups - g_large
  n_small <- floor(d / n_groups)
  group_sizes <- c(rep(n_small, g_small), rep(n_small + 1L, g_large))
  group_idx <- rep(seq_len(n_groups), group_sizes)

  theta <- matrix(0, d, d)
  switch(
    graph,
    band = {
      for (step_idx in seq_len(n_groups)) {
        diag(theta[seq_len(d - step_idx), (1L + step_idx):d]) <- 1
        diag(theta[(1L + step_idx):d, seq_len(d - step_idx)]) <- 1
      }
    },
    cluster = {
      edge_prob <- if (!is.null(prob)) {
        prob
      } else if (d / n_groups > 30) {
        0.3
      } else {
        min(1, 6 * n_groups / d)
      }
      thresh <- tri_edge_threshold(edge_prob)
      for (grp_id in seq_len(n_groups)) {
        members <- which(group_idx == grp_id)
        n_mem <- length(members)
        draw_mat <- matrix(runif(n_mem^2, 0, 0.5), n_mem, n_mem)
        draw_mat <- draw_mat + t(draw_mat)
        theta[members, members][draw_mat < thresh] <- 1
      }
    },
    hub = {
      for (grp_id in seq_len(n_groups)) {
        members <- which(group_idx == grp_id)
        theta[members[1L], members] <- 1
        theta[members, members[1L]] <- 1
      }
    },
    random = {
      edge_prob <- if (!is.null(prob)) prob else min(1, 3 / d)
      thresh <- tri_edge_threshold(edge_prob)
      draw_mat <- matrix(runif(d^2, 0, 0.5), d, d)
      draw_mat <- draw_mat + t(draw_mat)
      theta[draw_mat < thresh] <- 1
    }
  )

  diag(theta) <- 0
  omega <- theta * v

  # Make omega positive definite and standardize the covariance diagonal to 1.
  diag(omega) <- abs(min(eigen(omega)$values)) + 0.1 + u
  sigma <- stats::cov2cor(solve(omega))
  omega <- solve(sigma)

  sim_data <- mvrnorm(n, rep(0, d), sigma)
  sigmahat <- cov(sim_data) * (1 - 1 / n)

  if (verbose) {
    message("done.")
  }

  sim <- list(
    data = sim_data,
    sigma = sigma,
    sigmahat = sigmahat,
    omega = omega,
    theta = Matrix(theta, sparse = TRUE),
    sparsity = sum(theta) / (d * (d - 1)),
    graph.type = graph
  )
  class(sim) <- "fclime.generator"
  return(sim)
}

#' Convert edge probability to symmetric triangular-sum threshold
#'
#' Returns \eqn{t} such that \eqn{P(U_1 + U_2 < t) = p} for independent
#' \eqn{U_1, U_2 \sim \mathrm{Uniform}(0, 0.5)}: \eqn{\sqrt{p / 2}} for
#' \eqn{p < 0.5} and \eqn{1 - \sqrt{0.5(1 - p)}} otherwise.
#'
#' @param edge_prob Finite numeric scalar in `[0, 1]`.
#'
#' @return Scalar numeric threshold in `[0, 1]`.
#' @keywords internal
tri_edge_threshold <- function(edge_prob) {
  if (edge_prob < 0.5) {
    return(sqrt(edge_prob / 2))
  }
  return(1 - sqrt(0.5 - 0.5 * edge_prob))
}

#' Print a fclime.generator object
#'
#' Prints the sample size, dimension, graph topology, and true edge density of
#' a `"fclime.generator"` simulation object.
#'
#' @param x A `"fclime.generator"` object returned by
#'   [fclime.generator()].
#' @param ... Unused additional arguments.
#' @return Invisibly returns `x`.
#' @seealso [fclime.generator()], [plot.fclime.generator()]
#' @method print fclime.generator
#' @export
print.fclime.generator <- function(x, ...) {
  cat("Simulated data generated by fclime.generator()\n")
  cat("Sample size: n =", nrow(x$data), "\n")
  cat("Dimension: d =", ncol(x$data), "\n")
  cat("Graph type =", x$graph.type, "\n")
  cat(
    "Sparsity level:",
    round(sum(x$theta) / ncol(x$data) / (ncol(x$data) - 1), 4),
    "\n"
  )
  return(invisible(x))
}

#' Plot a fclime.generator object
#'
#' Displays a 2-by-2 diagnostic figure showing the true adjacency matrix, true
#' covariance matrix, undirected graph layout, and empirical covariance matrix.
#'
#' @param x A `"fclime.generator"` object returned by
#'   [fclime.generator()].
#' @param ... Unused additional arguments.
#' @return Invisibly returns `NULL`.
#' @seealso [fclime.generator()], [print.fclime.generator()]
#' @method plot fclime.generator
#' @export
plot.fclime.generator <- function(x, ...) {
  # nolint start: undesirable_function_linter.
  old_par <- par(
    mfrow = c(2, 2),
    pty = "s",
    omi = c(0.3, 0.3, 0.3, 0.3),
    mai = c(0.3, 0.3, 0.3, 0.3)
  )
  on.exit(par(old_par), add = TRUE)
  # nolint end

  theta_dense <- matrix(0, nrow(x$theta), ncol(x$theta))
  theta_dense[] <- x$theta
  graphics::image(
    theta_dense,
    col = gray.colors(256),
    main = "Adjacency Matrix"
  )
  graphics::image(x$sigma, col = gray.colors(256), main = "Covariance Matrix")
  igraph_obj <- graph_from_adjacency_matrix(
    x$theta,
    mode = "undirected",
    diag = FALSE
  )
  layout_grid <- layout_with_fr(igraph_obj)
  plot(
    igraph_obj,
    layout = layout_grid,
    edge.color = "gray50",
    vertex.color = "red",
    vertex.size = 3,
    vertex.label = NA,
    main = "Graph Pattern"
  )
  graphics::image(
    x$sigmahat,
    col = gray.colors(256),
    main = "Empirical Covariance Matrix"
  )
  return(invisible(NULL))
}
