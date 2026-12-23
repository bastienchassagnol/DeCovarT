# Comparison of two groups of bulk samples fitted one at a time by the
# single-cell model. Each bulk i gives an ILR estimate rho_i and its
# profile covariance U_i (`vcov_rho`, the inverse Schur complement that
# already accounts for the two technical scales). The second stage is a
# logistic-normal measurement-error model,
#   rho_i ~ N(beta_0 + beta_1 D_i, Xi_{D_i}),   rho_hat_i | rho_i ~ N(rho_i, U_i),
# with D_i = 1 for the treated arm and 0 for the reference arm.
# Every between-gastruloid covariance Xi_d is diagonal, so the mean
# composition pi_d = E psi(beta + sd * eps) is a fixed-node average.
# See vignette("02-2-single-cell-inference"), section "Comparing groups of
# bulk samples".

# Nodes and weights of the standard normal ---------------------------------

#' @noRd
.halton <- function(n, d) {
  primes <- c(2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47)
  if (d > length(primes)) {
    stop("The Halton sequence is limited to 15 dimensions.", call. = FALSE)
  }
  out <- matrix(0, n, d)
  for (k in seq_len(d)) {
    b <- primes[[k]]
    for (i in seq_len(n)) {
      f <- 1
      r <- 0
      m <- i
      while (m > 0) {
        f <- f / b
        r <- r + f * (m %% b)
        m <- m %/% b
      }
      out[i, k] <- r
    }
  }
  out
}

#' @noRd
.gauss_hermite_1d <- function(order) {
  # Golub-Welsch for the probabilists' Hermite polynomials (weight the
  # standard normal density): Jacobi matrix with off-diagonal sqrt(k).
  if (order == 1L) {
    return(list(nodes = 0, weights = 1))
  }
  jacobi <- matrix(0, order, order)
  off <- sqrt(seq_len(order - 1L))
  jacobi[cbind(seq_len(order - 1L), 2:order)] <- off
  jacobi[cbind(2:order, seq_len(order - 1L))] <- off
  eig <- eigen(jacobi, symmetric = TRUE)
  ord <- order(eig$values)
  list(nodes = eig$values[ord], weights = eig$vectors[1L, ord]^2)
}

#' Fixed nodes of the standard normal in \eqn{d} dimensions
#'
#' @description
#' Nodes \eqn{\boldsymbol{\varepsilon}_k} and weights \eqn{w_k} such that
#' \eqn{\sum_k w_k f(\boldsymbol{\varepsilon}_k)} approximates
#' \eqn{E f(\boldsymbol{\varepsilon})},
#' \eqn{\boldsymbol{\varepsilon}\sim\mathcal{N}_d(\mathbf{0},\mathbf{I})}.
#' `"gauss_hermite"` is the tensor product of `order` one-dimensional
#' Gauss-Hermite nodes (\eqn{\mathrm{order}^d} nodes); `"qmc"` maps a Halton
#' sequence of length `n_draws` through [stats::qnorm()], with a
#' Cranley-Patterson random shift when `seed` is given; `"mc"` draws
#' `n_draws` normal vectors. The nodes are fixed, so every function
#' averaged over them is smooth in its parameters and can be optimised.
#'
#' @param d Dimension.
#' @param method `"gauss_hermite"`, `"qmc"` or `"mc"`.
#' @param order Gauss-Hermite nodes per dimension.
#' @param n_draws Number of quasi- or pseudo-random points.
#' @param seed Optional seed (shift of the Halton points, or the draws).
#'
#' @return A list with `nodes` (a \eqn{K\times d} matrix), `weights`
#'   (length \eqn{K}, summing to one) and `method`.
#'
#' @family decovart_group_inference
#' @export
#' @examples
#' n <- standard_normal_nodes(2L, "gauss_hermite", order = 5L)
#' sum(n$weights * n$nodes[, 1]^2)
standard_normal_nodes <- function(
  d,
  method = c("gauss_hermite", "qmc", "mc"),
  order = 7L,
  n_draws = 1024L,
  seed = NULL
) {
  method <- match.arg(method)
  d <- as.integer(d)
  if (d < 1L) {
    stop("`d` must be a positive integer.", call. = FALSE)
  }
  if (method == "gauss_hermite") {
    one <- .gauss_hermite_1d(as.integer(order))
    grid <- as.matrix(expand.grid(rep(list(one$nodes), d)))
    wgrid <- as.matrix(expand.grid(rep(list(one$weights), d)))
    return(list(
      nodes = unname(grid),
      weights = apply(wgrid, 1L, prod),
      method = method
    ))
  }
  n_draws <- as.integer(n_draws)
  if (method == "qmc") {
    u <- .halton(n_draws, d)
    if (!is.null(seed)) {
      shift <- withr::with_seed(seed, stats::runif(d))
      u <- (u + rep(shift, each = n_draws)) %% 1
      u[u == 0] <- 0.5 / n_draws
    }
    eps <- stats::qnorm(u)
  } else {
    eps <- withr::with_seed(
      if (is.null(seed)) 1L else seed,
      matrix(stats::rnorm(n_draws * d), n_draws, d)
    )
  }
  list(nodes = eps, weights = rep(1 / n_draws, n_draws), method = method)
}

# Logistic-normal mean composition ----------------------------------------

#' @noRd
.softmax_rows <- function(eta) {
  eta <- eta - apply(eta, 1L, max)
  w <- exp(eta)
  w / rowSums(w)
}

#' @noRd
.mean_comp_diag <- function(location, sd, nodes, V) {
  if (all(sd == 0)) {
    return(isometric_logistic(location, V))
  }
  z <- nodes$nodes * rep(sd, each = nrow(nodes$nodes))
  z <- z + rep(location, each = nrow(z))
  colSums(.softmax_rows(z %*% t(V)) * nodes$weights)
}

#' Mean composition of a logistic-normal law
#'
#' @description
#' \eqn{\boldsymbol{\pi}=E\,\boldsymbol{\psi}(\boldsymbol{Z})} for
#' \eqn{\boldsymbol{Z}\sim\mathcal{N}_{J-1}(\boldsymbol{\beta},
#' \boldsymbol{\Xi})} and
#' \eqn{\boldsymbol{\psi}(\boldsymbol{z})=\operatorname{softmax}
#' (\mathbf{V}\boldsymbol{z})}. By Jensen's inequality \eqn{\boldsymbol{\pi}}
#' differs from \eqn{\boldsymbol{\psi}(\boldsymbol{\beta})} as soon as
#' \eqn{\boldsymbol{\Xi}\neq\mathbf{0}}. The expectation is a weighted sum
#' over the fixed nodes of [standard_normal_nodes()].
#'
#' @param location ILR location \eqn{\boldsymbol{\beta}} (length \eqn{J-1}).
#' @param covariance \eqn{(J-1)\times(J-1)} covariance
#'   \eqn{\boldsymbol{\Xi}}, or `NULL` for zero.
#' @param V ILR basis; [helmert_basis()] by default.
#' @param nodes Output of [standard_normal_nodes()]; built from `...` when
#'   `NULL`.
#' @param ... Passed to [standard_normal_nodes()].
#'
#' @return Numeric vector \eqn{\boldsymbol{\pi}} on the simplex.
#'
#' @family decovart_group_inference
#' @export
#' @examples
#' mean_composition_logistic_normal(c(0, 0), diag(0.5, 2))
#' isometric_logistic(c(0, 0))
mean_composition_logistic_normal <- function(
  location,
  covariance = NULL,
  V = NULL,
  nodes = NULL,
  ...
) {
  location <- as.numeric(location)
  d <- length(location)
  if (is.null(V)) {
    V <- helmert_basis(d + 1L)
  }
  if (is.null(covariance) || all(covariance == 0)) {
    return(isometric_logistic(location, V))
  }
  if (is.null(nodes)) {
    nodes <- standard_normal_nodes(d, ...)
  }
  lower <- t(base::chol(as.matrix(covariance)))
  z <- tcrossprod(nodes$nodes, lower) + rep(location, each = nrow(nodes$nodes))
  colSums(.softmax_rows(z %*% t(V)) * nodes$weights)
}

#' @noRd
.invert_mean_comp <- function(target, sd, nodes, V, start = NULL) {
  # Newton on the strictly convex potential
  # Phi(b) = E lse(V(b + sd eps)) - target' V b, whose gradient is
  # V'(pi(b) - target).
  d <- ncol(V)
  b <- if (is.null(start)) isometric_log_ratio(target, V) else start
  zero <- all(sd == 0)
  potential <- function(b) {
    eta <- if (zero) {
      matrix(drop(V %*% b), 1L)
    } else {
      z <- nodes$nodes *
        rep(sd, each = nrow(nodes$nodes)) +
        rep(b, each = nrow(nodes$nodes))
      z %*% t(V)
    }
    m <- apply(eta, 1L, max)
    lse <- m + log(rowSums(exp(eta - m)))
    w <- if (zero) 1 else nodes$weights
    sum(w * lse) - sum(target * drop(V %*% b))
  }
  for (iter in seq_len(100L)) {
    if (zero) {
      p_rows <- matrix(isometric_logistic(b, V), 1L)
      w <- 1
    } else {
      z <- nodes$nodes *
        rep(sd, each = nrow(nodes$nodes)) +
        rep(b, each = nrow(nodes$nodes))
      p_rows <- .softmax_rows(z %*% t(V))
      w <- nodes$weights
    }
    pi_b <- colSums(p_rows * w)
    grad <- drop(crossprod(V, pi_b - target))
    if (max(abs(pi_b - target)) < 1e-12) {
      break
    }
    s_mean <- diag(pi_b) - crossprod(p_rows * sqrt(w))
    hess <- crossprod(V, s_mean %*% V)
    step <- -solve(hess, grad)
    f0 <- potential(b)
    t <- 1
    while (
      t > 1e-8 && potential(b + t * step) > f0 + 1e-4 * t * sum(grad * step)
    ) {
      t <- t / 2
    }
    b <- b + t * step
  }
  b
}

# Second-stage model -------------------------------------------------------

#' @noRd
.n_cov_par <- function(covariance, d) {
  switch(
    covariance,
    none = 0L,
    spherical = 1L,
    spherical_group = 2L,
    diagonal = d
  )
}

#' @noRd
.cov_sd <- function(par, covariance, d) {
  switch(
    covariance,
    none = list(rep(0, d), rep(0, d)),
    spherical = list(rep(exp(par[[1L]]), d), rep(exp(par[[1L]]), d)),
    spherical_group = list(rep(exp(par[[1L]]), d), rep(exp(par[[2L]]), d)),
    diagonal = list(exp(par), exp(par))
  )
}

#' @noRd
.unpack_groups <- function(theta, setup) {
  d <- setup$d
  beta0 <- theta[seq_len(d)]
  pos <- d
  if (setup$null == "none") {
    beta1 <- theta[pos + seq_len(d)]
    pos <- pos + d
  }
  ncov <- .n_cov_par(setup$covariance, d)
  sd <- .cov_sd(theta[pos + seq_len(ncov)], setup$covariance, d)
  if (setup$null == "ilr") {
    beta1 <- rep(0, d)
  } else if (setup$null == "proportion") {
    pi0 <- .mean_comp_diag(beta0, sd[[1L]], setup$nodes, setup$V)
    b1 <- .invert_mean_comp(pi0, sd[[2L]], setup$nodes, setup$V, start = beta0)
    beta1 <- b1 - beta0
  }
  list(beta0 = beta0, beta1 = beta1, sd0 = sd[[1L]], sd1 = sd[[2L]])
}

#' @noRd
.ldmvnorm <- function(x, mean, sigma) {
  ch <- tryCatch(base::chol(sigma), error = function(e) NULL)
  if (is.null(ch)) {
    return(-Inf)
  }
  r <- backsolve(ch, x - mean, transpose = TRUE)
  -0.5 * length(x) * log(2 * pi) - sum(log(diag(ch))) - 0.5 * sum(r * r)
}

#' @noRd
.loglik_groups_par <- function(par, setup) {
  ll <- 0
  for (i in seq_len(setup$n)) {
    g <- setup$group[[i]]
    mean_i <- par$beta0 + par$beta1 * g
    sd_i <- if (g == 1L) par$sd1 else par$sd0
    if (setup$marginal == "gaussian") {
      ll <- ll +
        .ldmvnorm(
          setup$rho[i, ],
          mean_i,
          diag(sd_i^2, setup$d) + setup$vcov_rho[[i]]
        )
    } else {
      nd <- setup$integration_nodes[[i]]
      z <- sweep(nd$nodes, 2L, mean_i) / rep(sd_i, each = nrow(nd$nodes))
      log_phi <- -0.5 *
        setup$d *
        log(2 * pi) -
        sum(log(sd_i)) -
        0.5 * rowSums(z * z)
      a <- nd$log_weight + log_phi
      m <- max(a)
      ll <- ll + m + log(sum(exp(a - m)))
    }
    if (!is.finite(ll)) {
      return(-Inf)
    }
  }
  ll
}

#' @noRd
.groups_setup <- function(
  rho,
  vcov_rho,
  group,
  covariance,
  null,
  marginal,
  integration_nodes,
  nodes,
  V
) {
  rho <- as.matrix(rho)
  n <- nrow(rho)
  d <- ncol(rho)
  group <- as.integer(as.logical(group))
  if (length(group) != n || anyNA(group) || length(unique(group)) != 2L) {
    stop(
      "`group` must give one 0/1 (or FALSE/TRUE) value per row of `rho`, ",
      "with both groups present.",
      call. = FALSE
    )
  }
  if (is.null(vcov_rho)) {
    vcov_rho <- rep(list(matrix(0, d, d)), n)
  }
  if (is.array(vcov_rho) && length(dim(vcov_rho)) == 3L) {
    vcov_rho <- lapply(seq_len(n), function(i) vcov_rho[,, i])
  }
  finite_u <- vapply(
    vcov_rho,
    function(u) !is.null(u) && all(is.finite(u)),
    logical(1)
  )
  if (marginal == "nodes") {
    # The node marginal reads only the nodes; a bulk on a face has no U_i.
    vcov_rho[!finite_u] <- rep(list(diag(d)), sum(!finite_u))
  } else if (length(vcov_rho) != n || !all(finite_u)) {
    stop("`vcov_rho` must hold one finite covariance per bulk.", call. = FALSE)
  }
  if (marginal == "nodes") {
    if (is.null(integration_nodes) || length(integration_nodes) != n) {
      stop(
        "`marginal = \"nodes\"` needs one `integration_nodes_single_cell()` ",
        "result per bulk.",
        call. = FALSE
      )
    }
    if (covariance == "none") {
      stop("`marginal = \"nodes\"` needs a non-zero covariance.", call. = FALSE)
    }
  }
  if (
    covariance == "none" &&
      all(vapply(vcov_rho, function(u) all(u == 0), logical(1)))
  ) {
    stop(
      "`covariance = \"none\"` needs the bulk covariances `vcov_rho`.",
      call. = FALSE
    )
  }
  # With a common covariance the proportion null is the ILR null.
  if (null == "proportion" && covariance != "spherical_group") {
    null <- "ilr"
  }
  if (is.null(V)) {
    V <- helmert_basis(d + 1L)
  }
  list(
    rho = rho,
    vcov_rho = lapply(vcov_rho, as.matrix),
    group = group,
    n = n,
    d = d,
    covariance = covariance,
    null = null,
    marginal = marginal,
    integration_nodes = integration_nodes,
    nodes = nodes,
    V = V
  )
}

#' @noRd
.groups_start <- function(setup) {
  d <- setup$d
  m0 <- colMeans(setup$rho[setup$group == 0L, , drop = FALSE])
  m1 <- colMeans(setup$rho[setup$group == 1L, , drop = FALSE])
  resid <- setup$rho - rbind(m0, m1)[setup$group + 1L, , drop = FALSE]
  s <- log(max(stats::sd(as.numeric(resid)), 0.05))
  cov0 <- switch(
    setup$covariance,
    none = numeric(0),
    spherical = s,
    spherical_group = c(s, s),
    diagonal = rep(s, d)
  )
  if (setup$null == "none") {
    c(m0, m1 - m0, cov0)
  } else {
    c(colMeans(setup$rho), cov0)
  }
}

#' @noRd
.optimise_groups <- function(nll, start, setup, n_starts, seed) {
  d <- setup$d
  n_beta <- length(start) - .n_cov_par(setup$covariance, d)
  lower <- c(rep(-Inf, n_beta), rep(-12, length(start) - n_beta))
  upper <- c(rep(Inf, n_beta), rep(5, length(start) - n_beta))
  starts <- list(start)
  if (n_starts > 1L) {
    jitter <- withr::with_seed(
      seed,
      lapply(seq_len(n_starts - 1L), function(k) {
        start +
          c(
            stats::rnorm(n_beta, sd = 0.5),
            stats::rnorm(length(start) - n_beta, sd = 1)
          )
      })
    )
    starts <- c(starts, jitter)
  }
  best <- NULL
  for (st in starts) {
    st <- pmin(pmax(st, lower), upper)
    fit <- tryCatch(
      stats::optim(
        st,
        nll,
        method = "L-BFGS-B",
        lower = lower,
        upper = upper,
        control = list(maxit = 1000L, factr = 1e5)
      ),
      error = function(e) NULL
    )
    if (
      !is.null(fit) &&
        is.finite(fit$value) &&
        (is.null(best) || fit$value < best$value)
    ) {
      best <- fit
    }
  }
  if (is.null(best)) {
    stop("The group model could not be fitted from any start.", call. = FALSE)
  }
  best
}

#' Logistic-normal model for two groups of single-cell fits
#'
#' @description
#' Second stage of the group comparison. Bulk \eqn{i} contributes its ILR
#' estimate \eqn{\hat{\boldsymbol{\rho}}_i} and covariance
#' \eqn{\boldsymbol{U}_i} (`vcov_rho` of [deconvolute_single_cell()], which
#' already carries the estimation of the two scales). Fit the bulks with
#' `optimiser = "newton"`: an exact zero has no ILR coordinates. With
#' \eqn{D_i=\mathbb{I}(\text{bulk } i\text{ is treated})},
#' \deqn{
#'   \boldsymbol{\rho}_i\sim\mathcal{N}_{J-1}(\boldsymbol{\beta}_0+
#'   \boldsymbol{\beta}_1D_i,\boldsymbol{\Xi}_{D_i}),\qquad
#'   \hat{\boldsymbol{\rho}}_i\mid\boldsymbol{\rho}_i\sim
#'   \mathcal{N}_{J-1}(\boldsymbol{\rho}_i,\boldsymbol{U}_i).
#' }
#' `marginal = "gaussian"` integrates \eqn{\boldsymbol{\rho}_i} out in
#' closed form, giving
#' \eqn{\mathcal{N}(\boldsymbol{\beta}_0+\boldsymbol{\beta}_1D_i,
#' \boldsymbol{\Xi}_{D_i}+\boldsymbol{U}_i)}. `marginal = "nodes"`
#' integrates the profile likelihood of each bulk itself, from the fixed
#' nodes of [integration_nodes_single_cell()]. `vcov_rho = NULL` treats
#' \eqn{\hat{\boldsymbol{\rho}}_i} as exact (plug-in).
#'
#' Covariances: `"spherical_group"` (default, \eqn{\tau_d^2\mathbf{I}}, one
#' variance per group), `"spherical"` (\eqn{\tau^2\mathbf{I}}, one variance
#' for both), `"diagonal"` (common diagonal) and `"none"`
#' (\eqn{\boldsymbol{\Xi}_d=\mathbf{0}}). The default does not assume that
#' the two groups vary equally between samples. Nulls: `"ilr"`
#' (\eqn{\boldsymbol{\beta}_1=\mathbf{0}}) and `"proportion"`
#' (\eqn{\boldsymbol{\pi}_1=\boldsymbol{\pi}_0}, mean compositions). With a
#' common covariance the two nulls coincide.
#'
#' @param rho \eqn{N\times(J-1)} matrix of ILR estimates.
#' @param vcov_rho List of \eqn{N} covariances \eqn{\boldsymbol{U}_i}, a
#'   \eqn{(J-1)\times(J-1)\times N} array, or `NULL`.
#' @param group Logical or 0/1 indicator \eqn{D_i} (1 = treated arm).
#' @param covariance Between-sample covariance structure.
#' @param null `"none"` (full model), `"ilr"` or `"proportion"`.
#' @param marginal `"gaussian"` or `"nodes"`.
#' @param integration_nodes List of [integration_nodes_single_cell()]
#'   results, one per bulk, for `marginal = "nodes"`.
#' @param nodes Standard normal nodes for the mean composition
#'   ([standard_normal_nodes()]). By default, Gauss-Hermite of order 7
#'   up to six ILR coordinates, and \eqn{2^{14}} randomised Halton draws
#'   (shifted with `seed`) above six.
#' @param cell_types Optional names of the \eqn{J} types.
#' @param V ILR basis; [helmert_basis()] by default.
#' @param n_starts Number of starts of the optimiser.
#' @param seed Seed of the jittered starts.
#'
#' @return An object of class `decovart_groups`: `beta0`, `beta1`, `sd`
#'   (two rows, between-sample standard deviations per coordinate),
#'   `mean_composition` (\eqn{\boldsymbol{\pi}_0,\boldsymbol{\pi}_1}),
#'   `contrast` (\eqn{\boldsymbol{\vartheta}=\boldsymbol{\pi}_1-
#'   \boldsymbol{\pi}_0}), `loglik`, `par`, `vcov` (inverse Hessian of the
#'   free parameters, `NULL` when singular), `convergence` and the inputs.
#'
#' @family decovart_group_inference
#' @export
#' @examples
#' rho <- rbind(c(0.1, 0.0), c(0.2, -0.1), c(0.0, 0.1),
#'              c(0.8, 0.3), c(0.7, 0.2), c(0.9, 0.4))
#' U <- rep(list(diag(0.01, 2)), 6)
#' fit <- fit_composition_groups(rho, U, group = rep(0:1, each = 3))
#' fit$contrast
fit_composition_groups <- function(
  rho,
  vcov_rho = NULL,
  group,
  covariance = c("spherical_group", "spherical", "diagonal", "none"),
  null = c("none", "ilr", "proportion"),
  marginal = c("gaussian", "nodes"),
  integration_nodes = NULL,
  nodes = NULL,
  cell_types = NULL,
  V = NULL,
  n_starts = 3L,
  seed = 1L
) {
  covariance <- match.arg(covariance)
  null <- match.arg(null)
  marginal <- match.arg(marginal)
  d <- ncol(as.matrix(rho))
  if (is.null(nodes)) {
    # The order-7 tensor grid has 7^d nodes (7^13 needs 361 GiB of indices).
    nodes <- if (d <= 6L) {
      standard_normal_nodes(d, "gauss_hermite", order = 7L)
    } else {
      standard_normal_nodes(d, "qmc", n_draws = 2^14, seed = seed)
    }
  }
  setup <- .groups_setup(
    rho,
    vcov_rho,
    group,
    covariance,
    null,
    marginal,
    integration_nodes,
    nodes,
    V
  )
  nll <- function(theta) {
    par <- tryCatch(.unpack_groups(theta, setup), error = function(e) NULL)
    if (is.null(par)) {
      return(1e100)
    }
    v <- -.loglik_groups_par(par, setup)
    if (is.finite(v)) v else 1e100
  }
  best <- .optimise_groups(nll, .groups_start(setup), setup, n_starts, seed)
  .groups_result(
    best$par,
    -best$value,
    best$convergence,
    nll,
    setup,
    cell_types
  )
}

#' @noRd
.groups_result <- function(theta, loglik, convergence, nll, setup, cell_types) {
  par <- .unpack_groups(theta, setup)
  pi0 <- .mean_comp_diag(par$beta0, par$sd0, setup$nodes, setup$V)
  pi1 <- .mean_comp_diag(par$beta0 + par$beta1, par$sd1, setup$nodes, setup$V)
  if (is.null(cell_types)) {
    cell_types <- paste0("type", seq_len(setup$d + 1L))
  }
  names(pi0) <- names(pi1) <- cell_types
  hess <- tryCatch(stats::optimHess(theta, nll), error = function(e) NULL)
  vc <- if (!is.null(hess)) {
    tryCatch(
      {
        v <- solve(hess)
        if (any(!is.finite(v)) || any(diag(v) <= 0)) NULL else v
      },
      error = function(e) NULL
    )
  }
  structure(
    list(
      beta0 = par$beta0,
      beta1 = par$beta1,
      sd = rbind(reference = par$sd0, treated = par$sd1),
      mean_composition = rbind(reference = pi0, treated = pi1),
      contrast = pi1 - pi0,
      loglik = loglik,
      par = theta,
      vcov = vc,
      convergence = convergence,
      covariance = setup$covariance,
      null = setup$null,
      marginal = setup$marginal,
      cell_types = cell_types,
      setup = setup
    ),
    class = "decovart_groups"
  )
}

#' @export
print.decovart_groups <- function(x, ...) {
  cat(
    "Two-group logistic-normal model (",
    x$marginal,
    " marginal, ",
    x$covariance,
    " covariance, null = ",
    x$null,
    ")\n",
    sep = ""
  )
  cat("log-likelihood:", format(x$loglik, digits = 6), "\n")
  print(round(rbind(x$mean_composition, contrast = x$contrast), 4))
  invisible(x)
}

# Integration nodes from the profile likelihood ----------------------------

#' Fixed integration nodes of one bulk's profile likelihood
#'
#' @description
#' Prepares the exact marginal of [fit_composition_groups()]
#' (`marginal = "nodes"`). Nodes are placed at
#' \eqn{\boldsymbol{\rho}_k=\hat{\boldsymbol{\rho}}+\mathbf{L}
#' \boldsymbol{\varepsilon}_k}, with \eqn{\mathbf{L}\mathbf{L}^{\top}=
#' s^2\boldsymbol{U}} and \eqn{\boldsymbol{\varepsilon}_k} from
#' [standard_normal_nodes()], and carry the log weights
#' \deqn{
#'   \log w_k+\ell^{\ast}(\boldsymbol{\rho}_k)-\ell^{\ast}(\hat{\boldsymbol{\rho}})
#'   -\log\varphi_d(\boldsymbol{\varepsilon}_k)+\log\lvert\mathbf{L}\rvert,
#' }
#' so that
#' \eqn{\int e^{\ell^{\ast}(\boldsymbol{\rho})-\ell^{\ast}(\hat{\boldsymbol{\rho}})}
#' \varphi_d(\boldsymbol{\rho};\boldsymbol{m},\boldsymbol{\Xi})\,d\boldsymbol{\rho}}
#' is a weighted sum for any \eqn{(\boldsymbol{m},\boldsymbol{\Xi})}. The
#' profile log-likelihood \eqn{\ell^{\ast}} is evaluated once per node,
#' never inside the second-stage optimiser. The profile likelihood is not
#' a density in \eqn{\boldsymbol{\rho}}; the integral is an integrated
#' profile likelihood.
#'
#' @inheritParams deconvolute_single_cell
#' @param rho ILR estimate \eqn{\hat{\boldsymbol{\rho}}} of the bulk.
#' @param vcov_rho Its covariance \eqn{\boldsymbol{U}}.
#' @param inflation Scale \eqn{s} of the node cloud.
#' @inheritParams standard_normal_nodes
#'
#' @return A list with `nodes` (\eqn{K\times(J-1)}), `log_weight` and
#'   `loglik_hat`.
#'
#' @family decovart_group_inference
#' @examples
#' mu <- matrix(c(20, 40, 15, 2, 40, 20, 25, 5, 10, 30, 5, 30), nrow = 4)
#' sigma <- array(rep(diag(4), 3), dim = c(4, 4, 3))
#' y <- 50 * drop(mu %*% c(0.5, 0.3, 0.2)) + c(3, -2, 1, -1)
#' fit <- deconvolute_single_cell(y, mu, sigma, optimiser = "newton")
#' nd <- integration_nodes_single_cell(
#'   y, mu, sigma, fit$rho, fit$vcov_rho, order = 5L
#' )
#' nrow(nd$nodes)
#' @export
integration_nodes_single_cell <- function(
  y,
  mean_signature_matrix,
  Sigma,
  rho,
  vcov_rho,
  method = c("gauss_hermite", "qmc", "mc"),
  order = 5L,
  n_draws = 512L,
  inflation = 1,
  seed = NULL
) {
  method <- match.arg(method)
  rho <- as.numeric(rho)
  d <- length(rho)
  V <- helmert_basis(d + 1L)
  std <- standard_normal_nodes(
    d,
    method,
    order = order,
    n_draws = n_draws,
    seed = seed
  )
  lower <- t(base::chol(inflation^2 * as.matrix(vcov_rho)))
  pts <- tcrossprod(std$nodes, lower) + rep(rho, each = nrow(std$nodes))
  ell_hat <- profile_loglik_single_cell_ilr(
    rho,
    y,
    mean_signature_matrix,
    Sigma,
    V
  )
  ell <- apply(
    pts,
    1L,
    profile_loglik_single_cell_ilr,
    y = y,
    mean_signature_matrix = mean_signature_matrix,
    Sigma = Sigma,
    V = V
  )
  log_phi <- -0.5 * d * log(2 * pi) - 0.5 * rowSums(std$nodes^2)
  list(
    nodes = pts,
    log_weight = log(std$weights) +
      (ell - ell_hat) -
      log_phi +
      sum(log(diag(lower))),
    loglik_hat = ell_hat,
    method = method
  )
}

#' Integrated profile likelihood of one bulk by adaptive Gauss-Hermite
#'
#' @description
#' The log marginal of one bulk in the group model of
#' [fit_composition_groups()],
#' \deqn{
#'   \log\int e^{\ell^{\ast}(\boldsymbol{\rho})-\ell^{\ast}(\hat{\boldsymbol{\rho}})}
#'   \varphi_d(\boldsymbol{\rho};\boldsymbol{m},\boldsymbol{\Xi})\,d\boldsymbol{\rho},
#' }
#' at one group mean \eqn{\boldsymbol{m}} and covariance
#' \eqn{\boldsymbol{\Xi}}:
#' - `"gaussian"`: closed form of the quadratic profile
#'   \eqn{\ell^{\ast}(\boldsymbol{\rho})-\ell^{\ast}(\hat{\boldsymbol{\rho}})\approx
#'   -\tfrac12(\boldsymbol{\rho}-\hat{\boldsymbol{\rho}})^{\top}\boldsymbol{U}^{-1}
#'   (\boldsymbol{\rho}-\hat{\boldsymbol{\rho}})}, the marginal of
#'   `marginal = "gaussian"` up to the constant
#'   \eqn{\tfrac12\log\lvert2\pi\boldsymbol{U}\rvert}; exact only when the
#'   integrand's mass sits where the quadratic holds, near
#'   \eqn{\hat{\boldsymbol{\rho}}};
#' - `"laplace"`: Laplace approximation at the mode
#'   \eqn{\boldsymbol{\rho}^{\ast}} of the integrand, found by Newton steps
#'   on the analytic score and Hessian of the profile;
#' - `"adaptive"`: adaptive Gauss-Hermite rule of `order` points per
#'   dimension, centred at \eqn{\boldsymbol{\rho}^{\ast}} and scaled by
#'   \eqn{\mathbf{L}\mathbf{L}^{\top}=\boldsymbol{A}^{-1}},
#'   \eqn{\boldsymbol{A}=-\nabla^2\ell^{\ast}(\boldsymbol{\rho}^{\ast})+\boldsymbol{\Xi}^{-1}}
#'   (Liu and Pierce, 1994). Order 1 is the Laplace approximation.
#'
#' The fixed nodes of [integration_nodes_single_cell()] sit on
#' \eqn{\mathcal{N}(\hat{\boldsymbol{\rho}},\boldsymbol{U})}; when
#' \eqn{\boldsymbol{m}} is far from \eqn{\hat{\boldsymbol{\rho}}} in units of
#' \eqn{\boldsymbol{U}} the integrand's mass leaves that cloud. The adaptive
#' rule follows the mass.
#'
#' @inheritParams integration_nodes_single_cell
#' @param location Group mean \eqn{\boldsymbol{m}} (ILR coordinates).
#' @param covariance Group covariance \eqn{\boldsymbol{\Xi}}
#'   (\eqn{(J-1)\times(J-1)}).
#' @param method `"gaussian"`, `"laplace"` or `"adaptive"`.
#' @param order Points per dimension of the adaptive rule.
#' @param V ILR basis (default [helmert_basis()]).
#' @param max_iter Newton steps for the mode.
#'
#' @return A list with `value` (the log marginal), `mode`
#'   (\eqn{\boldsymbol{\rho}^{\ast}}, `NULL` for `"gaussian"`), `precision`
#'   (\eqn{\boldsymbol{A}}), `loglik_hat`
#'   (\eqn{\ell^{\ast}(\hat{\boldsymbol{\rho}})}), `n_eval` (profile
#'   evaluations of the rule) and `converged`.
#'
#' @family decovart_group_inference
#' @export
#' @examples
#' mu <- matrix(c(20, 40, 15, 2, 40, 20, 25, 5, 10, 30, 5, 30), nrow = 4)
#' sigma <- array(rep(diag(0.5, 4), 3), c(4, 4, 3))
#' y <- 10 * drop(mu %*% c(0.5, 0.3, 0.2)) + c(0.6, -0.4, 0.2, -0.3)
#' fit <- deconvolute_single_cell(y, mu, sigma, optimiser = "newton")
#' m <- fit$rho + 0.1
#' log_marginal_single_cell(y, mu, sigma, fit$rho, fit$vcov_rho, m,
#'   diag(0.04, 2), "adaptive", order = 3L)$value
log_marginal_single_cell <- function(
  y,
  mean_signature_matrix,
  Sigma,
  rho,
  vcov_rho = NULL,
  location,
  covariance,
  method = c("adaptive", "laplace", "gaussian"),
  order = 3L,
  V = NULL,
  max_iter = 50L
) {
  method <- match.arg(method)
  rho <- as.numeric(rho)
  location <- as.numeric(location)
  d <- length(rho)
  covariance <- as.matrix(covariance)
  if (length(location) != d || any(dim(covariance) != d)) {
    stop(
      "`location` and `covariance` must match the dimension of `rho`.",
      call. = FALSE
    )
  }
  if (is.null(V)) {
    V <- helmert_basis(d + 1L)
  }
  xi_inv <- solve(covariance)
  if (!is.null(vcov_rho)) {
    vcov_rho <- as.matrix(vcov_rho)
  }
  if (method == "gaussian") {
    if (is.null(vcov_rho)) {
      stop("`method = \"gaussian\"` needs `vcov_rho`.", call. = FALSE)
    }
    S <- covariance + vcov_rho
    value <- 0.5 *
      determinant(vcov_rho)$modulus[[1L]] -
      0.5 * determinant(S)$modulus[[1L]] -
      0.5 * drop(crossprod(rho - location, solve(S, rho - location)))
    return(list(
      value = value,
      mode = NULL,
      precision = NULL,
      loglik_hat = NA_real_,
      n_eval = 0L,
      converged = TRUE
    ))
  }
  prof <- function(r) {
    profile_loglik_single_cell_ilr(r, y, mean_signature_matrix, Sigma, V)
  }
  ell_hat <- prof(rho)
  log_target <- function(r) prof(r) + .ldmvnorm(r, location, covariance)
  # Start from the mode of the Gaussian route when U is known.
  r <- if (is.null(vcov_rho)) {
    rho
  } else {
    rho + drop(vcov_rho %*% solve(vcov_rho + covariance, location - rho))
  }
  f_r <- log_target(r)
  if (!is.finite(f_r)) {
    r <- rho
    f_r <- log_target(r)
  }
  converged <- FALSE
  for (iter in seq_len(max_iter)) {
    g <- gradient_profile_loglik_single_cell_ilr(
      r,
      y,
      mean_signature_matrix,
      Sigma,
      V
    ) -
      drop(xi_inv %*% (r - location))
    A <- -hessian_profile_loglik_single_cell_ilr(
      r,
      y,
      mean_signature_matrix,
      Sigma,
      V
    ) +
      xi_inv
    ev <- eigen(.symmetrise(A), symmetric = TRUE)
    # Far from rho_hat the profile need not be concave: floor the curvature.
    lam <- pmax(ev$values, 1e-8 * max(abs(ev$values), 1))
    step <- drop(ev$vectors %*% (crossprod(ev$vectors, g) / lam))
    t <- 1
    repeat {
      r_new <- r + t * step
      f_new <- log_target(r_new)
      if (is.finite(f_new) && f_new >= f_r - 1e-10) {
        break
      }
      t <- t / 2
      if (t < 1e-8) break
    }
    if (t < 1e-8) {
      break
    }
    done <- max(abs(t * step)) < 1e-8 || abs(f_new - f_r) < 1e-10
    r <- r_new
    f_r <- f_new
    if (done) {
      converged <- TRUE
      break
    }
  }
  A <- .symmetrise(
    -hessian_profile_loglik_single_cell_ilr(
      r,
      y,
      mean_signature_matrix,
      Sigma,
      V
    ) +
      xi_inv
  )
  ch <- tryCatch(base::chol(A), error = function(e) NULL)
  if (is.null(ch)) {
    return(list(
      value = NA_real_,
      mode = r,
      precision = A,
      loglik_hat = ell_hat,
      n_eval = 0L,
      converged = FALSE
    ))
  }
  log_det_l <- -sum(log(diag(ch)))
  if (method == "laplace" || order == 1L) {
    value <- f_r - ell_hat + 0.5 * d * log(2 * pi) + log_det_l
    return(list(
      value = value,
      mode = r,
      precision = A,
      loglik_hat = ell_hat,
      n_eval = 1L,
      converged = converged
    ))
  }
  std <- standard_normal_nodes(d, "gauss_hermite", order = as.integer(order))
  lower <- t(base::chol(chol2inv(ch)))
  pts <- tcrossprod(std$nodes, lower) + rep(r, each = nrow(std$nodes))
  f_k <- apply(pts, 1L, log_target)
  log_phi <- -0.5 * d * log(2 * pi) - 0.5 * rowSums(std$nodes^2)
  a <- log(std$weights) + f_k - ell_hat - log_phi
  mx <- max(a)
  list(
    value = mx + log(sum(exp(a - mx))) + log_det_l,
    mode = r,
    precision = A,
    loglik_hat = ell_hat,
    n_eval = nrow(pts),
    converged = converged
  )
}

# Omnibus test -------------------------------------------------------------

#' @noRd
.simulate_groups <- function(fit, n_boot, seed) {
  s <- fit$setup
  # matrix(byrow = TRUE) keeps one row per bulk also when J - 1 = 1.
  withr::with_seed(
    seed,
    lapply(seq_len(n_boot), function(b) {
      matrix(
        vapply(
          seq_len(s$n),
          function(i) {
            g <- s$group[[i]]
            sd_i <- if (g == 1L) fit$sd["treated", ] else fit$sd["reference", ]
            sigma <- diag(sd_i^2, s$d) + s$vcov_rho[[i]]
            drop(
              fit$beta0 +
                fit$beta1 * g +
                t(base::chol(sigma)) %*% stats::rnorm(s$d)
            )
          },
          numeric(s$d)
        ),
        nrow = s$n,
        ncol = s$d,
        byrow = TRUE
      )
    })
  )
}

#' @noRd
.refit_groups <- function(rho, fit, null) {
  s <- fit$setup
  fit_composition_groups(
    rho,
    s$vcov_rho,
    s$group,
    covariance = s$covariance,
    null = null,
    marginal = "gaussian",
    nodes = s$nodes,
    cell_types = fit$cell_types,
    V = s$V,
    n_starts = 1L
  )
}

#' Omnibus test of a composition change between two groups
#'
#' @description
#' Likelihood-ratio statistic
#' \eqn{T_{\mathrm{LR}}=2\{\ell(\hat{\boldsymbol{\theta}})-
#' \ell(\hat{\boldsymbol{\theta}}_0)\}} of [fit_composition_groups()] for
#' \eqn{H_0:\boldsymbol{\beta}_1=\mathbf{0}} (`estimand = "ilr"`) or
#' \eqn{H_0:\mathbf{V}^{\top}(\boldsymbol{\pi}_1-\boldsymbol{\pi}_0)=\mathbf{0}}
#' (`estimand = "proportion"`), both with \eqn{d=J-1} constraints. The
#' reference law is \eqn{\chi^2_d} (Wilks) and, with
#' `calibration = "bootstrap"`, a parametric bootstrap under the fitted
#' null that keeps each \eqn{\boldsymbol{U}_i} fixed (summary level, Gaussian
#' marginal only), with Monte Carlo p-value \eqn{(1+\#\{T_b\ge T\})/(B+1)}.
#' With one variance per group, the `"proportion"` null has no closed form: it
#' is solved at every evaluation, so the bootstrap is slower than with
#' `covariance = "spherical"`; use `cores`.
#'
#' @inheritParams fit_composition_groups
#' @param estimand `"proportion"` or `"ilr"`.
#' @param calibration `"chisq"` or `"bootstrap"` (both are reported with
#'   the bootstrap).
#' @param n_boot Bootstrap replicates.
#' @param cores Forked workers for the bootstrap ([parallel::mclapply()]).
#'
#' @return A list with `table` (one row: `statistic`, `df`, `p_chisq`,
#'   `p_boot`, `n_boot`), `full`, `null` and `boot` (bootstrap statistics).
#'
#' @family decovart_group_inference
#' @export
#' @examples
#' rho <- rbind(c(0.1, 0.0), c(0.2, -0.1), c(0.0, 0.1),
#'              c(0.8, 0.3), c(0.7, 0.2), c(0.9, 0.4))
#' U <- rep(list(diag(0.01, 2)), 6)
#' test_composition_groups(rho, U, group = rep(0:1, each = 3))$table
test_composition_groups <- function(
  rho,
  vcov_rho = NULL,
  group,
  covariance = c("spherical_group", "spherical", "diagonal", "none"),
  estimand = c("proportion", "ilr"),
  marginal = c("gaussian", "nodes"),
  integration_nodes = NULL,
  nodes = NULL,
  calibration = c("chisq", "bootstrap"),
  n_boot = 1000L,
  cores = 1L,
  seed = 1L,
  cell_types = NULL
) {
  covariance <- match.arg(covariance)
  estimand <- match.arg(estimand)
  marginal <- match.arg(marginal)
  calibration <- match.arg(calibration)
  args <- list(
    rho = rho,
    vcov_rho = vcov_rho,
    group = group,
    covariance = covariance,
    marginal = marginal,
    integration_nodes = integration_nodes,
    nodes = nodes,
    cell_types = cell_types,
    seed = seed
  )
  full <- do.call(fit_composition_groups, c(args, null = "none"))
  null <- do.call(fit_composition_groups, c(args, null = estimand))
  stat <- max(0, 2 * (full$loglik - null$loglik))
  d <- full$setup$d
  p_boot <- NA_real_
  boot <- NULL
  if (calibration == "bootstrap") {
    if (marginal != "gaussian") {
      stop(
        "The summary-level bootstrap needs `marginal = \"gaussian\"`.",
        call. = FALSE
      )
    }
    sims <- .simulate_groups(null, n_boot, seed)
    boot <- unlist(parallel::mclapply(
      sims,
      function(r) {
        tryCatch(
          {
            f1 <- .refit_groups(r, full, "none")
            f0 <- .refit_groups(r, full, null$null)
            max(0, 2 * (f1$loglik - f0$loglik))
          },
          error = function(e) NA_real_
        )
      },
      mc.cores = cores
    ))
    ok <- is.finite(boot)
    p_boot <- (1 + sum(boot[ok] >= stat)) / (sum(ok) + 1)
  }
  list(
    table = data.frame(
      estimand = estimand,
      covariance = covariance,
      marginal = marginal,
      statistic = stat,
      df = d,
      p_chisq = stats::pchisq(stat, d, lower.tail = FALSE),
      p_boot = p_boot,
      n_boot = if (is.null(boot)) 0L else sum(is.finite(boot)),
      stringsAsFactors = FALSE
    ),
    full = full,
    null = null,
    boot = boot
  )
}

# Per-type contrasts -------------------------------------------------------

#' @noRd
.contrast_of_theta <- function(theta, setup) {
  par <- .unpack_groups(theta, setup)
  .mean_comp_diag(par$beta0 + par$beta1, par$sd1, setup$nodes, setup$V) -
    .mean_comp_diag(par$beta0, par$sd0, setup$nodes, setup$V)
}

#' @noRd
.num_jacobian <- function(f, x, h = 1e-5) {
  f0 <- f(x)
  out <- matrix(0, length(f0), length(x))
  for (k in seq_along(x)) {
    step <- h * max(1, abs(x[[k]]))
    xp <- x
    xm <- x
    xp[[k]] <- xp[[k]] + step
    xm[[k]] <- xm[[k]] - step
    out[, k] <- (f(xp) - f(xm)) / (2 * step)
  }
  out
}

#' @noRd
.pivot_direction <- function(j, V) {
  e <- -rep(1 / nrow(V), nrow(V))
  e[[j]] <- e[[j]] + 1
  u <- drop(crossprod(V, e))
  u / sqrt(sum(u^2))
}

#' @noRd
.profile_contrast <- function(
  fit,
  j,
  value,
  start = NULL,
  estimand = "proportion"
) {
  # Constrained fit with pi_{1j} - pi_{0j} = value. The group-1 location
  # b1 = Q a + t u, with u the pivot direction of type j (p_j strictly
  # increasing in t) and Q an orthonormal basis of its complement; t is
  # solved by uniroot for each value of the free parameters. For the ILR
  # pivot u' beta1 = value the constraint is linear: beta1 = Q a + value u.
  s <- fit$setup
  d <- s$d
  u <- .pivot_direction(j, s$V)
  Q <- qr.Q(qr(cbind(u, diag(d))))[, -1L, drop = FALSE][,
    seq_len(d - 1L),
    drop = FALSE
  ]
  ncov <- .n_cov_par(s$covariance, d)
  solve_t <- function(a, sd1, target) {
    if (target <= 0 || target >= 1) {
      return(NULL)
    }
    f <- function(t) {
      .mean_comp_diag(drop(Q %*% a) + t * u, sd1, s$nodes, s$V)[[j]] - target
    }
    lo <- -10
    hi <- 10
    while (f(lo) > 0 && lo > -400) {
      lo <- lo * 2
    }
    while (f(hi) < 0 && hi < 400) {
      hi <- hi * 2
    }
    if (f(lo) > 0 || f(hi) < 0) {
      return(NULL)
    }
    stats::uniroot(f, c(lo, hi), tol = 1e-10)$root
  }
  unpack <- function(eta) {
    beta0 <- eta[seq_len(d)]
    sd <- .cov_sd(eta[d + seq_len(ncov)], s$covariance, d)
    a <- eta[d + ncov + seq_len(d - 1L)]
    if (estimand == "ilr_pivot") {
      return(list(
        beta0 = beta0,
        beta1 = drop(Q %*% a) + value * u,
        sd0 = sd[[1L]],
        sd1 = sd[[2L]]
      ))
    }
    pi0 <- .mean_comp_diag(beta0, sd[[1L]], s$nodes, s$V)
    t <- solve_t(a, sd[[2L]], pi0[[j]] + value)
    if (is.null(t)) {
      return(NULL)
    }
    b1 <- drop(Q %*% a) + t * u
    list(beta0 = beta0, beta1 = b1 - beta0, sd0 = sd[[1L]], sd1 = sd[[2L]])
  }
  nll <- function(eta) {
    par <- tryCatch(unpack(eta), error = function(e) NULL)
    if (is.null(par)) {
      return(1e100)
    }
    v <- -.loglik_groups_par(par, s)
    if (is.finite(v)) v else 1e100
  }
  if (is.null(start)) {
    full <- .unpack_groups(fit$par, s)
    cov_par <- fit$par[2L * d + seq_len(ncov)]
    shift <- if (estimand == "ilr_pivot") 0 else full$beta0
    start <- c(full$beta0, cov_par, drop(crossprod(Q, shift + full$beta1)))
  }
  n_beta <- d
  lower <- c(rep(-Inf, n_beta), rep(-12, ncov), rep(-Inf, d - 1L))
  upper <- c(rep(Inf, n_beta), rep(5, ncov), rep(Inf, d - 1L))
  opt <- tryCatch(
    stats::optim(
      start,
      nll,
      method = "L-BFGS-B",
      lower = lower,
      upper = upper,
      control = list(maxit = 1000L, factr = 1e5)
    ),
    error = function(e) NULL
  )
  if (is.null(opt) || opt$value >= 1e99) {
    return(list(loglik = -Inf, par = start))
  }
  list(loglik = -opt$value, par = opt$par)
}

#' Two-sided per-type contrasts between two groups
#'
#' @description
#' For each type \eqn{j}, the contrast of mean proportions
#' \eqn{\vartheta_j=\pi_{1j}-\pi_{0j}} of a full [fit_composition_groups()]
#' fit, a 95 % marginal interval and the two-sided p-value of
#' \eqn{H_{0j}:\vartheta_j=0}. No multiplicity adjustment.
#' - `"wald"`: delta method on the inverse Hessian; also returns the ILR
#'   pivot contrast \eqn{\boldsymbol{u}_j^{\top}\boldsymbol{\beta}_1}
#'   (\eqn{\boldsymbol{u}_j\propto\mathbf{V}^{\top}(\boldsymbol{e}_j-
#'   \mathbf{1}/J)}), which equals a scaled centred log-ratio contrast.
#' - `"profile"`: constrained refits along \eqn{\vartheta_j}, inverted at the
#'   \eqn{\chi^2_1} quantile; the p-value is the \eqn{\chi^2_1} tail of the
#'   profile statistic at zero. With `estimand = "ilr_pivot"` the profiled
#'   quantity is the ILR pivot \eqn{\boldsymbol{u}_j^{\top}\boldsymbol{\beta}_1},
#'   a linear constraint \eqn{\boldsymbol{\beta}_1=\mathbf{Q}\boldsymbol{a}+
#'   v\boldsymbol{u}_j} with no feasible limit.
#' - `"bootstrap"`: parametric bootstrap from the full fit (summary level,
#'   Gaussian marginal), percentile interval, and the p-value obtained by
#'   inverting that interval, \eqn{\min\{1,2\min(\#\{\vartheta^\ast_b\le0\}+1,
#'   \#\{\vartheta^\ast_b\ge0\}+1)/(B+1)\}}.
#'
#' @param fit A full model (`null = "none"`) from [fit_composition_groups()].
#' @param method `"wald"`, `"profile"` or `"bootstrap"`.
#' @param level Confidence level.
#' @param n_boot,cores,seed Bootstrap settings.
#' @param estimand Profiled quantity of `method = "profile"`: the
#'   difference of mean proportions (`"proportion"`) or the ILR pivot
#'   (`"ilr_pivot"`). Ignored by the other methods.
#'
#' @return A data frame with `cell_type`, `estimand`, `estimate`, `lower`,
#'   `upper`, `p_value`, `method`, and `lower_type`, `upper_type`. For the
#'   profile, an end is `"profile"` when the deviance crosses the
#'   \eqn{\chi^2_1} cut-off and `"boundary"` when it stays below the cut-off
#'   up to the feasible limit \eqn{\pi_{1j}=\pi_{0j}+v\in(0,1)}: the profile
#'   is flat towards a face of the simplex, and the end is the limit reached.
#'
#' @family decovart_group_inference
#' @export
#' @examples
#' rho <- rbind(c(0.1, 0.0), c(0.2, -0.1), c(0.0, 0.1),
#'              c(0.8, 0.3), c(0.7, 0.2), c(0.9, 0.4))
#' U <- rep(list(diag(0.01, 2)), 6)
#' fit <- fit_composition_groups(rho, U, group = rep(0:1, each = 3))
#' contrast_composition_groups(fit, "wald")
contrast_composition_groups <- function(
  fit,
  method = c("wald", "profile", "bootstrap"),
  level = 0.95,
  n_boot = 1000L,
  cores = 1L,
  seed = 1L,
  estimand = c("proportion", "ilr_pivot")
) {
  method <- match.arg(method)
  estimand <- match.arg(estimand)
  if (!inherits(fit, "decovart_groups") || fit$null != "none") {
    stop(
      "`fit` must be a full `fit_composition_groups()` model.",
      call. = FALSE
    )
  }
  s <- fit$setup
  est <- fit$contrast
  types <- fit$cell_types
  z <- stats::qnorm(1 - (1 - level) / 2)
  if (method == "wald") {
    if (is.null(fit$vcov)) {
      se <- rep(NA_real_, length(est))
      se_piv <- rep(NA_real_, length(est))
    } else {
      g <- .num_jacobian(function(th) .contrast_of_theta(th, s), fit$par)
      se <- sqrt(pmax(diag(g %*% fit$vcov %*% t(g)), 0))
      vb1 <- fit$vcov[s$d + seq_len(s$d), s$d + seq_len(s$d), drop = FALSE]
      se_piv <- vapply(
        seq_along(types),
        function(j) {
          u <- .pivot_direction(j, s$V)
          sqrt(max(drop(crossprod(u, vb1 %*% u)), 0))
        },
        numeric(1)
      )
    }
    piv <- vapply(
      seq_along(types),
      function(j) {
        sum(.pivot_direction(j, s$V) * fit$beta1)
      },
      numeric(1)
    )
    return(rbind(
      data.frame(
        cell_type = types,
        estimand = "proportion",
        estimate = unname(est),
        lower = unname(est - z * se),
        upper = unname(est + z * se),
        p_value = 2 * stats::pnorm(-abs(unname(est) / se)),
        method = "wald",
        lower_type = "wald",
        upper_type = "wald",
        stringsAsFactors = FALSE
      ),
      data.frame(
        cell_type = types,
        estimand = "ilr_pivot",
        estimate = piv,
        lower = piv - z * se_piv,
        upper = piv + z * se_piv,
        p_value = 2 * stats::pnorm(-abs(piv / se_piv)),
        method = "wald",
        lower_type = "wald",
        upper_type = "wald",
        stringsAsFactors = FALSE
      )
    ))
  }
  if (method == "bootstrap") {
    if (s$marginal != "gaussian") {
      stop(
        "The summary-level bootstrap needs `marginal = \"gaussian\"`.",
        call. = FALSE
      )
    }
    sims <- .simulate_groups(fit, n_boot, seed)
    draws <- parallel::mclapply(
      sims,
      function(r) {
        tryCatch(.refit_groups(r, fit, "none")$contrast, error = function(e) {
          rep(NA_real_, length(est))
        })
      },
      mc.cores = cores
    )
    draws <- do.call(rbind, draws)
    draws <- draws[stats::complete.cases(draws), , drop = FALSE]
    alpha <- 1 - level
    b <- nrow(draws)
    out <- data.frame(
      cell_type = types,
      estimand = "proportion",
      estimate = unname(est),
      lower = apply(
        draws,
        2L,
        stats::quantile,
        probs = alpha / 2,
        names = FALSE
      ),
      upper = apply(
        draws,
        2L,
        stats::quantile,
        probs = 1 - alpha / 2,
        names = FALSE
      ),
      p_value = vapply(
        seq_along(types),
        function(j) {
          min(
            1,
            2 *
              min(sum(draws[, j] <= 0) + 1, sum(draws[, j] >= 0) + 1) /
              (b + 1)
          )
        },
        numeric(1)
      ),
      method = "bootstrap",
      lower_type = "percentile",
      upper_type = "percentile",
      stringsAsFactors = FALSE
    )
    attr(out, "draws") <- draws
    return(out)
  }
  cut <- stats::qchisq(level, 1)
  # Delta-method standard errors set the first step of each search.
  if (estimand == "ilr_pivot") {
    wald <- contrast_composition_groups(fit, "wald", level = level)
    wald <- wald[wald$estimand == "ilr_pivot", ]
    est <- stats::setNames(wald$estimate, types)
    se_delta <- (wald$upper - wald$lower) / (2 * z)
  } else if (!is.null(fit$vcov)) {
    g <- .num_jacobian(function(th) .contrast_of_theta(th, s), fit$par)
    se_delta <- sqrt(pmax(diag(g %*% fit$vcov %*% t(g)), 0))
  } else {
    se_delta <- rep(NA_real_, length(est))
  }
  pi0 <- fit$mean_composition["reference", ]
  rows <- lapply(seq_along(types), function(j) {
    s0 <- if (is.finite(se_delta[[j]]) && se_delta[[j]] > 0) {
      se_delta[[j]]
    } else {
      abs(est[[j]]) / 4
    }
    s0 <- max(s0, 1e-6)
    dev <- function(v, start = NULL) {
      pr <- .profile_contrast(fit, j, v, start, estimand)
      if (!is.finite(pr$loglik) && !is.null(start)) {
        pr <- .profile_contrast(fit, j, v, NULL, estimand)
      }
      list(dev = 2 * (fit$loglik - pr$loglik), par = pr$par)
    }
    at0 <- dev(0)
    # An end that reaches the feasible limit (pi_1j = pi_0j + v in (0, 1))
    # without crossing the cut-off is a boundary end: the profile is flat
    # towards a face of the simplex.
    find_end <- function(direction) {
      # The ILR pivot is unbounded.
      limit <- if (estimand == "ilr_pivot") {
        direction * Inf
      } else if (direction < 0) {
        -pi0[[j]]
      } else {
        1 - pi0[[j]]
      }
      v_in <- est[[j]]
      step <- s0
      start <- NULL
      halvings <- 0L
      for (k in seq_len(80L)) {
        dist <- abs(limit - v_in)
        if (dist < 1e-12) {
          return(list(value = v_in, type = "boundary"))
        }
        step <- min(step, 0.99 * dist)
        v_out <- v_in + direction * step
        r <- dev(v_out, start)
        if (!is.finite(r$dev)) {
          halvings <- halvings + 1L
          if (halvings > 30L) {
            return(list(value = v_in, type = "boundary"))
          }
          step <- step / 2
          next
        }
        if (r$dev > cut) {
          f <- function(v) {
            x <- dev(v, r$par)$dev
            if (is.finite(x)) x - cut else NA_real_
          }
          root <- tryCatch(
            stats::uniroot(f, sort(c(v_in, v_out)), tol = 1e-3 * step)$root,
            error = function(e) v_out
          )
          return(list(value = root, type = "profile"))
        }
        v_in <- v_out
        start <- r$par
        step <- step * 1.6
      }
      list(value = v_in, type = "boundary")
    }
    lo <- find_end(-1)
    hi <- find_end(1)
    data.frame(
      cell_type = types[[j]],
      estimand = estimand,
      estimate = unname(est[[j]]),
      lower = lo$value,
      upper = hi$value,
      p_value = if (is.finite(at0$dev)) {
        stats::pchisq(max(at0$dev, 0), 1, lower.tail = FALSE)
      } else {
        NA_real_
      },
      method = "profile",
      lower_type = lo$type,
      upper_type = hi$type,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

# Expected information of one bulk ----------------------------------------

#' Expected-information covariance of the single-cell composition
#'
#' @description
#' Expected Fisher information of the single-cell model
#' \eqn{\boldsymbol{y}\sim\mathcal{N}_G(c\tilde{\boldsymbol{\mu}}\boldsymbol{p},
#' \phi\boldsymbol{S}_W(\boldsymbol{p}))} at a composition
#' \eqn{\boldsymbol{p}}, with the two scales at their closed-form profile
#' values. The composition block is
#' \deqn{
#'   I_{p_jp_k}=\frac{c^2}{\phi}\tilde{\boldsymbol{\mu}}_{\cdot j}^{\top}
#'   \boldsymbol{W}\tilde{\boldsymbol{\mu}}_{\cdot k}
#'   +\frac12\operatorname{tr}(\boldsymbol{W}\boldsymbol{\Sigma}_{W,j}
#'   \boldsymbol{W}\boldsymbol{\Sigma}_{W,k}),
#'   \qquad\boldsymbol{W}=\boldsymbol{S}_W(\boldsymbol{p})^{-1},
#' }
#' the scale blocks are those of `vignette("02-2-single-cell-inference")`
#' (\eqn{I_{c\phi}=0}), and the Schur complement removing \eqn{(c,\phi)}
#' is pushed to the ILR transformation by
#' \eqn{\mathbf{J}_{\boldsymbol{\psi}}=\mathbf{S}(\boldsymbol{p})\mathbf{V}}.
#' [vcov_single_cell()] returns the observed counterpart (inverse of minus
#' the profile Hessian). The expected version needs an interior
#' composition: on a face \eqn{\mathbf{J}_{\boldsymbol{\psi}}} loses rank
#' and the information is singular.
#'
#' @inheritParams deconvolute_single_cell
#' @param p Composition on the open simplex, one entry per column of
#'   `mean_signature_matrix`.
#'
#' @return A list with `vcov_rho` (\eqn{(J-1)\times(J-1)}, ILR
#'   coordinates) and `vcov` (\eqn{J\times J}, delta method to
#'   \eqn{\boldsymbol{p}}, rank \eqn{J-1}).
#'
#' @family decovart_inference
#' @export
#' @examples
#' mu <- matrix(c(20, 40, 15, 2, 40, 20, 25, 5, 10, 30, 5, 30), nrow = 4)
#' colnames(mu) <- c("ct1", "ct2", "ct3")
#' sigma <- array(rep(diag(4), 3), dim = c(4, 4, 3))
#' y <- 50 * drop(mu %*% c(0.5, 0.3, 0.2)) + c(3, -2, 1, -1)
#' expected_vcov_single_cell(c(0.5, 0.3, 0.2), y, mu, sigma)$vcov_rho
expected_vcov_single_cell <- function(p, y, mean_signature_matrix, Sigma) {
  p <- as.numeric(p)
  if (any(p <= 0) || abs(sum(p) - 1) > 1e-8) {
    stop("`p` must lie on the open simplex.", call. = FALSE)
  }
  vr <- .expected_vcov_rho_single_cell(
    p,
    as.numeric(y),
    mean_signature_matrix,
    Sigma
  )
  jac <- (diag(p) - tcrossprod(p)) %*% helmert_basis(length(p))
  list(vcov_rho = vr, vcov = jac %*% vr %*% t(jac))
}

#' @noRd
.expected_vcov_rho_single_cell <- function(p, y, mean_signature_matrix, Sigma) {
  # Expected Fisher information of the single-cell model in (p, c, phi),
  # Schur complement removing (c, phi), pushed to rho by the ILR transformation.
  p <- as.numeric(p)
  j <- length(p)
  g <- length(y)
  scales <- .single_cell_scales_at_p(y, mean_signature_matrix, Sigma, p)
  cc <- scales$mean_scale
  phi <- scales$variance_scale
  W <- .mixture_factorisation(p, Sigma)$inverse
  mu <- as.matrix(mean_signature_matrix)
  m <- drop(mu %*% p)
  wmu <- W %*% mu
  a <- lapply(seq_len(j), function(k) W %*% Sigma[,, k])
  i_pp <- matrix(0, j, j)
  for (k in seq_len(j)) {
    for (l in k:j) {
      i_pp[k, l] <- i_pp[l, k] <- cc^2 /
        phi *
        sum(mu[, k] * wmu[, l]) +
        0.5 * sum(a[[k]] * t(a[[l]]))
    }
  }
  i_pc <- cc * drop(crossprod(mu, W %*% m)) / phi
  i_pphi <- vapply(a, function(x) sum(diag(x)), numeric(1)) / (2 * phi)
  i_eta <- diag(c(sum(m * drop(W %*% m)) / phi, g / (2 * phi^2)))
  i_peta <- cbind(i_pc, i_pphi)
  schur <- i_pp - i_peta %*% solve(i_eta, t(i_peta))
  V <- helmert_basis(j)
  jac <- (diag(p) - tcrossprod(p)) %*% V
  solve(crossprod(jac, schur %*% jac))
}
