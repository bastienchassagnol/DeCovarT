# Covariance factorisation and Newton driver shared by the purified-profile
# convolution (weights p_j^2) and the single-cell signature mixture
# (weights p_j).

#' Weighted sum of cell-type covariances
#'
#' \eqn{\sum_j w_j\boldsymbol{\Sigma}_j}, symmetrised. The purified-profile
#' convolution uses \eqn{w_j=p_j^2}, the single-cell signature mixture
#' \eqn{w_j=p_j}.
#'
#' @noRd
.mixture_covariance <- function(weights, Sigma) {
  stacked <- matrix(Sigma, ncol = length(weights))
  .symmetrise(matrix(
    stacked %*% as.numeric(weights),
    nrow(Sigma),
    dimnames = dimnames(Sigma)[1:2]
  ))
}

#' Symmetric part of a square matrix
#'
#' @noRd
.symmetrise <- function(x) {
  x <- as.matrix(x)
  (x + t(x)) / 2
}

#' Cholesky factorisation of a weighted covariance mixture
#'
#' Factorises the \eqn{G\times G} mixture and returns the matrix, its
#' upper Cholesky factor, the log-determinant and the precision. A
#' mixture that is not numerically positive definite is first completed
#' by the uniform spectral shift of [.ensure_spd()]. No result is cached:
#' an identity check on the \eqn{G\times G\times J} array costs about as
#' much as the factorisation itself.
#'
#' @noRd
.mixture_factorisation <- function(weights, Sigma) {
  mixture <- .mixture_covariance(weights, Sigma)
  chol_factor <- tryCatch(base::chol(mixture), error = function(e) NULL)
  if (is.null(chol_factor)) {
    mixture <- .ensure_spd(mixture)
    chol_factor <- base::chol(mixture)
  }
  list(
    matrix = mixture,
    chol = chol_factor,
    log_det = 2 * sum(log(diag(chol_factor))),
    inverse = chol2inv(chol_factor)
  )
}

#' Trust-region Newton ascent in ILR coordinates
#'
#' Maximises `objective` with [stats::nlminb()], which, given an analytic
#' Hessian, runs the PORT model/trust-region Newton routine: each step
#' maximises the quadratic model inside a ball whose radius adapts to the
#' agreement between predicted and actual increase. There is no line
#' search and no fixed step length.
#'
#' `abs.tol = 0` switches off PORT's absolute function test
#' \eqn{|f|<\mathrm{abs.tol}}, which is meaningful only for a nonnegative
#' objective; a negative log-likelihood can cross zero.
#'
#' @param z0 Start in ILR coordinates.
#' @param objective,gradient,hessian Functions of `z` returning the
#'   log-likelihood, its score and its Hessian (to be maximised). Without
#'   `hessian` (`NULL`), PORT updates a secant approximation that starts from
#'   the identity.
#' @param epsilon Relative function and step tolerances.
#' @param itmax Maximum number of Newton iterations.
#'
#' @return List with `par`, `loglik`, `convergence` (0 means one of the
#'   PORT convergence tests was met), `iterations` and `message`.
#'
#' @noRd
.newton_ilr <- function(z0, objective, gradient, hessian, epsilon, itmax) {
  fit <- stats::nlminb(
    start = z0,
    objective = function(z) -objective(z),
    gradient = function(z) -gradient(z),
    hessian = if (!is.null(hessian)) function(z) -hessian(z),
    control = list(
      iter.max = itmax,
      rel.tol = epsilon,
      x.tol = epsilon,
      xf.tol = epsilon,
      abs.tol = 0
    )
  )
  message <- if (is.null(fit$message)) "" else as.character(fit$message)
  if (!is.finite(fit$objective)) {
    warning(
      "Newton-Raphson did not return a finite objective; the start is kept.",
      call. = FALSE
    )
    return(list(
      par = z0,
      loglik = objective(z0),
      convergence = 1L,
      iterations = 0L,
      message = "non-finite objective"
    ))
  }
  list(
    par = fit$par,
    loglik = -fit$objective,
    convergence = as.integer(fit$convergence),
    iterations = as.integer(fit$iterations),
    message = message
  )
}

#' Marquardt-Levenberg ascent in ILR coordinates
#'
#' [marqLevAlg::marqLevAlg()] with its relative distance to the maximum
#' (RDM) stopping rule of Commenges et al. (2006). `marqLevAlg()` negates
#' `fn` and `gr` itself when `minimize = FALSE`, but passes `hess` through
#' unchanged: its Cholesky step and RDM routines (dsinv/dchole) assume a
#' positive-definite matrix at the optimum, so the Hessian of the
#' log-likelihood is negated here. Without that, dsinv() fails on every
#' iteration, the RDM never leaves its sentinel and the run always
#' exhausts `itmax`.
#'
#' @inheritParams .newton_ilr
#'
#' @return List with `par`, `loglik`, `convergence` (0 when the three
#'   criteria are met, otherwise `istop`), `istop`, `iterations`, `rdm` and
#'   `message`. Without a usable estimate, `par` is the start.
#'
#' @noRd
.marquardt_ilr <- function(z0, objective, gradient, hessian, epsilon, itmax) {
  # Send the console output of marqLevAlg to the null device.
  fit <- withr::with_output_sink(
    nullfile(),
    marqLevAlg::marqLevAlg(
      b = z0,
      fn = objective,
      gr = gradient,
      hess = function(z) -hessian(z),
      epsa = epsilon,
      epsb = epsilon,
      epsd = epsilon,
      minimize = FALSE,
      multipleTry = 1,
      maxiter = itmax
    )
  )
  usable <- !anyNA(fit$b)
  if (!usable) {
    warning(
      "marqLevAlg::marqLevAlg() returned no usable estimate (istop = ",
      fit$istop,
      "); falling back to the equi-balanced initial guess.",
      call. = FALSE
    )
  } else if (fit$istop != 1) {
    warning(
      "marqLevAlg::marqLevAlg() stopped without jointly satisfying the ",
      "three Commenges et al. (2006) convergence criteria (istop = ",
      fit$istop,
      ", rdm = ",
      signif(fit$rdm, 3),
      "); returning the last iterate.",
      call. = FALSE
    )
  }
  par <- if (usable) fit$b else z0
  list(
    par = par,
    loglik = objective(par),
    convergence = if (usable && fit$istop == 1) 0L else as.integer(fit$istop),
    istop = fit$istop,
    iterations = as.integer(fit$ni),
    rdm = fit$rdm,
    message = paste0("istop = ", fit$istop)
  )
}

#' L-BFGS-B on the closure of the non-negative orthant
#'
#' Maximises \eqn{\ell(\boldsymbol{p})} over the closed simplex through
#' \eqn{\boldsymbol{p}=\mathcal{C}(\boldsymbol{w})=\boldsymbol{w}/
#' \mathbf{1}^{\top}\boldsymbol{w}}, with the box \eqn{\boldsymbol{w}\ge0}.
#' Exact zeros sit on the lower bound. The gradient is
#' \eqn{(\boldsymbol{U}-(\boldsymbol{p}^{\top}\boldsymbol{U})\mathbf{1})/
#' \mathbf{1}^{\top}\boldsymbol{w}}, so a Karush--Kuhn--Tucker point of the
#' box is one of the simplex: unlike stick-breaking, no direction dies on a
#' face. The objective is flat along \eqn{\boldsymbol{w}}, which the
#' gradient never follows.
#'
#' @param p0 Start on the simplex.
#' @param loglik,score Functions of the composition \eqn{\boldsymbol{p}}.
#' @param epsilon Relative reduction of the log-likelihood at which the
#'   solver stops (`factr = epsilon / .Machine$double.eps`).
#' @param itmax Maximum number of iterations.
#'
#' @return A list with `par` (the composition), `loglik`, `convergence`,
#'   `iterations` and `message`.
#'
#' @noRd
.lbfgsb_closure <- function(p0, loglik, score, epsilon, itmax) {
  # A trial point can make the covariance factorisation fail or a profile
  # scale non-positive; a finite penalty rejects it instead of aborting
  # optim(), which needs finite values.
  objective <- function(w) {
    value <- tryCatch(loglik(w / sum(w)), error = function(e) -Inf)
    if (is.finite(value)) value else -1e12
  }
  gradient <- function(w) {
    total <- sum(w)
    p <- w / total
    u <- tryCatch(score(p), error = function(e) rep(0, length(p)))
    (u - sum(u * p)) / total
  }
  fit <- stats::optim(
    par = p0,
    fn = objective,
    gr = gradient,
    method = "L-BFGS-B",
    lower = 0,
    upper = Inf,
    control = list(
      fnscale = -1,
      maxit = itmax,
      factr = epsilon / .Machine$double.eps
    )
  )
  list(
    par = fit$par / sum(fit$par),
    loglik = fit$value,
    convergence = as.integer(fit$convergence),
    iterations = as.integer(fit$counts[["function"]]),
    message = if (is.null(fit$message)) "" else as.character(fit$message)
  )
}

#' Maximum likelihood on a face of the simplex
#'
#' Coordinates in `fixed` are substituted, so an exact zero is
#' representable; the free block is \eqn{(1-\sum\mathrm{fixed})
#' \boldsymbol{\psi}(\boldsymbol{z})} on the ILR transformation of the free face.
#' That block is fitted by [.newton_ilr()] from its barycentre, with the
#' score and Hessian in the full composition pulled back by the chain
#' rule. The trust region keeps the first step bounded: a quasi-Newton
#' step scaled by a large pooled score can otherwise jump to a vertex,
#' where the likelihood is flat, and stop there.
#'
#' @param nms Cell-type names, length \eqn{J}.
#' @param fixed Named ratios held fixed, or `NULL`.
#' @param loglik,score,hessian Functions of the full composition
#'   \eqn{\boldsymbol{p}} (length \eqn{J}) returning the log-likelihood,
#'   its gradient and its Hessian.
#' @param epsilon,itmax Passed to [.newton_ilr()].
#' @param start `NULL`, or a list with a composition `p` close to the
#'   maximum, and the `score` and `hessian` there.
#'
#' @return A list with `coefficients`, `loglik`, `fixed` and
#'   `convergence` (`code`, `iterations`, `message`, `rdm`).
#'
#' @noRd
.fit_on_face <- function(
  nms,
  fixed,
  loglik,
  score,
  hessian,
  epsilon,
  itmax,
  start = NULL
) {
  n_celltypes <- length(nms)
  idx <- match(names(fixed), nms)
  if (length(fixed) > 0L && (is.null(names(fixed)) || anyNA(idx))) {
    stop(
      "`fixed` must be named by columns of `mean_signature_matrix`.",
      call. = FALSE
    )
  }
  fixed_value <- as.numeric(fixed)
  if (
    length(fixed_value) > 0L &&
      (any(!is.finite(fixed_value)) ||
        any(fixed_value < 0) ||
        sum(fixed_value) > 1 + 1e-12)
  ) {
    stop(
      "`fixed` must hold non-negative ratios summing to at most 1.",
      call. = FALSE
    )
  }
  free <- setdiff(seq_len(n_celltypes), idx)
  remaining <- max(0, 1 - sum(fixed_value))
  assemble <- function(z) {
    p <- numeric(n_celltypes)
    p[idx] <- fixed_value
    if (length(free) == 1L) {
      p[free] <- remaining
    } else if (length(free) > 1L && remaining > 0) {
      p[free] <- remaining * isometric_logistic(z)
    }
    stats::setNames(p, nms)
  }
  result <- function(p, value, convergence) {
    list(
      coefficients = p,
      loglik = value,
      fixed = stats::setNames(fixed_value, nms[idx]),
      convergence = convergence
    )
  }
  if (length(free) <= 1L || remaining <= 0) {
    p_hat <- assemble(numeric(0))
    return(result(
      p_hat,
      loglik(p_hat),
      list(
        code = 0L,
        iterations = 0L,
        message = "closed form",
        rdm = NA_real_
      )
    ))
  }
  # Floor a warm start off the faces: the ILR score vanishes there.
  z_start <- if (is.null(start)) {
    rep(0, length(free) - 1L)
  } else {
    warm <- pmax(as.numeric(start$p)[free], 1e-3)
    isometric_log_ratio(warm / sum(warm))
  }
  objective <- function(z) loglik(assemble(z))
  gradient <- function(z) {
    .ilr_gradient(z, remaining * score(assemble(z))[free])
  }
  curvature <- function(z, at) {
    .ilr_hessian(
      z,
      remaining * at$score[free],
      remaining^2 * at$hessian[free, free, drop = FALSE]
    )
  }
  # Where the curvature of a warm start is the identity, a quasi-Newton fit
  # needs no Hessian, the costly part of an iteration. Newton is the fallback.
  whitening <- if (!is.null(start)) {
    tryCatch(
      backsolve(chol(-curvature(z_start, start)), diag(length(z_start))),
      error = function(e) NULL
    )
  }
  fit <- NULL
  if (!is.null(whitening)) {
    to_z <- function(u) z_start + drop(whitening %*% u)
    fit <- .newton_ilr(
      numeric(length(z_start)),
      objective = function(u) objective(to_z(u)),
      gradient = function(u) drop(crossprod(whitening, gradient(to_z(u)))),
      hessian = NULL,
      epsilon = epsilon / 100,
      itmax = itmax
    )
    fit$par <- to_z(fit$par)
  }
  if (is.null(fit) || fit$convergence != 0L) {
    fit <- .newton_ilr(
      z_start,
      objective = objective,
      gradient = gradient,
      hessian = function(z) {
        p <- assemble(z)
        curvature(z, list(score = score(p), hessian = hessian(p)))
      },
      epsilon = epsilon,
      itmax = itmax
    )
  }
  result(
    assemble(fit$par),
    fit$loglik,
    list(
      code = fit$convergence,
      iterations = fit$iterations,
      message = fit$message,
      rdm = NA_real_
    )
  )
}

#' Maximum likelihood on a slice of the simplex where a contrast is fixed
#'
#' Maximises `loglik` over \eqn{\{\boldsymbol{p}\ge 0,\
#' \mathbf{1}^\top\boldsymbol{p}=1,\ \boldsymbol{u}^\top\boldsymbol{p}=c\}}
#' (ledger V63). The slice is \eqn{\boldsymbol{p}_0+N\boldsymbol{z}}, with
#' \eqn{N} an orthonormal basis of the complement of
#' \eqn{\mathrm{span}\{\mathbf{1},\boldsymbol{u}\}} (V63a) and
#' \eqn{\boldsymbol{p}_0} a strictly positive point of the slice: mass
#' \eqn{\alpha} spread evenly on \eqn{\{u_j>c\}}, \eqn{\beta} on
#' \eqn{\{u_j<c\}} and \eqn{\gamma=|U_0|/J} on \eqn{\{u_j=c\}} (V63b).
#' [stats::constrOptim()] keeps \eqn{\boldsymbol{p}_0+N\boldsymbol{z}\ge 0};
#' a zero reduced score \eqn{N^\top\nabla\ell} is the Lagrange condition of
#' the constrained problem (V63d). At \eqn{c=\min_j u_j} or
#' \eqn{\max_j u_j} (V63c) only the coordinates with \eqn{u_j=c} can be
#' positive, and the fit is [.fit_on_face()] with the others at zero.
#'
#' @param nms Cell-type names, length \eqn{J}.
#' @param u Contrast weights, length \eqn{J}, not all equal.
#' @param value The fixed value \eqn{c} of \eqn{\boldsymbol{u}^\top\boldsymbol{p}}.
#' @param loglik,score,hessian As in [.fit_on_face()].
#' @param epsilon,itmax Convergence tolerance and iteration cap.
#'
#' @return A list with `coefficients`, `loglik`, `contrast` and
#'   `convergence` (`code`, `iterations`, `message`, `rdm`).
#'
#' @noRd
.fit_on_contrast <- function(
  nms,
  u,
  value,
  loglik,
  score,
  hessian,
  epsilon,
  itmax
) {
  n_celltypes <- length(nms)
  tol <- 1e-12 * max(1, abs(u))
  upper <- which(u > value + tol)
  lower <- which(u < value - tol)
  level <- setdiff(seq_len(n_celltypes), c(upper, lower))
  result <- function(p, convergence) {
    p <- stats::setNames(pmax(p, 0) / sum(pmax(p, 0)), nms)
    list(
      coefficients = p,
      loglik = loglik(p),
      contrast = value,
      convergence = convergence
    )
  }
  if (length(upper) == 0L || length(lower) == 0L) {
    if (length(level) == 0L) {
      stop("`value` lies outside the range of the contrast.", call. = FALSE)
    }
    zeros <- setdiff(seq_len(n_celltypes), level)
    fit <- .fit_on_face(
      nms,
      stats::setNames(rep(0, length(zeros)), nms[zeros]),
      loglik,
      score,
      hessian,
      epsilon,
      itmax
    )
    return(result(fit$coefficients, fit$convergence))
  }
  gamma <- if (length(level) > 0L) length(level) / n_celltypes else 0
  mean_upper <- mean(u[upper])
  mean_lower <- mean(u[lower])
  alpha <- (1 - gamma) * (value - mean_lower) / (mean_upper - mean_lower)
  beta <- (1 - gamma) * (mean_upper - value) / (mean_upper - mean_lower)
  p0 <- numeric(n_celltypes)
  p0[upper] <- alpha / length(upper)
  p0[lower] <- beta / length(lower)
  p0[level] <- gamma / max(1L, length(level))
  if (n_celltypes == 2L) {
    return(result(
      p0,
      list(code = 0L, iterations = 0L, message = "closed form", rdm = NA_real_)
    ))
  }
  basis <- qr.Q(qr(cbind(1, u)), complete = TRUE)[, -(1:2), drop = FALSE]
  objective <- function(z) {
    ll <- loglik(p0 + drop(basis %*% z))
    if (is.finite(ll)) -ll else .Machine$double.xmax
  }
  gradient <- function(z) -drop(crossprod(basis, score(p0 + drop(basis %*% z))))
  # shortcut: the log barrier biases a boundary maximum by about mu;
  # 1e-9 keeps the deviance error far below the root tolerance.
  fit <- stats::constrOptim(
    theta = rep(0, ncol(basis)),
    f = objective,
    grad = gradient,
    ui = basis,
    ci = -p0,
    mu = 1e-9,
    method = "BFGS",
    outer.iterations = itmax,
    outer.eps = epsilon,
    control = list(maxit = 500L, reltol = epsilon)
  )
  out <- result(
    p0 + drop(basis %*% fit$par),
    list(
      code = as.integer(fit$convergence),
      iterations = as.integer(fit$outer.iterations),
      message = if (is.null(fit$message)) "" else as.character(fit$message),
      rdm = NA_real_
    )
  )
  # The barrier stalls BFGS next to a face: refit with the near-zero
  # coordinates at exactly zero and keep the better of the two maxima.
  zero <- which(out$coefficients < 1e-4)
  keep <- setdiff(seq_len(n_celltypes), zero)
  if (length(zero) == 0L || length(keep) < 2L) {
    return(out)
  }
  embed <- function(q) {
    p <- numeric(n_celltypes)
    p[keep] <- q
    p
  }
  reduced <- tryCatch(
    if (diff(range(u[keep])) <= tol) {
      .fit_on_face(
        nms,
        stats::setNames(rep(0, length(zero)), nms[zero]),
        loglik,
        score,
        hessian,
        epsilon,
        itmax
      )
    } else {
      .fit_on_contrast(
        nms[keep],
        u[keep],
        value,
        function(q) loglik(embed(q)),
        function(q) score(embed(q))[keep],
        function(q) hessian(embed(q))[keep, keep, drop = FALSE],
        epsilon,
        itmax
      )
    },
    error = function(e) NULL
  )
  if (
    is.null(reduced) ||
      abs(sum(u[keep] * reduced$coefficients[nms[keep]]) - value) > 1e-8 ||
      !(reduced$loglik > out$loglik)
  ) {
    return(out)
  }
  result(embed(reduced$coefficients[nms[keep]]), reduced$convergence)
}
