# Intervals for the single-cell mixture. The composition interval uses the
# profile log-likelihood (the Schur complement that removes c and phi).
# The two scales use the other Schur complement. The default map from
# the ILR coordinate to the simplex is the same inverse ILR transformation as
# confint_population(). Higher-order and sandwich corrections for a
# plug-in covariance are not implemented.
# See vignette("01-2-population-inference") and
# vignette("02-1-single-cell-generative-optimisation") and
# vignette("02-2-single-cell-inference").

#' Maximum likelihood on a face of the single-cell model
#'
#' @description
#' Profiles the two technical scales out. Without `fixed`, this is
#' [deconvolute_single_cell()] with `optimiser = "newton"`, started from the
#' L-BFGS-B estimate, so that both fits of a likelihood ratio use the same
#' solver. With `fixed`, the free
#' block is an ILR transformation of the remaining face, so a coordinate can
#' be held at zero, and it is fitted by Newton-Raphson on the profile
#' log-likelihood with the PORT trust region of [stats::nlminb()], as
#' [restricted_mle_population()].
#'
#' With `mean_scale` and `variance_scale`, the scales are known and held
#' at those values under both the full and the restricted fit, so the
#' model needs only \eqn{G\ge J} genes.
#'
#' @inheritParams deconvolute_single_cell
#' @param fixed Named ratios held fixed, as in [restricted_mle_population()].
#'
#' @return A list with `coefficients` (the fitted composition), `loglik`,
#'   `fixed` and `convergence`.
#'
#' @keywords internal
#' @family decovart_inference
#' @export
#' @examples
#' mu <- matrix(c(2, 0.2, 0.2, 2, 0.2, 3, 0.2, 3), nrow = 4)
#' colnames(mu) <- c("ct1", "ct2")
#' sigma <- array(rep(diag(0.05, 4), 2), c(4, 4, 2))
#' y <- 20 * drop(mu %*% c(0.7, 0.3)) + c(0.3, -0.2, 0.1, -0.1)
#' restricted_mle_single_cell(y, mu, sigma, fixed = c(ct2 = 0.3))$loglik
restricted_mle_single_cell <- function(
  y,
  mean_signature_matrix,
  Sigma,
  fixed = NULL,
  epsilon = 1e-8,
  itmax = 100L,
  mean_scale = NULL,
  variance_scale = NULL
) {
  known <- !is.null(mean_scale) && !is.null(variance_scale)
  checked <- .check_single_cell_inputs(
    y,
    mean_signature_matrix,
    Sigma,
    scales_known = known
  )
  y <- checked$y
  mean_signature_matrix <- checked$mean
  nms <- colnames(mean_signature_matrix)
  if (is.null(nms)) {
    nms <- paste0("ct", seq_len(checked$n_types))
    colnames(mean_signature_matrix) <- nms
  }
  if (length(fixed) == 0L) {
    fit <- deconvolute_single_cell(
      y,
      mean_signature_matrix,
      Sigma,
      epsilon = epsilon,
      itmax = itmax,
      profile = TRUE,
      initial_p = "lbfgsb",
      mean_scale = mean_scale,
      variance_scale = variance_scale,
      optimiser = "newton"
    )
    return(list(
      coefficients = stats::setNames(fit$composition, nms),
      loglik = fit$loglik,
      fixed = stats::setNames(numeric(0), character(0)),
      convergence = list(
        code = fit$convergence,
        iterations = fit$iterations,
        message = fit$message,
        rdm = NA_real_
      )
    ))
  }
  objective <- .single_cell_objective(
    y,
    mean_signature_matrix,
    Sigma,
    mean_scale,
    variance_scale
  )
  .fit_on_face(
    nms,
    fixed,
    loglik = objective$loglik,
    score = objective$score,
    hessian = objective$hessian,
    epsilon = epsilon,
    itmax = itmax
  )
}

#' Log-likelihood, score and Hessian of the single-cell model in p
#'
#' With both scales given they are held fixed; otherwise they are
#' concentrated out at every composition (profile log-likelihood).
#'
#' @noRd
.single_cell_objective <- function(
  y,
  mean_signature_matrix,
  Sigma,
  mean_scale = NULL,
  variance_scale = NULL
) {
  known <- !is.null(mean_scale) && !is.null(variance_scale)
  if (known) {
    mean_scale <- .positive_scalar(mean_scale, "mean_scale")
    variance_scale <- .positive_scalar(variance_scale, "variance_scale")
  }
  evaluator <- .single_cell_evaluator(
    y,
    mean_signature_matrix,
    Sigma,
    mean_scale = if (known) mean_scale,
    variance_scale = if (known) variance_scale
  )
  hessian <- function(p) {
    if (known) {
      return(hessian_loglik_single_cell(
        p,
        y,
        mean_signature_matrix,
        Sigma,
        mean_scale,
        variance_scale
      ))
    }
    scales <- .single_cell_scales_at_p(y, mean_signature_matrix, Sigma, p)
    .profile_hessian_single_cell(
      p,
      y,
      mean_signature_matrix,
      Sigma,
      scales$mean_scale,
      scales$variance_scale
    )
  }
  c(evaluator, list(hessian = hessian))
}

#' Small-sample calibration of the single-cell intervals
#'
#' `"ml"` keeps the maximum-likelihood variance scale and normal
#' quantiles. `"reml"` counts the \eqn{J} mean parameters (the scale
#' \eqn{c} and \eqn{J-1} composition coordinates): the residual degrees
#' of freedom are \eqn{\nu=G-J}, the covariances are inflated by
#' \eqn{G/\nu} (the REML divisor of \eqn{\hat\phi}), and quantiles come from
#' \eqn{t_{\nu}}, as in a linear model with unknown variance.
#'
#' @noRd
.single_cell_calibration <- function(variance, n_genes, n_types) {
  if (identical(variance, "reml")) {
    df <- n_genes - n_types
    list(variance = "reml", df = df, inflation = n_genes / df)
  } else {
    list(variance = "ml", df = Inf, inflation = 1)
  }
}

#' Platform scale and number of cells from the two fitted scales
#'
#' \eqn{c=a\,n} and \eqn{\phi=a^{2}n} give \eqn{a=\phi/c} and
#' \eqn{n=c^{2}/\phi}; \eqn{n} is a number of cells only when \eqn{a} is
#' known. Rows `platform_scale_a` and `cell_count_n` are appended to a
#' vector or to a matrix with rows `mean_scale` and `variance_scale`.
#' @noRd
.derived_scales <- function(scales) {
  if (is.null(dim(scales))) {
    return(c(
      scales,
      platform_scale_a = scales[["variance_scale"]] / scales[["mean_scale"]],
      cell_count_n = scales[["mean_scale"]]^2 / scales[["variance_scale"]]
    ))
  }
  rbind(
    scales,
    platform_scale_a = scales["variance_scale", ] / scales["mean_scale", ],
    cell_count_n = scales["mean_scale", ]^2 / scales["variance_scale", ]
  )
}

#' @noRd
.nuisance_intervals <- function(uncertainty, level, calibration, n_genes) {
  estimate <- c(
    mean_scale = uncertainty$mean_scale,
    variance_scale = uncertainty$variance_scale
  )
  vcov <- as.matrix(uncertainty$vcov_nuisance) * calibration$inflation
  se <- sqrt(pmax(diag(vcov), 0))
  names(se) <- names(estimate)
  df <- calibration$df
  interval_wald <- .wald_bounds(estimate, se, level, df = df)
  log_estimate <- log(estimate)
  names(log_estimate) <- names(estimate)
  interval <- exp(.wald_bounds(log_estimate, se / estimate, level, df = df))
  if (is.finite(df)) {
    # G phi_hat / phi ~ chi^2_df, the exact interval of a linear model.
    alpha <- (1 - level) / 2
    interval["variance_scale", ] <- n_genes *
      estimate[["variance_scale"]] /
      stats::qchisq(c(1 - alpha, alpha), df = df)
  }
  rownames(interval) <- names(estimate)
  # log a = log phi - log c and log n = 2 log c - log phi: delta method on
  # the log scale, so both bounds stay positive.
  log_vcov <- vcov / tcrossprod(estimate)
  contrasts <- rbind(
    platform_scale_a = c(-1, 1),
    cell_count_n = c(2, -1)
  )
  derived <- .derived_scales(estimate)[rownames(contrasts)]
  derived_se <- sqrt(pmax(
    rowSums((contrasts %*% log_vcov) * contrasts),
    0
  ))
  interval <- rbind(
    interval,
    exp(.wald_bounds(log(derived), derived_se, level, df = df))
  )
  estimate <- c(estimate, derived)
  list(
    estimate = estimate,
    vcov = vcov,
    interval = interval,
    interval_wald = interval_wald
  )
}

#' @noRd
.composition_intervals <- function(
  composition,
  y,
  mean_signature_matrix,
  Sigma,
  level,
  how,
  n_draws,
  seed,
  calibration,
  mean_scale = NULL,
  variance_scale = NULL
) {
  uncertainty <- vcov_single_cell(
    composition,
    y,
    mean_signature_matrix,
    Sigma,
    mean_scale = mean_scale,
    variance_scale = variance_scale,
    scales_known = !is.null(mean_scale),
    warn = FALSE
  )
  uncertainty$vcov_rho <- uncertainty$vcov_rho * calibration$inflation
  uncertainty$vcov <- uncertainty$vcov * calibration$inflation
  nuisance <- .nuisance_intervals(
    uncertainty,
    level,
    calibration,
    n_genes = length(y)
  )
  if (anyNA(uncertainty$vcov_rho)) {
    interval <- .empty_proportion_interval(composition, level)
    mapped <- list(
      interval = interval,
      rho = uncertainty$rho,
      rho_interval = NULL,
      mapping = NA_character_,
      n_draws = NA_integer_
    )
  } else if (identical(how, "ilr")) {
    mapped <- .map_wald_rho(
      rho = uncertainty$rho,
      vcov_rho = uncertainty$vcov_rho,
      p_names = names(composition),
      level = level,
      n_draws = n_draws,
      seed = seed,
      df = calibration$df
    )
  } else {
    se <- sqrt(pmax(diag(uncertainty$vcov), 0))
    names(se) <- names(composition)
    mapped <- list(
      interval = .wald_bounds(composition, se, level, df = calibration$df),
      rho = uncertainty$rho,
      rho_interval = NULL,
      mapping = "delta",
      n_draws = NA_integer_
    )
  }
  list(
    estimate = composition,
    interval = mapped$interval,
    rho = mapped$rho,
    rho_interval = mapped$rho_interval,
    vcov = uncertainty$vcov,
    vcov_rho = uncertainty$vcov_rho,
    mapping = mapped$mapping,
    n_draws = mapped$n_draws,
    variance = calibration$variance,
    df = calibration$df,
    nuisance = nuisance
  )
}

# Profile intervals and likelihood-ratio tests ----------------------------

#' Profile-likelihood intervals for one single-cell bulk sample
#'
#' @description
#' Inverts the likelihood-ratio test for one coordinate of the profile
#' log-likelihood. The two scales are concentrated out at every trial
#' value. An endpoint that lands on a face is not a Wilks interval;
#' use [lrt_single_cell()] for a boundary null.
#'
#' @inheritParams restricted_mle_single_cell
#' @param level Confidence level.
#' @param celltypes Cell types to profile. Defaults to every column.
#' @param variance `"ml"` (default) uses the \eqn{\chi^2_1} cut-off.
#'   `"reml"` uses \eqn{G\log\{1+F_{1,\nu;1-\alpha}/\nu\}} with
#'   \eqn{\nu=G-J}, the exact cut-off of the profile likelihood ratio
#'   when a variance scale is profiled out of a linear model. Ignored
#'   when the scales are known.
#' @param mean_scale,variance_scale Optional known scales, as in
#'   [restricted_mle_single_cell()]; the interval then inverts the
#'   likelihood ratio at those scales with the \eqn{\chi^2_1} cut-off.
#' @param contrast Optional linear contrasts \eqn{\boldsymbol{u}^\top
#'   \boldsymbol{p}} to profile instead of the coordinates: a numeric
#'   vector of length \eqn{J} or a matrix with one row per contrast and
#'   one column per cell type. Each row must vary across cell types. The
#'   restricted fit holds \eqn{\boldsymbol{u}^\top\boldsymbol{p}} fixed on
#'   the simplex, and the profile search runs over
#'   \eqn{[\min_j u_j, \max_j u_j]}. `celltypes` is then ignored.
#'
#' @return A matrix with columns `estimate`, `lower` and `upper`, one row
#'   per cell type, or per row of `contrast` when given.
#'
#' @seealso [confint_single_cell()], [lrt_single_cell()]
#' @family decovart_inference
#' @export
#' @examples
#' mu <- matrix(c(2, 0.2, 0.2, 2, 0.2, 3, 0.2, 3), nrow = 4)
#' colnames(mu) <- c("ct1", "ct2")
#' sigma <- array(rep(diag(0.05, 4), 2), c(4, 4, 2))
#' y <- 20 * drop(mu %*% c(0.7, 0.3)) + c(0.3, -0.2, 0.1, -0.1)
#' confint_profile_single_cell(y, mu, sigma)
confint_profile_single_cell <- function(
  y,
  mean_signature_matrix,
  Sigma,
  level = 0.95,
  celltypes = colnames(mean_signature_matrix),
  variance = c("ml", "reml"),
  epsilon = 1e-8,
  itmax = 100L,
  mean_scale = NULL,
  variance_scale = NULL,
  contrast = NULL
) {
  level <- .check_level(level)
  variance <- match.arg(variance)
  if (!is.null(mean_scale)) {
    variance <- "ml"
  }
  if (!is.null(contrast)) {
    contrast <- .check_contrast(
      contrast,
      ncol(as.matrix(mean_signature_matrix))
    )
  } else if (is.null(celltypes)) {
    stop("`mean_signature_matrix` needs column names.", call. = FALSE)
  }
  full <- restricted_mle_single_cell(
    y,
    mean_signature_matrix,
    Sigma,
    epsilon = epsilon,
    itmax = itmax,
    mean_scale = mean_scale,
    variance_scale = variance_scale
  )
  n_genes <- length(y)
  df <- n_genes - ncol(mean_signature_matrix)
  # With phi profiled out, 2 * log LR = G log(1 + F / df) for an F(1, df)
  # statistic in a linear model; "reml" uses that exact cut-off.
  cutoff <- if (identical(variance, "reml")) {
    n_genes * log1p(stats::qf(level, 1, df) / df)
  } else {
    stats::qchisq(level, df = 1L)
  }
  checked <- .check_single_cell_inputs(
    y,
    mean_signature_matrix,
    Sigma,
    scales_known = !is.null(mean_scale) && !is.null(variance_scale)
  )
  objective <- .single_cell_objective(
    checked$y,
    checked$mean,
    Sigma,
    mean_scale,
    variance_scale
  )
  nms <- names(full$coefficients)
  if (!is.null(contrast)) {
    intervals <- vapply(
      seq_len(nrow(contrast)),
      function(k) {
        u <- contrast[k, ]
        estimate <- sum(u * full$coefficients)
        deviance <- function(value) {
          restricted <- .fit_on_contrast(
            nms,
            u,
            value,
            objective$loglik,
            objective$score,
            objective$hessian,
            epsilon,
            itmax
          )
          2 * (full$loglik - restricted$loglik) - cutoff
        }
        c(
          estimate = estimate,
          lower = .profile_root(deviance, estimate = estimate, face = min(u)),
          upper = .profile_root(deviance, estimate = estimate, face = max(u))
        )
      },
      numeric(3)
    )
    colnames(intervals) <- rownames(contrast)
    return(t(intervals))
  }
  # Every restricted fit starts from the full estimate, with its curvature.
  start <- list(
    p = full$coefficients,
    score = objective$score(full$coefficients),
    hessian = objective$hessian(full$coefficients)
  )
  basis <- helmert_basis(length(nms))
  variance_p <- tryCatch(
    basis %*% solve(-crossprod(basis, start$hessian %*% basis), t(basis)),
    error = function(e) diag(NA_real_, length(nms))
  )
  half_width <- sqrt(cutoff * pmax(diag(variance_p), 0))
  names(half_width) <- nms
  intervals <- vapply(
    celltypes,
    function(celltype) {
      p_hat <- full$coefficients[[celltype]]
      deviance <- function(value) {
        restricted <- .fit_on_face(
          nms,
          fixed = stats::setNames(value, celltype),
          loglik = objective$loglik,
          score = objective$score,
          hessian = objective$hessian,
          epsilon = epsilon,
          itmax = itmax,
          start = start
        )
        2 * (full$loglik - restricted$loglik) - cutoff
      }
      step <- half_width[[celltype]]
      c(
        estimate = p_hat,
        lower = .profile_root(deviance, p_hat, face = 0, step = step),
        upper = .profile_root(deviance, p_hat, face = 1, step = step)
      )
    },
    numeric(3)
  )
  t(intervals)
}

#' @noRd
.check_contrast <- function(contrast, n_types) {
  if (is.null(dim(contrast))) {
    contrast <- matrix(contrast, nrow = 1L, dimnames = list("contrast", NULL))
  }
  if (
    !is.numeric(contrast) ||
      ncol(contrast) != n_types ||
      any(!is.finite(contrast))
  ) {
    stop(
      "`contrast` must be a finite numeric matrix with one column per ",
      "cell type.",
      call. = FALSE
    )
  }
  if (any(apply(contrast, 1L, function(u) diff(range(u)) <= 0))) {
    stop("Each row of `contrast` must vary across cell types.", call. = FALSE)
  }
  if (is.null(rownames(contrast))) {
    rownames(contrast) <- paste0("contrast", seq_len(nrow(contrast)))
  }
  contrast
}

#' Likelihood-ratio test for one single-cell composition
#'
#' @description
#' Compares the profiled maximum with the maximum on `fixed`
#' (passed as `null_value`). An interior null uses Wilks'
#' chi-square. A null on a face uses the chi-bar-square mixture of
#' [chi_bar_square_pvalue()]. The two technical scales are profiled
#' out under both hypotheses, so the degrees of freedom count
#' composition constraints only.
#'
#' @inheritParams restricted_mle_single_cell
#' @param null_value Named hypothesised ratios.
#' @param n_boundary,boundary_tol As in [lrt_population()].
#' @param mean_scale,variance_scale Optional known scales, held under both
#'   hypotheses (see [restricted_mle_single_cell()]).
#'
#' @return A one-row data frame, as for [lrt_population()].
#'
#' @seealso [confint_profile_single_cell()], [lrt_population()]
#' @family decovart_inference
#' @export
#' @examples
#' mu <- matrix(c(2, 0.2, 0.2, 2, 0.2, 3, 0.2, 3), nrow = 4)
#' colnames(mu) <- c("ct1", "ct2")
#' sigma <- array(rep(diag(0.05, 4), 2), c(4, 4, 2))
#' y <- 20 * drop(mu %*% c(1, 0)) + c(0.2, -0.1, 0.05, 0.05)
#' lrt_single_cell(y, mu, sigma, null_value = c(ct2 = 0))
lrt_single_cell <- function(
  y,
  mean_signature_matrix,
  Sigma,
  null_value,
  n_boundary = NULL,
  boundary_tol = 1e-6,
  epsilon = 1e-8,
  itmax = 100L,
  mean_scale = NULL,
  variance_scale = NULL
) {
  full <- restricted_mle_single_cell(
    y,
    mean_signature_matrix,
    Sigma,
    epsilon = epsilon,
    itmax = itmax,
    mean_scale = mean_scale,
    variance_scale = variance_scale
  )
  null <- restricted_mle_single_cell(
    y,
    mean_signature_matrix,
    Sigma,
    fixed = null_value,
    epsilon = epsilon,
    itmax = itmax,
    mean_scale = mean_scale,
    variance_scale = variance_scale
  )
  loglik_full <- max(full$loglik, null$loglik)
  statistic <- 2 * (loglik_full - null$loglik)
  counts <- .null_constraint_counts(
    null_value,
    ncol(mean_signature_matrix),
    boundary_tol
  )
  if (!is.null(n_boundary)) {
    counts$df_interior <- counts$n_constraints - as.integer(n_boundary)
    counts$n_boundary <- as.integer(n_boundary)
  }
  n_boundary <- counts$n_boundary
  df_interior <- counts$df_interior
  data.frame(
    statistic = statistic,
    n_boundary = n_boundary,
    df_interior = df_interior,
    p_value = chi_bar_square_pvalue(
      statistic,
      n_boundary = n_boundary,
      df_interior = df_interior
    ),
    loglik_full = loglik_full,
    loglik_null = null$loglik,
    calibration = if (n_boundary > 0L) {
      "chi-bar-square (Self-Liang)"
    } else {
      "chi-square (Wilks)"
    },
    row.names = toString(names(null_value)),
    stringsAsFactors = FALSE
  )
}

# Firth penalty on the profile ---------------------------------------------

#' @noRd
.jeffreys_penalty_single_cell <- function(z, hessian) {
  h <- tryCatch(hessian(z), error = function(e) NULL)
  if (is.null(h)) {
    return(-Inf)
  }
  ev <- eigen(-.symmetrise(h), symmetric = TRUE, only.values = TRUE)$values
  if (any(!is.finite(ev)) || min(ev) <= 1e-8) {
    return(-Inf)
  }
  0.5 * sum(log(ev))
}

#' Firth fit of one single-cell bulk sample
#'
#' @description
#' Maximises the profile log-likelihood plus half the log determinant
#' of the observed profile information. The penalty uses the negative
#' profile Hessian, not an expected Fisher matrix. Scales stay
#' concentrated out, so the penalty does not add a third free scale.
#' With `mean_scale` and `variance_scale` the scales are known instead:
#' the log-likelihood and the penalty are those of the fixed-scale model.
#'
#' @inheritParams deconvolute_single_cell
#'
#' @return A list with `coefficients`, `rho`, `loglik`, `penalty`,
#'   `penalised_loglik`, `mean_scale`, `variance_scale` and `convergence`.
#'
#' @seealso [confint_single_cell()], [fit_firth_population()]
#' @family decovart_inference
#' @export
#' @examples
#' mu <- matrix(c(2, 0.2, 0.2, 2, 0.2, 3, 0.2, 3), nrow = 4)
#' colnames(mu) <- c("ct1", "ct2")
#' sigma <- array(rep(diag(0.05, 4), 2), c(4, 4, 2))
#' y <- 20 * drop(mu %*% c(0.7, 0.3)) + c(0.3, -0.2, 0.1, -0.1)
#' fit_firth_single_cell(y, mu, sigma)$coefficients
fit_firth_single_cell <- function(
  y,
  mean_signature_matrix,
  Sigma,
  epsilon = 1e-8,
  itmax = 80L,
  mean_scale = NULL,
  variance_scale = NULL
) {
  known <- !is.null(mean_scale) && !is.null(variance_scale)
  start <- deconvolute_single_cell(
    y,
    mean_signature_matrix,
    Sigma,
    epsilon = epsilon,
    itmax = itmax,
    profile = TRUE,
    mean_scale = mean_scale,
    variance_scale = variance_scale,
    optimiser = "newton" # an exact zero has no ILR coordinates
  )
  z0 <- isometric_log_ratio(start$composition)
  ilr <- if (known) {
    args <- list(
      y = y,
      mean_signature_matrix = mean_signature_matrix,
      Sigma = Sigma,
      mean_scale = mean_scale,
      variance_scale = variance_scale
    )
    list(
      loglik = function(z) do.call(loglik_single_cell_ilr, c(list(z), args)),
      gradient = function(z) {
        do.call(gradient_loglik_single_cell_ilr, c(list(z), args))
      },
      hessian = function(z) {
        do.call(hessian_loglik_single_cell_ilr, c(list(z), args))
      }
    )
  } else {
    list(
      loglik = function(z) {
        profile_loglik_single_cell_ilr(z, y, mean_signature_matrix, Sigma)
      },
      gradient = function(z) {
        gradient_profile_loglik_single_cell_ilr(
          z,
          y,
          mean_signature_matrix,
          Sigma
        )
      },
      hessian = function(z) {
        hessian_profile_loglik_single_cell_ilr(
          z,
          y,
          mean_signature_matrix,
          Sigma
        )
      }
    )
  }
  penalty <- function(z) .jeffreys_penalty_single_cell(z, ilr$hessian)
  objective <- function(z) {
    ll <- ilr$loglik(z)
    pen <- penalty(z)
    if (!is.finite(ll) || !is.finite(pen)) {
      return(-1e10)
    }
    ll + pen
  }
  gradient <- function(z) {
    g_pen <- .central_gradient(penalty, z)
    if (any(!is.finite(g_pen))) {
      g_pen <- rep(0, length(z))
    }
    ilr$gradient(z) + g_pen
  }
  fit <- stats::optim(
    par = z0,
    fn = objective,
    gr = gradient,
    method = "BFGS",
    control = list(
      fnscale = -1,
      reltol = epsilon,
      maxit = as.integer(itmax)
    )
  )
  nms <- colnames(mean_signature_matrix)
  p_hat <- repair_simplex(isometric_logistic(fit$par), open = TRUE, nms = nms)
  scales <- if (known) {
    list(mean_scale = mean_scale, variance_scale = variance_scale)
  } else {
    .single_cell_scales_at_p(y, mean_signature_matrix, Sigma, p_hat)
  }
  list(
    coefficients = p_hat,
    rho = stats::setNames(fit$par, paste0("rho", seq_along(fit$par))),
    loglik = loglik_single_cell(
      p_hat,
      y,
      mean_signature_matrix,
      Sigma,
      scales$mean_scale,
      scales$variance_scale
    ),
    penalty = penalty(fit$par),
    penalised_loglik = fit$value,
    mean_scale = scales$mean_scale,
    variance_scale = scales$variance_scale,
    convergence = fit$convergence
  )
}

# Resampling ---------------------------------------------------------------

#' @noRd
.simulate_single_cell_bulk <- function(
  p,
  mean_signature_matrix,
  Sigma,
  mean_scale,
  variance_scale
) {
  mean_bulk <- mean_scale * drop(mean_signature_matrix %*% p)
  covariance <- variance_scale *
    .mixture_factorisation(as.numeric(p), Sigma)$matrix
  stats::setNames(
    as.numeric(.rmvnorm_chol(1L, mean_bulk, covariance)),
    rownames(mean_signature_matrix)
  )
}

#' Parametric bootstrap for one single-cell bulk sample
#'
#' @description
#' Draws
#' \eqn{\boldsymbol{Y}^{(b)}\sim\mathcal{N}(\hat c\tilde{\boldsymbol{\mu}}
#' \hat{\boldsymbol{p}},\hat\phi\boldsymbol{S}_W(\hat{\boldsymbol{p}}))}
#' and refits the profile model. Percentile intervals are returned for
#' the composition and for the two scales. The reference moments stay
#' fixed.
#'
#' With `mean_scale` and `variance_scale`, the scales are known: every
#' replicate is drawn at those scales and refitted with them held fixed.
#' `n_cells_sdlog > 0` then propagates an uncertain cell count: each
#' replicate multiplies both scales (\eqn{c=an} and \eqn{\phi=a^2n} are
#' linear in \eqn{n}) by a log-normal factor of mean one and that
#' log-scale standard deviation before drawing, and still refits at the
#' supplied scales.
#'
#' @inheritParams deconvolute_single_cell
#' @param n_boot Number of replicates.
#' @param level Confidence level.
#' @param optimiser Passed to [deconvolute_single_cell()] for the fit and
#'   every refit, so the bootstrap matches the estimator being assessed.
#' @param n_cells_sdlog Log-scale standard deviation of the cell count,
#'   used with known scales only.
#'
#' @return A list with `estimates`, `interval`, `n_failed` (refits that
#'   errored, left as `NA` columns), `scales`, `scale_interval` and `fit`.
#'   `scales` and `scale_interval` have rows `mean_scale` (\eqn{c}),
#'   `variance_scale` (\eqn{\phi}), `platform_scale_a`
#'   (\eqn{a=\phi/c}) and `cell_count_n` (\eqn{n=c^{2}/\phi}).
#'
#' @seealso [confint_single_cell()], [bootstrap_population()]
#' @family decovart_inference
#' @export
#' @examples
#' mu <- matrix(c(2, 0.2, 0.2, 2, 0.2, 3, 0.2, 3), nrow = 4)
#' colnames(mu) <- c("ct1", "ct2")
#' sigma <- array(rep(diag(0.05, 4), 2), c(4, 4, 2))
#' y <- 20 * drop(mu %*% c(0.7, 0.3)) + c(0.3, -0.2, 0.1, -0.1)
#' withr::local_seed(1)
#' bootstrap_single_cell(y, mu, sigma, n_boot = 5)$interval
bootstrap_single_cell <- function(
  y,
  mean_signature_matrix,
  Sigma,
  n_boot = 200L,
  level = 0.95,
  epsilon = 1e-6,
  itmax = 100L,
  optimiser = c("lbfgsb", "newton", "marquardt"),
  mean_scale = NULL,
  variance_scale = NULL,
  n_cells_sdlog = 0
) {
  optimiser <- match.arg(optimiser)
  level <- .check_level(level)
  n_boot <- as.integer(n_boot)
  if (length(n_boot) != 1L || is.na(n_boot) || n_boot < 1L) {
    stop("`n_boot` must be a positive integer.", call. = FALSE)
  }
  fit <- deconvolute_single_cell(
    y,
    mean_signature_matrix,
    Sigma,
    epsilon = epsilon,
    itmax = itmax,
    profile = TRUE,
    optimiser = optimiser,
    mean_scale = mean_scale,
    variance_scale = variance_scale
  )
  draw_factor <- function() {
    if (is.null(mean_scale) || n_cells_sdlog <= 0) {
      return(1)
    }
    exp(stats::rnorm(1L, -n_cells_sdlog^2 / 2, n_cells_sdlog))
  }
  nms <- names(fit$composition)
  estimates <- matrix(
    NA_real_,
    nrow = length(fit$composition),
    ncol = n_boot,
    dimnames = list(nms, NULL)
  )
  scales <- matrix(
    NA_real_,
    nrow = 2L,
    ncol = n_boot,
    dimnames = list(c("mean_scale", "variance_scale"), NULL)
  )
  for (b in seq_len(n_boot)) {
    factor_b <- draw_factor()
    y_b <- .simulate_single_cell_bulk(
      fit$composition,
      mean_signature_matrix,
      Sigma,
      factor_b * fit$mean_scale,
      factor_b * fit$variance_scale
    )
    fit_b <- tryCatch(
      deconvolute_single_cell(
        y_b,
        mean_signature_matrix,
        Sigma,
        epsilon = epsilon,
        itmax = itmax,
        profile = TRUE,
        optimiser = optimiser,
        mean_scale = mean_scale,
        variance_scale = variance_scale
      ),
      error = function(e) NULL
    )
    if (is.null(fit_b)) {
      next
    }
    estimates[, b] <- fit_b$composition
    scales[1L, b] <- fit_b$mean_scale
    scales[2L, b] <- fit_b$variance_scale
  }
  list(
    estimates = estimates,
    interval = .percentile_interval(estimates, level),
    n_failed = sum(is.na(estimates[1L, ])),
    scales = .derived_scales(scales),
    scale_interval = .percentile_interval(.derived_scales(scales), level),
    fit = fit
  )
}

#' Reference bootstrap for the single-cell mixture
#'
#' @description
#' Resamples the reference that produced
#' \eqn{(\tilde{\boldsymbol{\mu}},\boldsymbol{\Sigma}_j)} and refits
#' [deconvolute_single_cell()]. `resample = NULL` uses donors when every
#' cell type has at least two donor labels, and otherwise resamples
#' columns within each cell type. The within-type resample regenerates
#' the bulk from the fitted single-cell law, at the original
#' \eqn{(\hat{\boldsymbol{p}},\hat c,\hat\phi)} and the original
#' moments, and refits it with the resampled moments, so that both the
#' bulk noise and the reference error enter the interval.
#'
#' Shuffling cell-type names is not a reference bootstrap. It does not
#' redraw cells or donors, and the likelihood is equivariant under a
#' relabeling, so the draw would not be a source of uncertainty. That
#' check remains [equivariance_check_population()] for the population model.
#'
#' @inheritParams bootstrap_single_cell
#' @param reference_profiles Named list of gene-by-cell (or
#'   gene-by-replicate) matrices, one per cell type.
#' @param donor_ids Optional list of donor labels, aligned with
#'   `reference_profiles`.
#' @param resample `"donors"`, `"cells"`, or `NULL` for the automatic
#'   rule above.
#' @param regenerate_bulk `NULL` regenerates the bulk only for the
#'   within-type resample. `TRUE` or `FALSE` overrides that rule.
#' @param ridge Ridge passed to the sample covariance, relative to its
#'   mean diagonal.
#'
#' @return A list with `resample`, `regenerate_bulk`, `estimates`,
#'   `interval`, `n_failed`, `scales`, `scale_interval` and `fit`;
#'   `scales` and `scale_interval` also carry the derived rows
#'   `platform_scale_a` and `cell_count_n`.
#'
#' @seealso [reference_bootstrap_population()], [confint_single_cell()]
#' @family decovart_inference
#' @export
#' @examples
#' withr::local_seed(1)
#' mu <- cbind(ct1 = c(2, 2, 0.2, 0.2), ct2 = c(0.2, 0.2, 3, 3))
#' sigma <- array(rep(diag(0.05, 4), 2), c(4, 4, 2))
#' refs <- lapply(seq_len(2), function(j) {
#'   t(MASS::mvrnorm(n = 6, mu = mu[, j], Sigma = sigma[, , j]))
#' })
#' names(refs) <- colnames(mu)
#' y <- 20 * drop(mu %*% c(0.7, 0.3)) + rnorm(4, sd = 0.2)
#' reference_bootstrap_single_cell(y, refs, n_boot = 4)$resample
reference_bootstrap_single_cell <- function(
  y,
  reference_profiles,
  donor_ids = NULL,
  resample = NULL,
  n_boot = 100L,
  level = 0.95,
  regenerate_bulk = NULL,
  ridge = 1e-6,
  epsilon = 1e-6,
  itmax = 100L
) {
  level <- .check_level(level)
  plan <- .reference_resample_plan(donor_ids)
  if (is.null(resample)) {
    resample <- plan$method
  } else {
    resample <- match.arg(resample, c("donors", "cells"))
  }
  if (is.null(regenerate_bulk)) {
    regenerate_bulk <- !identical(resample, "donors")
  }
  checked <- .check_reference_profiles(
    reference_profiles,
    donor_ids,
    resample
  )
  refs <- checked$refs
  donor_ids <- checked$donor_ids
  if (nrow(refs[[1L]]) <= length(refs)) {
    stop(
      "The single-cell model needs more genes than cell types.",
      call. = FALSE
    )
  }
  n_boot <- as.integer(n_boot)
  if (length(n_boot) != 1L || is.na(n_boot) || n_boot < 1L) {
    stop("`n_boot` must be a positive integer.", call. = FALSE)
  }
  moments <- .moments_from_profiles(refs, ridge = ridge)
  fit <- deconvolute_single_cell(
    y,
    moments$mean_signature_matrix,
    moments$Sigma,
    epsilon = epsilon,
    itmax = itmax,
    profile = TRUE
  )
  estimates <- matrix(
    NA_real_,
    nrow = length(refs),
    ncol = n_boot,
    dimnames = list(names(refs), NULL)
  )
  scales <- matrix(
    NA_real_,
    nrow = 2L,
    ncol = n_boot,
    dimnames = list(c("mean_scale", "variance_scale"), NULL)
  )
  for (b in seq_len(n_boot)) {
    refs_b <- .resample_reference_profiles(refs, resample, donor_ids)
    moments_b <- .moments_from_profiles(refs_b, ridge = ridge)
    # Drawn from the fitted model (original moments), fitted with the
    # resampled ones, so the reference error reaches the refit.
    y_b <- if (isTRUE(regenerate_bulk)) {
      .simulate_single_cell_bulk(
        fit$composition,
        moments$mean_signature_matrix,
        moments$Sigma,
        fit$mean_scale,
        fit$variance_scale
      )
    } else {
      y
    }
    fit_b <- tryCatch(
      deconvolute_single_cell(
        y_b,
        moments_b$mean_signature_matrix,
        moments_b$Sigma,
        epsilon = epsilon,
        itmax = itmax,
        profile = TRUE
      ),
      error = function(e) NULL
    )
    if (is.null(fit_b)) {
      next
    }
    estimates[, b] <- fit_b$composition
    scales[1L, b] <- fit_b$mean_scale
    scales[2L, b] <- fit_b$variance_scale
  }
  list(
    resample = resample,
    regenerate_bulk = isTRUE(regenerate_bulk),
    estimates = estimates,
    interval = .percentile_interval(estimates, level),
    n_failed = sum(is.na(estimates[1L, ])),
    scales = .derived_scales(scales),
    scale_interval = .percentile_interval(.derived_scales(scales), level),
    fit = fit
  )
}

#' Propagate the error of the reference into single-cell intervals
#'
#' @description
#' [deconvolute_single_cell()] plugs in estimated reference moments and its
#' intervals treat them as known. This function redraws the moments from
#' their sampling law, refits every bulk at each draw, and combines two
#' variances in ILR coordinates, by the law of total variance: the one of
#' the fit at the supplied moments (bulk noise) and the one of the refits
#' (reference error), as proposed by Di Mari and Kuha (2026) for two-step
#' estimators. The scale factors stay profiled out, so the number of cells
#' in the bulk is not needed.
#'
#' Noise in the reference means also biases the composition, towards the
#' share of each cell type among the reference cells. A redraw adds that
#' noise a second time, so the mean shift of the refits estimates the bias;
#' `bias_correct = TRUE` subtracts it. The correction is first order: it
#' removes part of the bias when the cell types are hard to separate.
#'
#' @details
#' At each draw, cell type \eqn{j} receives `n_reference_cells[j]` Gaussian
#' cells with the supplied moments; their mean and their covariance, shrunk
#' towards its diagonal by `lambda`, replace the reference. All bulks share
#' the same draws, because a reference error moves them together: use
#' `rho_draws` for the covariance between bulks.
#'
#' The draw covers the sampling of the cells only. It ignores the
#' variability between donors, which one reference sample cannot show. As a
#' sensitivity analysis, replace \eqn{C_j} by the effective number
#' \eqn{C_j/\{1+(C_j-1)\mathrm{ICC}\}} for an assumed intra-donor
#' correlation. [reference_bootstrap_single_cell()] resamples the observed
#' cells or donors instead and returns percentile intervals, without bias
#' correction.
#'
#' @inheritParams deconvolute_single_cell
#' @param y Bulk profile, or a gene-by-sample matrix of bulk profiles.
#' @param n_reference_cells Number of reference cells of each type: one
#'   value, or one per column of `mean_signature_matrix`.
#' @param lambda Shrinkage intensity in \eqn{[0,1]} used to estimate
#'   `Sigma`, one value or one per cell type. It must be positive when a
#'   cell type has no more cells than genes.
#' @param n_draws Number of reference draws.
#' @param level Confidence level.
#' @param bias_correct Subtract the mean shift of the refits?
#'
#' @return A list with one row (or one array slice) per bulk:
#'   `estimate` (plug-in composition), `estimate_corrected`, `interval`
#'   (type by bound by bulk), `vcov_bulk` and `vcov_reference` (the two
#'   variances of the ILR coordinates), `rho_draws` (coordinate by bulk by
#'   draw) and `n_failed`, the refits that errored or stopped on a face of
#'   the simplex. The interval is `NA`, with a warning, for a bulk whose own
#'   fit lies on a face; `optimiser = "newton"` keeps every estimate inside
#'   the simplex.
#'
#' @references
#' Di Mari R, Kuha J (2026). Estimating the variance-covariance matrix of
#' two-step estimates of latent variable models: a general simulation-based
#' approach. *Statistical Analysis and Data Mining*.
#' \doi{10.1002/sam.70094}
#'
#' @seealso [confint_single_cell()], [reference_bootstrap_single_cell()]
#' @family decovart_inference
#' @export
#' @examples
#' mu <- cbind(ct1 = c(2, 2, 0.2, 0.2), ct2 = c(0.2, 0.2, 3, 3))
#' sigma <- array(rep(diag(0.05, 4), 2), c(4, 4, 2))
#' y <- 20 * drop(mu %*% c(0.7, 0.3)) + c(0.3, -0.2, 0.1, -0.1)
#' withr::local_seed(1)
#' propagate_reference_single_cell(y, mu, sigma,
#'   n_reference_cells = 50, n_draws = 5
#' )$interval
propagate_reference_single_cell <- function(
  y,
  mean_signature_matrix,
  Sigma,
  n_reference_cells,
  lambda = 0,
  n_draws = 100L,
  level = 0.95,
  bias_correct = TRUE,
  epsilon = 1e-6,
  itmax = 100L,
  optimiser = c("lbfgsb", "newton", "marquardt")
) {
  optimiser <- match.arg(optimiser)
  level <- .check_level(level)
  y <- .as_bulk_columns(y, mean_signature_matrix)
  types <- colnames(mean_signature_matrix)
  n_types <- ncol(mean_signature_matrix)
  n_genes <- nrow(mean_signature_matrix)
  if (length(n_draws) != 1L || is.na(n_draws) || n_draws < 2) {
    stop("`n_draws` must be a single integer >= 2.", call. = FALSE)
  }
  per_type <- function(x, name, ok, rule) {
    if (!is.numeric(x) || !length(x) %in% c(1L, n_types) || !all(ok(x))) {
      stop(
        "`",
        name,
        "` must be one number, or one per cell type, ",
        rule,
        ".",
        call. = FALSE
      )
    }
    rep_len(x, n_types)
  }
  n_reference_cells <- per_type(
    n_reference_cells,
    "n_reference_cells",
    function(x) is.finite(x) & x >= 2,
    ">= 2"
  )
  lambda <- per_type(
    lambda,
    "lambda",
    function(x) is.finite(x) & x >= 0 & x <= 1,
    "in [0, 1]"
  )
  if (any(lambda == 0 & n_reference_cells <= n_genes)) {
    stop(
      "`lambda` must be positive for a cell type with no more reference ",
      "cells than genes: its redrawn covariance is singular.",
      call. = FALSE
    )
  }
  fit_one <- function(column, mu, sigma) {
    deconvolute_single_cell(
      column,
      mu,
      sigma,
      epsilon = epsilon,
      itmax = itmax,
      optimiser = optimiser
    )
  }
  n_bulk <- ncol(y)
  bulks <- colnames(y)
  coords <- n_types - 1L
  fits <- lapply(seq_len(n_bulk), function(i) {
    fit_one(y[, i], mean_signature_matrix, Sigma)
  })
  roots <- lapply(seq_len(n_types), function(j) .covariance_root(Sigma[,, j]))
  rho_draws <- array(
    NA_real_,
    c(coords, n_bulk, n_draws),
    list(NULL, bulks, NULL)
  )
  for (b in seq_len(n_draws)) {
    mu_b <- mean_signature_matrix
    sigma_b <- Sigma
    for (j in seq_len(n_types)) {
      cells <- .rmvnorm_chol(
        round(n_reference_cells[[j]]),
        mean_signature_matrix[, j],
        root = roots[[j]]
      )
      mu_b[, j] <- colMeans(cells)
      s <- stats::cov(cells)
      sigma_b[,, j] <- (1 - lambda[[j]]) * s + lambda[[j]] * diag(diag(s))
    }
    for (i in seq_len(n_bulk)) {
      refit <- tryCatch(
        fit_one(y[, i], mu_b, sigma_b),
        error = function(e) NULL
      )
      # A face has no finite ILR coordinate: its variance is not returned.
      if (!is.null(refit) && all(is.finite(refit$vcov_rho))) {
        rho_draws[, i, b] <- refit$rho
      }
    }
  }
  estimate <- vapply(fits, function(f) f$composition, numeric(n_types))
  dimnames(estimate) <- list(types, bulks)
  corrected <- estimate
  interval <- array(
    NA_real_,
    c(n_types, 2L, n_bulk),
    list(types, .level_bounds(level), bulks)
  )
  vcov_bulk <- vcov_reference <- array(NA_real_, c(coords, coords, n_bulk))
  n_failed <- integer(n_bulk)
  for (i in seq_len(n_bulk)) {
    draws <- matrix(rho_draws[, i, ], nrow = coords)
    draws <- draws[, stats::complete.cases(t(draws)), drop = FALSE]
    n_failed[[i]] <- n_draws - ncol(draws)
    vcov_bulk[,, i] <- fits[[i]]$vcov_rho
    if (ncol(draws) < 2L || !all(is.finite(vcov_bulk[,, i]))) {
      warning(
        "No interval for bulk ",
        i,
        ": its fit, or all its refits but one, ",
        "lie on a face of the simplex.",
        call. = FALSE
      )
      next
    }
    vcov_reference[,, i] <- stats::cov(t(draws))
    rho <- as.numeric(fits[[i]]$rho)
    if (isTRUE(bias_correct)) {
      rho <- 2 * rho - rowMeans(draws)
      corrected[, i] <- isometric_logistic(rho)
    }
    interval[,, i] <- .map_wald_rho(
      rho = rho,
      vcov_rho = matrix(vcov_bulk[,, i] + vcov_reference[,, i], coords),
      p_names = types,
      level = level,
      n_draws = 2000L,
      seed = NULL
    )$interval
  }
  list(
    estimate = estimate,
    estimate_corrected = corrected,
    interval = interval,
    vcov_bulk = vcov_bulk,
    vcov_reference = vcov_reference,
    rho_draws = rho_draws,
    n_failed = n_failed
  )
}

# Dispatcher ---------------------------------------------------------------

#' Confidence intervals for one single-cell bulk sample
#'
#' @description
#' The composition and the two technical scales are separated by the
#' Schur complement of the observed Hessian. `method` chooses the
#' interval for the composition. The default is the inverse ILR transformation
#' applied to a Wald interval for \eqn{\boldsymbol{\rho}}, using the
#' profile information
#' \eqn{\{-\nabla^{2}_{\boldsymbol{\rho}}\ell^{\ast}\}^{-1}}.
#'
#' Intervals for \eqn{(c,\phi)} in `nuisance$interval` are Wald intervals
#' on the log scale, mapped back by the exponential, from the Schur
#' complement that removes \eqn{\boldsymbol{\rho}}. The rows
#' `platform_scale_a` (\eqn{a=\phi/c}) and `cell_count_n`
#' (\eqn{n=c^{2}/\phi}, a number of cells only when \eqn{a} is known)
#' follow by the delta method on \eqn{\log a=\log\phi-\log c} and
#' \eqn{\log n=2\log c-\log\phi}, so all four intervals are positive.
#' `nuisance$interval_wald` is the symmetric normal interval of
#' \eqn{(c,\phi)} on the original scale. Bootstrap methods replace both
#' with percentile intervals.
#'
#' \describe{
#'   \item{`ilr`}{Default. Inverse ILR transformation.}
#'   \item{`wald`}{Delta method on the composition. Endpoints can leave
#'     \eqn{[0,1]}.}
#'   \item{`firth`}{Wald interval at the penalised profile estimate.
#'     `interval_ilr` maps that estimate through the inverse ILR transformation.}
#'   \item{`profile`}{Interior likelihood-ratio interval. A face null is
#'     [lrt_single_cell()].}
#'   \item{`bootstrap`}{Parametric percentile interval.}
#'   \item{`reference`}{Donor bootstrap, or a within-type cell resample
#'     that regenerates the bulk. See
#'     [reference_bootstrap_single_cell()].}
#' }
#'
#' The Wald, ILR, Firth and profile intervals need an estimate inside the
#' simplex, so they start from a fit with `optimiser = "newton"`. The two
#' bootstraps refit with the default solver of [deconvolute_single_cell()].
#'
#' These intervals treat the reference covariance as known. They do not
#' add a sandwich or higher-order correction for that plug-in.
#'
#' `variance = "reml"` corrects for the \eqn{\nu=G-J} residual degrees of
#' freedom of the variance scale: covariances are inflated by
#' \eqn{G/\nu}, Wald and ILR quantiles come from \eqn{t_{\nu}} (a
#' multivariate \eqn{t} for the inverse ILR transformation when \eqn{J>2}), \eqn{\phi} gets
#' the chi-square interval \eqn{[G\hat\phi/\chi^2_{\nu;1-\alpha/2},
#' G\hat\phi/\chi^2_{\nu;\alpha/2}]}, and the profile interval uses the
#' cut-off of [confint_profile_single_cell()]. The maximum-likelihood
#' \eqn{\hat\phi} is biased by about \eqn{\nu/G}, so with few genes
#' (\eqn{G=10}, \eqn{J=2}) the `"ml"` intervals cover about 0.84 to 0.93
#' at the 0.95 level; the bootstrap methods are unaffected by `variance`.
#'
#' @inheritParams deconvolute_single_cell
#' @param method Interval for the composition. See Description.
#' @param level Confidence level.
#' @param variance `"ml"` (default) or `"reml"`; see Description.
#' @param n_draws Monte Carlo size for the inverse ILR transformation when \eqn{J>2}.
#' @param n_boot Bootstrap size.
#' @param seed Optional seed, restored on exit, for the ILR Monte Carlo
#'   map and for the bootstrap methods.
#' @param reference_profiles,donor_ids,resample,regenerate_bulk Passed
#'   to [reference_bootstrap_single_cell()] when
#'   `method = "reference"`.
#' @param ... `epsilon` and `itmax` for the selected method.
#'
#' @return A list with `method`, `estimate` (the fitted composition),
#'   `interval` and `nuisance`. Bootstrap results also include the
#'   replicate matrices.
#'
#' @seealso [vcov_single_cell()], [confint_population()], [lrt_single_cell()]
#' @family decovart_inference
#' @export
#' @examples
#' mu <- matrix(c(2, 0.2, 0.2, 2, 0.2, 3, 0.2, 3), nrow = 4)
#' colnames(mu) <- c("ct1", "ct2")
#' sigma <- array(rep(diag(0.05, 4), 2), c(4, 4, 2))
#' y <- 20 * drop(mu %*% c(0.7, 0.3)) + c(0.3, -0.2, 0.1, -0.1)
#' fit <- confint_single_cell(y, mu, sigma)
#' fit$interval
#' fit$nuisance$interval
confint_single_cell <- function(
  y,
  mean_signature_matrix = NULL,
  Sigma = NULL,
  method = c(
    "ilr",
    "wald",
    "firth",
    "profile",
    "bootstrap",
    "reference"
  ),
  level = 0.95,
  variance = c("ml", "reml"),
  n_draws = 2000L,
  n_boot = 200L,
  seed = NULL,
  reference_profiles = NULL,
  donor_ids = NULL,
  resample = NULL,
  regenerate_bulk = NULL,
  ...
) {
  method <- match.arg(method)
  variance <- match.arg(variance)
  level <- .check_level(level)
  if (identical(method, "reference")) {
    if (is.null(reference_profiles)) {
      stop(
        "method = \"reference\" needs `reference_profiles`.",
        call. = FALSE
      )
    }
    ref <- .with_seed(
      seed,
      reference_bootstrap_single_cell(
        y = y,
        reference_profiles = reference_profiles,
        donor_ids = donor_ids,
        resample = resample,
        n_boot = n_boot,
        level = level,
        regenerate_bulk = regenerate_bulk,
        ...
      )
    )
    return(list(
      method = "reference",
      resample = ref$resample,
      regenerate_bulk = ref$regenerate_bulk,
      estimate = ref$fit$composition,
      interval = ref$interval,
      nuisance = list(
        estimate = c(
          mean_scale = ref$fit$mean_scale,
          variance_scale = ref$fit$variance_scale
        ),
        interval = ref$scale_interval
      ),
      reference = ref
    ))
  }
  if (is.null(mean_signature_matrix) || is.null(Sigma)) {
    stop(
      "`mean_signature_matrix` and `Sigma` are required unless ",
      "method = \"reference\".",
      call. = FALSE
    )
  }
  if (identical(method, "bootstrap")) {
    boot <- .with_seed(
      seed,
      bootstrap_single_cell(
        y,
        mean_signature_matrix,
        Sigma,
        n_boot = n_boot,
        level = level,
        ...
      )
    )
    return(list(
      method = "bootstrap",
      estimate = boot$fit$composition,
      interval = boot$interval,
      nuisance = list(
        estimate = c(
          mean_scale = boot$fit$mean_scale,
          variance_scale = boot$fit$variance_scale
        ),
        interval = boot$scale_interval
      ),
      bootstrap = boot
    ))
  }
  calibration <- .single_cell_calibration(
    variance,
    n_genes = nrow(as.matrix(mean_signature_matrix)),
    n_types = ncol(as.matrix(mean_signature_matrix))
  )
  if (identical(method, "profile")) {
    profile <- confint_profile_single_cell(
      y,
      mean_signature_matrix,
      Sigma,
      level = level,
      variance = variance,
      ...
    )
    estimate <- stats::setNames(profile[, "estimate"], rownames(profile))
    interval <- profile[, c("lower", "upper"), drop = FALSE]
    colnames(interval) <- .level_bounds(level)
    pieces <- .composition_intervals(
      estimate,
      y,
      mean_signature_matrix,
      Sigma,
      level,
      how = "wald",
      n_draws = n_draws,
      seed = seed,
      calibration = calibration
    )
    return(list(
      method = "profile",
      estimate = estimate,
      interval = interval,
      variance = variance,
      nuisance = pieces$nuisance
    ))
  }
  if (identical(method, "firth")) {
    fit <- fit_firth_single_cell(
      y,
      mean_signature_matrix,
      Sigma,
      ...
    )
    pieces <- .composition_intervals(
      fit$coefficients,
      y,
      mean_signature_matrix,
      Sigma,
      level,
      how = "wald",
      n_draws = n_draws,
      seed = seed,
      calibration = calibration
    )
    mapped <- .composition_intervals(
      fit$coefficients,
      y,
      mean_signature_matrix,
      Sigma,
      level,
      how = "ilr",
      n_draws = n_draws,
      seed = seed,
      calibration = calibration
    )
    return(list(
      method = "firth",
      estimate = fit$coefficients,
      interval = pieces$interval,
      interval_ilr = mapped$interval,
      nuisance = pieces$nuisance,
      fit = fit
    ))
  }
  fit <- deconvolute_single_cell(
    y,
    mean_signature_matrix,
    Sigma,
    profile = TRUE,
    optimiser = "newton", # an exact zero has no ILR coordinates
    ...
  )
  pieces <- .composition_intervals(
    fit$composition,
    y,
    mean_signature_matrix,
    Sigma,
    level,
    how = method,
    n_draws = n_draws,
    seed = seed,
    calibration = calibration
  )
  c(list(method = method), pieces)
}
