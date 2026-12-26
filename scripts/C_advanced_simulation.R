###############################################################################
###                                                                         ###
###     APPENDIX C - ADVANCED SIMULATION                                    ###
###     J = 4 cell types in two lineages, single-cell law, known scales     ###
###                                                                         ###
###############################################################################
#
# Run from the repository root (see scripts/run_figure_benchmarks.sh).
#   Rscript scripts/C_advanced_simulation.R
# runs the benchmark. C_PART=mosaic, lr or summary runs one later section
# on the stored RDS, so a redraw does not resimulate.
#
# Sourcing this file from a test, a vignette or an article compositor
# defines the builders only.
###############################################################################

# Design and constants ----
###############################################################################
###                                                                         ###
###     APPENDIX C - ADVANCED SIMULATION: HIERARCHICAL FOUR-TYPE DESIGN             ###
###     J = 4 cell types in two pairs, single-cell law, known scales        ###
###                                                                         ###
###############################################################################
#
# Run from the repository root (see scripts/run_figure_benchmarks.sh for the
# OpenBLAS settings). Workers load the installed DeCovarT, so install the
# current tree first:
#
#   bash scripts/run_figure_benchmarks.sh C_advanced_simulation
#
# Smoke run (every scenario, N = 10 bulks, checkpoint CP1 checks):
#
#   C_SMOKE=1 C_CORES=8 Rscript scripts/C_advanced_simulation.R
#
# Question: what does each estimator gain from the covariance, globally and
# along each contrast, when the covariance carries most of the information
# of one contrast (CT1-CT2), little of another (CT3-CT4) and none of the
# parent contrast?
#
# Generative model (vignettes/R2-advanced-simulation.qmd, 04-3; ledger V55)
#  Means, covariances  hierarchical_eev_design(): balances b1 = (1,-1,0,0)/
#                      sqrt 2, b2 = (0,0,1,-1)/sqrt 2, b3 = (1,1,-1,-1)/2;
#                      Sigma_W,1|2 = kappa D^1/2 (I +/- delta H1) D^1/2,
#                      Sigma_W,3|4 = kappa D^1/2 (I +/- delta H2) D^1/2,
#                      delta = 0.85, kappa = 1, D constant on the orbits of
#                      {H1, H2}, log-spaced on [1, 10]; child contrasts
#                      calibrated at n0 = 1000 and p0 = 1/4 to the
#                      covariance shares 0.65 (b1) and 0.15 (b2); parent
#                      spread set by the Pearson correlation rho of the two
#                      child profiles of a pair; one common positive shift
#                      (P(cell < 0) < 1e-6 over a 500-cell panel per type)
#  Matched EEE         every type has S_W^EEV(p*): the same bulk law at the
#                      truth, no covariance information
#  Bulk                y ~ N(n (mu p + c), n S_W(p)), scales c = phi = n
#                      known; common random numbers: one standard-normal
#                      matrix per (G, composition), shared by n, rho and
#                      family (EEV and matched EEE bulks are identical)
#
# Factorial design (144 scenarios, N = 1000 bulks each)
#  Composition  (.25,.25,.25,.25), (.35,.15,.30,.20), (.45,.10,.35,.10),
#               (.55,.05,.30,.10)
#  Family       EEV, matched EEE;  G  40, 80, 160;  n  250, 1000, 4000;
#  rho          0.99, 0.90
#
# Methods (same bulks for every method)
#  Ladder       Barycentre (negative control), OLS + renormalisation, lsei,
#               WLS and GLS (covariance frozen at the true p, or at the
#               lsei estimate), diagonal likelihood, DeCovarT (L-BFGS-B,
#               known scales); intervals of DeCovarT: Wald, likelihood
#               ratio (confint_profile_single_cell), all bulks
#  Contrasts    Wald (delta method) and oracle (estimate +- Cramer-Rao
#               half-width at the true p) intervals of the marginals,
#               p1 - p2, p3 - p4 and the parent contrast, all bulks; parametric
#               bootstrap (L-BFGS-B, B = 999) of marginals and contrasts on
#               the first N_BOOT_BULKS bulks
#  Competitors  NNLS, RLM (negative coefficients set to zero, then
#               rescaled, as in the reproducibility pipeline), CIBERSORT
#               (standardised nu-SVR) in the benchmark stage; DECALS, DWLS,
#               DeMixSC (wNNLS), ReDeconv on the bulk per cell y / n and the
#               true moments; SCDC, MuSiC, MEAD, RNA-Sieve on the raw bulk
#               and a moment-matched reference panel (sample mean and
#               covariance equal to the truth, C_REFERENCE cells per type,
#               4 pseudo-individuals); no rounding, no truncation
#
# Outputs (output/C_advanced_simulation/)
#  C_advanced_simulation_benchmark.rds   every method, interval and competitor; the bulks
#  C_advanced_simulation_design.csv      descriptors of the 144 scenarios (CP0)
#
# Sourcing this file from a test or a vignette defines the builders only.
###############################################################################

C_N0 <- 1000L
C_G <- c(40L, 80L, 160L)
C_N <- c(250L, 1000L, 4000L)
C_RHO <- c(0.99, 0.90)
C_FAMILIES <- c("EEV", "EEE")
C_DELTA <- 0.85
C_F_TARGET <- c(0.65, 0.15)
C_COMPOSITIONS <- list(
  C1 = c(0.25, 0.25, 0.25, 0.25),
  C2 = c(0.35, 0.15, 0.30, 0.20),
  C3 = c(0.45, 0.10, 0.35, 0.10),
  C4 = c(0.55, 0.05, 0.30, 0.10)
)
C_TYPES <- paste0("CT", 1:4)
# Rows: the linear functionals of p that are scored (marginals, contrasts).
C_TARGETS <- rbind(
  diag(4),
  c(1, -1, 0, 0),
  c(0, 0, 1, -1),
  c(1, 1, -1, -1)
)
dimnames(C_TARGETS) <- list(
  c(C_TYPES, "CT1 - CT2", "CT3 - CT4", "parents"),
  C_TYPES
)

#' Single-cell likelihood with known scales and common random numbers:
#' y = n mu p + chol(n S_W(p))' eps.
crn_single_cell_likelihood <- function(n_cells) {
  likelihood <- single_cell_likelihood(n_cells, n_cells)
  likelihood$simulate <- function(mean, Sigma, theta, n) {
    p <- as.numeric(theta$p)
    s_w <- apply(sweep(Sigma, 3L, p, "*"), c(1L, 2L), sum)
    eps <- withr::with_seed(
      theta$crn_seed,
      matrix(stats::rnorm(nrow(mean) * n), nrow(mean), n)
    )
    Y <- theta$n_cells * drop(mean %*% p) + t(chol(theta$n_cells * s_w)) %*% eps
    samples <- paste0("sample_", seq_len(n))
    dimnames(Y) <- list(rownames(mean), samples)
    list(
      Y = Y,
      truth = matrix(p, length(p), n, dimnames = list(colnames(mean), samples)),
      nuisance = rbind(
        mean_scale = rep(theta$n_cells, n),
        variance_scale = rep(theta$n_cells, n)
      )
    )
  }
  likelihood
}

# Condition number of a symmetric positive definite matrix.
.cond <- function(x) {
  ev <- eigen(x, symmetric = TRUE, only.values = TRUE)$values
  max(ev) / min(ev)
}

#' Closed-form tangent information of the design (ledger V55e), to check
#' fisher_split() at every scenario.
C_closed_form <- function(design, p, n) {
  d <- design$settings$delta
  a <- p[[1L]] - p[[2L]]
  b <- p[[3L]] - p[[4L]]
  lam <- function(e1, e2) 1 + d * (a * e1 + b * e2)
  signs <- expand.grid(e1 = c(1, -1), e2 = c(1, -1))
  l2 <- lam(signs$e1, signs$e2)^2
  g <- design$settings$n_genes
  cov11 <- d^2 * g / 4 * sum(1 / l2)
  cov12 <- d^2 * g / 4 * sum(signs$e1 * signs$e2 / l2)
  plus <- 1 / lam(1, -1)
  minus <- 1 / lam(-1, -1)
  i_m <- design$information_mean
  n0 <- design$settings$n0
  m11 <- n * i_m[[1L]] / n0 * (plus + minus) / 2
  m22 <- n * i_m[[2L]] / n0 * (plus + minus) / 2
  m12 <- n * sqrt(i_m[[1L]] * i_m[[2L]]) / n0 * (plus - minus) / 2
  h <- g %/% 2L
  alpha <- sum(1 / design$base_variance[seq_len(h)])
  s <- design$parent_spread
  m33 <- n *
    alpha /
    design$settings$kappa /
    2 *
    ((s[[1L]] - s[[2L]])^2 / lam(1, 1) + (s[[1L]] + s[[2L]])^2 / lam(-1, 1))
  mean <- matrix(c(m11, m12, 0, m12, m22, 0, 0, 0, m33), 3L)
  cov <- matrix(c(cov11, cov12, 0, cov12, cov11, 0, 0, 0, 0), 3L)
  if (identical(design$settings$family, "EEE")) {
    cov[] <- 0
  }
  list(mean = mean, cov = cov)
}

#' Descriptors of one scenario: information split along the balances,
#' Cramer-Rao widths of the scored targets (full likelihood and oracle
#' GLS), conditioning, proximity, positivity.
C_descriptors <- function(design, p, n) {
  info <- fisher_split(
    p,
    design$mu,
    design$sigma,
    "single_cell",
    n_cells = n,
    basis = design$basis
  )
  closed <- C_closed_form(design, p, n)
  scale <- max(abs(info$tangent$total))
  closed_error <- max(
    abs(info$tangent$mean - closed$mean),
    abs(info$tangent$cov - closed$cov)
  ) /
    scale
  z <- stats::qnorm(0.975)
  # Variance of a target t'p = (B' t)' V (B' t), V the tangent covariance.
  width <- function(information) {
    v <- solve(information)
    coef <- C_TARGETS %*% design$basis
    2 * z * sqrt(rowSums((coef %*% v) * coef))
  }
  w_full <- width(info$tangent$total)
  w_gls <- width(info$tangent$mean)
  s_w <- apply(sweep(design$sigma, 3L, p, "*"), c(1L, 2L), sum)
  root <- 1 / sqrt(design$base_variance)
  whiten <- function(x) root * t(root * x)
  shares <- diag(info$tangent$cov) / diag(info$tangent$total)
  cosine <- function(x, y) sum(x * y) / sqrt(sum(x^2) * sum(y^2))
  sd_cell <- sqrt(apply(design$sigma, 3L, diag))
  out <- tibble::tibble(
    f_cov = info$f_cov,
    f_cov_b1 = shares[[1L]],
    f_cov_b2 = shares[[2L]],
    f_cov_b3 = shares[[3L]],
    info_mean_b1 = info$tangent$mean[1L, 1L],
    info_mean_b2 = info$tangent$mean[2L, 2L],
    info_mean_b3 = info$tangent$mean[3L, 3L],
    info_cov_b1 = info$tangent$cov[1L, 1L],
    info_cov_b2 = info$tangent$cov[2L, 2L],
    closed_form_error = closed_error,
    gain_b1 = sqrt(
      solve(info$tangent$mean)[1L, 1L] / solve(info$tangent$total)[1L, 1L]
    ),
    gain_b2 = sqrt(
      solve(info$tangent$mean)[2L, 2L] / solve(info$tangent$total)[2L, 2L]
    ),
    cond_sw = .cond(s_w),
    cond_sw_dmetric = .cond(whiten(s_w)),
    cond_sigma = max(apply(design$sigma, 3L, .cond)),
    cond_sigma_dmetric = max(apply(design$sigma, 3L, function(x) {
      .cond(whiten(x))
    })),
    rho_12 = stats::cor(design$mu[, 1L], design$mu[, 2L]),
    rho_34 = stats::cor(design$mu[, 3L], design$mu[, 4L]),
    cosine_12 = cosine(design$mu[, 1L], design$mu[, 2L]),
    cosine_34 = cosine(design$mu[, 3L], design$mu[, 4L]),
    shift = design$shift,
    positivity_margin = min(design$mu - design$settings$positivity_k * sd_cell)
  )
  cr <- stats::setNames(
    as.list(c(w_full, w_gls)),
    c(
      paste0("cr_width_", rownames(C_TARGETS)),
      paste0("cr_width_gls_", rownames(C_TARGETS))
    )
  )
  dplyr::bind_cols(out, tibble::as_tibble(cr))
}

#' Scenario configuration: one row per (G, rho, family, composition, n)
C_config <- function(seed = 20261208L, compositions = C_COMPOSITIONS) {
  grid <- tidyr::expand_grid(
    n_genes = C_G,
    rho = C_RHO,
    cov_family = C_FAMILIES,
    composition = names(compositions)
  )
  rows <- purrr::pmap(grid, function(n_genes, rho, cov_family, composition) {
    p <- stats::setNames(compositions[[composition]], C_TYPES)
    design <- hierarchical_eev_design(
      n_genes,
      delta = C_DELTA,
      n0 = C_N0,
      f_target = C_F_TARGET,
      rho_children = rho,
      family = cov_family,
      p_true = p
    )
    colnames(design$mu) <- C_TYPES
    dimnames(design$sigma)[[3L]] <- C_TYPES
    k_g <- match(n_genes, C_G)
    k_c <- match(composition, names(compositions))
    crn_seed <- seed + 1000L * k_g + k_c
    purrr::map(C_N, function(n) {
      tibble::tibble(
        ID = sprintf(
          "MC_%s_G%03d_r%02d_%s_n%04d",
          cov_family,
          n_genes,
          round(100 * rho),
          composition,
          n
        ),
        cov_family = cov_family,
        n_genes = n_genes,
        rho = rho,
        composition = composition,
        n_cells = n,
        entropy = round(compute_shannon_entropy(p) / log(4), 3),
        C_descriptors(design, p, n),
        true_theta = list(list(
          p = p,
          mu = design$mu,
          sigma = design$sigma,
          n_cells = n,
          platform_scale = 1,
          crn_seed = crn_seed,
          reference_seed = seed + 500000L + 1000L * k_g,
          base_variance = design$base_variance,
          basis = design$basis
        ))
      )
    })
  })
  dplyr::bind_rows(purrr::flatten(rows))
}

#' CP0: pre-registered design criteria, checked before any simulation.
#' Conditioning is checked in the D-metric (the framework's criteria assume
#' an isotropic base; the raw values are D-range times larger).
C_check_design <- function(config) {
  at_anchor <- config$composition == "C1" &
    config$n_cells == C_N0 &
    config$cov_family == "EEV"
  checks <- c(
    "f_cov(b1) in [0.6, 0.75] at n0, p0" = all(
      config$f_cov_b1[at_anchor] >= 0.6 & config$f_cov_b1[at_anchor] <= 0.75
    ),
    "f_cov(b2) in [0.1, 0.2] at n0, p0" = all(
      config$f_cov_b2[at_anchor] >= 0.1 & config$f_cov_b2[at_anchor] <= 0.2
    ),
    "f_cov(b3) = 0" = all(abs(config$f_cov_b3) < 1e-10),
    "cond Sigma_j < 15 (D-metric)" = all(config$cond_sigma_dmetric < 15),
    "cond S_W(p*) < 5 (D-metric)" = all(config$cond_sw_dmetric < 5),
    "positivity margin >= 0" = all(config$positivity_margin > -1e-9),
    "fisher_split = closed form (1e-10)" = all(
      config$closed_form_error < 1e-10
    ),
    "rho reached (1e-10)" = all(
      abs(config$rho_12 - config$rho) < 1e-10 &
        abs(config$rho_34 - config$rho) < 1e-10
    )
  )
  checks
}

# Methods ---------------------------------------------------------------------

# lsei, GLS and WLS read the bulk per cell, y / c.
lsei_plug_in <- function(y, mean_signature_matrix, mean_scale = 1) {
  DeCovarT::deconvolute_ratios_deconrnaseq(
    y / mean_scale,
    mean_signature_matrix
  )
}

frozen_plug_in <- function(
  y,
  mean_signature_matrix,
  Sigma,
  mean_scale = 1,
  p_frozen = NULL,
  diagonal = FALSE
) {
  if (is.null(p_frozen)) {
    # Feasible version: the covariance is frozen at the lsei estimate.
    p_frozen <- DeCovarT::deconvolute_ratios_deconrnaseq(
      y / mean_scale,
      mean_signature_matrix
    )
  }
  fit <- if (diagonal) {
    DeCovarT::deconvolute_ratios_wls
  } else {
    DeCovarT::deconvolute_ratios_gls
  }
  fit(
    y / mean_scale,
    mean_signature_matrix,
    Sigma,
    p_frozen = as.numeric(p_frozen),
    law = "single_cell"
  )
}

barycentre_constant <- function(y, mean_signature_matrix) {
  stats::setNames(
    rep(1 / ncol(mean_signature_matrix), ncol(mean_signature_matrix)),
    colnames(mean_signature_matrix)
  )
}

diagonal_sigma <- function(Sigma) {
  for (j in seq_len(dim(Sigma)[[3L]])) {
    Sigma[,, j] <- diag(diag(Sigma[,, j]), nrow(Sigma))
  }
  Sigma
}

#' Methods at one true composition (the oracle anchor)
#'
#' @param intervals Interval methods of DeCovarT (L-BFGS-B); `NULL` for none.
C_methods <- function(
  p_true,
  itmax = 100L,
  epsilon = 1e-6,
  intervals = c("wald", "profile")
) {
  frozen <- function(p_frozen, diagonal) {
    list(
      FUN = frozen_plug_in,
      scales = "true",
      additional_parameters = list(p_frozen = p_frozen, diagonal = diagonal)
    )
  }
  decovart <- function(ci_methods, working_sigma = NULL) {
    out <- list(
      FUN = deconvolute_single_cell,
      additional_parameters = list(
        epsilon = epsilon,
        itmax = itmax,
        optimiser = "lbfgsb"
      ),
      scales = "true",
      working_sigma = working_sigma
    )
    if (length(ci_methods) > 0L) {
      out$ci <- list(methods = ci_methods, optimiser = "lbfgsb")
    }
    out
  }
  list(
    "Barycentre (constant)" = list(FUN = barycentre_constant),
    "OLS + renormalisation" = list(FUN = deconvolute_ratios_ols),
    "lsei" = list(FUN = lsei_plug_in, scales = "true"),
    "WLS (oracle)" = frozen(as.numeric(p_true), TRUE),
    "WLS (feasible)" = frozen(NULL, TRUE),
    "GLS (oracle)" = frozen(as.numeric(p_true), FALSE),
    "GLS (feasible)" = frozen(NULL, FALSE),
    "Diagonal likelihood" = decovart(NULL, diagonal_sigma),
    "DeCovarT (L-BFGS-B)" = decovart(intervals),
    "NNLS" = list(FUN = deconvolute_ratios_nnls),
    "RLM" = list(FUN = rlm_clipped),
    "CIBERSORT" = list(FUN = deconvolute_ratios_cibersort)
  )
}

#' Huber M-estimation of y ~ mu p, negative coefficients set to zero and the
#' rest rescaled, as `rlm_deconvolution()` of the reproducibility pipeline
#' (`deconvolute_ratios_rlm()` stops on a negative coefficient).
rlm_clipped <- function(y, mean_signature_matrix) {
  p <- pmax(
    MASS::rlm(y ~ mean_signature_matrix + 0, method = "M")$coefficients,
    0
  )
  if (sum(p) <= 0) {
    stop("Robust regression gave no positive coefficient.", call. = FALSE)
  }
  stats::setNames(p / sum(p), colnames(mean_signature_matrix))
}

#' Benchmark stage: one run_simulation_benchmark() call per (n,
#' composition), so that the likelihood carries the right n and the oracle
#' anchor the right p.
run_C_benchmark <- function(
  config,
  n_replicates,
  cores = 1L,
  seed = 1L,
  scenarios = seq_len(nrow(config)),
  ...
) {
  key <- paste(config$n_cells, config$composition)
  groups <- split(scenarios, key[scenarios])
  outs <- lapply(groups, function(ids) {
    theta <- config$true_theta[[ids[[1L]]]]
    run_simulation_benchmark(
      scenario_config = config,
      deconvolution_functions = C_methods(theta$p, ...),
      n = n_replicates,
      cores = cores,
      verbose = TRUE,
      likelihood = crn_single_cell_likelihood(theta$n_cells),
      return_data = TRUE,
      seed = seed,
      scenarios = ids
    )
  })
  data <- vector("list", nrow(config))
  for (k in seq_along(groups)) {
    data[groups[[k]]] <- outs[[k]]$data
  }
  bind <- function(get) dplyr::bind_rows(purrr::map(outs, get))
  list(
    regression = list(
      global = bind(function(x) x$regression$global),
      cell_type = bind(function(x) x$regression$cell_type)
    ),
    monte_carlo = bind("monte_carlo"),
    optimisation = bind("optimisation"),
    intervals = bind("intervals"),
    descriptors = bind("descriptors"),
    supplementary = bind("supplementary"),
    data = data
  )
}

# Contrast intervals and bootstrap ----------------------------------------------

#' Wald (observed information at the estimate, delta method) and oracle
#' intervals of every scored target, for the DeCovarT estimates of one
#' scenario. No Wald interval on a face. The oracle is the estimate plus or
#' minus the Cramer-Rao half-width, from the expected information at the
#' true p (`cr_width`, named by target). The package's `oracle` interval
#' uses the observed information at the true p, which is not positive
#' definite on most smoke bulks (the score is not zero there).
contrast_intervals_one <- function(bulk, p_hat, theta, cr_width, level = 0.95) {
  z <- stats::qnorm(1 - (1 - level) / 2)
  n <- theta$n_cells
  rows <- lapply(seq_len(ncol(bulk)), function(i) {
    y <- bulk[, i]
    at <- function(p) {
      if (any(!is.finite(p)) || min(p) < 1e-8) {
        return(NULL)
      }
      v <- tryCatch(
        DeCovarT::vcov_single_cell(
          p,
          y,
          theta$mu,
          theta$sigma,
          mean_scale = n,
          variance_scale = n,
          scales_known = TRUE,
          warn = FALSE
        )$vcov,
        error = function(e) NULL
      )
      if (is.null(v) || anyNA(v)) NULL else v
    }
    est <- drop(C_TARGETS %*% p_hat[, i])
    truth <- drop(C_TARGETS %*% theta$p)
    one <- function(v, method) {
      se <- if (is.null(v)) {
        NA_real_
      } else {
        sqrt(pmax(rowSums((C_TARGETS %*% v) * C_TARGETS), 0))
      }
      tibble::tibble(
        sample = i,
        method = method,
        target = rownames(C_TARGETS),
        estimate = est,
        truth = truth,
        lower = est - z * se,
        upper = est + z * se
      )
    }
    oracle <- tibble::tibble(
      sample = i,
      method = "oracle",
      target = rownames(C_TARGETS),
      estimate = est,
      truth = truth,
      lower = est - cr_width[rownames(C_TARGETS)] / 2,
      upper = est + cr_width[rownames(C_TARGETS)] / 2
    )
    dplyr::bind_rows(one(at(p_hat[, i]), "wald"), oracle)
  })
  dplyr::bind_rows(rows)
}

#' Percentile bootstrap (L-BFGS-B) of every scored target for one bulk.
bootstrap_targets_one <- function(
  y,
  theta,
  n_boot,
  level = 0.95,
  itmax = 100L,
  epsilon = 1e-6
) {
  started <- proc.time()[["elapsed"]]
  boot <- DeCovarT::bootstrap_single_cell(
    y,
    theta$mu,
    theta$sigma,
    n_boot = n_boot,
    level = level,
    optimiser = "lbfgsb",
    epsilon = epsilon,
    itmax = itmax,
    mean_scale = theta$n_cells,
    variance_scale = theta$n_cells
  )
  values <- C_TARGETS %*% boot$estimates
  alpha <- (1 - level) / 2
  q <- apply(
    values,
    1L,
    stats::quantile,
    probs = c(alpha, 1 - alpha),
    na.rm = TRUE
  )
  tibble::tibble(
    method = "bootstrap",
    target = rownames(C_TARGETS),
    estimate = drop(C_TARGETS %*% boot$fit$composition),
    truth = drop(C_TARGETS %*% theta$p),
    lower = q[1L, ],
    upper = q[2L, ],
    n_failed = boot$n_failed,
    elapsed_sec = proc.time()[["elapsed"]] - started
  )
}

#' Contrast stage on the stored bulks: Wald and oracle intervals on every
#' bulk, bootstrap on the first `n_boot_bulks`.
# Workers of the contrast stage. They sit at top level and take every input
# as an argument: a closure defined inside run_C_contrasts() ships its
# whole frame (the benchmark, about 7 GB per worker) to each worker.
.C_wald_task <- function(x) {
  dplyr::mutate(
    contrast_intervals_one(x$bulk, x$p_hat, x$theta, x$cr),
    ID = x$ID,
    .before = 1L
  )
}

.C_boot_task <- function(x, thetas, n_boot, itmax, epsilon) {
  theta <- thetas[[x$k]]
  out <- withr::with_seed(
    x$seed,
    tryCatch(
      bootstrap_targets_one(
        x$y,
        theta,
        n_boot,
        itmax = itmax,
        epsilon = epsilon
      ),
      error = function(e) {
        tibble::tibble(method = "bootstrap", status = conditionMessage(e))
      }
    )
  )
  dplyr::mutate(out, ID = x$ID, sample = x$i, .before = 1L)
}

run_C_contrasts <- function(
  benchmark,
  config,
  n_boot_bulks,
  n_boot,
  cores = 1L,
  itmax = 100L,
  epsilon = 1e-6,
  seed = 1L,
  boot_scenarios = seq_len(nrow(config))
) {
  opt <- benchmark$optimisation
  opt <- opt[opt$algorithm == "DeCovarT (L-BFGS-B)", ]
  mapper <- function(x, f, ...) {
    if (cores > 1L) {
      furrr::future_map(x, f, ..., .options = furrr::furrr_options(seed = TRUE))
    } else {
      lapply(x, f, ...)
    }
  }
  wald_inputs <- lapply(seq_len(nrow(config)), function(k) {
    bulk <- benchmark$data[[k]]$bulk
    rows <- opt[opt$ID == config$ID[[k]], ]
    cr <- unlist(config[k, paste0("cr_width_", rownames(C_TARGETS))])
    names(cr) <- rownames(C_TARGETS)
    list(
      ID = config$ID[[k]],
      bulk = bulk,
      theta = config$true_theta[[k]],
      cr = cr,
      p_hat = t(as.matrix(rows[match(colnames(bulk), rows$sample_id), C_TYPES]))
    )
  })
  wald <- mapper(wald_inputs, .C_wald_task)
  rm(wald_inputs)
  tasks <- tidyr::expand_grid(k = boot_scenarios, i = seq_len(n_boot_bulks))
  boot_inputs <- lapply(seq_len(nrow(tasks)), function(r) {
    k <- tasks$k[[r]]
    i <- tasks$i[[r]]
    list(
      k = k,
      i = i,
      ID = config$ID[[k]],
      seed = seed + 100000L * k + i,
      y = benchmark$data[[k]]$bulk[, i]
    )
  })
  boot <- mapper(
    boot_inputs,
    .C_boot_task,
    thetas = config$true_theta,
    n_boot = n_boot,
    itmax = itmax,
    epsilon = epsilon
  )
  dplyr::bind_rows(dplyr::bind_rows(wald), dplyr::bind_rows(boot))
}

# Competitors -----------------------------------------------------------------

# Long rows of a types x samples estimate (as run_competitor_batch()).
.competitor_long <- function(
  id,
  algorithm,
  estimate,
  types,
  n_bulk,
  elapsed,
  status
) {
  values <- function(x) {
    if (is.null(x)) {
      return(rep(NA_real_, n_bulk * length(types)))
    }
    as.numeric(as.matrix(x)[types, , drop = FALSE])
  }
  tibble::tibble(
    scenario_id = id,
    algorithm = algorithm,
    replicate = rep(seq_len(n_bulk), each = length(types)),
    celltype = rep(types, times = n_bulk),
    estimate = values(estimate),
    lower = values(attr(estimate, "lower")),
    upper = values(attr(estimate, "upper")),
    elapsed_sec = elapsed / n_bulk,
    status = status
  )
}

#' Reference panel whose sample mean and covariance (divisor C - 1) equal
#' the truth exactly.
moment_matched_panel <- function(mu_j, sigma_j, n_cells, seed) {
  g <- length(mu_j)
  stopifnot(n_cells > g)
  z <- withr::with_seed(seed, matrix(stats::rnorm(g * n_cells), g, n_cells))
  z <- z - rowMeans(z)
  w <- backsolve(chol(tcrossprod(z) / (n_cells - 1)), z, transpose = TRUE)
  mu_j + crossprod(chol(sigma_j), w)
}

#' Inputs of the competitor stage for one scenario: the raw bulk and the
#' bulk per cell y / n, the true moments, and a moment-matched reference
#' panel with 4 pseudo-individuals. Nothing is rounded or clipped; the
#' negative values are counted.
competitor_input <- function(theta, id, bulk, n_reference) {
  mu <- theta$mu
  types <- colnames(mu)
  reference <- lapply(stats::setNames(seq_along(types), types), function(j) {
    x <- moment_matched_panel(
      mu[, j],
      theta$sigma[,, j],
      n_reference,
      theta$reference_seed + j
    )
    dimnames(x) <- list(
      rownames(mu),
      paste0(types[[j]], "_", seq_len(n_reference))
    )
    x
  })
  cell_type <- rep(types, each = n_reference)
  individual <- paste0(
    "ind_",
    pseudo_individuals(cell_type, n_pseudo = 4L, seed = theta$reference_seed)
  )
  list(
    ID = id,
    mu = mu,
    sigma = theta$sigma,
    bulk = bulk,
    bulk_per_cell = bulk / theta$n_cells,
    reference = reference,
    reference_counts = t(do.call(cbind, reference)),
    cell_type = cell_type,
    individual = individual,
    n_negative = c(
      bulk = sum(bulk < 0),
      reference = sum(vapply(reference, function(r) sum(r < 0), numeric(1)))
    )
  )
}

# The R-side competitors of one scenario; every failure is kept as a status.
competitor_one <- function(input) {
  types <- colnames(input$mu)
  n_bulk <- ncol(input$bulk)
  calls <- list(
    "DECALS" = function() {
      DeCovarT::deconvolute_decals(input$bulk_per_cell, input$mu, input$sigma)
    },
    "DWLS" = function() {
      DeCovarT::deconvolute_dwls(input$bulk_per_cell, input$mu)
    },
    "DeMixSC (wNNLS)" = function() {
      DeCovarT::deconvolute_demixsc(input$bulk_per_cell, input$mu)
    },
    "SCDC" = function() {
      DeCovarT::deconvolute_scdc(
        input$bulk,
        input$reference_counts,
        input$cell_type
      )
    },
    "MuSiC" = function() {
      DeCovarT::deconvolute_music(
        input$bulk,
        input$reference_counts,
        input$cell_type,
        input$individual
      )
    }
  )
  dplyr::bind_rows(lapply(names(calls), function(algorithm) {
    started <- proc.time()[["elapsed"]]
    estimate <- tryCatch(
      suppressWarnings(suppressMessages(calls[[algorithm]]())),
      error = function(e) e
    )
    elapsed <- proc.time()[["elapsed"]] - started
    if (inherits(estimate, "error")) {
      return(.competitor_long(
        input$ID,
        algorithm,
        NULL,
        types,
        n_bulk,
        elapsed,
        paste("error:", conditionMessage(estimate))
      ))
    }
    .competitor_long(
      input$ID,
      algorithm,
      estimate,
      types,
      n_bulk,
      elapsed,
      "ok"
    )
  }))
}

#' Every competitor on the selected scenarios
run_C_competitors <- function(benchmark, config, ids, n_reference, cores = 1L) {
  inputs <- lapply(ids, function(i) {
    competitor_input(
      config$true_theta[[i]],
      config$ID[[i]],
      benchmark$data[[i]]$bulk,
      n_reference
    )
  })
  negatives <- dplyr::bind_rows(lapply(inputs, function(x) {
    tibble::tibble(
      ID = x$ID,
      bulk = x$n_negative[["bulk"]],
      reference = x$n_negative[["reference"]]
    )
  }))
  r_side <- if (cores > 1L) {
    furrr::future_map(
      inputs,
      competitor_one,
      .options = furrr::furrr_options(seed = TRUE)
    )
  } else {
    lapply(inputs, competitor_one)
  }
  batch <- function(methods, raw) {
    scenarios <- lapply(inputs, function(x) {
      list(
        scenario_id = x$ID,
        bulk = if (raw) x$bulk else x$bulk_per_cell,
        reference = x$reference,
        individual = split(x$individual, x$cell_type)[colnames(x$mu)],
        mean_signature_matrix = x$mu,
        Sigma = x$sigma
      )
    })
    tryCatch(
      run_competitor_batch(scenarios, methods = methods, workers = cores),
      error = function(e) {
        cli::cli_alert_warning("{methods}: {conditionMessage(e)}")
        NULL
      }
    )
  }
  list(
    estimates = dplyr::bind_rows(
      dplyr::bind_rows(r_side),
      batch("ReDeconv", raw = FALSE),
      batch(c("MEAD", "RNA-Sieve"), raw = TRUE)
    ),
    negatives = negatives
  )
}

#' Score the competitors with the likelihood of their n
score_C_competitors <- function(benchmark, competitors, config) {
  ids <- which(config$ID %in% competitors$scenario_id)
  scored <- lapply(split(ids, config$n_cells[ids]), function(group) {
    stub <- list(
      data = lapply(benchmark$data[group], function(d) d[c("bulk", "truth")])
    )
    score_competitors(
      stub,
      competitors,
      config[group, ],
      likelihood = crn_single_cell_likelihood(config$n_cells[[group[[1L]]]])
    )
  })
  for (name in c("monte_carlo", "optimisation", "intervals")) {
    benchmark[[name]] <- dplyr::bind_rows(
      benchmark[[name]],
      dplyr::bind_rows(lapply(scored, `[[`, name))
    )
  }
  for (name in c("global", "cell_type")) {
    benchmark$regression[[name]] <- dplyr::bind_rows(
      benchmark$regression[[name]],
      dplyr::bind_rows(lapply(scored, function(s) s$regression[[name]]))
    )
  }
  benchmark
}

# Metrics -----------------------------------------------------------------------

#' Per-bulk errors of every scored target (marginals, contrasts), one row
#' per (ID, algorithm, sample_id, target).
C_errors <- function(benchmark) {
  opt <- benchmark$optimisation
  truth <- do.call(
    rbind,
    lapply(benchmark$theta_true, function(th) th$p[C_TYPES])
  )
  err <- (as.matrix(opt[C_TYPES]) - truth[opt$ID, , drop = FALSE]) %*%
    t(C_TARGETS)
  tibble::tibble(
    ID = rep(opt$ID, ncol(err)),
    algorithm = rep(opt$algorithm, ncol(err)),
    sample_id = rep(opt$sample_id, ncol(err)),
    target = rep(colnames(err), each = nrow(err)),
    error = as.numeric(err)
  )
}

#' One row per (scenario, method, target): bias, RMSE and its Monte Carlo
#' standard error (delta method), and the paired RMSE difference to
#' `reference` with its standard error. "global" is the RMSE over the four
#' proportions.
C_rmse <- function(benchmark, reference = "GLS (oracle)") {
  e <- C_errors(benchmark)
  glob <- e[e$target %in% C_TYPES, ] |>
    dplyr::summarise(
      sq = mean(.data$error^2),
      .by = c("ID", "algorithm", "sample_id")
    ) |>
    dplyr::mutate(target = "global", .before = "sq")
  per <- dplyr::bind_rows(
    dplyr::mutate(e, sq = .data$error^2),
    glob
  )
  ref <- per[
    per$algorithm == reference,
    c("ID", "sample_id", "target", "sq")
  ] |>
    dplyr::rename(sq_ref = "sq")
  per |>
    dplyr::left_join(ref, by = c("ID", "sample_id", "target")) |>
    dplyr::summarise(
      n_bulks = sum(is.finite(.data$sq)),
      bias = mean(.data$error, na.rm = TRUE),
      rmse = sqrt(mean(.data$sq, na.rm = TRUE)),
      rmse_ref = sqrt(mean(.data$sq_ref[is.finite(.data$sq)], na.rm = TRUE)),
      mcse = stats::sd(.data$sq, na.rm = TRUE) /
        (2 * .data$rmse * sqrt(.data$n_bulks)),
      delta = .data$rmse - .data$rmse_ref,
      delta_mcse = stats::sd(
        .data$sq / (2 * .data$rmse) - .data$sq_ref / (2 * .data$rmse_ref),
        na.rm = TRUE
      ) /
        sqrt(.data$n_bulks),
      .by = c("ID", "algorithm", "target")
    ) |>
    dplyr::left_join(benchmark$config, by = "ID")
}

# CP1 smoke checks ----------------------------------------------------------------

#' Checks of the smoke run: DeCovarT = GLS (oracle) on interior bulks of
#' the EEE families (matched, and spherical D = I), optimiser tolerance,
#' runtime per bulk.
C_advanced_simulation_smoke_checks <- function(
  benchmark,
  config,
  itmax,
  epsilon
) {
  opt <- benchmark$optimisation
  wide <- function(alg) {
    x <- opt[opt$algorithm == alg, c("ID", "sample_id", C_TYPES)]
    x[order(x$ID, x$sample_id), ]
  }
  dec <- wide("DeCovarT (L-BFGS-B)")
  gls <- wide("GLS (oracle)")
  stopifnot(identical(dec$ID, gls$ID), identical(dec$sample_id, gls$sample_id))
  eee <- dec$ID %in% config$ID[config$cov_family == "EEE"]
  interior <- apply(as.matrix(gls[C_TYPES]), 1L, min) > 1e-3
  gap <- apply(abs(as.matrix(dec[C_TYPES]) - as.matrix(gls[C_TYPES])), 1L, max)
  # Log-likelihood of GLS (oracle) minus that of DeCovarT: zero when both
  # reach the same maximum; the gap in p can stay larger along flat directions.
  rows <- which(eee & interior)
  dll <- vapply(
    rows,
    function(r) {
      k <- match(dec$ID[[r]], config$ID)
      theta <- config$true_theta[[k]]
      y <- benchmark$data[[k]]$bulk[, dec$sample_id[[r]]]
      ll <- function(p) {
        loglik_single_cell(
          p,
          y,
          theta$mu,
          theta$sigma,
          theta$n_cells,
          theta$n_cells
        )
      }
      ll(as.numeric(gls[r, C_TYPES])) - ll(as.numeric(dec[r, C_TYPES]))
    },
    numeric(1)
  )
  matched <- tibble::tibble(
    check = "matched EEE: |DeCovarT - GLS (oracle)| on interior bulks",
    n = length(rows),
    max = max(gap[rows]),
    q95 = stats::quantile(gap[rows], 0.95),
    max_loglik_gap = max(dll)
  )
  # Spherical EEE: D = I, every type kappa I.
  k <- which(
    config$cov_family == "EEE" &
      config$n_genes == min(C_G) &
      config$n_cells == C_N0 &
      config$rho == C_RHO[[1L]]
  )[[1L]]
  theta <- config$true_theta[[k]]
  sigma_iso <- array(diag(nrow(theta$mu)), dim(theta$sigma))
  bulk <- benchmark$data[[k]]$bulk
  n <- theta$n_cells
  sph <- vapply(
    seq_len(ncol(bulk)),
    function(i) {
      y <- bulk[, i]
      a <- deconvolute_single_cell(
        y,
        theta$mu,
        sigma_iso,
        epsilon = epsilon,
        itmax = itmax,
        mean_scale = n,
        variance_scale = n,
        optimiser = "lbfgsb"
      )$composition
      b <- deconvolute_ratios_gls(
        y / n,
        theta$mu,
        sigma_iso,
        p_frozen = theta$p,
        law = "single_cell"
      )
      if (min(b) > 1e-3) max(abs(a - b)) else NA_real_
    },
    numeric(1)
  )
  spherical <- tibble::tibble(
    check = "spherical EEE (D = I): |DeCovarT - GLS (oracle)| on interior bulks",
    n = sum(is.finite(sph)),
    max = max(sph, na.rm = TRUE),
    q95 = stats::quantile(sph, 0.95, na.rm = TRUE)
  )
  # Tolerance: refit with itmax 1000 and epsilon 1e-10 at the largest G.
  ks <- which(
    config$n_genes == max(C_G) &
      config$cov_family == "EEV" &
      config$rho == C_RHO[[1L]]
  )
  tol <- unlist(lapply(ks, function(k) {
    theta <- config$true_theta[[k]]
    bulk <- benchmark$data[[k]]$bulk
    n <- theta$n_cells
    vapply(
      seq_len(min(5L, ncol(bulk))),
      function(i) {
        fit <- function(it, eps) {
          deconvolute_single_cell(
            bulk[, i],
            theta$mu,
            theta$sigma,
            epsilon = eps,
            itmax = it,
            mean_scale = n,
            variance_scale = n,
            optimiser = "lbfgsb"
          )$composition
        }
        max(abs(fit(itmax, epsilon) - fit(5000L, 1e-15)))
      },
      numeric(1)
    )
  }))
  tolerance <- tibble::tibble(
    check = sprintf(
      "L-BFGS-B: itmax %d -> 5000, epsilon %g -> 1e-15 (G = %d)",
      itmax,
      epsilon,
      max(C_G)
    ),
    n = length(tol),
    max = max(tol),
    q95 = stats::quantile(tol, 0.95)
  )
  dplyr::bind_rows(matched, spherical, tolerance)
}

# Benchmark ----
run_C_benchmark_main <- function() {
  SMOKE <- identical(Sys.getenv("C_SMOKE"), "1")
  N_REPLICATES <- if (SMOKE) 10L else 1000L
  N_BOOT <- if (SMOKE) 19L else 999L
  N_BOOT_BULKS <- if (SMOKE) {
    2L
  } else {
    as.integer(Sys.getenv("C_BOOT_BULKS", "200"))
  }
  C_REFERENCE <- 500L
  CORES <- as.integer(Sys.getenv("C_CORES", if (SMOKE) "8" else "38"))
  POSTPROCESS_ONLY <- identical(Sys.getenv("C_POSTPROCESS_ONLY"), "1")
  RESUME <- identical(Sys.getenv("C_RESUME"), "1")
  OUT_DIR <- file.path(
    "output",
    if (SMOKE) "C_advanced_simulation_smoke" else "C_advanced_simulation"
  )
  BENCHMARK_FILE <- file.path(OUT_DIR, "C_advanced_simulation_benchmark.rds")
  CHECKPOINT_FILE <- file.path(
    OUT_DIR,
    "C_advanced_simulation_checkpoint_main.rds"
  )
  SEED <- 20261208L
  # CP1: at epsilon 1e-6 (factr 4.5e9) L-BFGS-B stopped up to 0.09 from the
  # matched-EEE optimum; 1e-14 reaches it to 2e-10 nats at about 0.02 s a fit.
  ITMAX <- 1000L
  EPSILON <- 1e-14

  library(DeCovarT)
  local({
    a <- 0.5^abs(outer(seq_len(64L), seq_len(64L), "-"))
    if (
      max(abs(crossprod(chol(a)) - a)) > 1e-10 ||
        max(abs(solve(a) %*% a - diag(64L))) > 1e-8
    ) {
      stop(
        "BLAS returns wrong chol()/solve(); set OPENBLAS_CORETYPE=Haswell ",
        "before starting R.",
        call. = FALSE
      )
    }
  })
  source(file.path("scripts", "benchmark_metrics", "benchmark_artefacts.R"))
  dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
  cli::cli_h1("Appendix C: hierarchical advanced simulation")

  if (!POSTPROCESS_ONLY) {
    config <- C_config(SEED)
    design <- config[setdiff(names(config), "true_theta")]
    utils::write.csv(
      design,
      file.path(OUT_DIR, "C_advanced_simulation_design.csv"),
      row.names = FALSE
    )
    cp0 <- C_check_design(config)
    for (k in names(cp0)) {
      if (cp0[[k]]) {
        cli::cli_alert_success("CP0 {k}")
      } else {
        cli::cli_alert_danger("CP0 {k}")
      }
    }
    if (!all(cp0)) {
      stop("CP0 failed: ", toString(names(cp0)[!cp0]), call. = FALSE)
    }
    cli::cli_alert_info(
      "{.val {nrow(config)}} scenarios, N = {.val {N_REPLICATES}}, bootstrap B = {.val {N_BOOT}} on {.val {N_BOOT_BULKS}} bulks, {.val {CORES}} workers."
    )
    if (CORES > 1L) {
      future::plan(future::multisession, workers = CORES)
    }
    started <- proc.time()[["elapsed"]]

    if (RESUME && file.exists(CHECKPOINT_FILE)) {
      run <- readRDS(CHECKPOINT_FILE)
    } else {
      cli::cli_h2("Benchmark stage")
      run <- run_C_benchmark(
        config,
        n_replicates = N_REPLICATES,
        cores = CORES,
        seed = SEED,
        itmax = ITMAX,
        epsilon = EPSILON
      )
      run$theta_true <- stats::setNames(config$true_theta, config$ID)
      saveRDS(run, CHECKPOINT_FILE)
    }
    cli::cli_alert_info(
      "Benchmark stage: {.val {round(proc.time()[['elapsed']] - started)}} s."
    )

    cli::cli_h2("Contrast intervals and bootstrap")
    t1 <- proc.time()[["elapsed"]]
    run$contrast_intervals <- run_C_contrasts(
      run,
      config,
      N_BOOT_BULKS,
      N_BOOT,
      cores = CORES,
      itmax = ITMAX,
      epsilon = EPSILON,
      seed = SEED
    )
    cli::cli_alert_info(
      "Contrast stage: {.val {round(proc.time()[['elapsed']] - t1)}} s."
    )

    cli::cli_h2("Competitors")
    t2 <- proc.time()[["elapsed"]]
    comp <- run_C_competitors(
      run,
      config,
      seq_len(nrow(config)),
      n_reference = C_REFERENCE,
      cores = CORES
    )
    run$competitor_status <- unique(comp$estimates[c(
      "scenario_id",
      "algorithm",
      "status"
    )])
    run$negatives <- comp$negatives
    run <- score_C_competitors(run, comp$estimates, config)
    cli::cli_alert_info(
      "Competitor stage: {.val {round(proc.time()[['elapsed']] - t2)}} s; negative values: bulk {.val {sum(comp$negatives$bulk)}}, reference {.val {sum(comp$negatives$reference)}}."
    )

    if (SMOKE) {
      run$smoke_checks <- C_advanced_simulation_smoke_checks(
        run,
        config,
        ITMAX,
        EPSILON
      )
      print(run$smoke_checks)
    }
    meta <- benchmark_meta(SEED, N_REPLICATES, C_REFERENCE)
    meta$n_boot <- N_BOOT
    meta$n_boot_bulks <- N_BOOT_BULKS
    meta$cp0 <- cp0
    meta$elapsed_sec <- proc.time()[["elapsed"]] - started
    save_benchmark(run, config, meta, BENCHMARK_FILE)
    cli::cli_alert_success(
      "Benchmark finished in {.val {round(meta$elapsed_sec)}} s."
    )
  }
  cli::cli_alert_success("Appendix C written to {.file {OUT_DIR}}.")
}

# Information mosaic ----
.mixture <- function(sigma, w) apply(sweep(sigma, 3L, w, "*"), c(1L, 2L), sum)
balance_labels <- c(
  b1 = "b1: CT1 - CT2",
  b2 = "b2: CT3 - CT4",
  b3 = "b3: parents"
)

design_at <- function(g, rho, family = "EEV", p = C_COMPOSITIONS$C1) {
  d <- hierarchical_eev_design(
    g,
    delta = C_DELTA,
    n0 = C_N0,
    f_target = C_F_TARGET,
    rho_children = rho,
    family = family,
    p_true = p
  )
  colnames(d$mu) <- C_TYPES
  dimnames(d$sigma)[[3L]] <- C_TYPES
  d
}

# a. Mean hierarchy -------------------------------------------------------------
hierarchy_panel <- function(rho) {
  d <- design_at(80L, rho)
  r <- stats::cor(d$mu)
  cosine <- crossprod(d$mu) / tcrossprod(sqrt(colSums(d$mu^2)))
  tree <- ggdendro::dendro_data(stats::hclust(stats::as.dist(1 - r), "average"))
  dendro <- ggplot(ggdendro::segment(tree)) +
    geom_segment(aes(
      x = .data$x,
      y = .data$y,
      xend = .data$xend,
      yend = .data$yend
    )) +
    geom_text(
      data = ggdendro::label(tree),
      aes(.data$x, .data$y, label = .data$label),
      vjust = 1.6,
      family = font,
      size = 3.4
    ) +
    scale_y_continuous(
      "1 - Pearson correlation",
      expand = expansion(add = c(0.25, 0.05))
    ) +
    labs(title = sprintf("rho = %.2f", rho), x = NULL) +
    theme_fig() +
    theme(axis.text.x = element_blank(), panel.grid = element_blank())
  cells <- expand.grid(row = C_TYPES, col = C_TYPES, stringsAsFactors = FALSE)
  i <- match(cells$row, C_TYPES)
  j <- match(cells$col, C_TYPES)
  cells$value <- ifelse(
    i > j,
    r[cbind(i, j)],
    ifelse(i < j, cosine[cbind(i, j)], NA)
  )
  cells$label <- ifelse(
    i == j,
    "",
    sprintf(ifelse(i > j, "%.2f", "%.5f"), cells$value)
  )
  cells$what <- ifelse(i > j, "Pearson", ifelse(i < j, "cosine", ""))
  heat <- ggplot(cells, aes(.data$col, .data$row)) +
    geom_tile(aes(fill = .data$value), colour = "white") +
    geom_text(aes(label = .data$label), family = font, size = 3) +
    scale_fill_gradient2(
      "similarity",
      low = "#2166AC",
      mid = "#F7F7F7",
      high = "#B2182B",
      midpoint = 0,
      limits = c(-1, 1),
      na.value = "grey92"
    ) +
    scale_y_discrete(limits = rev(C_TYPES)) +
    labs(x = "lower: Pearson correlation; upper: uncentred cosine", y = NULL) +
    theme_fig() +
    theme(panel.grid = element_blank())
  dendro + heat + plot_layout(widths = c(1, 1.3))
}

profile_scenario <- function(
  g = 80L,
  rho = 0.99,
  comp = "C1",
  n = C_N0,
  n_grid = 61L
) {
  cfg <- C_config()
  row <- cfg[
    cfg$n_genes == g &
      cfg$rho == rho &
      cfg$cov_family == "EEV" &
      cfg$composition == comp &
      cfg$n_cells == n,
  ]
  theta <- row$true_theta[[1L]]
  y <- crn_single_cell_likelihood(n)$simulate(
    theta$mu,
    theta$sigma,
    theta,
    1L
  )$Y[, 1L]
  b <- theta$basis
  p_star <- as.numeric(theta$p)
  z_star <- drop(crossprod(b, p_star - 0.25))
  diag_sigma <- diagonal_sigma(theta$sigma)
  s_star <- .mixture(theta$sigma, p_star)
  parts <- function(p, sigma, frozen = NULL) {
    s <- if (is.null(frozen)) .mixture(sigma, p) else frozen
    r <- y - n * drop(theta$mu %*% p)
    ch <- chol(n * s)
    w <- backsolve(ch, r, transpose = TRUE)
    c(logdet = -sum(log(diag(ch))), quad = -0.5 * sum(w^2))
  }
  # Expected log-likelihood under the truth, E over y ~ N(n mu p*, n S*).
  parts_expected <- function(p, sigma, frozen = NULL) {
    s <- if (is.null(frozen)) .mixture(sigma, p) else frozen
    ch <- chol(n * s)
    m <- n * drop(theta$mu %*% (p_star - p))
    w <- backsolve(ch, m, transpose = TRUE)
    inv <- chol2inv(ch)
    c(
      logdet = -sum(log(diag(ch))),
      quad = -0.5 * (sum(inv * (n * s_star)) + sum(w^2))
    )
  }
  curves <- list()
  for (q in 1:3) {
    sd_q <- 1 /
      sqrt(fisher_split(
        p_star,
        theta$mu,
        theta$sigma,
        "single_cell",
        n,
        basis = b
      )$tangent$total[q, q])
    # Grid of +-4 SD, cut at 97% of the distance to the simplex boundary along b_q.
    step <- b[, q]
    room <- function(dir) min((p_star / -(dir * step))[dir * step < 0])
    zq <- z_star[[q]] +
      seq(
        max(-4 * sd_q, -0.97 * room(-1)),
        min(4 * sd_q, 0.97 * room(1)),
        length.out = n_grid
      )
    for (what in c("observed", "expected")) {
      f_parts <- if (what == "observed") parts else parts_expected
      for (model in c("full", "GLS (frozen at p*)", "diagonal")) {
        sigma <- if (model == "diagonal") diag_sigma else theta$sigma
        frozen <- if (model == "GLS (frozen at p*)") s_star
        other <- z_star[-q]
        for (k in seq_along(zq)) {
          obj <- function(u) {
            z <- numeric(3)
            z[q] <- zq[[k]]
            z[-q] <- u
            p <- 0.25 + drop(b %*% z)
            if (min(p) <= 1e-9) {
              return(1e12)
            }
            -sum(f_parts(p, sigma, frozen))
          }
          if (obj(other) >= 1e12) {
            other <- z_star[-q]
          }
          fit <- stats::optim(
            other,
            obj,
            method = "Nelder-Mead",
            control = list(reltol = 1e-12, maxit = 2000)
          )
          other <- fit$par
          if (fit$value >= 1e12) {
            next
          }
          z <- numeric(3)
          z[q] <- zq[[k]]
          z[-q] <- other
          pr <- f_parts(0.25 + drop(b %*% z), sigma, frozen)
          curves[[length(curves) + 1L]] <- tibble::tibble(
            balance = names(balance_labels)[[q]],
            surface = what,
            model = model,
            z = zq[[k]],
            z_star = z_star[[q]],
            total = sum(pr),
            logdet = pr[["logdet"]],
            quad = pr[["quad"]]
          )
        }
      }
    }
  }
  dplyr::bind_rows(curves)
}

run_C_information_mosaic <- function(
  out_dir = file.path("output", "C_advanced_simulation")
) {
  OUT_DIR <- out_dir
  dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
  font <- if ("Noto Sans" %in% systemfonts::system_fonts()$family) {
    "Noto Sans"
  } else {
    "sans"
  }
  theme_fig <- function(base_size = 11) {
    theme_decovart_facets(base_size = base_size) +
      theme(text = element_text(family = font), legend.position = "bottom")
  }
  save_svg <- function(plot, name, width, height) {
    ggsave(
      file.path(OUT_DIR, paste0(name, ".svg")),
      plot,
      device = svglite::svglite,
      width = width,
      height = height
    )
  }
  fig_a <- (hierarchy_panel(0.99) / hierarchy_panel(0.90)) +
    plot_annotation(
      title = "The common shift makes every uncentred cosine about 1; the Pearson correlation keeps the hierarchy",
      caption = "G = 80, EEV. Child correlation rho set by the parent amplitude at fixed child information."
    )
  save_svg(fig_a, "C_advanced_simulation_a_mean_hierarchy", 11, 8)

  # b. Information blocks -----------------------------------------------------------
  blocks <- dplyr::bind_rows(lapply(c("C1", "C4"), function(comp) {
    p <- C_COMPOSITIONS[[comp]]
    d <- design_at(80L, 0.99, p = p)
    info <- fisher_split(
      p,
      d$mu,
      d$sigma,
      "single_cell",
      C_N0,
      basis = d$basis
    )$tangent
    dplyr::bind_rows(lapply(
      c(mean = "mean", cov = "cov", total = "total"),
      function(k) {
        m <- info[[k]]
        tibble::tibble(
          composition = sprintf("p* = (%s)", paste(p, collapse = ", ")),
          part = c(mean = "I_T mean", cov = "I_T cov", total = "I_T")[[k]],
          row = rep(names(balance_labels), 3L),
          col = rep(names(balance_labels), each = 3L),
          value = as.numeric(m)
        )
      }
    ))
  }))
  blocks$part <- factor(blocks$part, c("I_T mean", "I_T cov", "I_T"))
  fig_b <- ggplot(blocks, aes(.data$col, .data$row)) +
    geom_tile(
      aes(fill = sign(.data$value) * log10(1 + abs(.data$value))),
      colour = "white"
    ) +
    # Entries below 1e-6 are rounding noise of exact zeros (V55c, V55e).
    geom_text(
      aes(
        label = formatC(
          ifelse(abs(.data$value) < 1e-6, 0, .data$value),
          format = "fg",
          digits = 3
        )
      ),
      family = font,
      size = 3
    ) +
    scale_fill_gradient2(
      "sign x log10(1 + |I|)",
      low = "#2166AC",
      mid = "#F7F7F7",
      high = "#B2182B"
    ) +
    scale_y_discrete(limits = rev(names(balance_labels))) +
    facet_grid(composition ~ part) +
    labs(
      x = NULL,
      y = NULL,
      title = "The covariance informs b1 and b2 only; the parent balance b3 decouples at every composition",
      caption = "Tangent information on the balances, G = 80, n = 1000, EEV, rho = 0.99 (fisher_split(basis = ))."
    ) +
    theme_fig() +
    theme(panel.grid = element_blank())
  save_svg(fig_b, "C_advanced_simulation_b_information_blocks", 11, 6.5)

  # c. Share and width as n grows ------------------------------------------------------
  grid_n <- round(10^seq(1.5, 5, length.out = 40))
  curves <- dplyr::bind_rows(lapply(c(40L, 80L, 160L), function(g) {
    dplyr::bind_rows(lapply(c("C1", "C4"), function(comp) {
      p <- C_COMPOSITIONS[[comp]]
      d <- design_at(g, 0.99, p = p)
      dplyr::bind_rows(lapply(grid_n, function(n) {
        x <- C_descriptors(d, p, n)
        tibble::tibble(
          G = g,
          composition = comp,
          n = n,
          balance = c("b1", "b2"),
          f_cov = c(x$f_cov_b1, x$f_cov_b2),
          width = c(x$`cr_width_CT1 - CT2`, x$`cr_width_CT3 - CT4`),
          width_gls = c(x$`cr_width_gls_CT1 - CT2`, x$`cr_width_gls_CT3 - CT4`)
        )
      }))
    }))
  }))
  curves$composition <- factor(
    curves$composition,
    c("C1", "C4"),
    c("p* = (.25, .25, .25, .25)", "p* = (.55, .05, .30, .10)")
  )
  curves$balance <- factor(
    curves$balance,
    names(balance_labels)[1:2],
    balance_labels[1:2]
  )
  design_n <- data.frame(n = C_N)
  share <- ggplot(
    curves[curves$G == 80L, ],
    aes(.data$n, .data$f_cov, colour = .data$balance)
  ) +
    geom_vline(
      data = design_n,
      aes(xintercept = .data$n),
      colour = "grey80",
      linetype = "dashed"
    ) +
    geom_line(linewidth = 0.8) +
    scale_x_log10() +
    scale_y_continuous("f_cov(b_q)", limits = c(0, 1)) +
    scale_colour_manual(NULL, values = c("#B2182B", "#2166AC")) +
    facet_wrap(~composition) +
    labs(x = "cells per bulk n", subtitle = "G = 80") +
    theme_fig()
  width <- ggplot(
    curves,
    aes(
      .data$n,
      .data$width,
      colour = .data$balance,
      linetype = factor(.data$G)
    )
  ) +
    geom_vline(
      data = design_n,
      aes(xintercept = .data$n),
      colour = "grey80",
      linetype = "dashed"
    ) +
    geom_line(linewidth = 0.7) +
    scale_x_log10() +
    scale_y_log10("95% Cramer-Rao width of the contrast") +
    scale_colour_manual(NULL, values = c("#B2182B", "#2166AC")) +
    scale_linetype_manual("G", values = c("dotted", "dashed", "solid")) +
    facet_wrap(~composition) +
    labs(x = "cells per bulk n") +
    theme_fig()
  fig_c <- (share / width) +
    plot_annotation(
      title = "The covariance share falls with n; the widths shrink with G",
      caption = "Dashed verticals: the simulated n. Widths of p1 - p2 and p3 - p4 from the full tangent information, EEV, rho = 0.99."
    )
  save_svg(fig_c, "C_advanced_simulation_c_share_and_width", 10, 8)

  # d. Contrast profile likelihoods -------------------------------------------------------
  prof <- profile_scenario()
  long <- dplyr::bind_rows(
    dplyr::transmute(
      prof,
      .data$balance,
      .data$surface,
      .data$z,
      .data$z_star,
      row = ifelse(.data$model == "full", "full likelihood", .data$model),
      value = .data$total
    ),
    dplyr::transmute(
      prof[prof$model == "full", ],
      .data$balance,
      .data$surface,
      .data$z,
      .data$z_star,
      row = "log-determinant term",
      value = .data$logdet
    ),
    dplyr::transmute(
      prof[prof$model == "full", ],
      .data$balance,
      .data$surface,
      .data$z,
      .data$z_star,
      row = "quadratic term",
      value = .data$quad
    )
  ) |>
    dplyr::mutate(
      value = .data$value - max(.data$value),
      .by = c("balance", "surface", "row")
    )
  long$row <- factor(
    long$row,
    c(
      "full likelihood",
      "log-determinant term",
      "quadratic term",
      "GLS (frozen at p*)",
      "diagonal"
    )
  )
  long$balance <- factor(long$balance, names(balance_labels), balance_labels)
  fig_d <- ggplot(long, aes(.data$z, .data$value, linetype = .data$surface)) +
    geom_vline(aes(xintercept = .data$z_star), colour = "#B2182B") +
    geom_line(colour = "#1D4E89", linewidth = 0.7) +
    facet_grid(row ~ balance, scales = "free") +
    scale_linetype_manual(
      NULL,
      values = c(expected = "dashed", observed = "solid"),
      labels = c(expected = "expected under p*", observed = "first bulk")
    ) +
    labs(
      x = "balance coordinate b_q' p (others profiled out)",
      y = "log-likelihood minus its maximum (nats)",
      title = "Along CT1 - CT2 only the full likelihood is sharply curved; GLS and the diagonal model see the means alone",
      caption = "G = 80, n = 1000, EEV, rho = 0.99, p* = 1/4. Red: true value. Log-determinant and quadratic rows: the two terms of the full likelihood along its profile path."
    ) +
    theme_fig()
  save_svg(fig_d, "C_advanced_simulation_d_contrast_profiles", 11, 11)
  cli::cli_alert_success("Design figures written to {.file {OUT_DIR}}.")
}

# Likelihood-ratio contrasts ----
###############################################################################
###                                                                         ###
###     APPENDIX C - LIKELIHOOD-RATIO INTERVALS OF THE THREE CONTRASTS       ###
###     p1 - p2, p3 - p4 and the parent contrast, on the stored bulks       ###
###                                                                         ###
###############################################################################
#
# Inverts the likelihood-ratio test of u'p (confint_profile_single_cell(
# contrast = ), ledger V63) on the bulks stored in
# output/C_advanced_simulation/C_advanced_simulation_benchmark.rds. No bulk is simulated again. Scales are
# known (mean_scale = variance_scale = n), as for the marginal intervals of
# the benchmark. Scenarios: the 36 EEV scenarios with rho = 0.90.
#
# Install the current tree first (workers load the installed DeCovarT), then
#
#   OPENBLAS_CORETYPE=Haswell OPENBLAS_NUM_THREADS=1 \
#     C_LR_SMOKE=1 Rscript scripts/C_advanced_simulation.R
#   OPENBLAS_CORETYPE=Haswell OPENBLAS_NUM_THREADS=1 \
#     Rscript scripts/C_advanced_simulation.R > logs/C_lr_contrasts_2026-12-11.log 2>&1
#
# Smoke: one scenario (the anchor), 20 bulks, 4 workers.
# Self-check: on 20 bulks of the anchor, contrast = diag(4) gives the
# coordinate profile intervals to 1e-5.
# Output: output/C_advanced_simulation/C_advanced_simulation_lr_contrasts.rds, one row per bulk and contrast
# (ID, sample, method = "profile", target, estimate, truth, lower, upper,
# elapsed_sec), the layout of benchmark$contrast_intervals.
###############################################################################

lr_task <- function(x, contrasts) {
  rows <- lapply(seq_len(ncol(x$bulk)), function(i) {
    started <- proc.time()[["elapsed"]]
    ci <- tryCatch(
      DeCovarT::confint_profile_single_cell(
        x$bulk[, i],
        x$mu,
        x$sigma,
        mean_scale = x$n,
        variance_scale = x$n,
        contrast = contrasts
      ),
      error = function(e) {
        matrix(
          NA_real_,
          nrow(contrasts),
          3L,
          dimnames = list(rownames(contrasts), c("estimate", "lower", "upper"))
        )
      }
    )
    data.frame(
      ID = x$ID,
      sample = x$samples[[i]],
      method = "profile",
      target = rownames(contrasts),
      estimate = ci[, "estimate"],
      truth = drop(contrasts %*% x$p),
      lower = ci[, "lower"],
      upper = ci[, "upper"],
      elapsed_sec = proc.time()[["elapsed"]] - started
    )
  })
  do.call(rbind, rows)
}


run_C_lr_contrasts <- function() {
  SMOKE <- identical(Sys.getenv("C_LR_SMOKE"), "1")
  CORES <- as.integer(Sys.getenv("C_CORES", if (SMOKE) "4" else "38"))
  CHUNK <- 25L
  ANCHOR <- "MC_EEV_G080_r90_C3_n0250"
  IN_FILE <- file.path(
    "output",
    "C_advanced_simulation",
    "C_advanced_simulation_benchmark.rds"
  )
  OUT_FILE <- file.path(
    "output",
    "C_advanced_simulation",
    if (SMOKE) {
      "C_advanced_simulation_lr_contrasts_smoke.rds"
    } else {
      "C_advanced_simulation_lr_contrasts.rds"
    }
  )
  CONTRASTS <- rbind(
    "CT1 - CT2" = c(1, -1, 0, 0),
    "CT3 - CT4" = c(0, 0, 1, -1),
    "parents" = c(1, 1, -1, -1)
  )

  library(DeCovarT)
  cli::cli_h1("Appendix C: LR intervals of the contrasts")
  benchmark <- readRDS(IN_FILE)
  config <- benchmark$config
  keep <- config$cov_family == "EEV" & config$rho == 0.90
  ids <- if (SMOKE) ANCHOR else config$ID[keep]
  stopifnot(length(ids) == if (SMOKE) 1L else 36L)
  n_bulks <- if (SMOKE) 20L else ncol(benchmark$data[[1L]]$bulk)
  tasks <- unlist(
    lapply(ids, function(id) {
      k <- match(id, config$ID)
      theta <- benchmark$theta_true[[id]]
      bulk <- benchmark$data[[k]]$bulk[, seq_len(n_bulks), drop = FALSE]
      lapply(
        split(seq_len(n_bulks), ceiling(seq_len(n_bulks) / CHUNK)),
        function(s) {
          list(
            ID = id,
            samples = s,
            bulk = bulk[, s, drop = FALSE],
            mu = theta$mu,
            sigma = theta$sigma,
            n = theta$n_cells,
            p = as.numeric(theta$p)
          )
        }
      )
    }),
    recursive = FALSE
  )
  anchor_theta <- benchmark$theta_true[[ANCHOR]]
  anchor_bulk <- benchmark$data[[match(ANCHOR, config$ID)]]$bulk[, 1:20]
  rm(benchmark)
  invisible(gc())

  cli::cli_h2("Self-check: unit contrasts reproduce the coordinate intervals")
  unit <- diag(4)
  rownames(unit) <- colnames(anchor_theta$mu)
  gaps <- vapply(
    seq_len(ncol(anchor_bulk)),
    function(i) {
      args <- list(
        anchor_bulk[, i],
        anchor_theta$mu,
        anchor_theta$sigma,
        mean_scale = anchor_theta$n_cells,
        variance_scale = anchor_theta$n_cells
      )
      a <- do.call(confint_profile_single_cell, args)
      b <- do.call(confint_profile_single_cell, c(args, list(contrast = unit)))
      max(abs(a - b))
    },
    numeric(1)
  )
  cli::cli_alert_info(
    "max |coordinate - unit contrast| over 20 bulks: {signif(max(gaps), 3)}"
  )
  if (!(max(gaps) < 1e-5)) {
    stop(
      "Self-check failed: unit contrasts differ from the coordinate profile.",
      call. = FALSE
    )
  }
  cli::cli_alert_success("Self-check passed (< 1e-5).")

  cli::cli_alert_info(
    "{length(ids)} scenario(s), {n_bulks} bulks each, {length(tasks)} tasks, {CORES} workers."
  )
  started <- proc.time()[["elapsed"]]
  if (CORES > 1L) {
    future::plan(future::multisession, workers = CORES)
    out <- furrr::future_map(
      tasks,
      lr_task,
      contrasts = CONTRASTS,
      .options = furrr::furrr_options(seed = TRUE, scheduling = Inf)
    )
    future::plan(future::sequential)
  } else {
    out <- lapply(tasks, lr_task, contrasts = CONTRASTS)
  }
  result <- tibble::as_tibble(do.call(rbind, out))
  cli::cli_alert_info("Elapsed: {round(proc.time()[['elapsed']] - started)} s.")
  saveRDS(result, OUT_FILE)

  summary <- dplyr::summarise(
    result,
    n = dplyr::n(),
    n_na = sum(is.na(lower) | is.na(upper)),
    coverage = mean(lower <= truth & truth <= upper, na.rm = TRUE),
    mean_width = mean(upper - lower, na.rm = TRUE),
    .by = c(ID, target)
  )
  print(as.data.frame(summary), digits = 3)
  cli::cli_alert_success("Written {.file {OUT_FILE}} ({nrow(result)} rows).")
}

# Summary numbers ----
run_C_summary_numbers <- function() {
  suppressMessages({
    library(dplyr)
    library(tidyr)
    library(ggplot2)
    library(DeCovarT)
  })
  options(width = 220, pillar.sigfig = 3, dplyr.summarise.inform = FALSE)
  args <- commandArgs(trailingOnly = TRUE)
  file <- if (length(args) >= 1L) {
    args[[1]]
  } else {
    "output/C_advanced_simulation/C_advanced_simulation_benchmark.rds"
  }
  out_dir <- if (length(args) >= 2L) args[[2]] else dirname(file)
  b <- readRDS(file)
  cfg <- b$config
  show <- function(x, digits = 3) print(as.data.frame(x), digits = digits)
  font <- if ("Noto Sans" %in% systemfonts::system_fonts()$family) {
    "Noto Sans"
  } else {
    "sans"
  }
  theme_fig <- function() {
    theme_decovart_facets(base_size = 11) +
      theme(text = element_text(family = font), legend.position = "bottom")
  }

  cat(
    "meta:",
    b$meta$date,
    b$meta$git_commit,
    "N =",
    b$meta$n_replicates,
    "B =",
    b$meta$n_boot,
    "on",
    b$meta$n_boot_bulks,
    "bulks; elapsed",
    round(b$meta$elapsed_sec / 3600, 2),
    "h\n"
  )
  cat(
    "CP0:",
    paste(names(b$meta$cp0), b$meta$cp0, sep = " = ", collapse = "; "),
    "\n"
  )
  if (!is.null(b$smoke_checks)) {
    cat("\n== CP1 smoke checks ==\n")
    show(b$smoke_checks, 3)
  }
  cat(
    "\nNegative values: bulks",
    sum(b$negatives$bulk),
    "; reference panels",
    sum(b$negatives$reference),
    "\n"
  )
  cat("\n== Competitor status (scenarios per status) ==\n")
  show(count(b$competitor_status, algorithm, ok = status == "ok"))

  ladder <- c(
    "Barycentre (constant)",
    "OLS + renormalisation",
    "lsei",
    "WLS (oracle)",
    "WLS (feasible)",
    "GLS (oracle)",
    "GLS (feasible)",
    "Diagonal likelihood",
    "DeCovarT (L-BFGS-B)"
  )
  targets <- c("CT1 - CT2", "CT3 - CT4", "parents", "global")
  rmse <- C_rmse(b)
  cat(
    "\nScenarios x methods x targets:",
    nrow(rmse),
    "; bulks per row: ",
    paste(range(rmse$n_bulks), collapse = "-"),
    "\n"
  )
  cat("Bulks with an estimate, per method (min over scenarios):\n")
  show(
    rmse |>
      filter(target == "global") |>
      summarise(min_bulks = min(n_bulks), .by = algorithm)
  )

  cat("\n== RMSE per contrast, median over scenarios, by family and n ==\n")
  show(
    rmse |>
      filter(target %in% targets, algorithm %in% ladder) |>
      summarise(
        rmse = median(rmse),
        .by = c(cov_family, n_cells, target, algorithm)
      ) |>
      pivot_wider(names_from = c(target), values_from = rmse) |>
      arrange(cov_family, n_cells, match(algorithm, ladder))
  )

  cat(
    "\n== Competitors: RMSE / RMSE of GLS (oracle), median over scenarios ==\n"
  )
  show(
    rmse |>
      filter(!algorithm %in% ladder, target %in% targets) |>
      summarise(
        ratio = median(rmse / rmse_ref),
        .by = c(cov_family, n_cells, target, algorithm)
      ) |>
      pivot_wider(names_from = target, values_from = ratio) |>
      arrange(cov_family, n_cells, algorithm)
  )

  cat(
    "\n== DeCovarT - GLS (oracle): paired RMSE difference, EEV, rho = 0.99 ==\n"
  )
  paired <- rmse |>
    filter(algorithm == "DeCovarT (L-BFGS-B)", target %in% targets)
  show(
    paired |>
      filter(cov_family == "EEV", rho == 0.99) |>
      transmute(
        n_genes,
        composition,
        n_cells,
        target,
        delta = sprintf("%.4f (%.4f)", delta, delta_mcse)
      ) |>
      pivot_wider(names_from = target, values_from = delta) |>
      arrange(n_genes, composition, n_cells)
  )

  cat(
    "\n== Observed RMSE ratio GLS/DeCovarT against the Cramer-Rao gain (EEV) ==\n"
  )
  gain <- paired |>
    filter(cov_family == "EEV", target %in% c("CT1 - CT2", "CT3 - CT4")) |>
    mutate(
      observed = rmse_ref / rmse,
      predicted = ifelse(target == "CT1 - CT2", gain_b1, gain_b2)
    )
  show(
    gain |>
      filter(rho == 0.99) |>
      transmute(
        n_genes,
        composition,
        n_cells,
        target,
        ratio = sprintf("%.2f / %.2f", observed, predicted)
      ) |>
      pivot_wider(names_from = target, values_from = ratio) |>
      arrange(n_genes, composition, n_cells)
  )
  cat(
    "Spearman correlation of observed and predicted gains:",
    round(stats::cor(gain$observed, gain$predicted, method = "spearman"), 3),
    "\n"
  )

  cat("\n== Matched EEE: DeCovarT - GLS (oracle) ==\n")
  show(
    paired |>
      filter(cov_family == "EEE") |>
      summarise(
        max_abs_delta = max(abs(delta)),
        max_mcse = max(delta_mcse),
        .by = target
      )
  )

  cat(
    "\n== rho: largest change of a contrast estimate between rho = 0.99 and 0.90, interior bulks ==\n"
  )
  cat(
    "(p1 - p2 and p3 - p4 do not depend on the parent spread when b3 decouples; the parent contrast does.)\n"
  )
  opt <- b$optimisation |> filter(algorithm %in% ladder)
  key <- cfg |> select(ID, cov_family, n_genes, composition, n_cells, rho)
  # Benchmark tables may already carry the design columns.
  join_key <- function(x) {
    left_join(x, key[c("ID", setdiff(names(key), names(x)))], by = "ID")
  }
  wide <- opt |>
    select(ID, algorithm, sample_id, all_of(C_TYPES)) |>
    mutate(
      inside = pmin(CT1, CT2, CT3, CT4) > 1e-3,
      `CT1 - CT2` = CT1 - CT2,
      `CT3 - CT4` = CT3 - CT4,
      parents = (CT1 + CT2 - CT3 - CT4) / 2
    ) |>
    select(-all_of(C_TYPES)) |>
    left_join(key, by = "ID") |>
    pivot_longer(
      c(`CT1 - CT2`, `CT3 - CT4`, parents, inside),
      names_to = "type",
      values_to = "p"
    ) |>
    select(-ID) |>
    pivot_wider(names_from = rho, values_from = p, names_prefix = "rho_")
  interior <- wide |>
    filter(type == "inside") |>
    transmute(
      algorithm,
      cov_family,
      n_genes,
      composition,
      n_cells,
      sample_id,
      inside = rho_0.99 == 1 & rho_0.9 == 1
    )
  show(
    wide |>
      filter(type != "inside") |>
      left_join(
        interior,
        by = c(
          "algorithm",
          "cov_family",
          "n_genes",
          "composition",
          "n_cells",
          "sample_id"
        )
      ) |>
      summarise(
        interior = max(abs(rho_0.99 - rho_0.9)[inside]),
        all = max(abs(rho_0.99 - rho_0.9)),
        .by = c(algorithm, type)
      ) |>
      pivot_wider(names_from = type, values_from = c(interior, all))
  )

  cat(
    "\n== Marginal intervals of DeCovarT (benchmark): coverage and width, by n ==\n"
  )
  iv <- b$intervals |>
    filter(algorithm == "DeCovarT (L-BFGS-B)", is_composition) |>
    join_key()
  show(
    iv |>
      summarise(
        coverage = mean(coverage, na.rm = TRUE),
        width = mean(mean_width, na.rm = TRUE),
        intervals = mean(n_intervals),
        .by = c(cov_family, n_cells, ci_method)
      ) |>
      arrange(cov_family, n_cells, ci_method)
  )

  cat(
    "\n== Contrast intervals (Wald, oracle: all bulks; bootstrap: first bulks) ==\n"
  )
  ci <- b$contrast_intervals |>
    filter(is.finite(lower), is.finite(upper)) |>
    mutate(covered = lower <= truth & truth <= upper, width = upper - lower)
  cr <- cfg |>
    select(ID, starts_with("cr_width_")) |>
    pivot_longer(
      starts_with("cr_width_"),
      names_to = "name",
      values_to = "cr"
    ) |>
    filter(!grepl("^cr_width_gls_", name)) |>
    mutate(target = sub("^cr_width_", "", name), .keep = "unused")
  ci_sum <- ci |>
    summarise(
      n = n(),
      coverage = mean(covered),
      width = mean(width),
      .by = c(ID, method, target)
    ) |>
    left_join(key, by = "ID") |>
    left_join(cr, by = c("ID", "target"))
  show(
    ci_sum |>
      filter(
        target %in% c("CT1 - CT2", "CT3 - CT4", "parents", "CT1", "CT3")
      ) |>
      summarise(
        coverage = weighted.mean(coverage, n),
        width = mean(width),
        cr_width = mean(cr),
        bulks = mean(n),
        .by = c(cov_family, n_cells, method, target)
      ) |>
      arrange(cov_family, n_cells, target, method)
  )

  cat("\n== Runtime per bulk (s), median over scenarios ==\n")
  show(
    b$optimisation |>
      join_key() |>
      summarise(
        sec = median(elapsed_sec, na.rm = TRUE),
        .by = c(algorithm, n_genes)
      ) |>
      pivot_wider(names_from = n_genes, values_from = sec, names_prefix = "G")
  )
  boot <- b$contrast_intervals |> filter(method == "bootstrap")
  if ("elapsed_sec" %in% names(boot)) {
    cat("\nBootstrap seconds per bulk (B =", b$meta$n_boot, "):\n")
    show(
      boot |>
        distinct(ID, sample, elapsed_sec) |>
        join_key() |>
        summarise(sec = median(elapsed_sec), .by = n_genes)
    )
  }

  # Figures ----------------------------------------------------------------------
  fig_e_data <- paired |>
    filter(target != "global") |>
    mutate(
      z = delta / delta_mcse,
      lo95 = delta - 1.96 * delta_mcse,
      hi95 = delta + 1.96 * delta_mcse,
      lo50 = delta - 0.674 * delta_mcse,
      hi50 = delta + 0.674 * delta_mcse,
      G = factor(n_genes),
      target = factor(target, c("CT1 - CT2", "CT3 - CT4", "parents")),
      composition = factor(
        composition,
        names(C_COMPOSITIONS),
        vapply(C_COMPOSITIONS, function(p) paste(p, collapse = "/"), "")
      )
    ) |>
    filter(rho == 0.99)
  fig_e <- ggplot(fig_e_data, aes(x = factor(n_cells), y = delta, colour = G)) +
    geom_hline(yintercept = 0, colour = "grey50") +
    ggdist::geom_pointinterval(
      aes(ymin = lo95, ymax = hi95),
      position = position_dodge(0.6),
      interval_size_range = c(0.5, 0.5)
    ) +
    ggdist::geom_pointinterval(
      aes(ymin = lo50, ymax = hi50),
      position = position_dodge(0.6),
      interval_size_range = c(1.4, 1.4),
      point_size = 1.6
    ) +
    facet_grid(cov_family + target ~ composition, scales = "free_y") +
    scale_colour_manual(
      values = c("40" = "#9ECAE1", "80" = "#4292C6", "160" = "#08519C")
    ) +
    labs(
      x = "cells per bulk n",
      y = "RMSE(DeCovarT) - RMSE(GLS oracle)",
      title = "The full likelihood beats oracle GLS along CT1 - CT2 under EEV, and only there",
      caption = "Paired over the same 1,000 bulks; 50% (thick) and 95% Monte Carlo intervals (delta method). rho = 0.99."
    ) +
    theme_fig()
  ggsave(
    file.path(out_dir, "C_advanced_simulation_e_paired_rmse.svg"),
    fig_e,
    device = svglite::svglite,
    width = 11,
    height = 10
  )

  fig_f_data <- rmse |>
    filter(
      algorithm %in% setdiff(ladder, "Barycentre (constant)"),
      target %in% targets,
      rho == 0.99,
      n_genes == 80
    ) |>
    mutate(
      ratio = rmse / rmse_ref,
      algorithm = factor(algorithm, rev(ladder)),
      target = factor(target, targets)
    )
  fig_f <- ggplot(fig_f_data, aes(ratio, algorithm, colour = factor(n_cells))) +
    geom_vline(xintercept = 1, colour = "grey50") +
    geom_point(position = position_dodge(0.5)) +
    scale_x_log10() +
    facet_grid(cov_family + composition ~ target) +
    scale_colour_manual(
      "n",
      values = c("250" = "#FDAE6B", "1000" = "#E6550D", "4000" = "#A63603")
    ) +
    labs(
      x = "RMSE / RMSE of GLS (oracle), log scale",
      y = NULL,
      title = "Each rung of the ladder, relative to oracle GLS",
      caption = "G = 80, rho = 0.99; 1,000 bulks per point."
    ) +
    theme_fig()
  ggsave(
    file.path(out_dir, "C_advanced_simulation_f_ladder.svg"),
    fig_f,
    device = svglite::svglite,
    width = 11,
    height = 14
  )
  cat("\nFigures written to", out_dir, "\n")
}

# Dispatcher ----
# article/scripts/C_advanced_simulation.R has the same file name and sources this
# script for its builders: it must not start the simulation.
.C_called <- any(grepl(
  "(?<!article/)scripts/C_advanced_simulation\\.R$",
  sub(
    "^--file=",
    "",
    grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  ),
  perl = TRUE
))
if (.C_called) {
  .C_part <- Sys.getenv("C_PART", "benchmark")
  if (.C_part %in% c("", "benchmark")) {
    run_C_benchmark_main()
  } else if (identical(.C_part, "mosaic")) {
    suppressMessages({
      library(DeCovarT)
      library(ggplot2)
      library(patchwork)
    })
    args <- commandArgs(trailingOnly = TRUE)
    if (length(args)) {
      run_C_information_mosaic(args[[1]])
    } else {
      run_C_information_mosaic()
    }
  } else if (identical(.C_part, "lr")) {
    run_C_lr_contrasts()
  } else if (identical(.C_part, "summary")) {
    run_C_summary_numbers()
  } else {
    stop(
      "Unknown C_PART ",
      .C_part,
      "; expected benchmark, mosaic, lr or summary.",
      call. = FALSE
    )
  }
}
