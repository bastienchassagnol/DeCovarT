###############################################################################
###                                                                         ###
###     FIGURE 07 - MATCHED CORE: SINGLE-CELL AND POPULATION LAWS           ###
###     J = 3 cell types, G = 20 genes, fixed counts, known scales          ###
###                                                                         ###
###############################################################################
#
# Run from the repository root (see scripts/run_figure_benchmarks.sh for the
# OpenBLAS settings). Workers load the installed DeCovarT, so install the
# current tree first:
#
#   bash scripts/run_figure_benchmarks.sh fig07
#
# A smoke run (8 single-cell and 4 population scenarios, N = 10 bulks,
# one worker) checks the whole pipeline in a few minutes:
#
#   FIG07_SMOKE=1 Rscript scripts/fig07_matched_core.R
#
# Question: how much does the covariance add to deconvolution under the
# single-cell law, as the number of cells n grows, and how does this compare
# with the population law at the same means and compositions?
#
# Generative model (vignettes/R2-matched-core.qmd), version 2
#  Means           G = 20, J = 3, Gram cosines 0.8 between types 1 and 2,
#                  0.1 with type 3 (mean scale 10, seed 20260807)
#  Compositions    exact barycentre, and Shannon entropies 0.5 and 0.1;
#                  n is an effective aggregation size of the Gaussian
#                  aggregate, so no rounding to whole cells
#  Single cell     y ~ N(n mu p, n S_W(p)), S_W(p) = sum_j p_j Sigma_W,j,
#                  known scales c = phi = n
#  Population      y ~ N(mu p, S_B(p)), S_B(p) = sum_j p_j^2 Sigma_B,j,
#                  Sigma_B,j = Sigma_W,j / (n0 p0_j), n0 = FIG07_N0 = 1000
#  Covariances     two mechanisms, the same kappa, calibrated once at n0
#                  and p0 and reused at every n:
#                  EEV  Sigma_W,j(t) = kappa (I + t sum_q a_jq H_q), two flat,
#                       anticommuting modes (fcov_modes(spectrum = "flat")),
#                       one random rotation per realisation: orientation
#                       only, t_max = sqrt(3 G / 2). kappa is analytic:
#                       f_max = 0.10 sits at 0.7 t_max at n0 and p0.
#                  VII  Sigma_W,j(t) = kappa (1 + t a_j) I, a = A w_r with
#                       w_r = (cos phi_r, sin phi_r), phi_r = 2 pi (r - 1) / 5:
#                       volume only, rank-one covariance information
#                       (ledger V54g), t = sqrt(2 f n0 M1 / ((1 - f) kappa G)).
#  Common random   one standard-normal matrix per (realisation,
#  numbers         composition), mapped through every law, n and target
#
# Factorial design
#  f*              0, 0.025, 0.05, 0.10 (calibration target at n0)
#  n               10^2, 10^3, 10^4 (single cell only)
#  Composition     3 levels;  Realisation  5 rotations of the modes (EEV)
#                  or volume directions (VII);  Family  EEV, VII
#  Scenarios       per family: single cell 4 x 3 x 3 x 5 = 180, population
#                  4 x 3 x 5 = 60; 480 in all
#
# Methods (the same bulks for every method of an arm)
#  lsei, NNLS, RLM,       mean only (lsei reads y / c in the single-cell arm)
#  CIBERSORT
#  WLS, GLS               frozen covariance of the arm's law, at the
#  (barycentre, oracle)   barycentre or at the true p; no dV / dp
#  Diagonal likelihood    DeCovarT Newton-Raphson on diag(Sigma_j)
#  Newton-Raphson,        DeCovarT under the arm's law (known scales in the
#  L-BFGS-B, Firth        single-cell arm), started at the floored lsei
#                         estimate (the package default in both laws);
#                         intervals Wald, ILR, profile and oracle
#                         (Newton-Raphson), Wald and ILR (others)
#  Start diagnostics      Newton-Raphson from the barycentre, from the
#                         floored DeMixSC estimate, and from DeMixSC plus 5
#                         Dirichlet(1) restarts keeping the best likelihood
#                         (multistart_population(), as DeCovarT_reproducibility)
#  Competitors            realisation 1, first N_COMPETITOR bulks: DECALS,
#                         DWLS, DeMixSC, ReDeconv on the bulk per cell and the
#                         true moments; MEAD, RNA-Sieve, SCDC, MuSiC (BayesPrism
#                         dropped: too slow, attracted to its prior) on shifted, rounded counts (below) with a
#                         reference panel of C_REFERENCE cells per type
#  Count conversion       every gene is shifted by s_g = max_j ceil(4 sd_gj -
#                         mu_gj), 0 if negative, then rounded: cells x + s,
#                         bulk y + c s. With sum_j p_j = 1 the shifted means
#                         mu + s keep y / c = (mu + s) p exact; rounding and
#                         the residual truncation at 0 change the law.
#  Bootstrap              Newton-Raphson, B = 999, single-cell arm,
#                         EEV, realisation 1, f* in {0, 0.10}, every n,
#                         balanced and highly unbalanced (12 scenarios)
#  Boundary tests         unit tests only (tests/testthat), no run here
#
# Outputs (output/fig07/)
#  fig07_benchmark.rds          both arms, every method, the competitors
#  fig07*_*.svg                 the figures of R2-matched-core (EEV; VII with
#                               the suffix _vii)
#  density_visualisations/,     the fig03-style diagnostic books (PDF)
#  performance_visualisations/
#
# Sourcing this file from a test or a vignette defines the builders only.
###############################################################################

# Calibration and matching anchor: n0 cells at the exact barycentre.
FIG07_N0 <- 1000L
FIG07_TARGETS <- c(0, 0.025, 0.05, 0.10)
FIG07_POSITION <- 0.7
FIG07_FAMILIES <- c("EEV", "VII")

# Mixture covariance sum_j w_j Sigma_j.
.mix <- function(Sigma, w) apply(sweep(Sigma, 3L, w, "*"), c(1L, 2L), sum)

# Standard-normal draws shared by every law, n and f* of a (realisation,
# composition) pair: the first n columns are the same for every n.
.crn_draws <- function(seed, n_genes, n) {
  withr::with_seed(seed, matrix(stats::rnorm(n_genes * n), n_genes, n))
}

#' Single-cell likelihood with fixed cell counts, known scales and common
#' random numbers: y = n mu p + chol(n S_W(p))' eps.
crn_single_cell_likelihood <- function(n_cells) {
  likelihood <- single_cell_likelihood(n_cells, n_cells)
  likelihood$simulate <- function(mean, Sigma, theta, n) {
    p <- as.numeric(theta$p)
    s_w <- apply(sweep(Sigma, 3L, p, "*"), c(1L, 2L), sum)
    eps <- withr::with_seed(
      theta$crn_seed,
      matrix(stats::rnorm(nrow(mean) * n), nrow(mean), n)
    )
    Y <- theta$n_cells * drop(mean %*% p) +
      t(chol(theta$n_cells * s_w)) %*% eps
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

#' Population likelihood with common random numbers: y = mu p +
#' chol(S_B(p))' eps.
crn_population_likelihood <- function() {
  likelihood <- population_likelihood()
  likelihood$simulate <- function(mean, Sigma, theta, n) {
    p <- as.numeric(theta$p)
    v <- apply(sweep(Sigma, 3L, p^2, "*"), c(1L, 2L), sum)
    eps <- withr::with_seed(
      theta$crn_seed,
      matrix(stats::rnorm(nrow(mean) * n), nrow(mean), n)
    )
    Y <- drop(mean %*% p) + t(chol(v)) %*% eps
    samples <- paste0("sample_", seq_len(n))
    dimnames(Y) <- list(rownames(mean), samples)
    list(
      Y = Y,
      truth = matrix(p, length(p), n, dimnames = list(colnames(mean), samples)),
      nuisance = NULL
    )
  }
  likelihood
}

#' Covariances of the matched core: base, scale and perturbations
#'
#' @return A list with `mu`, `p0`, `base` (unit scale), `kappa`, and
#'   `realisations`, one list per draw of the modes with, for every target,
#'   the output of perturb_covariances_fcov() at scale kappa.
build_matched_core_covariances <- function(
  mu,
  targets = FIG07_TARGETS,
  n_realisations = 5L,
  n0 = FIG07_N0,
  position = FIG07_POSITION,
  seed = 20261130L
) {
  n_genes <- nrow(mu)
  n_celltypes <- ncol(mu)
  stopifnot(n_celltypes == 3L, n_genes %% 2L == 0L)
  p0 <- rep(1 / n_celltypes, n_celltypes)
  base <- diag(n_genes)
  draws <- lapply(seq_len(n_realisations), function(r) {
    fcov_modes(base, p0, seed = seed + r, spectrum = "flat")
  })
  # Analytic calibration (04-3 #sec-cs-eev-flat, ledger V53): with S = I and
  # flat modes, t_max = sqrt(3 G / 2), K = 1, M1 = ||mu A||_F^2 and
  # kappa = n0 M1 f_max / ((1 - f_max) K (position t_max)^2).
  loadings <- draws[[1L]]$loadings
  m1 <- sum((mu %*% loadings)^2)
  t_max <- sqrt(3 * n_genes / 2)
  f_max <- max(targets)
  kappa <- n0 * m1 * f_max / ((1 - f_max) * (position * t_max)^2)
  realisations <- lapply(draws, function(d) {
    lapply(
      stats::setNames(targets, as.character(targets)),
      function(f) {
        out <- perturb_covariances_fcov(
          kappa * base,
          mu,
          p0,
          modes = lapply(d$modes, `*`, kappa),
          loadings = d$loadings,
          target = f,
          n_cells = n0
        )
        if (!isTRUE(out$admissible)) {
          stop("f* = ", f, " is not admissible at kappa = ", kappa, call. = FALSE)
        }
        # Self-checks: analytic t and t_max; target reached at n0; share at
        # 10 n0 is f / (f + (1 - f) 10); population share 4 f / (1 + 3 f);
        # the three types share one spectrum (EEV).
        t_analytic <- sqrt(f * n0 * m1 / ((1 - f) * kappa))
        at_10 <- fisher_split(p0, mu, out$sigma, "single_cell", 10 * n0)$f_cov
        sigma_b <- sweep(out$sigma, 3L, n0 * p0, "/")
        f_pop <- fisher_split(p0, mu, sigma_b, "population")$f_cov
        spectra <- apply(out$sigma, 3L, function(x) {
          sort(eigen(x, symmetric = TRUE, only.values = TRUE)$values)
        })
        stopifnot(
          abs(out$t - t_analytic) < 1e-6 * max(1, t_analytic),
          abs(out$t_max - t_max) < 1e-8,
          abs(out$f_cov - f) < 1e-8,
          abs(at_10 - f / (f + (1 - f) * 10)) < 1e-8,
          abs(f_pop - 4 * f / (1 + 3 * f)) < 1e-8,
          max(abs(spectra - spectra[, 1L])) < 1e-6 * kappa
        )
        out
      }
    )
  })
  list(
    family = "EEV",
    mu = mu,
    p0 = p0,
    base = base,
    kappa = kappa,
    m1 = m1,
    t_max = t_max,
    loadings = loadings,
    realisations = realisations
  )
}

#' Volume-only (VII) covariances at the kappa of the EEV family
#'
#' Sigma_W,j = kappa (1 + t a_j) I with a = A w_r: S_W(p0) = kappa I, and the
#' covariance information is rank one along w_r (ledger V54g).
build_volume_covariances <- function(eev, targets = FIG07_TARGETS, n_realisations = 5L,
                                     n0 = FIG07_N0) {
  mu <- eev$mu
  p0 <- eev$p0
  n_genes <- nrow(mu)
  kappa <- eev$kappa
  realisations <- lapply(seq_len(n_realisations), function(r) {
    phi <- 2 * pi * (r - 1) / n_realisations
    a <- drop(eev$loadings %*% c(cos(phi), sin(phi)))
    t_max <- 1 / max(-a)
    lapply(stats::setNames(targets, as.character(targets)), function(f) {
      t <- sqrt(2 * f * n0 * eev$m1 / ((1 - f) * kappa * n_genes))
      if (t >= t_max) {
        stop("VII: f* = ", f, " needs t = ", signif(t, 4), " >= t_max = ",
          signif(t_max, 4), " for realisation ", r, call. = FALSE)
      }
      volumes <- 1 + t * a
      sigma <- array(0, c(n_genes, n_genes, 3L),
        dimnames = list(rownames(mu), rownames(mu), colnames(mu)))
      for (j in 1:3) sigma[,, j] <- kappa * volumes[[j]] * diag(n_genes)
      # Self-checks: target at n0, share f / (f + (1 - f) 10) at 10 n0,
      # population share 4 f / (1 + 3 f), S_W(p0) = kappa I.
      f_n0 <- fisher_split(p0, mu, sigma, "single_cell", n0)$f_cov
      at_10 <- fisher_split(p0, mu, sigma, "single_cell", 10 * n0)$f_cov
      f_pop <- fisher_split(p0, mu, sweep(sigma, 3L, n0 * p0, "/"), "population")$f_cov
      stopifnot(
        abs(f_n0 - f) < 1e-8,
        abs(at_10 - f / (f + (1 - f) * 10)) < 1e-8,
        abs(f_pop - 4 * f / (1 + 3 * f)) < 1e-8,
        abs(sum(p0 * volumes) - 1) < 1e-12
      )
      list(sigma = sigma, t = t, t_max = t_max, f_cov = f_n0, volumes = volumes,
        admissible = TRUE)
    })
  })
  # Not modifyList(): it ignores the unnamed realisation list.
  out <- eev
  out$family <- "VII"
  out$realisations <- realisations
  stopifnot(!is.null(out$realisations[[1L]][[1L]]$volumes))
  out
}

# Descriptors of one scenario under its arm's law.
.matched_descriptors <- function(p, mu, sigma, arm, n_cells) {
  law <- if (arm == "single_cell") "single_cell" else "population"
  info <- fisher_split(
    p,
    mu,
    sigma,
    law = law,
    n_cells = if (arm == "single_cell") n_cells else 1,
    direction = c(1, -1, 0)
  )
  # Overlap of the component laws at the bulk scale: N(mu_j, Sigma_W,j / n)
  # (single cell), N(mu_j, Sigma_B,j) (population).
  scaled <- if (arm == "single_cell") sigma / n_cells else sigma
  overlap <- tryCatch(
    MixSim::overlap(Pi = p, Mu = t(mu), S = unname(scaled))$BarOmega,
    error = function(e) NA_real_
  )
  # Cramer-Rao RMSE of one bulk over the J proportions: tangent coordinates
  # are orthonormal, so tr Cov(p) = tr I_T^-1 (mean only: GLS at the true p;
  # full: DeCovarT).
  cr <- function(m) {
    v <- tryCatch(sum(diag(solve(m))), error = function(e) NA_real_)
    sqrt(v / length(p))
  }
  tibble::tibble(
    f_cov = info$f_cov,
    cr_rmse_mean = cr(info$tangent$mean),
    cr_rmse_full = cr(info$tangent$total),
    f_cov_contrast = info$f_cov_direction,
    information_mean_contrast = info$direction_information[["mean"]],
    information_cov_contrast = info$direction_information[["cov"]],
    information_trace = sum(diag(info$tangent$total)),
    overlap = overlap
  )
}

#' Scenario configuration of both arms
#'
#' @return A list with `single_cell` and `population` tibbles, one row per
#'   scenario with its descriptors and the `true_theta` list column read by
#'   run_simulation_benchmark().
build_matched_core_config <- function(
  covariances,
  n_cells = c(100L, 1000L, 10000L),
  proportions = NULL,
  realisations = seq_along(covariances$realisations),
  targets = NULL,
  seed = 20261130L
) {
  mu <- covariances$mu
  types <- colnames(mu)
  proportions_lookup <- proportions
  if (is.null(proportions_lookup)) {
    proportions_lookup <- lapply(
      c("balanced" = 1, "moderately unbalanced" = 0.5, "highly unbalanced" = 0.1),
      function(h) {
        p <- composition_from_entropy(h, ncol(mu), nms = types)
        stats::setNames(as.numeric(p), types)
      }
    )
  }
  all_targets <- as.numeric(names(covariances$realisations[[1L]]))
  if (is.null(targets)) {
    targets <- all_targets
  }
  p_code <- c(
    "balanced" = "Ba",
    "moderately unbalanced" = "Mo",
    "highly unbalanced" = "Hi"
  )
  grid <- tidyr::expand_grid(
    realisation = realisations,
    f_target = targets,
    proportions = names(proportions_lookup)
  )
  rows <- purrr::pmap(grid, function(realisation, f_target, proportions) {
    pert <- covariances$realisations[[realisation]][[as.character(f_target)]]
    p <- proportions_lookup[[proportions]]
    k <- match(proportions, names(proportions_lookup))
    common <- list(
      cov_family = covariances$family,
      realisation = realisation,
      f_target = f_target,
      t = pert$t,
      t_max = pert$t_max,
      f_cov_calibration = pert$f_cov,
      proportions = proportions,
      entropy = round(compute_shannon_entropy(p), 3),
      crn_seed = seed + 1000L * realisation + k,
      reference_seed = seed + 500000L + 1000L * realisation + k
    )
    sigma_w <- pert$sigma
    sigma_b <- sweep(sigma_w, 3L, FIG07_N0 * covariances$p0, "/")
    sc <- purrr::map(n_cells, function(n) {
      tibble::tibble(
        arm = "single_cell",
        n_cells = n,
        !!!common[setdiff(names(common), c("crn_seed", "reference_seed"))],
        .matched_descriptors(p, mu, sigma_w, "single_cell", n),
        true_theta = list(list(
          p = p,
          mu = mu,
          sigma = sigma_w,
          n_cells = n,
          platform_scale = 1,
          crn_seed = common$crn_seed,
          reference_seed = common$reference_seed
        ))
      )
    })
    pop <- tibble::tibble(
      arm = "population",
      n_cells = NA_integer_,
      !!!common[setdiff(names(common), c("crn_seed", "reference_seed"))],
      .matched_descriptors(p, mu, sigma_b, "population", NA),
      true_theta = list(list(
        p = p,
        mu = mu,
        sigma = sigma_b,
        crn_seed = common$crn_seed,
        reference_seed = common$reference_seed
      ))
    )
    list(single_cell = dplyr::bind_rows(sc), population = pop)
  })
  id <- function(tbl) {
    dplyr::mutate(
      tbl,
      ID = sprintf(
        "MC_%s_%s_r%d_f%03d%s_%s",
        .data$cov_family,
        ifelse(.data$arm == "single_cell", "sc", "pop"),
        .data$realisation,
        round(100 * .data$f_target),
        ifelse(is.na(.data$n_cells), "", paste0("_n", .data$n_cells)),
        p_code[.data$proportions]
      ),
      .before = 1L
    )
  }
  list(
    single_cell = id(dplyr::bind_rows(purrr::map(rows, "single_cell"))),
    population = id(dplyr::bind_rows(purrr::map(rows, "population")))
  )
}

# lsei, GLS and WLS read the bulk per cell, y / c (c = 1 in the population
# arm, where no scale is passed).
lsei_plug_in <- function(y, mean_signature_matrix, mean_scale = 1) {
  DeCovarT::deconvolute_ratios_deconrnaseq(y / mean_scale, mean_signature_matrix)
}

frozen_plug_in <- function(
  y,
  mean_signature_matrix,
  Sigma,
  mean_scale = 1,
  p_frozen,
  law,
  diagonal = FALSE
) {
  fit <- if (diagonal) {
    DeCovarT::deconvolute_ratios_wls
  } else {
    DeCovarT::deconvolute_ratios_gls
  }
  fit(y / mean_scale, mean_signature_matrix, Sigma, p_frozen = p_frozen, law = law)
}

# Negative control: the barycentre, whatever the bulk.
barycentre_constant <- function(y, mean_signature_matrix) {
  stats::setNames(
    rep(1 / ncol(mean_signature_matrix), ncol(mean_signature_matrix)),
    colnames(mean_signature_matrix)
  )
}

#' Newton-Raphson of the arm's law from another start: the barycentre, the
#' floored DeMixSC estimate, or DeMixSC plus `n_starts` Dirichlet(1)
#' restarts keeping the best log-likelihood (seeded by the bulk itself).
#' Self-contained: future workers receive this closure without the script's
#' global environment, so helpers must live inside it.
newton_from <- function(
  y,
  mean_signature_matrix,
  Sigma,
  mean_scale = NULL,
  variance_scale = NULL,
  start = c("demixsc", "barycentre", "multistart"),
  n_starts = 5L,
  epsilon = 1e-6,
  itmax = 100L
) {
  start <- match.arg(start)
  # Floored DeMixSC estimate on the bulk per cell (lsei if DeMixSC fails).
  demixsc_start <- function(y, mean_signature_matrix, mean_scale = 1) {
    bulk <- matrix(y / mean_scale, ncol = 1L,
      dimnames = list(rownames(mean_signature_matrix), "bulk"))
    p <- tryCatch(
      as.numeric(suppressWarnings(DeCovarT::deconvolute_demixsc(bulk, mean_signature_matrix))),
      error = function(e) NULL
    )
    if (is.null(p) || length(p) != ncol(mean_signature_matrix) || any(!is.finite(p))) {
      p <- as.numeric(DeCovarT::deconvolute_ratios_deconrnaseq(y / mean_scale, mean_signature_matrix))
    }
    p <- pmax(p, 1e-3)
    p / sum(p)
  }
  single_cell <- !is.null(mean_scale)
  solver <- if (single_cell) {
    DeCovarT::deconvolute_single_cell
  } else {
    DeCovarT::deconvolute_ratios_Newton_Raphson
  }
  scales <- if (single_cell) list(mean_scale = mean_scale, variance_scale = variance_scale)
  k <- ncol(mean_signature_matrix)
  p_start <- if (identical(start, "barycentre")) {
    rep(1 / k, k)
  } else {
    demixsc_start(y, mean_signature_matrix, if (single_cell) mean_scale else 1)
  }
  common <- list(y, mean_signature_matrix, Sigma, epsilon = epsilon, itmax = itmax)
  if (!identical(start, "multistart")) {
    return(do.call(solver, c(common, list(initial_p = p_start),
      scales, if (!single_cell) list(return_model = TRUE))))
  }
  seed <- as.integer(abs(sum(y * seq_along(y))) %% 2147483647)
  ms <- withr::with_seed(seed, do.call(
    DeCovarT::multistart_population,
    c(common, list(n_starts = n_starts, solver = solver, initial_p = p_start), scales)
  ))
  ms$fit
}

diagonal_sigma <- function(Sigma) {
  for (j in seq_len(dim(Sigma)[[3L]])) {
    Sigma[,, j] <- diag(diag(Sigma[,, j]), nrow(Sigma))
  }
  Sigma
}

#' Methods of one arm at one true composition (the oracle anchor)
#'
#' @param intervals If `FALSE` (smoke tests of the plots), no intervals.
#' @param bootstrap If `TRUE`, Newton-Raphson with the bootstrap only.
#' @param only If not `NULL`, the labels of the methods to keep (patch runs,
#'   scripts/fig07_patch_starts.R).
matched_core_methods <- function(
  arm,
  p_true,
  itmax = 100L,
  epsilon = 1e-6,
  intervals = TRUE,
  bootstrap = FALSE,
  n_boot = 999L,
  only = NULL
) {
  single_cell <- identical(arm, "single_cell")
  law <- if (single_cell) "single_cell" else "population"
  scales <- if (single_cell) "true"
  barycentre <- rep(1 / length(p_true), length(p_true))
  menu <- function(methods, optimiser = "newton") {
    if (isTRUE(intervals)) list(methods = methods, optimiser = optimiser)
  }
  frozen <- function(p_frozen, diagonal) {
    list(
      FUN = frozen_plug_in,
      scales = scales,
      additional_parameters = list(
        p_frozen = p_frozen,
        law = law,
        diagonal = diagonal
      )
    )
  }
  solver <- list(epsilon = epsilon, itmax = itmax)
  decovart <- function(optimiser, ci_methods, working_sigma = NULL) {
    if (single_cell) {
      out <- list(
        FUN = deconvolute_single_cell,
        additional_parameters = c(solver, optimiser = optimiser),
        scales = "true",
        ci = menu(ci_methods, optimiser)
      )
    } else {
      out <- list(
        FUN = switch(
          optimiser,
          newton = deconvolute_ratios_Newton_Raphson,
          lbfgsb = deconvolute_ratios_L_BFGS_B
        ),
        additional_parameters = solver,
        ci = menu(ci_methods, optimiser)
      )
    }
    if (is.null(ci_methods)) {
      out$ci <- NULL
    }
    out$working_sigma <- working_sigma
    out
  }
  if (isTRUE(bootstrap)) {
    newton <- decovart("newton", NULL)
    newton$ci <- list(methods = "bootstrap", optimiser = "newton", n_boot = n_boot)
    return(list("Newton-Raphson" = newton))
  }
  out <- list(
    "Barycentre (constant)" = list(FUN = barycentre_constant),
    "lsei" = list(FUN = lsei_plug_in, scales = scales),
    "NNLS" = list(FUN = deconvolute_ratios_nnls),
    "RLM" = list(FUN = deconvolute_ratios_rlm),
    "CIBERSORT" = list(FUN = deconvolute_ratios_cibersort),
    "WLS (barycentre)" = frozen(barycentre, TRUE),
    "GLS (barycentre)" = frozen(barycentre, FALSE),
    "WLS (oracle)" = frozen(p_true, TRUE),
    "GLS (oracle)" = frozen(p_true, FALSE),
    "Diagonal likelihood" = decovart("newton", NULL, diagonal_sigma),
    "Newton-Raphson" = decovart("newton", c("wald", "ilr", "profile", "oracle")),
    "L-BFGS-B" = decovart("lbfgsb", c("wald", "ilr")),
    "Firth" = list(
      FUN = if (single_cell) fit_firth_single_cell else fit_firth_population,
      scales = scales,
      ci = menu(c("wald", "ilr"))
    )
  )
  starts <- c(
    "Newton-Raphson (barycentre start)" = "barycentre",
    "Newton-Raphson (DeMixSC start)" = "demixsc",
    "Newton-Raphson (multistart)" = "multistart"
  )
  for (label in names(starts)) {
    out[[label]] <- list(
      FUN = newton_from,
      scales = scales,
      additional_parameters = c(solver, start = starts[[label]])
    )
  }
  if (!is.null(only)) out <- out[only]
  out
}

# The likelihood of an arm at a cell count.
.arm_likelihood <- function(arm, n_cells) {
  if (identical(arm, "single_cell")) {
    crn_single_cell_likelihood(n_cells)
  } else {
    crn_population_likelihood()
  }
}

#' Run one arm: one benchmark call per (n, composition), so that the
#' likelihood carries the right n and the oracle anchor the right p.
run_matched_core_arm <- function(
  config,
  n_replicates,
  cores = 1L,
  seed = 1L,
  scenarios = seq_len(nrow(config)),
  ...
) {
  arm <- config$arm[[1L]]
  key <- paste(config$n_cells, config$proportions)
  groups <- split(scenarios, key[scenarios])
  outs <- lapply(groups, function(ids) {
    theta <- config$true_theta[[ids[[1L]]]]
    run_simulation_benchmark(
      scenario_config = config,
      deconvolution_functions = matched_core_methods(arm, theta$p, ...),
      n = n_replicates,
      cores = cores,
      verbose = TRUE,
      likelihood = .arm_likelihood(arm, theta$n_cells),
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

# Competitors -----------------------------------------------------------------

# Long rows of a types x samples estimate (as run_competitor_batch()).
.competitor_long <- function(id, algorithm, estimate, types, n_bulk, elapsed, status) {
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

#' Inputs of the competitor stage for one scenario
#'
#' The bulk per cell y / c and the true moments for the mean-based methods;
#' shifted, rounded counts and a reference panel of `n_reference` cells (or
#' purified profiles) per type for the reference-based methods.
competitor_input <- function(theta, id, bulk, arm, n_reference) {
  mu <- theta$mu
  sigma <- theta$sigma
  types <- colnames(mu)
  scale <- if (identical(arm, "single_cell")) theta$n_cells else 1
  sd <- sqrt(apply(sigma, 3L, diag))
  shift <- pmax(0, ceiling(apply(4 * sd - mu, 1L, max)))
  reference <- withr::with_seed(theta$reference_seed, {
    lapply(stats::setNames(seq_along(types), types), function(j) {
      x <- mu[, j] +
        t(chol(sigma[,, j])) %*%
          matrix(stats::rnorm(nrow(mu) * n_reference), nrow(mu))
      dimnames(x) <- list(rownames(mu), paste0(types[[j]], "_", seq_len(n_reference)))
      round(pmax(x + shift, 0))
    })
  })
  cell_type <- rep(types, each = n_reference)
  individual <- paste0(
    "ind_",
    pseudo_individuals(cell_type, n_pseudo = 4L, seed = theta$reference_seed)
  )
  list(
    ID = id,
    mu = mu,
    sigma = sigma,
    shift = shift,
    bulk_per_cell = bulk / scale,
    bulk_counts = round(pmax(bulk + scale * shift, 0)),
    reference = reference,
    reference_counts = t(do.call(cbind, reference)),
    cell_type = cell_type,
    individual = individual
  )
}

# The R-side competitors of one scenario; every failure is kept as a status.
competitor_one <- function(input) {
  types <- colnames(input$mu)
  n_bulk <- ncol(input$bulk_per_cell)
  calls <- list(
    "DECALS" = function() {
      DeCovarT::deconvolute_decals(input$bulk_per_cell, input$mu, input$sigma)
    },
    "DWLS" = function() {
      DeCovarT::deconvolute_dwls(input$bulk_per_cell, input$mu)
    },
    "DeMixSC" = function() {
      DeCovarT::deconvolute_demixsc(input$bulk_per_cell, input$mu)
    },
    "SCDC" = function() {
      DeCovarT::deconvolute_scdc(
        input$bulk_counts,
        input$reference_counts,
        input$cell_type
      )
    },
    "MuSiC" = function() {
      DeCovarT::deconvolute_music(
        input$bulk_counts,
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
        input$ID, algorithm, NULL, types, n_bulk, elapsed,
        paste("error:", conditionMessage(estimate))
      ))
    }
    .competitor_long(input$ID, algorithm, estimate, types, n_bulk, elapsed, "ok")
  }))
}

#' Every competitor on the selected scenarios of one arm
run_matched_core_competitors <- function(
  benchmark,
  config,
  ids,
  n_bulks,
  n_reference,
  cores = 1L
) {
  arm <- config$arm[[1L]]
  inputs <- lapply(ids, function(i) {
    competitor_input(
      config$true_theta[[i]],
      config$ID[[i]],
      benchmark$data[[i]]$bulk[, seq_len(n_bulks), drop = FALSE],
      arm,
      n_reference
    )
  })
  r_side <- if (cores > 1L) {
    furrr::future_map(
      inputs,
      competitor_one,
      .options = furrr::furrr_options(seed = TRUE)
    )
  } else {
    lapply(inputs, competitor_one)
  }
  batch <- function(methods, counts) {
    scenarios <- lapply(inputs, function(x) {
      list(
        scenario_id = x$ID,
        bulk = if (counts) x$bulk_counts else x$bulk_per_cell,
        reference = if (counts) x$reference else lapply(x$reference, function(r) r - x$shift),
        individual = split(x$individual, x$cell_type)[colnames(x$mu)],
        mean_signature_matrix = if (counts) x$mu + x$shift else x$mu,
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
  dplyr::bind_rows(
    dplyr::bind_rows(r_side),
    batch("ReDeconv", counts = FALSE),
    batch(c("MEAD", "RNA-Sieve"), counts = TRUE)
  )
}

#' Score the competitors with the likelihood of their arm and n
score_matched_core_competitors <- function(benchmark, competitors, config, n_bulks) {
  ids <- which(config$ID %in% competitors$scenario_id)
  key <- paste(config$n_cells[ids])
  scored <- lapply(split(ids, key), function(group) {
    stub <- list(
      data = lapply(benchmark$data[group], function(d) {
        keep <- seq_len(n_bulks)
        list(
          bulk = d$bulk[, keep, drop = FALSE],
          truth = d$truth[, keep, drop = FALSE]
        )
      })
    )
    theta <- config$true_theta[[group[[1L]]]]
    score_competitors(
      stub,
      competitors,
      config[group, ],
      likelihood = .arm_likelihood(config$arm[[1L]], theta$n_cells)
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

# Results and figures --------------------------------------------------------

#' One row per (scenario, method): RMSE over the J proportions and bulks,
#' with its Monte Carlo standard error (delta method), and the paired
#' difference to `reference` with its standard error.
matched_core_rmse <- function(benchmark, reference = "GLS (oracle)") {
  types <- colnames(benchmark$theta_true[[1L]]$mu)
  truth <- do.call(rbind, lapply(benchmark$theta_true, function(th) th$p[types]))
  opt <- benchmark$optimisation
  err <- as.matrix(opt[types]) - truth[opt$ID, , drop = FALSE]
  opt$sq <- rowMeans(err^2)
  per_bulk <- opt[c("ID", "algorithm", "sample_id", "sq")]
  ref <- dplyr::rename(
    per_bulk[per_bulk$algorithm == reference, c("ID", "sample_id", "sq")],
    sq_ref = "sq"
  )
  per_bulk <- dplyr::left_join(per_bulk, ref, by = c("ID", "sample_id"))
  per_bulk |>
    dplyr::summarise(
      n_bulks = sum(is.finite(.data$sq)),
      rmse = sqrt(mean(.data$sq, na.rm = TRUE)),
      rmse_ref = sqrt(mean(.data$sq_ref[is.finite(.data$sq)], na.rm = TRUE)),
      mcse = stats::sd(.data$sq, na.rm = TRUE) /
        (2 * .data$rmse * sqrt(.data$n_bulks)),
      # Paired delta method on RMSE_A - RMSE_B = sqrt(mean a) - sqrt(mean b).
      delta = .data$rmse - .data$rmse_ref,
      delta_mcse = stats::sd(
        .data$sq / (2 * .data$rmse) - .data$sq_ref / (2 * .data$rmse_ref),
        na.rm = TRUE
      ) / sqrt(.data$n_bulks),
      .by = c("ID", "algorithm")
    ) |>
    dplyr::left_join(benchmark$config, by = "ID")
}

.arm_label <- function(arm, n_cells) {
  ifelse(arm == "population", "population", sprintf("single cell, n = %s", prettyNum(n_cells, big.mark = ",")))
}

.proportion_levels <- c("balanced", "moderately unbalanced", "highly unbalanced")

#' Figure 7a: share of the Fisher information of the 1-2 contrast carried by
#' the covariance, by law and n (realisation 1)
plot_matched_core_information <- function(config, family = "EEV") {
  d <- config[config$realisation == 1L & config$cov_family == family, ]
  d$column <- factor(
    .arm_label(d$arm, d$n_cells),
    levels = c(sprintf("single cell, n = %s", prettyNum(c(100, 1000, 10000), big.mark = ",")), "population")
  )
  d <- tidyr::pivot_longer(
    d,
    c("information_mean_contrast", "information_cov_contrast"),
    names_to = "part",
    values_to = "information"
  )
  d$part <- factor(
    ifelse(d$part == "information_cov_contrast", "covariance", "mean"),
    levels = c("covariance", "mean")
  )
  d$proportions <- factor(d$proportions, .proportion_levels)
  ggplot2::ggplot(
    d,
    ggplot2::aes(x = factor(.data$f_target), y = .data$information, fill = .data$part)
  ) +
    ggplot2::geom_col(position = "fill", width = 0.75) +
    ggplot2::facet_grid(
      rows = ggplot2::vars(.data$proportions),
      cols = ggplot2::vars(.data$column)
    ) +
    ggplot2::scale_fill_manual(
      values = c(mean = "#1D4E89", covariance = "#D55E00"),
      name = "Information from"
    ) +
    ggplot2::scale_y_continuous(
      labels = scales::label_percent(),
      breaks = c(0, 0.5, 1),
      expand = c(0, 0)
    ) +
    ggplot2::labs(
      x = bquote("Calibration target " * f^"*" * " (at n = " * .(FIG07_N0) * " and the barycentre)"),
      y = "Share of the information of p1 - p2",
      title = sprintf("%s: the covariance share falls with n under the single-cell law only", family)
    ) +
    theme_decovart_facets() +
    ggplot2::theme(legend.position = "top", panel.spacing.y = grid::unit(1, "lines"))
}

#' Figure 7b: RMSE of DeCovarT minus RMSE of GLS frozen at the true p,
#' against the realised covariance share; one line per realisation
plot_matched_core_delta <- function(rmse, method = "Newton-Raphson", family = "EEV") {
  d <- rmse[rmse$algorithm == method & rmse$cov_family == family, ]
  d$column <- factor(
    .arm_label(d$arm, d$n_cells),
    levels = c(sprintf("single cell, n = %s", prettyNum(c(100, 1000, 10000), big.mark = ",")), "population")
  )
  d$proportions <- factor(d$proportions, .proportion_levels)
  ggplot2::ggplot(
    d,
    ggplot2::aes(x = .data$f_cov, y = .data$delta, group = .data$realisation)
  ) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey50", linewidth = 0.3) +
    ggplot2::geom_line(colour = "grey60", linewidth = 0.4) +
    ggplot2::geom_pointrange(
      ggplot2::aes(
        ymin = .data$delta - 2 * .data$delta_mcse,
        ymax = .data$delta + 2 * .data$delta_mcse
      ),
      colour = "#1D4E89",
      size = 0.15
    ) +
    ggplot2::facet_grid(
      rows = ggplot2::vars(.data$proportions),
      cols = ggplot2::vars(.data$column),
      scales = "free"
    ) +
    ggplot2::scale_x_continuous(
      labels = scales::label_percent(),
      breaks = scales::breaks_extended(n = 3)
    ) +
    ggplot2::labs(
      x = "Realised covariance share of the Fisher information, f_cov (free scale per column)",
      y = "RMSE(DeCovarT) - RMSE(GLS at the true p)",
      title = sprintf("%s: the gain over GLS grows with f_cov under the single-cell law only", family)
    ) +
    theme_decovart_facets()
}

#' Figure 7c: RMSE of DeCovarT against the component overlap, coloured by
#' the realised covariance share
plot_matched_core_overlap <- function(rmse, method = "Newton-Raphson", family = "EEV") {
  d <- rmse[rmse$algorithm == method & rmse$cov_family == family, ]
  d$law <- ifelse(d$arm == "population", "population", "single cell")
  d$proportions <- factor(d$proportions, .proportion_levels)
  ggplot2::ggplot(
    d,
    ggplot2::aes(x = .data$overlap, y = .data$rmse, colour = .data$f_cov, shape = .data$law)
  ) +
    ggplot2::geom_point(size = 1.8, alpha = 0.85) +
    ggplot2::facet_wrap(ggplot2::vars(.data$proportions), nrow = 1L) +
    ggplot2::scale_x_log10() +
    ggplot2::scale_y_log10() +
    colorspace::scale_colour_continuous_sequential(
      palette = "Viridis",
      rev = FALSE,
      labels = scales::label_percent(),
      name = "f_cov"
    ) +
    ggplot2::scale_shape_manual(values = c("single cell" = 16, population = 2), name = "Law") +
    ggplot2::labs(
      x = "Overlap of the component laws at the bulk scale (MixSim, log scale)",
      y = "RMSE of DeCovarT (log scale)",
      title = sprintf("%s: RMSE rises with overlap; a larger f_cov does not lower it", family)
    ) +
    theme_decovart_facets()
}

#' Figure 7e: observed RMSE difference against the Cramer-Rao prediction
#' sqrt(tr I_full^-1 / J) - sqrt(tr I_mean^-1 / J); dashed: identity
plot_matched_core_predicted <- function(rmse, method = "Newton-Raphson") {
  d <- rmse[rmse$algorithm == method, ]
  d$predicted <- d$cr_rmse_full - d$cr_rmse_mean
  d$column <- factor(
    .arm_label(d$arm, d$n_cells),
    levels = c(sprintf("single cell, n = %s", prettyNum(c(100, 1000, 10000), big.mark = ",")), "population")
  )
  d$proportions <- factor(d$proportions, .proportion_levels)
  ggplot2::ggplot(
    d,
    ggplot2::aes(
      x = .data$predicted,
      y = .data$delta,
      colour = .data$cov_family,
      shape = .data$cov_family
    )
  ) +
    ggplot2::geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey50") +
    ggplot2::geom_hline(yintercept = 0, colour = "grey80", linewidth = 0.3) +
    ggplot2::geom_point(size = 1.4, alpha = 0.8) +
    ggplot2::facet_grid(
      rows = ggplot2::vars(.data$proportions),
      cols = ggplot2::vars(.data$column),
      scales = "free"
    ) +
    ggplot2::scale_x_continuous(breaks = scales::breaks_extended(n = 3)) +
    ggplot2::scale_colour_manual(values = c(EEV = "#1D4E89", VII = "#D55E00"), name = "Covariance family") +
    ggplot2::scale_shape_manual(values = c(EEV = 16, VII = 17), name = "Covariance family") +
    ggplot2::labs(
      x = "Cramer-Rao prediction: RMSE(full information) - RMSE(mean information) (free scales)",
      y = "Observed RMSE(DeCovarT) - RMSE(GLS at the true p)",
      title = "Single-cell gains follow the predicted ranking at a fraction of its size; population gains do not"
    ) +
    theme_decovart_facets() +
    ggplot2::theme(legend.position = "top", panel.spacing.x = grid::unit(1.2, "lines"))
}

render_matched_core_figures <- function(benchmark, out_dir) {
  rmse <- matched_core_rmse(benchmark)
  saveRDS(rmse, file.path(out_dir, "fig07_rmse.rds"))
  figures <- list(fig07e_predicted_gain = list(plot_matched_core_predicted(rmse), 11, 7))
  for (family in intersect(FIG07_FAMILIES, unique(benchmark$config$cov_family))) {
    suffix <- if (identical(family, "EEV")) "" else paste0("_", tolower(family))
    figures[[paste0("fig07a_information_share", suffix)]] <-
      list(plot_matched_core_information(benchmark$config, family), 10, 7)
    figures[[paste0("fig07b_delta_rmse", suffix)]] <-
      list(plot_matched_core_delta(rmse, family = family), 10, 7)
    figures[[paste0("fig07c_rmse_overlap", suffix)]] <-
      list(plot_matched_core_overlap(rmse, family = family), 10, 4)
  }
  for (name in names(figures)) {
    ggplot2::ggsave(
      file.path(out_dir, paste0(name, ".svg")),
      figures[[name]][[1L]],
      device = svglite::svglite,
      width = figures[[name]][[2L]],
      height = figures[[name]][[3L]]
    )
  }
  invisible(rmse)
}

if (
  interactive() ||
    any(grepl(
      "fig07_matched_core\\.R$",
      sub(
        "^--file=",
        "",
        grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
      )
    ))
) {
  SMOKE <- identical(Sys.getenv("FIG07_SMOKE"), "1")
  N_REPLICATES <- if (SMOKE) 10L else 1000L
  N_BOOT <- if (SMOKE) 19L else 999L
  N_COMPETITOR <- if (SMOKE) 10L else 200L
  C_REFERENCE <- if (SMOKE) 30L else 200L
  # Half of the machine's cores (44 of 88); one in a smoke run.
  CORES <- if (SMOKE) 1L else as.integer(Sys.getenv("FIG07_CORES", parallel::detectCores() %/% 2L))
  POSTPROCESS_ONLY <- identical(Sys.getenv("FIG07_POSTPROCESS_ONLY"), "1")
  RESUME <- identical(Sys.getenv("FIG07_RESUME"), "1")
  OUT_DIR <- file.path("output", if (SMOKE) "fig07_smoke" else "fig07")
  BENCHMARK_FILE <- file.path(OUT_DIR, "fig07_benchmark.rds")
  CHECKPOINT_FILE <- file.path(OUT_DIR, "fig07_checkpoint_main.rds")
  SEED <- 20261130L
  SEED_MEAN <- 20260807L # R2's mean signature
  ITMAX <- 100L
  EPSILON <- 1e-6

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
  stopifnot(requireNamespace("MixSim", quietly = TRUE))
  dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

  cli::cli_h1("Figure 07: matched core, single-cell and population laws")

  if (!POSTPROCESS_ONLY) {
    types <- paste0("celltype_", 1:3)
    mu <- generate_mean_signature_matrix(
      n_genes = 20L,
      n_celltypes = 3L,
      mean_scale = 10,
      target_gram = matrix(
        c(1, 0.8, 0.1, 0.8, 1, 0.1, 0.1, 0.1, 1),
        nrow = 3L,
        dimnames = list(types, types)
      ),
      seed = SEED_MEAN,
      nonnegative = TRUE,
      celltype_names = types
    )
    covariances <- build_matched_core_covariances(mu, seed = SEED)
    volume <- build_volume_covariances(covariances)
    cli::cli_alert_info(
      "Scale kappa = {.val {signif(covariances$kappa, 4)}}; t_max = {.val {round(covariances$t_max, 3)}}; M1 = {.val {signif(covariances$m1, 4)}}; realised cosines {.val {round((crossprod(mu) / tcrossprod(sqrt(colSums(mu^2))))[upper.tri(diag(3))], 3)}}."
    )
    vol_range <- range(unlist(lapply(volume$realisations, function(r) r[[length(r)]]$volumes)))
    cli::cli_alert_info(
      "VII volumes at f* = {max(FIG07_TARGETS)}: from {.val {signif(vol_range[1], 3)}} to {.val {signif(vol_range[2], 3)}} (times kappa)."
    )
    one_family <- function(cv) {
      if (SMOKE) {
        build_matched_core_config(
          cv,
          n_cells = c(100L, 10000L),
          realisations = 1:2,
          targets = c(0, max(FIG07_TARGETS)),
          seed = SEED
        )
      } else {
        build_matched_core_config(cv, seed = SEED)
      }
    }
    by_family <- lapply(list(covariances, volume), one_family)
    config <- list(
      single_cell = dplyr::bind_rows(lapply(by_family, `[[`, "single_cell")),
      population = dplyr::bind_rows(lapply(by_family, `[[`, "population"))
    )
    if (SMOKE) {
      config <- lapply(config, function(x) x[x$proportions %in% c("balanced", "highly unbalanced"), ])
    }
    cli::cli_alert_info(
      "{.val {nrow(config$single_cell)}} single-cell and {.val {nrow(config$population)}} population scenarios, N = {.val {N_REPLICATES}}, {.val {CORES}} workers."
    )
    if (CORES > 1L) {
      future::plan(future::multisession, workers = CORES)
    }
    started <- proc.time()[["elapsed"]]

    if (RESUME && file.exists(CHECKPOINT_FILE)) {
      arms <- readRDS(CHECKPOINT_FILE)
    } else {
      arms <- lapply(config, function(cfg) {
        cli::cli_h2("Arm: {cfg$arm[[1L]]}")
        run_matched_core_arm(
          cfg,
          n_replicates = N_REPLICATES,
          cores = CORES,
          seed = SEED,
          itmax = ITMAX,
          epsilon = EPSILON
        )
      })
      sc <- config$single_cell
      boot_ids <- which(
        sc$cov_family == "EEV" &
          sc$realisation == 1L &
          sc$f_target %in% c(0, max(FIG07_TARGETS)) &
          sc$proportions %in% c("balanced", "highly unbalanced")
      )
      cli::cli_alert_info("Parametric bootstrap on {length(boot_ids)} scenarios.")
      boot <- run_matched_core_arm(
        sc,
        n_replicates = N_REPLICATES,
        cores = CORES,
        seed = SEED,
        scenarios = boot_ids,
        itmax = ITMAX,
        epsilon = EPSILON,
        bootstrap = TRUE,
        n_boot = N_BOOT
      )
      arms$single_cell$intervals <- dplyr::bind_rows(
        arms$single_cell$intervals,
        boot$intervals
      )
      rm(boot)
      saveRDS(arms, CHECKPOINT_FILE)
    }

    for (arm in names(arms)) {
      cfg <- config[[arm]]
      ids <- which(cfg$realisation == 1L)
      cli::cli_h2("Competitors, arm {arm}: {length(ids)} scenarios")
      competitors <- run_matched_core_competitors(
        arms[[arm]],
        cfg,
        ids,
        n_bulks = min(N_COMPETITOR, N_REPLICATES),
        n_reference = C_REFERENCE,
        cores = CORES
      )
      arms[[arm]]$competitor_status <- unique(
        competitors[c("scenario_id", "algorithm", "status")]
      )
      arms[[arm]] <- score_matched_core_competitors(
        arms[[arm]],
        competitors,
        cfg,
        n_bulks = min(N_COMPETITOR, N_REPLICATES)
      )
    }

    # One benchmark: the population arm after the single-cell arm.
    config_all <- dplyr::bind_rows(config$single_cell, config$population)
    benchmark <- list()
    for (name in c("monte_carlo", "optimisation", "intervals", "descriptors", "supplementary")) {
      benchmark[[name]] <- dplyr::bind_rows(lapply(arms, `[[`, name))
    }
    benchmark$regression <- list(
      global = dplyr::bind_rows(lapply(arms, function(a) a$regression$global)),
      cell_type = dplyr::bind_rows(lapply(arms, function(a) a$regression$cell_type))
    )
    benchmark$data <- c(arms$single_cell$data, arms$population$data)
    benchmark$paired <- dplyr::bind_rows(lapply(arms, `[[`, "competitor_status"))
    cli::cli_alert_success(
      "Benchmark finished in {.val {round(proc.time()[['elapsed']] - started)}} s."
    )
    meta <- benchmark_meta(SEED, N_REPLICATES, C_REFERENCE)
    meta$kappa <- covariances$kappa
    meta$vii_volumes <- lapply(volume$realisations, function(r) r[[length(r)]]$volumes)
    meta$n_competitor <- N_COMPETITOR
    save_benchmark(benchmark, config_all, meta, BENCHMARK_FILE)
  }

  benchmark <- readRDS(BENCHMARK_FILE)
  render_matched_core_figures(benchmark, OUT_DIR)
  # fig03-style diagnostic books (multi-page PDFs), realisation 1;
  # FIG07_BOOKS=0 skips them.
  if (!identical(Sys.getenv("FIG07_BOOKS"), "0")) {
    source(file.path("scripts", "visualisation", "load_visualisation.R"))
    plot_data <- figure_plot_data(benchmark, figure = "fig07")
    saveRDS(plot_data, file.path(OUT_DIR, "fig07_plot_data.rds"))
    for (folder in c("density_visualisations", "performance_visualisations")) {
      dir.create(file.path(OUT_DIR, folder), showWarnings = FALSE)
    }
    for (stem in names(plot_data)) {
      tryCatch(
        render_figure_from_data(stem, plot_data, OUT_DIR),
        error = function(e) {
          cli::cli_alert_warning("Book {stem} not drawn: {conditionMessage(e)}")
        }
      )
    }
  }
  if (!SMOKE) {
    target <- file.path("vignettes", "figures", "fig07")
    dir.create(target, showWarnings = FALSE, recursive = TRUE)
    file.copy(
      list.files(OUT_DIR, pattern = "^fig07[a-z]_.*\\.svg$", full.names = TRUE),
      target,
      overwrite = TRUE
    )
  }
  cli::cli_alert_success("Figure 07 written to {.file {OUT_DIR}}.")
}
