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
# Generative model (vignettes/R2-matched-core.qmd)
#  Means           R2's mean signature (G = 20, J = 3, cosines 0.9 between
#                  types 1 and 2, 0.1 with type 3, seed 20260807)
#  Compositions    R2's entropies 1, 0.5, 0.1 rounded to cell counts out of
#                  100: (.34, .33, .33), (.84, .08, .08), (.98, .01, .01);
#                  the same p at every n (no multinomial draw)
#  Single cell     a bulk sums m_j = n p_j cells, each N(mu_j, Sigma_W,j):
#                  y ~ N(n mu p, n S_W(p)), S_W(p) = sum_j p_j Sigma_W,j;
#                  the scales c = phi = n are known
#  Population      y ~ N(mu p, S_B(p)), S_B(p) = sum_j p_j^2 Sigma_B,j, with
#                  Sigma_B,j = Sigma_W,j / (n0 p0_j), n0 = 100, p0 the
#                  barycentre: both laws give S_W(p0) / n0 at p0 and n0
#  Covariances     Sigma_W,j(t) = kappa (S + t sum_q a_jq E_q), S the mean of
#                  three factor covariances of generate_factor_covariances(),
#                  Q = 2 traceless modes (fcov_modes()), p0' a_q = 0. t is
#                  calibrated ONCE, at n0 = 100 and p0, to the covariance
#                  share f* of the single-cell Fisher information; the same
#                  covariances are reused at n = 10^3 and 10^4, where the
#                  realised share falls (the mean information grows with n,
#                  the covariance information does not). kappa is the
#                  smallest scale at which f* = 0.5 sits at 0.7 t_max for
#                  every realisation.
#  Common random   one standard-normal matrix per (realisation, composition)
#  numbers         is mapped through the Cholesky factor of every law, n and
#                  f*: z = mu p + L eps, so differences between arms, n and
#                  f* carry little Monte Carlo noise. Reference panels use
#                  their own seeds.
#
# Factorial design
#  f*              0, 0.05, 0.10, 0.25, 0.50 (calibration target at n0)
#  n               10^2, 10^3, 10^4 (single cell only)
#  Composition     3 levels
#  Realisation     5 draws of the modes (covariance heterogeneity)
#  Scenarios       single cell 5 x 3 x 3 x 5 = 225; population 5 x 3 x 5 = 75
#
# Methods (the same bulks for every method of an arm)
#  lsei, NNLS, RLM,       mean only (lsei reads y / c in the single-cell arm)
#  CIBERSORT
#  WLS, GLS               frozen covariance of the arm's law, at the
#  (barycentre, oracle)   barycentre or at the true p; no dV / dp
#  Diagonal likelihood    DeCovarT Newton-Raphson on diag(Sigma_j)
#  Newton-Raphson,        DeCovarT under the arm's law (known scales in the
#  L-BFGS-B, Firth        single-cell arm); intervals Wald, ILR, profile and
#                         oracle (Newton-Raphson), Wald and ILR (others)
#  Competitors            realisation 1, first N_COMPETITOR bulks: DECALS,
#                         DWLS, DeMixSC, ReDeconv on the bulk per cell and the
#                         true moments; MEAD, RNA-Sieve, SCDC, BayesPrism,
#                         MuSiC on shifted, rounded counts (below) with a
#                         reference panel of C_REFERENCE cells per type
#  Count conversion       every gene is shifted by s_g = max_j ceil(4 sd_gj -
#                         mu_gj), 0 if negative, then rounded: cells x + s,
#                         bulk y + c s. With sum_j p_j = 1 the shifted means
#                         mu + s keep y / c = (mu + s) p exact; rounding and
#                         the residual truncation at 0 change the law.
#  Bootstrap              Newton-Raphson, B = 999, single-cell arm,
#                         realisation 1, f* in {0, 0.5}, every n, balanced
#                         and highly unbalanced compositions (12 scenarios)
#  Boundary tests         unit tests only (tests/testthat), no run here
#
# Outputs (output/fig07/)
#  fig07_benchmark.rds          both arms, every method, the competitors
#  fig07_*.svg                  the three figures of R2-matched-core
#
# Sourcing this file from a test or a vignette defines the builders only.
###############################################################################

FIG07_N0 <- 100L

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
  targets = c(0, 0.05, 0.10, 0.25, 0.50),
  n_realisations = 5L,
  n0 = FIG07_N0,
  position = 0.7,
  seed = 20261130L
) {
  n_celltypes <- ncol(mu)
  p0 <- rep(1 / n_celltypes, n_celltypes)
  base <- apply(
    generate_factor_covariances(mu, seed = seed)$total,
    c(1L, 2L),
    mean
  )
  draws <- lapply(seq_len(n_realisations), function(r) {
    fcov_modes(base, p0, n_modes = n_celltypes - 1L, seed = seed + r)
  })
  # M scales as 1 / kappa; K and t_max do not depend on kappa.
  f_max <- max(targets)
  kappa <- max(vapply(
    draws,
    function(d) {
      at_one <- perturb_covariances_fcov(
        base,
        mu,
        p0,
        modes = d$modes,
        loadings = d$loadings,
        target = f_max,
        n_cells = n0
      )
      f_max * at_one$M / ((1 - f_max) * at_one$K * (position * at_one$t_max)^2)
    },
    numeric(1)
  ))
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
        # Self-check: target reached at n0, and the share at 10 n0 follows
        # f / (f + (1 - f) n / n0) (R2-matched-core, eq-mc-share-n).
        if (isTRUE(out$admissible)) {
          at_10 <- fisher_split(p0, mu, out$sigma, "single_cell", 10 * n0)$f_cov
          stopifnot(
            abs(out$f_cov - f) < 1e-8,
            abs(at_10 - f / (f + (1 - f) * 10)) < 1e-8
          )
        }
        if (!isTRUE(out$admissible)) {
          stop("f* = ", f, " is not admissible at kappa = ", kappa, call. = FALSE)
        }
        out
      }
    )
  })
  list(mu = mu, p0 = p0, base = base, kappa = kappa, realisations = realisations)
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
  tibble::tibble(
    f_cov = info$f_cov,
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
        stats::setNames(fixed_cell_counts(FIG07_N0, p) / FIG07_N0, types)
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
        "MC_%s_r%d_f%03d%s_%s",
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
matched_core_methods <- function(
  arm,
  p_true,
  itmax = 100L,
  epsilon = 1e-6,
  intervals = TRUE,
  bootstrap = FALSE,
  n_boot = 999L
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
        additional_parameters = c(solver, initial_p = "barycentre"),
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
  list(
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
    "BayesPrism" = function() {
      DeCovarT::deconvolute_bayesprism(
        input$bulk_counts,
        input$reference_counts,
        input$cell_type,
        n_cores = 1L,
        seed = 1L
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
  ifelse(arm == "population", "population", sprintf("single cell, n = %s", format(n_cells, big.mark = ",")))
}

.proportion_levels <- c("balanced", "moderately unbalanced", "highly unbalanced")

#' Figure 7a: share of the Fisher information of the 1-2 contrast carried by
#' the covariance, by law and n (realisation 1)
plot_matched_core_information <- function(config) {
  d <- config[config$realisation == 1L, ]
  d$column <- factor(
    .arm_label(d$arm, d$n_cells),
    levels = c(sprintf("single cell, n = %s", format(c(100, 1000, 10000), big.mark = ",")), "population")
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
    ggplot2::scale_y_continuous(labels = scales::label_percent(), expand = c(0, 0)) +
    ggplot2::labs(
      x = expression("Calibration target " * f^"*" * " (at n = 100 and the barycentre)"),
      y = "Share of the information of p1 - p2",
      title = "The covariance share falls with n under the single-cell law only"
    ) +
    theme_decovart_facets() +
    ggplot2::theme(legend.position = "top")
}

#' Figure 7b: RMSE of DeCovarT minus RMSE of GLS frozen at the true p,
#' against the realised covariance share; one line per realisation
plot_matched_core_delta <- function(rmse, method = "Newton-Raphson") {
  d <- rmse[rmse$algorithm == method, ]
  d$column <- factor(
    .arm_label(d$arm, d$n_cells),
    levels = c(sprintf("single cell, n = %s", format(c(100, 1000, 10000), big.mark = ",")), "population")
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
      scales = "free_y"
    ) +
    ggplot2::scale_x_continuous(labels = scales::label_percent()) +
    ggplot2::labs(
      x = "Realised covariance share of the Fisher information, f_cov",
      y = "RMSE(DeCovarT) - RMSE(GLS at the true p)",
      title = "DeCovarT gains over frozen GLS only where the covariance carries information"
    ) +
    theme_decovart_facets()
}

#' Figure 7c: RMSE of DeCovarT against the component overlap, coloured by
#' the realised covariance share
plot_matched_core_overlap <- function(rmse, method = "Newton-Raphson") {
  d <- rmse[rmse$algorithm == method, ]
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
      title = "At equal overlap, a larger covariance share lowers the RMSE"
    ) +
    theme_decovart_facets()
}

render_matched_core_figures <- function(benchmark, out_dir) {
  rmse <- matched_core_rmse(benchmark)
  saveRDS(rmse, file.path(out_dir, "fig07_rmse.rds"))
  figures <- list(
    fig07a_information_share = list(plot_matched_core_information(benchmark$config), 10, 7),
    fig07b_delta_rmse = list(plot_matched_core_delta(rmse), 10, 7),
    fig07c_rmse_overlap = list(plot_matched_core_overlap(rmse), 10, 4)
  )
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
  CORES <- if (SMOKE) 1L else parallel::detectCores() %/% 2L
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
        c(1, 0.9, 0.1, 0.9, 1, 0.1, 0.1, 0.1, 1),
        nrow = 3L,
        dimnames = list(types, types)
      ),
      seed = SEED_MEAN,
      nonnegative = TRUE,
      celltype_names = types
    )
    covariances <- build_matched_core_covariances(mu, seed = SEED)
    cli::cli_alert_info(
      "Scale kappa = {.val {signif(covariances$kappa, 4)}}; t / t_max at f* = 0.5: {.val {round(vapply(covariances$realisations, function(r) r[['0.5']]$t / r[['0.5']]$t_max, 0), 2)}}."
    )
    config <- if (SMOKE) {
      build_matched_core_config(
        covariances,
        n_cells = c(100L, 10000L),
        realisations = 1:2,
        targets = c(0, 0.5),
        seed = SEED
      )
    } else {
      build_matched_core_config(covariances, seed = SEED)
    }
    if (SMOKE) {
      config <- lapply(config, function(x) x[x$proportions == "balanced", ])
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
        sc$realisation == 1L &
          sc$f_target %in% c(0, 0.5) &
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
    meta$n_competitor <- N_COMPETITOR
    save_benchmark(benchmark, config_all, meta, BENCHMARK_FILE)
  }

  benchmark <- readRDS(BENCHMARK_FILE)
  render_matched_core_figures(benchmark, OUT_DIR)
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
