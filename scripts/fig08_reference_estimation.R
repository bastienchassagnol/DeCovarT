###############################################################################
###                                                                         ###
###     FIGURE 08 - REFERENCE ESTIMATION: HOW MUCH COVARIANCE SURVIVES      ###
###     J = 3 cell types, G in {20, 50, 100, 200}, C_j in {10, ..., 200}    ###
###                                                                         ###
###############################################################################
#
# Run from the repository root (OpenBLAS settings in
# scripts/run_figure_benchmarks.sh); workers load the installed DeCovarT:
#
#   bash scripts/run_figure_benchmarks.sh fig08
#   FIG08_SMOKE=1 Rscript scripts/fig08_reference_estimation.R   # minutes
#
# Question: when the cell-type covariances must be estimated from C_j
# reference cells (single-cell law) or C_j purified profiles (population
# law), which regularisation keeps the covariance information that the
# matched core (R2, fig07) shows to be useful?
#
# Design (vignettes/R4-reference-estimation.qmd)
#  Means           Gram cosines 0.8 (types 1-2) and 0.1, mean scale
#                  10 sqrt(G / 20): mean and covariance information both
#                  grow with G
#  Composition     moderately unbalanced (Shannon entropy 0.5)
#  Cells per bulk  n = 1000 (effective aggregation size), known scales
#  Truths (12)     Celeux-Govaert VII, VEI, VVI, EEE, VEE, EEV, VVE (VII,
#                  VEI, VEE: the varying-volume models that Celeux and
#                  Govaert 1995 recommend); three gene
#                  modules; size direction + two factors at 60 degrees;
#                  two factors + isotropic residual at 30, 60, 90 degrees.
#                  Every truth is rescaled by one scalar so that the mean
#                  per-gene variance equals R2's kappa at G = 20; its
#                  covariance share of the information is measured.
#  Arms            single cell: cells ~ N(mu_j, Sigma_W,j),
#                  y ~ N(n mu p, n S_W(p));
#                  population: profiles ~ N(mu_j, Sigma_B,j),
#                  Sigma_B,j = Sigma_W,j / (n0 p0_j), y ~ N(mu p, S_B(p))
#  Axes            G x C_j = {20, 50, 100, 200} x {10, 20, 50, 200}
#  Replicates      R_MC = 20 reference panels per cell; N = 100 bulks per
#                  (truth, G, arm), shared across C_j and panels
#  Estimators      oracle; shrinkage to the isotropic target; shrinkage to
#                  the diagonal (lambda by 5-fold held-out log-score);
#                  the oracle family (EDDA with the known labels for the
#                  Celeux-Govaert families, block averaging for the
#                  modules, Gaussian factor analysis at the oracle rank for
#                  the factor truths); EDDA (BIC): the Celeux-Govaert
#                  family chosen by BIC among those whose estimate exists
#                  (estimate_covariance_family(family = "best"))
#  Fits            DeCovarT under the arm's law (default start: the
#                  floored lsei estimate), GLS frozen at the barycentre,
#                  NNLS (no covariance); true means everywhere
#
# Outputs (output/fig08/): fig08_results.rds (one row per task) and
# fig08_bulk_errors.rds (per-bulk squared errors, for paired differences).
#
# Sourcing this file defines the builders only.
###############################################################################

FIG08_N0 <- 1000L
FIG08_GPCM <- c("VII", "VEI", "VVI", "EEE", "VEE", "EEV", "VVE")
FIG08_TRUTHS <- c(
  FIG08_GPCM, "block", "size_factor",
  "low_rank_30", "low_rank_60", "low_rank_90"
)
FIG08_ESTIMATORS <- c(
  "isotropic shrinkage", "diagonal shrinkage", "oracle family", "EDDA (BIC)"
)

.gram_r4 <- function(types) {
  matrix(
    c(1, 0.8, 0.1, 0.8, 1, 0.1, 0.1, 0.1, 1),
    3L,
    dimnames = list(types, types)
  )
}

#' Means at G genes, from the R2 Gram, with ||mu_j|| growing as sqrt(G)
r4_means <- function(n_genes, seed = 20260807L) {
  types <- paste0("celltype_", 1:3)
  generate_mean_signature_matrix(
    n_genes = n_genes,
    n_celltypes = 3L,
    mean_scale = 10 * sqrt(n_genes / 20),
    target_gram = .gram_r4(types),
    seed = seed,
    nonnegative = TRUE,
    celltype_names = types
  )
}

#' R2's kappa (fig07): per-gene variance of the matched core at G = 20
r2_kappa <- function(f_max = 0.10, position = 0.7, n0 = FIG08_N0) {
  mu <- r4_means(20L)
  p0 <- rep(1 / 3, 3)
  loadings <- qr.Q(qr(cbind(p0, diag(3))))[, -1L, drop = FALSE]
  m1 <- sum((mu %*% loadings)^2)
  n0 * m1 * f_max / ((1 - f_max) * (position * sqrt(3 * 20 / 2))^2)
}

#' One truth: per-cell covariances (G x G x 3), rescaled to mean per-gene
#' variance kappa, with the oracle rank and module membership
r4_truth <- function(truth, mu, kappa, seed) {
  n_genes <- nrow(mu)
  out <- switch(
    EXPR = truth,
    VII = ,
    VEI = ,
    VVI = ,
    EEE = ,
    VEE = ,
    EEV = ,
    VVE = list(
      sigma = generate_gpcm_covariances(truth, n_genes, 3L, seed = seed)$sigma,
      rank = NULL
    ),
    block = {
      sizes <- tabulate(cut(seq_len(n_genes), 3L, labels = FALSE))
      b <- generate_block_covariance(
        n_genes, 3L, block_sizes = sizes, within = 0.5, seed = seed
      )
      list(sigma = b$sigma, rank = NULL, membership = b$membership)
    },
    size_factor = list(
      sigma = generate_factor_covariances(mu, angle = 60, seed = seed)$total,
      rank = 3L
    ),
    {
      angle <- as.numeric(sub("low_rank_", "", truth, fixed = TRUE))
      list(
        sigma = generate_factor_covariances(
          mu, angle = angle, size_variance = 0, seed = seed
        )$total,
        rank = 2L
      )
    }
  )
  scale <- kappa / mean(apply(out$sigma, 3L, function(s) mean(diag(s))))
  out$sigma <- out$sigma * scale
  dimnames(out$sigma) <- list(rownames(mu), rownames(mu), colnames(mu))
  out$truth <- truth
  out
}

# Oracle-family estimator: the package's estimate_covariance_family() with
# the truth's family (EDDA with the known labels), modules or rank.
# x: list of C_j x G matrices of reference cells, one per type.
r4_family_estimate <- function(x, truth_info) {
  truth <- truth_info$truth
  if (truth %in% FIG08_GPCM) {
    DeCovarT::estimate_covariance_family(x, truth)
  } else if (identical(truth, "block")) {
    DeCovarT::estimate_covariance_family(x, "block", blocks = truth_info$membership)
  } else {
    DeCovarT::estimate_covariance_family(x, "factor", n_factors = truth_info$rank)
  }
}

r4_estimate <- function(x, estimator, truth_info, seed) {
  sig <- switch(
    estimator,
    "isotropic shrinkage" = ,
    "diagonal shrinkage" = lapply(seq_along(x), function(j) {
      DeCovarT::estimate_covariance_shrinkage(
        x[[j]],
        target = if (startsWith(estimator, "isotropic")) "isotropic" else "diagonal",
        n_folds = 5L,
        seed = seed + j
      )$sigma
    }),
    "oracle family" = r4_family_estimate(x, truth_info),
    "EDDA (BIC)" = DeCovarT::estimate_covariance_family(x, "best")
  )
  if (is.null(sig)) {
    return(NULL)
  }
  if (is.array(sig)) {
    return(sig)
  }
  if (any(vapply(sig, is.null, TRUE))) {
    return(NULL)
  }
  arr <- array(unlist(sig), c(ncol(x[[1L]]), ncol(x[[1L]]), length(x)))
  ok <- all(vapply(seq_len(dim(arr)[3L]), function(j) {
    is.matrix(tryCatch(chol(arr[,, j]), error = function(e) NULL))
  }, TRUE))
  if (!ok) NULL else arr
}

.effective_ranks <- function(s) {
  w <- pmax(eigen(s, symmetric = TRUE, only.values = TRUE)$values, 0)
  pi_r <- w / sum(w)
  c(
    participation = sum(w)^2 / sum(w^2),
    entropic = exp(-sum(pi_r[pi_r > 0] * log(pi_r[pi_r > 0])))
  )
}

# Leading-d subspace angle between the covariances of types 1 and 2; NA
# when a type's leading subspace is not defined (eigenvalue d tied with
# d + 1, as for a spherical estimate).
.type_angle <- function(sigma, d) {
  u <- lapply(1:2, function(j) {
    eg <- eigen(sigma[,, j], symmetric = TRUE)
    if (eg$values[[d]] - eg$values[[d + 1L]] <= 1e-8 * eg$values[[1L]]) {
      return(NULL)
    }
    eg$vectors[, seq_len(d), drop = FALSE]
  })
  if (any(vapply(u, is.null, TRUE))) {
    return(NA_real_)
  }
  max(principal_angles(u[[1L]], u[[2L]], degrees = TRUE))
}

# Fit the shared bulks with one covariance array.
r4_fit <- function(bulk, mu, sigma, arm, n_cells, truth_p) {
  types <- colnames(mu)
  dimnames(sigma) <- list(rownames(mu), rownames(mu), types)
  fit_one <- function(y) {
    dec <- tryCatch(
      if (identical(arm, "single_cell")) {
        DeCovarT::deconvolute_single_cell(
          y, mu, sigma,
          epsilon = 1e-6, itmax = 100L,
          mean_scale = n_cells, variance_scale = n_cells
        )$composition
      } else {
        DeCovarT::deconvolute_ratios_Newton_Raphson(
          y, mu, sigma,
          epsilon = 1e-6, itmax = 100L
        )
      },
      error = function(e) rep(NA_real_, 3L)
    )
    scale <- if (identical(arm, "single_cell")) n_cells else 1
    gls <- tryCatch(
      DeCovarT::deconvolute_ratios_gls(
        y / scale, mu, sigma,
        p_frozen = rep(1 / 3, 3),
        law = arm
      ),
      error = function(e) rep(NA_real_, 3L)
    )
    c(
      decovart = mean((as.numeric(dec[types]) - truth_p)^2),
      gls = mean((as.numeric(gls[types]) - truth_p)^2)
    )
  }
  t(apply(bulk, 2L, fit_one))
}

#' One task: (truth, G, arm, C_j, replicate) -> metrics and per-bulk errors
r4_task <- function(task) {
  set <- task$setting
  withr::with_seed(task$seed, {
    x <- lapply(seq_len(3L), function(j) {
      t(set$mu[, j] + t(chol(set$sigma[,, j])) %*%
        matrix(stats::rnorm(nrow(set$mu) * task$n_reference), nrow(set$mu)))
    })
  })
  rows <- list()
  errors <- list()
  for (estimator in task$estimators) {
    started <- proc.time()[["elapsed"]]
    sigma_hat <- if (identical(estimator, "oracle")) {
      set$sigma
    } else {
      tryCatch(
        r4_estimate(x, estimator, set$truth_info, task$seed),
        error = function(e) NULL
      )
    }
    est_time <- proc.time()[["elapsed"]] - started
    # Does the ML estimate of the truth's family exist for this panel?
    exists <- if (set$truth_info$truth %in% FIG08_GPCM && task$n_reference > 1L) {
      DeCovarT::family_minimum_cells(
        set$truth_info$truth, nrow(set$mu), 3L, task$n_reference
      )$feasible
    } else {
      NA
    }
    if (is.null(sigma_hat)) {
      rows[[estimator]] <- tibble::tibble(
        estimator = estimator, failed = TRUE, family_exists = exists
      )
      next
    }
    cov_err <- do.call(rbind, lapply(seq_len(3L), function(j) {
      unlist(DeCovarT::covariance_error(
        sigma_hat[,, j],
        set$sigma[,, j],
        n_factors = set$truth_info$rank
      ))
    }))
    ranks <- do.call(rbind, lapply(seq_len(3L), function(j) {
      .effective_ranks(sigma_hat[,, j])
    }))
    fit <- r4_fit(set$bulk, set$mu, sigma_hat, set$arm, FIG08_N0, set$p)
    errors[[estimator]] <- fit
    rows[[estimator]] <- tibble::tibble(
      estimator = estimator,
      failed = FALSE,
      family_exists = exists,
      chosen_family = if (is.null(attr(sigma_hat, "family"))) {
        NA_character_
      } else {
        attr(sigma_hat, "family")
      },
      estimation_sec = est_time,
      !!!as.list(colMeans(cov_err)),
      participation_rank = mean(ranks[, "participation"]),
      entropic_rank = mean(ranks[, "entropic"]),
      type_angle = if (!is.null(set$truth_info$rank)) {
        .type_angle(sigma_hat, set$truth_info$rank)
      } else {
        NA_real_
      },
      rmse_decovart = sqrt(mean(fit[, "decovart"], na.rm = TRUE)),
      rmse_gls = sqrt(mean(fit[, "gls"], na.rm = TRUE)),
      fail_decovart = mean(!is.finite(fit[, "decovart"]))
    )
  }
  list(
    results = dplyr::bind_rows(rows) |>
      dplyr::mutate(
        truth = set$truth_info$truth,
        n_genes = nrow(set$mu),
        arm = set$arm,
        n_reference = task$n_reference,
        replicate = task$replicate,
        .before = 1L
      ),
    errors = errors
  )
}

#' Settings (truth, G, arm) with their truth, means and shared bulks
r4_settings <- function(truths, genes, n_bulks, kappa, seed = 20261201L) {
  grid <- tidyr::expand_grid(truth = truths, n_genes = genes)
  out <- list()
  for (k in seq_len(nrow(grid))) {
    g <- grid$n_genes[[k]]
    mu <- r4_means(g)
    p <- stats::setNames(
      as.numeric(composition_from_entropy(0.5, 3L)),
      colnames(mu)
    )
    info <- r4_truth(grid$truth[[k]], mu, kappa, seed + k)
    for (arm in c("single_cell", "population")) {
      sigma <- if (arm == "single_cell") {
        info$sigma
      } else {
        info$sigma / (FIG08_N0 / 3)
      }
      v <- if (arm == "single_cell") {
        FIG08_N0 * apply(sweep(sigma, 3L, p, "*"), c(1L, 2L), sum)
      } else {
        apply(sweep(sigma, 3L, p^2, "*"), c(1L, 2L), sum)
      }
      m <- if (arm == "single_cell") FIG08_N0 * drop(mu %*% p) else drop(mu %*% p)
      bulk <- withr::with_seed(seed + 100L * k + (arm == "population"), {
        m + t(chol(v)) %*% matrix(stats::rnorm(g * n_bulks), g, n_bulks)
      })
      rownames(bulk) <- rownames(mu)
      nnls_err <- apply(bulk, 2L, function(y) {
        mean((DeCovarT::deconvolute_ratios_nnls(y, mu) - p)^2)
      })
      fisher <- fisher_split(
        p, mu, sigma,
        law = arm,
        n_cells = if (arm == "single_cell") FIG08_N0 else 1
      )
      out[[length(out) + 1L]] <- list(
        truth_info = info[c("truth", "rank", "membership")],
        mu = mu,
        p = as.numeric(p),
        sigma = sigma,
        arm = arm,
        bulk = bulk,
        nnls_sq = nnls_err,
        f_cov = fisher$f_cov,
        information_trace = sum(diag(fisher$tangent$total)),
        true_type_angle = if (!is.null(info$rank)) .type_angle(sigma, info$rank) else NA_real_
      )
    }
  }
  out
}

r4_tasks <- function(settings, references, n_replicates, seed = 20261202L) {
  tasks <- list()
  for (s in seq_along(settings)) {
    tasks[[length(tasks) + 1L]] <- list(
      setting = settings[[s]], n_reference = NA_integer_, replicate = 0L,
      estimators = "oracle", seed = seed + 1e6 * s
    )
    for (cj in references) {
      for (r in seq_len(n_replicates)) {
        tasks[[length(tasks) + 1L]] <- list(
          setting = settings[[s]],
          n_reference = cj,
          replicate = r,
          estimators = FIG08_ESTIMATORS,
          seed = seed + 1e6 * s + 1000L * cj + r
        )
      }
    }
  }
  tasks
}

.r4_oracle_task <- function(task) {
  # The oracle needs no reference panel: draw none.
  task$n_reference <- 1L
  out <- r4_task(task)
  out$results$n_reference <- NA_integer_
  out
}

if (
  interactive() ||
    any(grepl(
      "fig08_reference_estimation\\.R$",
      sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
    ))
) {
  SMOKE <- identical(Sys.getenv("FIG08_SMOKE"), "1")
  GENES <- if (SMOKE) c(20L, 50L) else c(20L, 50L, 100L, 200L)
  REFERENCES <- if (SMOKE) c(10L, 50L) else c(10L, 20L, 50L, 200L)
  TRUTHS <- if (SMOKE) c("VEE", "EEV", "block", "low_rank_60") else FIG08_TRUTHS
  N_REPLICATES <- if (SMOKE) 2L else 20L
  N_BULKS <- if (SMOKE) 10L else 100L
  CORES <- if (SMOKE) 1L else 40L
  OUT_DIR <- file.path("output", if (SMOKE) "fig08_smoke" else "fig08")
  library(DeCovarT)
  stopifnot(requireNamespace("mclust", quietly = TRUE))
  dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
  # furrr (seed = TRUE) leaves the session on L'Ecuyer-CMRG after the first
  # truth, and withr::with_seed() keeps the current kind: in a full run the
  # first truth (VII) is drawn with Mersenne-Twister and every later one with
  # L'Ecuyer-CMRG. A rerun of some truths must set FIG08_RNG_KIND=L'Ecuyer-CMRG
  # (any truth but VII) to draw the same truths and bulks.
  # shortcut: truth draws depend on run order; pin .rng_kind in r4_settings()
  # at the next full rerun.
  if (nzchar(Sys.getenv("FIG08_RNG_KIND"))) {
    RNGkind(Sys.getenv("FIG08_RNG_KIND"))
  }
  cli::cli_h1("Figure 08: reference estimation")
  kappa <- r2_kappa()
  cli::cli_alert_info("Per-gene variance kappa = {.val {signif(kappa, 4)}}.")
  if (CORES > 1L) {
    future::plan(future::multisession, workers = CORES)
  }
  started <- proc.time()[["elapsed"]]
  for (truth in TRUTHS) {
    part <- file.path(OUT_DIR, paste0("fig08_part_", truth, ".rds"))
    if (file.exists(part)) {
      cli::cli_alert_info("{truth}: done, skipped.")
      next
    }
    settings <- r4_settings(truth, GENES, N_BULKS, kappa)
    tasks <- r4_tasks(settings, REFERENCES, N_REPLICATES)
    cli::cli_alert_info("{truth}: {length(tasks)} tasks.")
    run <- function(task) {
      if (identical(task$estimators, "oracle")) .r4_oracle_task(task) else r4_task(task)
    }
    res <- if (CORES > 1L) {
      furrr::future_map(tasks, run, .options = furrr::furrr_options(seed = TRUE))
    } else {
      lapply(tasks, run)
    }
    setting_meta <- dplyr::bind_rows(lapply(settings, function(s) {
      tibble::tibble(
        truth = s$truth_info$truth,
        n_genes = nrow(s$mu),
        arm = s$arm,
        f_cov_truth = s$f_cov,
        information_trace = s$information_trace,
        true_type_angle = s$true_type_angle,
        rmse_nnls = sqrt(mean(s$nnls_sq))
      )
    }))
    saveRDS(
      list(
        results = dplyr::bind_rows(lapply(res, `[[`, "results")),
        errors = lapply(res, `[[`, "errors"),
        settings = setting_meta
      ),
      part
    )
    cli::cli_alert_success(
      "{truth} done at {.val {round(proc.time()[['elapsed']] - started)}} s."
    )
  }
  parts <- lapply(
    file.path(OUT_DIR, paste0("fig08_part_", TRUTHS, ".rds")),
    readRDS
  )
  saveRDS(
    list(
      results = dplyr::bind_rows(lapply(parts, `[[`, "results")),
      settings = dplyr::bind_rows(lapply(parts, `[[`, "settings")),
      meta = list(
        kappa = kappa,
        genes = GENES,
        references = REFERENCES,
        n_replicates = N_REPLICATES,
        n_bulks = N_BULKS,
        date = format(Sys.time()),
        session_info = utils::sessionInfo()
      )
    ),
    file.path(OUT_DIR, "fig08_results.rds")
  )
  cli::cli_alert_success("Figure 08 results written to {.file {OUT_DIR}}.")
}
