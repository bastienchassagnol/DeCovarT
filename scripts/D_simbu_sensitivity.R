###############################################################################
###   APPENDIX D - SENSITIVITY OF THE PSEUDO-BULK SIMULATION (FIGURE 3)     ###
###############################################################################
#
# Run from the repository root, after scripts/fig03_simbu_pseudobulk.R:
#   OPENBLAS_CORETYPE=Haswell OPENBLAS_NUM_THREADS=1 \
#     Rscript scripts/D_simbu_sensitivity.R
#
# Options: parts (all by default), cores (45), resolution (broad,fine),
# partitions (1 to 5) and folds (1 to 4) for the nested part (run disjoint sets
# side by side), out.
# Panel c, the external cohort, comes from the main script, to run before with
# bulk_cells=kul3 n_cells=1000 n_bulk=50 out=output/D_simbu_sensitivity/external
# Parts:
#   nested     a. nested cross-validation over the patients of SMC
#   calibrated a. intervals of DeCovarT at the shrinkage intensity chosen on the
#              calibration patients, for every split that `nested` has stored
#   swap       a. DeCovarT on the test samples with the means, the covariances or
#              both taken from the test patients, for the same splits
#   cell_size  b. signatures from raw, library-size-normalised, corrected cells
#   absent     d. boundary test for one and two absent types: level and power
#   scales     e. interval width with profiled and with oracle scale factors
# Each unit of work is stored in out/fits and is not run again once stored.

suppressPackageStartupMessages({
  library(Matrix)
  library(DeCovarT)
})
source("scripts/fig03_simbu_functions.R")
arg_value <- function(name, default) {
  hit <- grep(paste0("^", name, "="), commandArgs(TRUE), value = TRUE)
  if (length(hit)) {
    strsplit(sub("^[^=]*=", "", hit[[1L]]), ",")[[1L]]
  } else {
    default
  }
}
parts <- arg_value(
  "parts",
  c("nested", "calibrated", "swap", "cell_size", "absent", "scales", "tables")
)
resolutions <- arg_value("resolution", c("broad", "fine"))
cores <- as.integer(arg_value("cores", "45"))
main_dir <- "output/fig03_simbu_pseudobulk"
out_dir <- arg_value("out", "output/D_simbu_sensitivity")
repro <- arg_value("repro", "../DeCovarT_reproducibility")
fits_dir <- file.path(out_dir, "fits")
dir.create(fits_dir, recursive = TRUE, showWarnings = FALSE)

DOMINANT <- list(
  broad = c(independent = "Tumour epithelial", sister = "CD4 T"),
  fine = c(independent = "Tumour", sister = "CD4+ T")
)
N_CELLS <- 1000L
SEED <- 20261224L

smc <- readRDS(file.path(main_dir, "cells_smc.rds"))
scenario_compositions <- function(res) {
  compositions(
    levels(smc$cells[[res]]),
    DOMINANT[[res]][["independent"]],
    DOMINANT[[res]][["sister"]]
  )
}
main_fit <- function(scenario, what = "DeCovarT") {
  readRDS(file.path(main_dir, "fits", paste0(scenario, "__", what, ".rds")))
}
main_inputs <- function(res) {
  panel <- readRDS(file.path(main_dir, paste0("panel_", res, ".rds")))
  genes <- select_panel(panel, PANEL_SIZE)
  list(counts = smc$counts[genes, ], type = factor(smc$cells[[res]]))
}
say <- function(...) message(format(Sys.time()), " | ", ...)
pmap <- function(n, fun) {
  got <- parallel::mclapply(
    seq_len(n),
    fun,
    mc.cores = cores,
    mc.preschedule = FALSE
  )
  bad <- vapply(got, inherits, logical(1), "try-error")
  if (any(bad)) {
    stop(sum(bad), " jobs failed: ", got[[which(bad)[[1L]]]])
  }
  got
}
once <- function(name, fun) {
  path <- file.path(fits_dir, paste0(name, ".rds"))
  if (!file.exists(path)) {
    saveRDS(fun(), path)
    say(name)
  }
  invisible(readRDS(path))
}

# Profile likelihood-ratio intervals of every type of every bulk (columns).
lr_intervals <- function(
  bulk,
  mu,
  sigma_of,
  mean_scale = NULL,
  variance_scale = NULL
) {
  got <- pmap(ncol(bulk), function(b) {
    ci <- tryCatch(
      confint_profile_single_cell(
        bulk[, b],
        mu,
        sigma_of(b),
        mean_scale = mean_scale,
        variance_scale = variance_scale
      ),
      error = function(e) {
        matrix(
          NA_real_,
          ncol(mu),
          3L,
          dimnames = list(colnames(mu), c("estimate", "lower", "upper"))
        )
      }
    )
    data.frame(
      bulk = colnames(bulk)[b],
      cell_type = rownames(ci),
      ci,
      row.names = NULL
    )
  })
  do.call(rbind, got)
}

# a. Nested cross-validation over patients -------------------------------------

N_PARTITIONS <- 5L
N_FOLDS <- 4L
N_BUILD <- 12L
BULKS_PER_COMPOSITION <- 5L
MIN_CELLS <- 20L
CALIBRATED <- "DeCovarT, intensity from the calibration patients"

# One partition: four outer folds of patients; in each, the patients outside
# the test fold are split into N_BUILD that give the panel and the signatures
# and the rest, for calibration. Redrawn until each part has MIN_CELLS cells
# of every type.
draw_partition <- function(type, patient, seed) {
  n <- table(patient, type)
  enough <- function(who) all(colSums(n[who, , drop = FALSE]) >= MIN_CELLS)
  withr::with_seed(seed, {
    repeat {
      shuffled <- sample(rownames(n))
      fold <- rep(seq_len(N_FOLDS), length.out = length(shuffled))
      splits <- lapply(seq_len(N_FOLDS), function(k) {
        rest <- sample(shuffled[fold != k])
        list(
          test = shuffled[fold == k],
          build = rest[seq_len(N_BUILD)],
          calibration = rest[-seq_len(N_BUILD)]
        )
      })
      if (all(vapply(unlist(splits, recursive = FALSE), enough, logical(1)))) {
        break
      }
    }
    splits
  })
}

# Panel of one set of patients: gate, Welch's statistic with its asymptotic
# chi-square law instead of 2,000 permutations, FDR 5%, deviance R2 ranking.
training_panel <- function(cells, type, patient, tests) {
  counts <- smc$counts[, cells]
  size <- smc$cells$library_size[cells]
  size <- size / stats::median(size)
  blocks <- split(rownames(counts), ceiling(seq_len(nrow(counts)) / 400))
  got <- pmap(length(blocks), function(i) {
    suppressWarnings(tests$compare_type_effect_tests(
      counts[blocks[[i]], , drop = FALSE],
      type[cells],
      size,
      strata = patient[cells],
      tests = "welch"
    ))
  })
  out <- do.call(rbind, got)
  # The rule of select_panel(): genes that pass, ranked by deviance R2.
  out$welch_perm_pass <- stats::p.adjust(out$welch_pval, "BH") <= 0.05 &
    !is.na(out$welch_pval)
  select_panel(out, PANEL_SIZE)
}

# Signatures of the building patients, and bulk samples of the calibration and
# of the test patients (columns named by composition).
split_data <- function(res, partition, k, split, genes) {
  type <- factor(smc$cells[[res]])
  patient <- smc$cells$patient
  build <- which(patient %in% split$build)
  counts <- smc$counts[genes, ]
  comps <- scenario_compositions(res)
  sets <- lapply(c(calibration = "calibration", test = "test"), function(set) {
    from <- which(patient %in% split[[set]])
    drawn <- lapply(seq_along(comps), function(i) {
      d <- draw_pseudobulks(
        counts[, from],
        type[from],
        comps[[i]],
        N_CELLS,
        BULKS_PER_COMPOSITION,
        SEED + 1000L * partition + 100L * k + 10L * i + (set == "test")
      )
      colnames(d$bulk) <- paste0(names(comps)[[i]], "_", seq_len(ncol(d$bulk)))
      d
    })
    list(
      bulk = do.call(cbind, lapply(drawn, `[[`, "bulk")),
      truth = do.call(
        cbind,
        lapply(drawn, function(d) {
          matrix(
            d$p,
            length(d$p),
            BULKS_PER_COMPOSITION,
            dimnames = list(names(d$p), NULL)
          )
        })
      )
    )
  })
  list(moments = cell_moments(counts[, build], type[build]), sets = sets)
}

# True proportions of the bulk samples of a split, one row per cell type.
split_truth <- function(sets) {
  do.call(
    rbind,
    lapply(names(sets), function(set) {
      d <- sets[[set]]
      data.frame(
        set = set,
        bulk = rep(colnames(d$bulk), each = nrow(d$truth)),
        cell_type = rep(rownames(d$truth), ncol(d$bulk)),
        truth = as.vector(d$truth)
      )
    })
  )
}
add_truth <- function(x, sets) {
  truth <- split_truth(sets)
  x$truth <- truth$truth[match(
    paste(x$set, x$bulk, x$cell_type),
    paste(truth$set, truth$bulk, truth$cell_type)
  )]
  rownames(x) <- NULL
  x
}

# DeCovarT on the bulk samples of a split, at every shrinkage intensity: the
# estimates and intervals at the intensity of the paper, and the estimates at
# the intensity with the smallest error on the calibration patients. `stopped`
# counts the fits that did not reach the maximum of the log-likelihood.
nested_decovart <- function(res, moments, sets) {
  comps <- scenario_compositions(res)
  composition <- rep(names(comps), each = BULKS_PER_COMPOSITION)
  sigmas <- lapply(LAMBDA_GRID, function(l) shrink_moments(moments, l))
  jobs <- expand.grid(
    b = seq_along(composition),
    l = seq_along(LAMBDA_GRID),
    set = names(sets),
    stringsAsFactors = FALSE
  )
  got <- pmap(nrow(jobs), function(i) {
    fit <- deconvolute_single_cell(
      sets[[jobs$set[[i]]]]$bulk[, jobs$b[[i]]],
      moments$mu,
      sigmas[[jobs$l[[i]]]]
    )
    fit[c("p", "loglik", "convergence")]
  })
  estimates <- lapply(stats::setNames(nm = names(sets)), function(set) {
    lapply(seq_along(LAMBDA_GRID), function(l) {
      fits <- got[jobs$set == set & jobs$l == l]
      list(
        p = vapply(fits, `[[`, numeric(ncol(moments$mu)), "p"),
        loglik = vapply(fits, `[[`, numeric(1), "loglik")
      )
    })
  })
  # Route 1: largest summed bulk likelihood, per set and composition (paper).
  by_likelihood <- lapply(estimates, function(e) {
    ll <- vapply(
      e,
      function(x) tapply(x$loglik, composition, sum)[names(comps)],
      numeric(length(comps))
    )
    stats::setNames(max.col(ll, "first"), names(comps))
  })
  # Route 2: smallest error on the calibration patients, one value for all.
  rmse_cal <- vapply(
    estimates$calibration,
    function(x) {
      sqrt(mean((x$p - sets$calibration$truth)^2))
    },
    numeric(1)
  )
  by_error <- which.min(rmse_cal)
  rows <- lapply(stats::setNames(nm = names(sets)), function(set) {
    bulk <- sets[[set]]$bulk
    chosen <- by_likelihood[[set]][composition]
    ci <- lr_intervals(bulk, moments$mu, function(b) sigmas[[chosen[[b]]]])
    p_error <- estimates[[set]][[by_error]]$p
    rbind(
      data.frame(set = set, method = "DeCovarT", ci),
      data.frame(
        set = set,
        method = CALIBRATED,
        bulk = rep(colnames(bulk), each = nrow(p_error)),
        cell_type = rep(colnames(moments$mu), ncol(bulk)),
        estimate = as.vector(p_error),
        lower = NA_real_,
        upper = NA_real_
      )
    )
  })
  list(
    rows = rows,
    lambda = data.frame(
      set = rep(names(by_likelihood), each = length(comps)),
      composition = names(comps),
      by_likelihood = LAMBDA_GRID[unlist(by_likelihood)],
      by_error = LAMBDA_GRID[[by_error]]
    ),
    stopped = sum(vapply(got, `[[`, numeric(1), "convergence") != 0)
  )
}

nested_split <- function(res, partition, k, split, adapters, tests) {
  type <- factor(smc$cells[[res]])
  patient <- smc$cells$patient
  build <- which(patient %in% split$build)
  genes <- training_panel(build, type, patient, tests)
  counts <- smc$counts[genes, ]
  d <- split_data(res, partition, k, split, genes)
  moments <- d$moments
  sets <- d$sets
  decovart <- nested_decovart(res, moments, sets)
  out <- list()
  for (set in names(sets)) {
    bulk <- sets[[set]]$bulk
    out[[paste(set, "DeCovarT")]] <- decovart$rows[[set]]
    complete <- build[
      patient[build] %in%
        complete_patients(type[build], patient[build], 5L)
    ]
    others <- list(
      MEAD = function() {
        deconvolute_mead(
          bulk,
          t(as.matrix(counts[, complete])),
          as.character(type[complete]),
          patient[complete],
          moments$mu,
          intervals = TRUE
        )
      },
      `RNA-Sieve` = function() {
        deconvolute_rnasieve(
          bulk,
          t(as.matrix(counts[, build])),
          as.character(type[build])
        )
      },
      BayesPrism = function() {
        deconvolute_bayesprism(
          bulk,
          t(as.matrix(counts[, build])),
          as.character(type[build]),
          n_cores = min(cores, ncol(bulk)),
          seed = SEED,
          intervals = TRUE,
          mean_signature_matrix = moments$mu
        )
      }
    )
    for (method in names(others)) {
      got <- adapters$run_with_conditions(function() {
        utils::capture.output(x <- others[[method]]())
        x
      })
      long <- if (inherits(got$value, "error")) {
        expand.grid(
          sample_id = colnames(bulk),
          cell_type = colnames(moments$mu),
          proportion = NA_real_,
          lower = NA_real_,
          upper = NA_real_,
          stringsAsFactors = FALSE
        )
      } else {
        adapters$package_result_long(got$value)
      }
      out[[paste(set, method)]] <- data.frame(
        set = set,
        method = method,
        bulk = long$sample_id,
        cell_type = long$cell_type,
        estimate = long$proportion,
        lower = long$lower,
        upper = long$upper
      )
    }
  }
  out <- add_truth(do.call(rbind, out), sets)
  list(
    estimates = data.frame(
      resolution = res,
      partition = partition,
      fold = k,
      out
    ),
    lambda = data.frame(
      resolution = res,
      partition = partition,
      fold = k,
      decovart$lambda
    ),
    stopped = decovart$stopped,
    split = split,
    genes = genes
  )
}

if ("nested" %in% parts) {
  adapters <- new.env(parent = globalenv())
  sys.source(file.path(repro, "R", "02_00_utils.R"), adapters)
  sys.source(file.path(repro, "R", "04_01_stats_deconvolution.R"), adapters)
  tests <- new.env(parent = globalenv())
  for (f in c(
    "02_00_utils.R",
    "02_01_stats_quality_control.R",
    "02_02_stats_cross_cell.R"
  )) {
    sys.source(file.path(repro, "R", f), tests)
  }
  for (res in resolutions) {
    for (r in as.integer(arg_value("partitions", seq_len(N_PARTITIONS)))) {
      # The same partitions at both resolutions: the fine types decide.
      splits <- draw_partition(smc$cells$fine, smc$cells$patient, SEED + r)
      for (k in as.integer(arg_value("folds", seq_len(N_FOLDS)))) {
        once(sprintf("nested_%s_%d_%d", res, r, k), function() {
          nested_split(res, r, k, splits[[k]], adapters, tests)
        })
      }
    }
  }
}

# Bulk samples and signatures of a stored split.
stored_split <- function(x) {
  id <- x$lambda[1L, ]
  split_data(id$resolution, id$partition, id$fold, x$split, x$genes)
}

# Intervals of DeCovarT at the intensity chosen on the calibration patients.
calibrated_split <- function(x) {
  id <- x$lambda[1L, ]
  d <- stored_split(x)
  sigma <- shrink_moments(d$moments, id$by_error)
  out <- lapply(names(d$sets), function(set) {
    data.frame(
      id[c("resolution", "partition", "fold")],
      set = set,
      method = CALIBRATED,
      lr_intervals(d$sets[[set]]$bulk, d$moments$mu, function(b) sigma),
      row.names = NULL
    )
  })
  add_truth(do.call(rbind, out), d$sets)
}

# Do the means or the covariances of the training patients cause the loss? Each
# comes from the training or from the test patients, at both ends of the grid of
# shrinkage intensities.
swap_split <- function(x) {
  id <- x$lambda[1L, ]
  d <- stored_split(x)
  from <- which(smc$cells$patient %in% x$split$test)
  moments <- list(
    training = d$moments,
    test = cell_moments(
      smc$counts[x$genes, from],
      factor(smc$cells[[id$resolution]])[from]
    )
  )
  designs <- expand.grid(
    means = names(moments),
    covariances = names(moments),
    lambda = range(LAMBDA_GRID),
    stringsAsFactors = FALSE
  )
  sigmas <- lapply(seq_len(nrow(designs)), function(i) {
    shrink_moments(moments[[designs$covariances[[i]]]], designs$lambda[[i]])
  })
  test <- d$sets$test
  jobs <- expand.grid(
    design = seq_len(nrow(designs)),
    b = seq_len(ncol(test$bulk))
  )
  got <- pmap(nrow(jobs), function(k) {
    i <- jobs$design[[k]]
    b <- jobs$b[[k]]
    fit <- deconvolute_single_cell(
      test$bulk[, b],
      moments[[designs$means[[i]]]]$mu,
      sigmas[[i]]
    )
    c(
      squared_error = mean((fit$p - test$truth[, b])^2),
      effective_cells = fit$mean_scale^2 / fit$variance_scale,
      convergence = fit$convergence
    )
  })
  data.frame(
    id[c("resolution", "partition", "fold")],
    designs[jobs$design, ],
    bulk = colnames(test$bulk)[jobs$b],
    do.call(rbind, got),
    row.names = NULL
  )
}

for (part in intersect(c("calibrated", "swap"), parts)) {
  analyse <- list(calibrated = calibrated_split, swap = swap_split)[[part]]
  for (path in sort(Sys.glob(file.path(fits_dir, "nested_*.rds")))) {
    name <- sub("^nested", part, sub("[.]rds$", "", basename(path)))
    once(name, function() analyse(readRDS(path)))
  }
}

# b. Cell-size factor ----------------------------------------------------------

if ("cell_size" %in% parts) {
  for (res in resolutions) {
    x <- main_inputs(res)
    size <- smc$cells$library_size
    raw <- cell_moments(x$counts, x$type)
    norm <- cell_moments(
      x$counts %*% Matrix::Diagonal(x = mean(size) / size),
      x$type
    )
    corrected <- rescale_single_cell_moments(
      list(mean_profiles = norm$mu, covariance_matrices = norm$sigma),
      cell_size = colSums(norm$mu) *
        tapply(size, x$type, mean)[colnames(norm$mu)] /
        mean(size)
    )
    signatures <- list(
      raw = raw,
      normalised = norm,
      corrected = list(
        mu = corrected$mean_signature_matrix,
        sigma = corrected$Sigma
      )
    )
    for (comp in names(scenario_compositions(res))) {
      scenario <- sprintf("%s_%s_%d", res, comp, N_CELLS)
      once(paste0("cell_size_", scenario), function() {
        d <- main_fit(scenario, "data")
        lambda <- main_fit(scenario)$lambda
        out <- lapply(names(signatures), function(s) {
          mu <- signatures[[s]]$mu
          sigma <- shrink_moments(signatures[[s]], lambda)
          got <- pmap(ncol(d$bulk), function(b) {
            y <- d$bulk[, b]
            data.frame(
              signature = s,
              bulk = b,
              cell_type = colnames(mu),
              DeCovarT = unname(deconvolute_single_cell(y, mu, sigma)$p),
              NNLS = as.numeric(deconvolute_ratios_nnls(y, mu))
            )
          })
          do.call(rbind, got)
        })
        out <- do.call(rbind, out)
        data.frame(
          scenario = scenario,
          out,
          truth = d$p[out$cell_type],
          row.names = NULL
        )
      })
    }
  }
}

# d. Absent types --------------------------------------------------------------

ABSENT <- list(
  broad = c("CD8 T / NK", "Endothelial"),
  fine = c("Regulatory T", "cDC")
)
if ("absent" %in% parts) {
  for (res in resolutions) {
    x <- main_inputs(res)
    moments <- cell_moments(x$counts, x$type)
    types <- colnames(moments$mu)
    sigma <- shrink_moments(
      moments,
      main_fit(sprintf("%s_balanced_%d", res, N_CELLS))$lambda
    )
    designs <- data.frame(
      absent = c(1L, 2L, 1L, 1L, 1L, 1L),
      share = c(0, 0, 0.005, 0.01, 0.02, 0.05),
      n_bulk = c(400L, 400L, 100L, 100L, 100L, 100L)
    )
    for (i in seq_len(nrow(designs))) {
      tested <- ABSENT[[res]][seq_len(designs$absent[[i]])]
      once(sprintf("absent_%s_%d", res, i), function() {
        p <- stats::setNames(
          rep(
            (1 - designs$share[[i]] * length(tested)) /
              (length(types) - length(tested)),
            length(types)
          ),
          types
        )
        p[tested] <- designs$share[[i]]
        d <- draw_pseudobulks(
          x$counts,
          x$type,
          p,
          N_CELLS,
          designs$n_bulk[[i]],
          SEED + 50000L + i
        )
        null <- stats::setNames(rep(0, length(tested)), tested)
        got <- pmap(ncol(d$bulk), function(b) {
          t0 <- tryCatch(
            lrt_single_cell(d$bulk[, b], moments$mu, sigma, null),
            error = function(e) NULL
          )
          data.frame(
            bulk = b,
            statistic = if (is.null(t0)) NA else t0$statistic,
            p_value = if (is.null(t0)) NA else t0$p_value
          )
        })
        data.frame(
          resolution = res,
          absent = designs$absent[[i]],
          share = d$p[[tested[[1L]]]],
          tested = toString(tested),
          do.call(rbind, got)
        )
      })
    }
  }
}

# e. Profiled against oracle scale factors -------------------------------------

if ("scales" %in% parts) {
  # `k` copies of n / k cells: same mean as n cells, variance k times larger,
  # so c = n and phi = k n.
  x <- main_inputs("broad")
  moments <- cell_moments(x$counts, x$type)
  p <- scenario_compositions("broad")$sister
  for (n in c(250L, 1000L, 4000L)) {
    for (k in c(1L, 4L)) {
      once(sprintf("scales_%d_%d", n, k), function() {
        sigma <- shrink_moments(
          moments,
          main_fit(sprintf("broad_sister_%d", n))$lambda
        )
        d <- draw_pseudobulks(
          x$counts,
          x$type,
          p,
          n %/% k,
          50L,
          SEED + 60000L + n + k
        )
        bulk <- k * d$bulk
        cells <- k * sum(d$m)
        profiled <- lr_intervals(bulk, moments$mu, function(b) sigma)
        oracle <- lr_intervals(
          bulk,
          moments$mu,
          function(b) sigma,
          cells,
          k * cells
        )
        out <- rbind(
          data.frame(scales = "profiled", profiled),
          data.frame(scales = "oracle", oracle)
        )
        data.frame(
          n_cells = n,
          dispersion = k,
          out,
          truth = d$p[out$cell_type],
          row.names = NULL
        )
      })
    }
  }
}

if ("tables" %in% parts) {
  read_all <- function(prefix) {
    lapply(
      sort(Sys.glob(file.path(fits_dir, paste0(prefix, "_*.rds")))),
      readRDS
    )
  }
  nested <- read_all("nested")
  swap <- do.call(rbind, read_all("swap"))
  # A fit stopped at the iteration limit is below the maximum (code 1).
  say(
    "fits stopped before the maximum: ",
    sum(vapply(nested, `[[`, integer(1L), "stopped"), swap$convergence != 0)
  )
  # The intervals at the calibrated intensity replace the estimates without
  # bounds. Both fit the same samples, but the interval function stops later:
  # along a flat direction the two estimates differ by a few thousandths.
  calibrated <- do.call(rbind, read_all("calibrated"))
  nested_estimates <- do.call(rbind, lapply(nested, `[[`, "estimates"))
  bare <- nested_estimates$method == CALIBRATED
  keys <- c("resolution", "partition", "fold", "set", "bulk", "cell_type")
  both <- merge(
    nested_estimates[bare, c(keys, "estimate")],
    calibrated[c(keys, "estimate")],
    by = keys
  )
  stopifnot(
    nrow(both) == sum(bare),
    nrow(calibrated) == sum(bare),
    max(abs(both$estimate.x - both$estimate.y)) < 0.02
  )
  nested_estimates <- rbind(
    nested_estimates[!bare, ],
    calibrated[names(nested_estimates)]
  )
  # What signatures from size-normalised cells estimate: the share of each type
  # in the RNA, its proportion times its mean library size, closed to one.
  add_rna_share <- function(x) {
    res <- sub("_.*", "", x$scenario[[1L]])
    size <- tapply(smc$cells$library_size, smc$cells[[res]], mean)
    rna <- x$truth * size[as.character(x$cell_type)]
    x$rna_share <- rna / stats::ave(rna, x$signature, x$bulk, FUN = sum)
    x
  }
  # Panel c: the same scenarios with the bulk samples of the external cohort,
  # and with those of the main simulation (exact reference).
  at_n <- function(path) {
    x <- readRDS(path)
    keep <- x$design$scenario[x$design$n_cells == N_CELLS]
    list(
      design = x$design[x$design$scenario %in% keep, ],
      estimates = x$estimates[x$estimates$scenario %in% keep, ],
      status = x$status[x$status$scenario %in% keep, ],
      lambda = x$lambda[x$lambda$scenario %in% keep, ]
    )
  }
  saveRDS(
    list(
      external = at_n(file.path(out_dir, "external", "fig03_benchmark.rds")),
      exact = at_n(file.path(main_dir, "fig03_benchmark.rds")),
      nested = nested_estimates,
      nested_lambda = do.call(rbind, lapply(nested, `[[`, "lambda")),
      nested_splits = lapply(nested, `[[`, "split"),
      swap = swap,
      cell_size = do.call(rbind, lapply(read_all("cell_size"), add_rna_share)),
      absent = do.call(rbind, read_all("absent")),
      scales = do.call(rbind, read_all("scales")),
      session = utils::sessionInfo()
    ),
    file.path(out_dir, "D_benchmark.rds")
  )
}
say("done")
