###############################################################################
###        FIGURE 3 - PSEUDO-BULK SIMULATION ON REAL SINGLE CELLS           ###
###############################################################################
#
# Run from the repository root, after scripts/fig03_simbu_prepare.R:
#   OPENBLAS_CORETYPE=Haswell OPENBLAS_NUM_THREADS=1 \
#     Rscript scripts/fig03_simbu_pseudobulk.R stages=data,decovart,comparators,tables
#
# Options (name=value):
#   stages      data, decovart, intervals, comparators, tables (all by default)
#   methods     comparators to run (all by default, see `runners` below)
#   resolution  broad, fine            composition  balanced, independent, sister
#   n_cells     250,1000,4000          n_bulk       100
#   panel_size  500                    lambda       the grid LAMBDA_GRID
#   bulk_cells  smc or kul3, the cohort whose cells make the pseudo-bulks
#   cores       60                     out          output/fig03_simbu_pseudobulk
#
# Design: 2 resolutions x 3 compositions x 3 numbers of cells = 18 scenarios,
# `n_bulk` pseudo-bulks each. The same pooled SMC tumour cells give the
# reference and the pseudo-bulks, so the reference is exact.
# Every fit is stored on its own (out/fits/<scenario>__<method>.rds) and a
# stored fit is not run again: delete the file to redo it.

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
stages <- arg_value(
  "stages",
  c("data", "decovart", "intervals", "comparators", "tables")
)
out_dir <- arg_value("out", "output/fig03_simbu_pseudobulk")
in_dir <- "output/fig03_simbu_pseudobulk"
n_bulk <- as.integer(arg_value("n_bulk", "100"))
cores <- as.integer(arg_value("cores", "60"))
panel_size <- as.integer(arg_value("panel_size", PANEL_SIZE))
bulk_cells <- match.arg(arg_value("bulk_cells", "smc"), c("smc", "kul3"))
lambda_grid <- as.numeric(arg_value("lambda", LAMBDA_GRID))
repro <- arg_value("repro", "../DeCovarT_reproducibility")
dir.create(file.path(out_dir, "fits"), recursive = TRUE, showWarnings = FALSE)

DOMINANT <- list(
  broad = c(independent = "Tumour epithelial", sister = "CD4 T"),
  fine = c(independent = "Tumour", sister = "CD4+ T")
)

# Every scenario of the design has a fixed seed, whatever subset is run.
design <- expand.grid(
  n_cells = c(250L, 1000L, 4000L),
  composition = c("balanced", "independent", "sister"),
  resolution = c("broad", "fine"),
  stringsAsFactors = FALSE
)
design$scenario <- sprintf(
  "%s_%s_%d",
  design$resolution,
  design$composition,
  design$n_cells
)
design$seed <- 20261223L + seq_len(nrow(design))
design <- design[
  design$resolution %in%
    arg_value("resolution", c("broad", "fine")) &
    design$composition %in%
      arg_value("composition", unique(design$composition)) &
    design$n_cells %in%
      as.integer(arg_value("n_cells", unique(design$n_cells))),
]

message(
  format(Sys.time()),
  " | ",
  nrow(design),
  " scenarios, ",
  n_bulk,
  " pseudo-bulks, stages ",
  paste(stages, collapse = ", ")
)

# Inputs ----------------------------------------------------------------------

smc <- readRDS(file.path(in_dir, "cells_smc.rds"))
inputs <- lapply(
  stats::setNames(nm = unique(design$resolution)),
  function(res) {
    panel <- readRDS(file.path(in_dir, paste0("panel_", res, ".rds")))
    genes <- select_panel(panel, panel_size)
    counts <- smc$counts[genes, ]
    type <- factor(smc$cells[[res]])
    list(
      counts = counts,
      type = type,
      patient = smc$cells$patient,
      size_factor = smc$cells$library_size / mean(smc$cells$library_size),
      moments = cell_moments(counts, type)
    )
  }
)
rm(smc)

scenario_data <- function(s) {
  readRDS(file.path(out_dir, "fits", paste0(s$scenario, "__data.rds")))
}
scenario_rows <- function() {
  split(design, factor(design$scenario, design$scenario))
}
fit_path <- function(s, method) {
  file.path(
    out_dir,
    "fits",
    paste0(s$scenario, "__", gsub("[^A-Za-z0-9]+", "_", method), ".rds")
  )
}

if ("data" %in% stages) {
  # Cells of the pseudo-bulks: those of the reference, or the external cohort.
  cells_of <- function(res) inputs[[res]][c("counts", "type")]
  if (bulk_cells == "kul3") {
    kul3 <- readRDS(file.path(in_dir, "cells_kul3.rds"))
    cells_of <- function(res) {
      list(
        counts = kul3$counts[rownames(inputs[[res]]$counts), ],
        type = factor(kul3$cells[[res]], levels(inputs[[res]]$type))
      )
    }
  }
  for (s in scenario_rows()) {
    path <- fit_path(s, "data")
    if (file.exists(path)) {
      next
    }
    x <- cells_of(s$resolution)
    p <- compositions(
      levels(x$type),
      DOMINANT[[s$resolution]][["independent"]],
      DOMINANT[[s$resolution]][["sister"]]
    )[[s$composition]]
    saveRDS(
      c(
        draw_pseudobulks(x$counts, x$type, p, s$n_cells, n_bulk, s$seed),
        list(scenario = s)
      ),
      path
    )
  }
}

# DeCovarT and the least-squares family ---------------------------------------

if ("decovart" %in% stages) {
  for (res in names(inputs)) {
    rows <- Filter(
      function(s) {
        s$resolution == res &&
          !file.exists(fit_path(s, "DeCovarT"))
      },
      scenario_rows()
    )
    if (!length(rows)) {
      next
    }
    mu <- inputs[[res]]$moments$mu
    # One job per scenario, shrinkage intensity and pseudo-bulk.
    fits <- list()
    for (lambda in lambda_grid) {
      sigma <- shrink_moments(inputs[[res]]$moments, lambda)
      jobs <- expand.grid(
        b = seq_len(n_bulk),
        s = names(rows),
        stringsAsFactors = FALSE
      )
      bulks <- lapply(rows, function(s) scenario_data(s)$bulk)
      got <- parallel::mclapply(
        seq_len(nrow(jobs)),
        function(i) {
          started <- proc.time()[["elapsed"]]
          fit <- tryCatch(
            deconvolute_single_cell(
              bulks[[jobs$s[[i]]]][, jobs$b[[i]]],
              mu,
              sigma
            ),
            error = identity
          )
          fit_row(
            fit,
            jobs$s[[i]],
            jobs$b[[i]],
            lambda,
            proc.time()[["elapsed"]] - started,
            colnames(mu)
          )
        },
        mc.cores = cores,
        mc.preschedule = FALSE
      )
      fits <- c(fits, got)
      message(format(Sys.time()), " | DeCovarT ", res, " lambda ", lambda)
    }
    for (s in rows) {
      saveRDS(
        select_lambda(Filter(function(f) f$scenario == s$scenario, fits)),
        fit_path(s, "DeCovarT")
      )
    }
  }
}

if ("intervals" %in% stages) {
  # Profile likelihood-ratio intervals at the selected shrinkage intensity,
  # one job per pseudo-bulk and cell type, stored scenario by scenario.
  for (s in scenario_rows()) {
    path <- fit_path(s, "DeCovarT intervals")
    if (file.exists(path)) {
      next
    }
    mu <- inputs[[s$resolution]]$moments$mu
    lambda <- readRDS(fit_path(s, "DeCovarT"))$lambda
    sigma <- shrink_moments(inputs[[s$resolution]]$moments, lambda)
    bulk <- scenario_data(s)$bulk
    jobs <- expand.grid(
      cell_type = colnames(mu),
      b = seq_len(ncol(bulk)),
      stringsAsFactors = FALSE
    )
    got <- parallel::mclapply(
      seq_len(nrow(jobs)),
      function(i) {
        started <- proc.time()[["elapsed"]]
        ci <- tryCatch(
          confint_profile_single_cell(
            bulk[, jobs$b[[i]]],
            mu,
            sigma,
            celltypes = jobs$cell_type[[i]]
          )[1L, ],
          error = function(e) {
            c(estimate = NA_real_, lower = NA_real_, upper = NA_real_)
          }
        )
        data.frame(
          jobs[i, ],
          t(ci),
          elapsed = proc.time()[["elapsed"]] - started
        )
      },
      mc.cores = cores,
      mc.preschedule = FALSE
    )
    saveRDS(do.call(rbind, got), path)
    message(format(Sys.time()), " | intervals ", s$scenario)
  }
}

# Comparators -----------------------------------------------------------------

if ("comparators" %in% stages) {
  # Adapters of the gastruloid analysis: same settings as article Figure 4.
  adapters <- new.env(parent = globalenv())
  sys.source(file.path(repro, "R", "02_00_utils.R"), adapters)
  sys.source(file.path(repro, "R", "04_01_stats_deconvolution.R"), adapters)
  # dicepro is installed in the renv library of that repository only.
  renv_lib <- Sys.glob(file.path(repro, "renv/library/*/R-4.6/*"))
  .libPaths(c(.libPaths(), renv_lib))

  runners <- list(
    NNLS = function(d) adapters$deconvolute_nnls(d$bulk, d$mu),
    RLM = function(d) adapters$deconvolute_rlm(d$bulk, d$mu),
    lsei = function(d) adapters$deconvolute_lsei(d$bulk, d$mu),
    WLS = function(d) {
      adapters$deconvolute_frozen(d$bulk, d$mu, d$sigma(), TRUE)
    },
    GLS = function(d) adapters$deconvolute_frozen(d$bulk, d$mu, d$sigma()),
    # DeCovarT without the covariances (intensity 1), one job per pseudo-bulk.
    `Diagonal likelihood` = function(d) {
      variances <- shrink_moments(d$moments, 1)
      p <- parallel::mclapply(
        seq_len(ncol(d$bulk)),
        function(b) deconvolute_single_cell(d$bulk[, b], d$mu, variances)$p,
        mc.cores = cores,
        mc.preschedule = FALSE
      )
      p <- do.call(rbind, p)
      rownames(p) <- colnames(d$bulk)
      adapters$proportions_long(p)
    },
    DWLS = function(d) adapters$deconvolute_dwls(d$bulk, d$mu),
    DeMixSC = function(d) adapters$deconvolute_demixsc_wnnls(d$bulk, d$mu),
    SCDC = function(d) adapters$deconvolute_scdc(d$bulk, d$cells(), d$type),
    CIBERSORT = function(d) adapters$deconvolute_cibersort(d$bulk, d$mu),
    DICEPro = function(d) adapters$deconvolute_dicepro(d$bulk, d$mu),
    ReDeconv = function(d) adapters$deconvolute_redeconv(d$bulk, d$mu, d$sd),
    # Its estimator is a constrained least squares; no interval is reported
    # for it, since its covariance needs bulks of varying composition.
    DECALS = function(d) {
      out <- adapters$deconvolute_decals(d$bulk, d$mu, NULL)
      out$lower <- out$upper <- NA_real_
      out
    },
    `RNA-Sieve` = function(d) {
      adapters$deconvolute_rnasieve(d$bulk, d$cells(), d$type)
    },
    MuSiC = function(d) {
      k <- d$complete
      adapters$package_result_long(deconvolute_music(
        d$bulk,
        d$cells()[k, ],
        as.character(d$type[k]),
        d$patient[k]
      ))
    },
    MEAD = function(d) {
      k <- d$complete
      adapters$package_result_long(deconvolute_mead(
        d$bulk,
        d$cells()[k, ],
        as.character(d$type[k]),
        d$patient[k],
        d$mu,
        intervals = TRUE
      ))
    },
    BayesPrism = function(d) {
      adapters$package_result_long(deconvolute_bayesprism(
        d$bulk,
        d$cells(),
        as.character(d$type),
        n_cores = max(1L, cores %/% 2L),
        seed = 20261223L,
        intervals = TRUE,
        mean_signature_matrix = d$mu
      ))
    }
  )
  methods <- intersect(names(runners), arg_value("methods", names(runners)))
  comparator_input <- function(s) {
    x <- inputs[[s$resolution]]
    mu <- x$moments$mu
    list(
      bulk = scenario_data(s)$bulk,
      mu = mu,
      moments = x$moments,
      sd = sqrt(apply(x$moments$sigma, 3L, diag)),
      # GLS and WLS use the covariance that DeCovarT selected on these bulks.
      sigma = function() {
        shrink_moments(x$moments, readRDS(fit_path(s, "DeCovarT"))$lambda)
      },
      cells = function() t(as.matrix(x$counts)),
      type = x$type,
      patient = x$patient,
      # MEAD and MuSiC: patients with at least 5 cells of every type.
      complete = x$patient %in% complete_patients(x$type, x$patient, 5L)
    )
  }
  for (method in methods) {
    todo <- Filter(
      function(s) !file.exists(fit_path(s, method)),
      scenario_rows()
    )
    # Two methods are parallel over bulks, the others over scenarios.
    outer <- if (method %in% c("BayesPrism", "Diagonal likelihood")) {
      1L
    } else {
      min(cores, length(todo), 9L)
    }
    status <- parallel::mclapply(
      todo,
      function(s) {
        set.seed(s$seed)
        started <- proc.time()[["elapsed"]]
        got <- adapters$run_with_conditions(function() {
          runners[[method]](comparator_input(s))
        })
        elapsed <- proc.time()[["elapsed"]] - started
        failed <- inherits(got$value, "error")
        saveRDS(
          list(
            scenario = s$scenario,
            method = method,
            elapsed = elapsed,
            status = if (failed) {
              paste("error:", conditionMessage(got$value))
            } else {
              "ok"
            },
            note = if (!failed) attr(got$value, "note"),
            warnings = got$warnings,
            estimates = if (!failed) as.data.frame(got$value)
          ),
          fit_path(s, method)
        )
        sprintf(
          "%s %s %.0f s",
          s$scenario,
          if (failed) {
            conditionMessage(got$value)
          } else {
            "ok"
          },
          elapsed
        )
      },
      mc.cores = max(1L, outer),
      mc.preschedule = FALSE
    )
    message(
      format(Sys.time()),
      " | ",
      method,
      ": ",
      paste(unlist(status), collapse = "; ")
    )
  }
}

# One table for the figure ----------------------------------------------------

if ("tables" %in% stages) {
  truth <- do.call(
    rbind,
    lapply(scenario_rows(), function(s) {
      d <- scenario_data(s)
      data.frame(
        scenario = s$scenario,
        cell_type = names(d$p),
        truth = unname(d$p)
      )
    })
  )
  collected <- lapply(scenario_rows(), function(s) {
    files <- Sys.glob(file.path(out_dir, "fits", paste0(s$scenario, "__*.rds")))
    files <- files[!grepl("__(data|DeCovarT|DeCovarT_intervals)\\.rds$", files)]
    others <- lapply(files, readRDS)
    decovart <- readRDS(fit_path(s, "DeCovarT"))
    bulk_names <- sprintf("bulk_%03d", seq_len(n_bulk))
    own <- data.frame(
      sample_id = rep(rownames(decovart$p), ncol(decovart$p)),
      cell_type = rep(colnames(decovart$p), each = nrow(decovart$p)),
      proportion = as.vector(decovart$p),
      lower = NA_real_,
      upper = NA_real_
    )
    path <- fit_path(s, "DeCovarT intervals")
    if (file.exists(path)) {
      ci <- readRDS(path)
      k <- match(
        paste(own$sample_id, own$cell_type),
        paste(bulk_names[ci$b], ci$cell_type)
      )
      own$lower <- ci$lower[k]
      own$upper <- ci$upper[k]
    }
    keep <- c("sample_id", "cell_type", "proportion", "lower", "upper")
    list(
      estimates = do.call(
        rbind,
        c(
          list(data.frame(scenario = s$scenario, method = "DeCovarT", own)),
          lapply(
            Filter(function(f) !is.null(f$estimates), others),
            function(f) {
              data.frame(
                scenario = f$scenario,
                method = f$method,
                f$estimates[, keep]
              )
            }
          )
        )
      ),
      status = do.call(
        rbind,
        c(
          list(data.frame(
            scenario = s$scenario,
            method = "DeCovarT",
            status = "ok",
            elapsed = sum(decovart$elapsed),
            note = ""
          )),
          lapply(others, function(f) {
            data.frame(
              scenario = f$scenario,
              method = f$method,
              status = f$status,
              elapsed = f$elapsed,
              note = paste(c(f$note, f$warnings), collapse = " | ")
            )
          })
        )
      ),
      lambda = data.frame(
        scenario = s$scenario,
        decovart$sweep,
        selected = decovart$sweep$lambda == decovart$lambda
      ),
      scales = data.frame(
        scenario = s$scenario,
        sample_id = rownames(decovart$p),
        mean_scale = unname(decovart$mean_scale),
        variance_scale = unname(decovart$variance_scale)
      )
    )
  })
  bind <- function(what) {
    out <- do.call(rbind, lapply(collected, `[[`, what))
    rownames(out) <- NULL
    out
  }
  # Correlation between cell types of their mean Pearson residuals under a
  # negative binomial without cell type, as in article Figure 4e.
  qc <- new.env(parent = globalenv())
  sys.source(file.path(repro, "R", "02_01_vis_quality_control.R"), qc)
  residual_correlation <- lapply(inputs, function(x) {
    res <- qc$pearson_residuals_m0(x$counts, x$size_factor)
    stats::cor(vapply(
      levels(x$type),
      function(j) rowMeans(res[, x$type == j]),
      numeric(nrow(res))
    ))
  })
  estimates <- bind("estimates")
  estimates$truth <- truth$truth[match(
    paste(estimates$scenario, estimates$cell_type),
    paste(truth$scenario, truth$cell_type)
  )]
  # DICEPro adds an unknown class; the reference is complete, so its truth is
  # zero, as in the gastruloid analysis.
  estimates$truth[estimates$cell_type == "Unknown"] <- 0
  stopifnot(!anyNA(estimates$truth))
  saveRDS(
    list(
      design = design,
      truth = truth,
      estimates = estimates,
      status = bind("status"),
      lambda = bind("lambda"),
      scales = bind("scales"),
      bulk = stats::setNames(
        lapply(scenario_rows(), function(s) scenario_data(s)$bulk),
        design$scenario
      ),
      moments = lapply(inputs, function(x) x$moments),
      residual_correlation = residual_correlation,
      # Cells and patients per type, for the design panel.
      cells = lapply(inputs, function(x) {
        table(patient = x$patient, type = x$type)
      }),
      panel_size = panel_size,
      n_bulk = n_bulk,
      session = utils::sessionInfo()
    ),
    file.path(out_dir, "fig03_benchmark.rds")
  )
  print(stats::xtabs(~ method + (status == "ok"), bind("status")))
}
message(format(Sys.time()), " | done")
