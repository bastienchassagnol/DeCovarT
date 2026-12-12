###############################################################################
###                                                                         ###
###     FIGURE 07 - LIKELIHOOD-RATIO INTERVALS OF THE THREE CONTRASTS       ###
###     p1 - p2, p3 - p4 and the parent contrast, on the stored bulks       ###
###                                                                         ###
###############################################################################
#
# Inverts the likelihood-ratio test of u'p (confint_profile_single_cell(
# contrast = ), ledger V63) on the bulks stored in
# output/fig07/fig07_benchmark.rds. No bulk is simulated again. Scales are
# known (mean_scale = variance_scale = n), as for the marginal intervals of
# the benchmark. Scenarios: the 36 EEV scenarios with rho = 0.90.
#
# Install the current tree first (workers load the installed DeCovarT), then
#
#   OPENBLAS_CORETYPE=Haswell OPENBLAS_NUM_THREADS=1 \
#     FIG07_LR_SMOKE=1 Rscript scripts/fig07_lr_contrasts.R
#   OPENBLAS_CORETYPE=Haswell OPENBLAS_NUM_THREADS=1 \
#     Rscript scripts/fig07_lr_contrasts.R > logs/fig07_lr_contrasts_2026-12-11.log 2>&1
#
# Smoke: one scenario (the anchor), 20 bulks, 4 workers.
# Self-check: on 20 bulks of the anchor, contrast = diag(4) gives the
# coordinate profile intervals to 1e-5.
# Output: output/fig07/fig07_lr_contrasts.rds, one row per bulk and contrast
# (ID, sample, method = "profile", target, estimate, truth, lower, upper,
# elapsed_sec), the layout of benchmark$contrast_intervals.
###############################################################################

SMOKE <- identical(Sys.getenv("FIG07_LR_SMOKE"), "1")
CORES <- as.integer(Sys.getenv("FIG07_CORES", if (SMOKE) "4" else "38"))
CHUNK <- 25L
ANCHOR <- "MC_EEV_G080_r90_C3_n0250"
IN_FILE <- file.path("output", "fig07", "fig07_benchmark.rds")
OUT_FILE <- file.path(
  "output",
  "fig07",
  if (SMOKE) "fig07_lr_contrasts_smoke.rds" else "fig07_lr_contrasts.rds"
)
CONTRASTS <- rbind(
  "CT1 - CT2" = c(1, -1, 0, 0),
  "CT3 - CT4" = c(0, 0, 1, -1),
  "parents" = c(1, 1, -1, -1)
)

#' One task: the LR intervals of the three contrasts on a block of bulks.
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

if (sys.nframe() == 0L) {
  library(DeCovarT)
  cli::cli_h1("Figure 07: LR intervals of the contrasts")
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
      lapply(split(seq_len(n_bulks), ceiling(seq_len(n_bulks) / CHUNK)), function(s) {
        list(
          ID = id,
          samples = s,
          bulk = bulk[, s, drop = FALSE],
          mu = theta$mu,
          sigma = theta$sigma,
          n = theta$n_cells,
          p = as.numeric(theta$p)
        )
      })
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
  gaps <- vapply(seq_len(ncol(anchor_bulk)), function(i) {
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
  }, numeric(1))
  cli::cli_alert_info("max |coordinate - unit contrast| over 20 bulks: {signif(max(gaps), 3)}")
  if (!(max(gaps) < 1e-5)) {
    stop("Self-check failed: unit contrasts differ from the coordinate profile.", call. = FALSE)
  }
  cli::cli_alert_success("Self-check passed (< 1e-5).")

  cli::cli_alert_info("{length(ids)} scenario(s), {n_bulks} bulks each, {length(tasks)} tasks, {CORES} workers.")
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
