# Patch run of the two start diagnostics of R2 (vignette R2-matched-core):
# "Newton-Raphson (DeMixSC start)" and "Newton-Raphson (multistart)".
# Usage: OPENBLAS_CORETYPE=Haswell OPENBLAS_NUM_THREADS=1 \
#   FIG07_CORES=38 Rscript scripts/fig07_patch_starts.R
#
# Why: in the round-3 full run (2026-12-01) both methods returned no estimate
# for every bulk. newton_from() called a helper defined at the script's top
# level, and future multisession workers receive the closure without the
# script's global environment (the one-core smoke run did not show it). The
# helper now lives inside newton_from(). This script reruns only these two
# methods on the same scenarios, seed and common random numbers, checks that
# the bulks are identical to the stored ones, and replaces their rows in
# output/fig07/fig07_benchmark.rds (the original is kept as
# fig07_benchmark_prepatch.rds). Then rerun the post-processing:
#   FIG07_POSTPROCESS_ONLY=1 Rscript scripts/fig07_matched_core.R
suppressMessages(library(DeCovarT))
source(file.path("scripts", "fig07_matched_core.R"))
OUT_DIR <- file.path("output", "fig07")
BENCHMARK_FILE <- file.path(OUT_DIR, "fig07_benchmark.rds")
BACKUP_FILE <- file.path(OUT_DIR, "fig07_benchmark_prepatch.rds")
SEED <- 20261130L
SEED_MEAN <- 20260807L
N_REPLICATES <- 1000L
CORES <- as.integer(Sys.getenv("FIG07_CORES", parallel::detectCores() %/% 2L))
METHODS <- c("Newton-Raphson (DeMixSC start)", "Newton-Raphson (multistart)")

types <- paste0("celltype_", 1:3)
mu <- generate_mean_signature_matrix(
  n_genes = 20L, n_celltypes = 3L, mean_scale = 10,
  target_gram = matrix(c(1, 0.8, 0.1, 0.8, 1, 0.1, 0.1, 0.1, 1), nrow = 3L,
    dimnames = list(types, types)),
  seed = SEED_MEAN, nonnegative = TRUE, celltype_names = types
)
covariances <- build_matched_core_covariances(mu, seed = SEED)
volume <- build_volume_covariances(covariances)
by_family <- lapply(list(covariances, volume), build_matched_core_config, seed = SEED)
config <- list(
  single_cell = dplyr::bind_rows(lapply(by_family, `[[`, "single_cell")),
  population = dplyr::bind_rows(lapply(by_family, `[[`, "population"))
)

benchmark <- readRDS(BENCHMARK_FILE)
stopifnot(identical(
  c(config$single_cell$ID, config$population$ID),
  names(benchmark$data)
))

started <- proc.time()[["elapsed"]]
ARMS_FILE <- file.path(OUT_DIR, "fig07_patch_arms.rds")
if (file.exists(ARMS_FILE)) {
  arms <- readRDS(ARMS_FILE)
} else {
  if (CORES > 1L) future::plan(future::multisession, workers = CORES)
  arms <- lapply(config, function(cfg) {
    cli::cli_h2("Patch, arm {cfg$arm[[1L]]}")
    run_matched_core_arm(cfg, n_replicates = N_REPLICATES, cores = CORES,
      seed = SEED, itmax = 100L, epsilon = 1e-6, only = METHODS)
  })
  saveRDS(arms, ARMS_FILE)
}

# Common random numbers: the patch must see the stored bulks.
new_data <- c(arms$single_cell$data, arms$population$data)
same <- vapply(seq_along(new_data), function(k) {
  isTRUE(all.equal(unname(new_data[[k]]$bulk), unname(benchmark$data[[k]]$bulk)))
}, logical(1))
stopifnot(all(same))
fails <- dplyr::bind_rows(lapply(arms, `[[`, "optimisation")) |>
  dplyr::summarise(fail = mean(is.na(celltype_1)), .by = algorithm)
print(fails)
stopifnot(all(fails$fail < 0.5))

# The stored optimisation table also has `status`, added by the competitor
# scoring of the main run; the patched methods have none (NA).
replace_rows <- function(old, new) {
  stopifnot(all(setdiff(names(old), names(new)) %in% "status"))
  dplyr::bind_rows(old[!old$algorithm %in% METHODS, ], new[intersect(names(old), names(new))])
}
if (!file.exists(BACKUP_FILE)) file.copy(BENCHMARK_FILE, BACKUP_FILE)
for (name in c("monte_carlo", "optimisation")) {
  benchmark[[name]] <- replace_rows(benchmark[[name]],
    dplyr::bind_rows(lapply(arms, `[[`, name)))
}
for (name in c("global", "cell_type")) {
  benchmark$regression[[name]] <- replace_rows(benchmark$regression[[name]],
    dplyr::bind_rows(lapply(arms, function(a) a$regression[[name]])))
}
benchmark$meta$patch <- list(
  methods = METHODS,
  date = format(Sys.time()),
  reason = "helper not exported to future workers in the 2026-12-01 run"
)
saveRDS(benchmark, BENCHMARK_FILE)
cli::cli_alert_success(
  "Patched {length(METHODS)} methods in {round(proc.time()[['elapsed']] - started)} s."
)
