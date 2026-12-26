# Shrinkage intensities below the grid of the pseudo-bulk simulation (Figure 3,
# supplement D1): the bulk likelihood selects 0.01, the lowest value of
# LAMBDA_GRID, in the 18 scenarios. This check refits the first bulk samples of
# each scenario at 0, 0.001 and 0.01, and compares likelihood and error.
#
# Run, from the DeCovarT repository root:
#   OPENBLAS_NUM_THREADS=1 Rscript scripts/check_fig03_lambda_below_grid.R \
#     [cores=16] [bulks=5]
# Input: output/fig03_simbu_pseudobulk/fig03_benchmark.rds (DVC).
# Output: output/fig03_simbu_pseudobulk/checks/lambda_below_grid.csv, one row
# per scenario, bulk sample and intensity.

pkgload::load_all(".", quiet = TRUE)
source(file.path("scripts", "fig03_simbu_functions.R"))
arg_value <- function(key, default) {
  hit <- grep(paste0("^", key, "="), commandArgs(TRUE), value = TRUE)
  if (length(hit)) sub("^[^=]*=", "", hit[[1L]]) else default
}
cores <- as.integer(arg_value("cores", "16"))
bulks <- as.integer(arg_value("bulks", "5"))
out_dir <- file.path("output", "fig03_simbu_pseudobulk")
b <- readRDS(file.path(out_dir, "fig03_benchmark.rds"))

rows <- list()
for (res in names(b$moments)) {
  mu <- b$moments[[res]]$mu
  jobs <- expand.grid(
    bulk = seq_len(bulks),
    scenario = b$design$scenario[b$design$resolution == res],
    stringsAsFactors = FALSE
  )
  for (lambda in c(0, 0.001, 0.01)) {
    sigma <- shrink_moments(b$moments[[res]], lambda)
    rows <- c(
      rows,
      parallel::mclapply(
        seq_len(nrow(jobs)),
        function(i) {
          s <- jobs$scenario[[i]]
          started <- proc.time()[["elapsed"]]
          fit <- tryCatch(
            deconvolute_single_cell(b$bulk[[s]][, jobs$bulk[[i]]], mu, sigma),
            error = identity
          )
          f <- fit_row(fit, s, jobs$bulk[[i]], lambda, NA_real_, colnames(mu))
          truth <- b$truth[b$truth$scenario == s, ]
          truth <- truth$truth[match(colnames(mu), truth$cell_type)]
          data.frame(
            scenario = s,
            bulk = f$b,
            lambda = lambda,
            loglik = f$loglik,
            rmse = sqrt(mean((f$p - truth)^2)),
            elapsed = proc.time()[["elapsed"]] - started,
            message = f$message
          )
        },
        mc.cores = cores,
        mc.preschedule = FALSE
      )
    )
  }
}
out <- do.call(rbind, rows)
stopifnot(!anyNA(out$loglik), all(out$message == ""))
dir.create(file.path(out_dir, "checks"), showWarnings = FALSE)
utils::write.csv(
  out[setdiff(names(out), "message")],
  file.path(out_dir, "checks", "lambda_below_grid.csv"),
  row.names = FALSE
)

wide <- stats::reshape(
  out[c("scenario", "bulk", "lambda", "loglik", "rmse")],
  idvar = c("scenario", "bulk"),
  timevar = "lambda",
  direction = "wide"
)
rmse <- sqrt(tapply(out$rmse^2, out[c("scenario", "lambda")], mean))
gain <- function(x) range(tapply(x, wide$scenario, mean))
cat(
  "Mean log-likelihood gain per bulk sample over 0.01, range over scenarios",
  "\n  at 0.001:",
  signif(gain(wide$loglik.0.001 - wide$loglik.0.01), 3),
  "\n  at 0:",
  signif(gain(wide$loglik.0 - wide$loglik.0.01), 3),
  "\nRMSE of a scenario divided by its value at 0.01, range over scenarios",
  "\n  at 0.001:",
  signif(range(rmse[, "0.001"] / rmse[, "0.01"]), 3),
  "\n  at 0:",
  signif(range(rmse[, "0"] / rmse[, "0.01"]), 3),
  "\nRMSE over the 18 scenarios at 0, 0.001 and 0.01:",
  signif(sqrt(colMeans(rmse^2)), 4),
  "\n"
)
