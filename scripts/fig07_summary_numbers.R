# Numbers quoted in the Results of vignettes/R2-matched-core.qmd.
# Usage: Rscript scripts/fig07_summary_numbers.R [output/fig07/fig07_benchmark.rds]
#
# RMSE over the three proportions and the bulks of a scenario; Monte Carlo
# standard errors by the delta method, paired for differences
# (matched_core_rmse() of scripts/fig07_matched_core.R); coverage with the
# Wilson interval stored by compute_benchmark_metrics().
suppressMessages({
  library(dplyr)
  library(tidyr)
  library(DeCovarT)
})
source(file.path("scripts", "fig07_matched_core.R"))
options(width = 200, pillar.sigfig = 3, dplyr.summarise.inform = FALSE)
args <- commandArgs(trailingOnly = TRUE)
file <- if (length(args)) args[[1]] else "output/fig07/fig07_benchmark.rds"
b <- readRDS(file)
cfg <- b$config
cat("meta:", b$meta$date, b$meta$git_commit, "N =", b$meta$n_replicates,
    "kappa =", signif(b$meta$kappa, 4), "\n")
show <- function(x, digits = 3) print(as.data.frame(x), digits = digits)
cfg$column <- ifelse(cfg$arm == "population", "population", paste0("sc_n", cfg$n_cells))

cat("\n== Realised covariance share f_cov at the true p (median over realisations) ==\n")
show(
  cfg |>
    summarise(f_cov = median(f_cov), .by = c(column, proportions, f_target)) |>
    pivot_wider(names_from = column, values_from = f_cov)
)

cat("\n== Trace of the tangent information (median over realisations) ==\n")
show(
  cfg |>
    summarise(info = median(information_trace), .by = c(column, proportions, f_target)) |>
    pivot_wider(names_from = column, values_from = info)
)

rmse <- matched_core_rmse(b)
rmse$column <- ifelse(rmse$arm == "population", "population", paste0("sc_n", rmse$n_cells))

cat("\n== RMSE by method: median over realisations and targets [median MC SE] ==\n")
show(
  rmse |>
    summarise(value = sprintf("%.4f [%.4f]", median(rmse), median(mcse)),
              .by = c(column, proportions, algorithm)) |>
    pivot_wider(names_from = column, values_from = value)
)

cat("\n== RMSE(DeCovarT NR) - RMSE(GLS oracle) by target: median [median paired MC SE] ==\n")
show(
  rmse |>
    filter(algorithm == "Newton-Raphson") |>
    summarise(value = sprintf("%+.4f [%.4f]", median(delta), median(delta_mcse)),
              .by = c(column, proportions, f_target)) |>
    pivot_wider(names_from = column, values_from = value)
)

cat("\n== Same, against GLS at the barycentre and against lsei ==\n")
for (ref in c("GLS (barycentre)", "lsei")) {
  cat("\nreference:", ref, "\n")
  show(
    matched_core_rmse(b, reference = ref) |>
      mutate(column = ifelse(arm == "population", "population", paste0("sc_n", n_cells))) |>
      filter(algorithm == "Newton-Raphson") |>
      summarise(value = sprintf("%+.4f [%.4f]", median(delta), median(delta_mcse)),
                .by = c(column, proportions, f_target)) |>
      pivot_wider(names_from = column, values_from = value)
  )
}

cat("\n== Spearman correlation of the RMSE difference with f_cov, per column ==\n")
show(
  rmse |>
    filter(algorithm == "Newton-Raphson") |>
    summarise(rho = cor(f_cov, delta, method = "spearman"), .by = column)
)

cat("\n== Numerical failures (fraction of bulks without estimate, max over scenarios) ==\n")
show(
  b$optimisation |>
    summarise(fail = mean(!numerical_converged), .by = c(ID, algorithm)) |>
    summarise(max_fail = max(fail), .by = algorithm)
)

cat("\n== Coverage of the 95% intervals (median over scenarios, composition entries) ==\n")
iv <- b$intervals |> filter(is_composition)
iv$column <- ifelse(iv$arm == "population", "population", paste0("sc_n", iv$n_cells))
show(
  iv |>
    summarise(value = sprintf("%.3f [%.3f, %.3f]", median(coverage), median(coverage_lower),
                              median(coverage_upper)),
              .by = c(column, algorithm, ci_method)) |>
    pivot_wider(names_from = column, values_from = value)
)

cat("\n== Competitor status (failed scenarios) ==\n")
show(b$paired |> filter(!startsWith(status, "ok")) |> count(algorithm, status))
