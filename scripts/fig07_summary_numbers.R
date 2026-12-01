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
if (!is.null(b$meta$vii_volumes)) {
  cat("VII volumes at f_max (per realisation):\n")
  print(round(do.call(rbind, b$meta$vii_volumes), 3))
}
show <- function(x, digits = 3) print(as.data.frame(x), digits = digits)
cfg$column <- ifelse(cfg$arm == "population", "population", paste0("sc_n", cfg$n_cells))

cat("\n== Realised covariance share f_cov at the true p (median over realisations) ==\n")
show(
  cfg |>
    summarise(f_cov = median(f_cov), .by = c(cov_family, column, proportions, f_target)) |>
    pivot_wider(names_from = column, values_from = f_cov)
)

cat("\n== Trace of the tangent information (median over realisations) ==\n")
show(
  cfg |>
    summarise(info = median(information_trace), .by = c(cov_family, column, proportions, f_target)) |>
    pivot_wider(names_from = column, values_from = info)
)

rmse <- matched_core_rmse(b)
rmse$column <- ifelse(rmse$arm == "population", "population", paste0("sc_n", rmse$n_cells))

cat("\n== RMSE by method: median over realisations and targets [median MC SE] ==\n")
show(
  rmse |>
    summarise(value = sprintf("%.4f [%.4f]", median(rmse), median(mcse)),
              .by = c(cov_family, column, proportions, algorithm)) |>
    pivot_wider(names_from = column, values_from = value)
)

cat("\n== RMSE(DeCovarT NR) - RMSE(GLS oracle) by target: median [median paired MC SE] ==\n")
show(
  rmse |>
    filter(algorithm == "Newton-Raphson") |>
    summarise(value = sprintf("%+.4f [%.4f]", median(delta), median(delta_mcse)),
              .by = c(cov_family, column, proportions, f_target)) |>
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
                .by = c(cov_family, column, proportions, f_target)) |>
      pivot_wider(names_from = column, values_from = value)
  )
}

starts <- c("Newton-Raphson", "Newton-Raphson (barycentre start)",
            "Newton-Raphson (DeMixSC start)", "Newton-Raphson (multistart)")
cat("\n== Start points: RMSE(start) - RMSE(GLS oracle), f* = 0.10 and 0: median [paired MC SE] ==\n")
for (f in c(0, 0.10)) {
  cat("\nf* =", f, "\n")
  show(
    rmse |>
      filter(algorithm %in% starts, f_target == f) |>
      summarise(value = sprintf("%+.4f [%.4f]", median(delta), median(delta_mcse)),
                .by = c(cov_family, column, proportions, algorithm)) |>
      pivot_wider(names_from = column, values_from = value) |>
      arrange(cov_family, proportions, algorithm)
  )
}

cat("\n== Log-likelihood: share of bulks where a start beats the default (lsei) start by > 1e-4 ==\n")
opt <- b$optimisation |> filter(algorithm %in% starts)
ll <- opt |>
  select(ID, sample_id, algorithm, loglik_regret) |>
  pivot_wider(names_from = algorithm, values_from = loglik_regret)
# loglik_regret = loglik(truth) - loglik(estimate): lower is a higher likelihood.
show(
  ll |>
    left_join(cfg[c("ID", "cov_family", "column", "proportions")], by = "ID") |>
    summarise(
      multistart_better = mean(`Newton-Raphson (multistart)` < `Newton-Raphson` - 1e-4, na.rm = TRUE),
      barycentre_better = mean(`Newton-Raphson (barycentre start)` < `Newton-Raphson` - 1e-4, na.rm = TRUE),
      default_better = mean(`Newton-Raphson` < `Newton-Raphson (multistart)` - 1e-4, na.rm = TRUE),
      .by = c(cov_family, column, proportions)
    ) |>
    arrange(cov_family, column, proportions)
)

cat("\n== Face frequency (any estimate below 1e-6), realisation 1, n = n0 or population ==\n")
types <- colnames(b$theta_true[[1L]]$mu)
show(
  b$optimisation |>
    filter(algorithm %in% c("GLS (oracle)", starts, "lsei")) |>
    select(ID, algorithm, all_of(types)) |>
    left_join(cfg[c("ID", "cov_family", "column", "proportions", "realisation", "f_target")], by = "ID") |>
    filter(realisation == 1, column %in% c("sc_n1000", "population", "sc_n10000")) |>
    mutate(face = apply(across(all_of(types)), 1, min) < 1e-6) |>
    summarise(face = mean(face, na.rm = TRUE), .by = c(cov_family, column, proportions, f_target, algorithm)) |>
    pivot_wider(names_from = algorithm, values_from = face) |>
    arrange(cov_family, column, proportions, f_target)
)

cat("\n== Observed gain against the Cramer-Rao prediction (Newton-Raphson) ==\n")
show(
  rmse |>
    filter(algorithm == "Newton-Raphson") |>
    mutate(predicted = cr_rmse_full - cr_rmse_mean) |>
    summarise(
      spearman = cor(predicted, delta, method = "spearman"),
      median_ratio = median((delta / predicted)[f_target > 0], na.rm = TRUE),
      .by = c(cov_family, column, proportions)
    ) |>
    arrange(cov_family, column, proportions)
)

cat("\n== Spearman correlation of the RMSE difference with f_cov, per column ==\n")
show(
  rmse |>
    filter(algorithm == "Newton-Raphson") |>
    summarise(rho = cor(f_cov, delta, method = "spearman"), .by = c(cov_family, column))
)

if (!is.null(b$meta$vii_volumes)) {
  cat("\n== VII, f* = 0.10: RMSE(NR) - RMSE(GLS oracle) along the volume direction w,\n",
      "   orthogonal to it, and on the contrast p1 - p2; align = |cos(w, p1 - p2)| ==\n")
  u12 <- c(1, -1, 0) / sqrt(2)
  directions <- b$optimisation |>
    filter(cov_family == "VII", f_target == 0.1,
           algorithm %in% c("Newton-Raphson", "GLS (oracle)")) |>
    select(ID, algorithm, all_of(types)) |>
    left_join(cfg[c("ID", "column", "proportions", "realisation")], by = "ID") |>
    group_by(ID, column, proportions, realisation, algorithm) |>
    group_modify(function(d, key) {
      a <- b$meta$vii_volumes[[key$realisation]] - 1
      w <- a / sqrt(sum(a^2))
      o <- c(w[2] - w[3], w[3] - w[1], w[1] - w[2])
      o <- o / sqrt(sum(o^2))
      e <- sweep(as.matrix(d[types]), 2L, b$theta_true[[key$ID]]$p)
      tibble(
        along_w = sqrt(mean((e %*% w)^2, na.rm = TRUE)),
        orthogonal = sqrt(mean((e %*% o)^2, na.rm = TRUE)),
        p1_p2 = sqrt(mean((e %*% u12)^2, na.rm = TRUE)),
        align = abs(sum(w * u12))
      )
    }) |>
    ungroup()
  show(
    directions |>
      pivot_wider(id_cols = c(column, proportions, realisation, align),
                  names_from = algorithm, values_from = c(along_w, orthogonal, p1_p2)) |>
      transmute(
        column, proportions, realisation, align,
        along_w = `along_w_Newton-Raphson` - `along_w_GLS (oracle)`,
        orthogonal = `orthogonal_Newton-Raphson` - `orthogonal_GLS (oracle)`,
        p1_p2 = `p1_p2_Newton-Raphson` - `p1_p2_GLS (oracle)`
      ) |>
      arrange(column, proportions, realisation)
  )
}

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
