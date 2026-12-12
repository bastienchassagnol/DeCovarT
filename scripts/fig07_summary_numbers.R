# Numbers and result figures of the hierarchical matched core (vignette
# R2-matched-core, review retour_figure_3.qmd).
# Usage: Rscript scripts/fig07_summary_numbers.R [benchmark.rds] [out_dir]
#
# RMSE over the bulks of a scenario for every scored target (marginals,
# contrasts, global over the four proportions); Monte Carlo standard errors
# by the delta method, paired for differences to GLS (oracle)
# (fig07_rmse() of scripts/fig07_matched_core.R). Coverage of the marginal
# intervals with the Wilson interval stored by the benchmark; coverage of
# the contrast intervals recomputed here, with a Wilson interval.
#
#  fig07e_paired_rmse.svg   RMSE(DeCovarT) - RMSE(GLS oracle) per contrast,
#                           50% and 95% Monte Carlo intervals
#  fig07f_ladder.svg        RMSE of every ladder method relative to GLS
#                           (oracle), per contrast
suppressMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(DeCovarT)
})
source(file.path("scripts", "fig07_matched_core.R"))
options(width = 220, pillar.sigfig = 3, dplyr.summarise.inform = FALSE)
args <- commandArgs(trailingOnly = TRUE)
file <- if (length(args) >= 1L) args[[1]] else "output/fig07/fig07_benchmark.rds"
out_dir <- if (length(args) >= 2L) args[[2]] else dirname(file)
b <- readRDS(file)
cfg <- b$config
show <- function(x, digits = 3) print(as.data.frame(x), digits = digits)
font <- if ("Noto Sans" %in% systemfonts::system_fonts()$family) "Noto Sans" else "sans"
theme_fig <- function() {
  theme_decovart_facets(base_size = 11) +
    theme(text = element_text(family = font), legend.position = "bottom")
}

cat("meta:", b$meta$date, b$meta$git_commit, "N =", b$meta$n_replicates,
  "B =", b$meta$n_boot, "on", b$meta$n_boot_bulks, "bulks; elapsed",
  round(b$meta$elapsed_sec / 3600, 2), "h\n")
cat("CP0:", paste(names(b$meta$cp0), b$meta$cp0, sep = " = ", collapse = "; "), "\n")
if (!is.null(b$smoke_checks)) {
  cat("\n== CP1 smoke checks ==\n")
  show(b$smoke_checks, 3)
}
cat("\nNegative values: bulks", sum(b$negatives$bulk), "; reference panels",
  sum(b$negatives$reference), "\n")
cat("\n== Competitor status (scenarios per status) ==\n")
show(count(b$competitor_status, algorithm, ok = status == "ok"))

ladder <- c("Barycentre (constant)", "OLS + renormalisation", "lsei", "WLS (oracle)",
  "WLS (feasible)", "GLS (oracle)", "GLS (feasible)", "Diagonal likelihood",
  "DeCovarT (L-BFGS-B)")
targets <- c("CT1 - CT2", "CT3 - CT4", "parents", "global")
rmse <- fig07_rmse(b)
cat("\nScenarios x methods x targets:", nrow(rmse), "; bulks per row: ",
  paste(range(rmse$n_bulks), collapse = "-"), "\n")
cat("Bulks with an estimate, per method (min over scenarios):\n")
show(rmse |> filter(target == "global") |> summarise(min_bulks = min(n_bulks), .by = algorithm))

cat("\n== RMSE per contrast, median over scenarios, by family and n ==\n")
show(
  rmse |>
    filter(target %in% targets, algorithm %in% ladder) |>
    summarise(rmse = median(rmse), .by = c(cov_family, n_cells, target, algorithm)) |>
    pivot_wider(names_from = c(target), values_from = rmse) |>
    arrange(cov_family, n_cells, match(algorithm, ladder))
)

cat("\n== Competitors: RMSE / RMSE of GLS (oracle), median over scenarios ==\n")
show(
  rmse |>
    filter(!algorithm %in% ladder, target %in% targets) |>
    summarise(ratio = median(rmse / rmse_ref), .by = c(cov_family, n_cells, target, algorithm)) |>
    pivot_wider(names_from = target, values_from = ratio) |>
    arrange(cov_family, n_cells, algorithm)
)

cat("\n== DeCovarT - GLS (oracle): paired RMSE difference, EEV, rho = 0.99 ==\n")
paired <- rmse |>
  filter(algorithm == "DeCovarT (L-BFGS-B)", target %in% targets)
show(
  paired |>
    filter(cov_family == "EEV", rho == 0.99) |>
    transmute(n_genes, composition, n_cells, target,
      delta = sprintf("%.4f (%.4f)", delta, delta_mcse)) |>
    pivot_wider(names_from = target, values_from = delta) |>
    arrange(n_genes, composition, n_cells)
)

cat("\n== Observed RMSE ratio GLS/DeCovarT against the Cramer-Rao gain (EEV) ==\n")
gain <- paired |>
  filter(cov_family == "EEV", target %in% c("CT1 - CT2", "CT3 - CT4")) |>
  mutate(observed = rmse_ref / rmse,
    predicted = ifelse(target == "CT1 - CT2", gain_b1, gain_b2))
show(
  gain |>
    filter(rho == 0.99) |>
    transmute(n_genes, composition, n_cells, target,
      ratio = sprintf("%.2f / %.2f", observed, predicted)) |>
    pivot_wider(names_from = target, values_from = ratio) |>
    arrange(n_genes, composition, n_cells)
)
cat("Spearman correlation of observed and predicted gains:",
  round(stats::cor(gain$observed, gain$predicted, method = "spearman"), 3), "\n")

cat("\n== Matched EEE: DeCovarT - GLS (oracle) ==\n")
show(
  paired |>
    filter(cov_family == "EEE") |>
    summarise(max_abs_delta = max(abs(delta)), max_mcse = max(delta_mcse), .by = target)
)

cat("\n== rho: largest change of a contrast estimate between rho = 0.99 and 0.90, interior bulks ==\n")
cat("(p1 - p2 and p3 - p4 do not depend on the parent spread when b3 decouples; the parent contrast does.)\n")
opt <- b$optimisation |> filter(algorithm %in% ladder)
key <- cfg |> select(ID, cov_family, n_genes, composition, n_cells, rho)
# Benchmark tables may already carry the design columns.
join_key <- function(x) left_join(x, key[c("ID", setdiff(names(key), names(x)))], by = "ID")
wide <- opt |>
  select(ID, algorithm, sample_id, all_of(FIG07_TYPES)) |>
  mutate(inside = pmin(CT1, CT2, CT3, CT4) > 1e-3, `CT1 - CT2` = CT1 - CT2, `CT3 - CT4` = CT3 - CT4,
    parents = (CT1 + CT2 - CT3 - CT4) / 2) |>
  select(-all_of(FIG07_TYPES)) |>
  left_join(key, by = "ID") |>
  pivot_longer(c(`CT1 - CT2`, `CT3 - CT4`, parents, inside), names_to = "type", values_to = "p") |>
  select(-ID) |>
  pivot_wider(names_from = rho, values_from = p, names_prefix = "rho_")
interior <- wide |>
  filter(type == "inside") |>
  transmute(algorithm, cov_family, n_genes, composition, n_cells, sample_id,
    inside = rho_0.99 == 1 & rho_0.9 == 1)
show(
  wide |>
    filter(type != "inside") |>
    left_join(interior, by = c("algorithm", "cov_family", "n_genes", "composition", "n_cells", "sample_id")) |>
    summarise(interior = max(abs(rho_0.99 - rho_0.9)[inside]), all = max(abs(rho_0.99 - rho_0.9)),
      .by = c(algorithm, type)) |>
    pivot_wider(names_from = type, values_from = c(interior, all))
)

cat("\n== Marginal intervals of DeCovarT (benchmark): coverage and width, by n ==\n")
iv <- b$intervals |>
  filter(algorithm == "DeCovarT (L-BFGS-B)", is_composition) |>
  join_key()
show(
  iv |>
    summarise(coverage = mean(coverage, na.rm = TRUE), width = mean(mean_width, na.rm = TRUE),
      intervals = mean(n_intervals), .by = c(cov_family, n_cells, ci_method)) |>
    arrange(cov_family, n_cells, ci_method)
)

cat("\n== Contrast intervals (Wald, oracle: all bulks; bootstrap: first bulks) ==\n")
ci <- b$contrast_intervals |>
  filter(is.finite(lower), is.finite(upper)) |>
  mutate(covered = lower <= truth & truth <= upper, width = upper - lower)
cr <- cfg |>
  select(ID, starts_with("cr_width_")) |>
  pivot_longer(starts_with("cr_width_"), names_to = "name", values_to = "cr") |>
  filter(!grepl("^cr_width_gls_", name)) |>
  mutate(target = sub("^cr_width_", "", name), .keep = "unused")
ci_sum <- ci |>
  summarise(n = n(), coverage = mean(covered), width = mean(width),
    .by = c(ID, method, target)) |>
  left_join(key, by = "ID") |>
  left_join(cr, by = c("ID", "target"))
show(
  ci_sum |>
    filter(target %in% c("CT1 - CT2", "CT3 - CT4", "parents", "CT1", "CT3")) |>
    summarise(coverage = weighted.mean(coverage, n), width = mean(width),
      cr_width = mean(cr), bulks = mean(n), .by = c(cov_family, n_cells, method, target)) |>
    arrange(cov_family, n_cells, target, method)
)

cat("\n== Runtime per bulk (s), median over scenarios ==\n")
show(
  b$optimisation |>
    join_key() |>
    summarise(sec = median(elapsed_sec, na.rm = TRUE), .by = c(algorithm, n_genes)) |>
    pivot_wider(names_from = n_genes, values_from = sec, names_prefix = "G")
)
boot <- b$contrast_intervals |> filter(method == "bootstrap")
if ("elapsed_sec" %in% names(boot)) {
  cat("\nBootstrap seconds per bulk (B =", b$meta$n_boot, "):\n")
  show(boot |> distinct(ID, sample, elapsed_sec) |> join_key() |>
    summarise(sec = median(elapsed_sec), .by = n_genes))
}

# Figures ----------------------------------------------------------------------
fig_e_data <- paired |>
  filter(target != "global") |>
  mutate(
    z = delta / delta_mcse,
    lo95 = delta - 1.96 * delta_mcse, hi95 = delta + 1.96 * delta_mcse,
    lo50 = delta - 0.674 * delta_mcse, hi50 = delta + 0.674 * delta_mcse,
    G = factor(n_genes), target = factor(target, c("CT1 - CT2", "CT3 - CT4", "parents")),
    composition = factor(composition, names(FIG07_COMPOSITIONS),
      vapply(FIG07_COMPOSITIONS, function(p) paste(p, collapse = "/"), ""))
  ) |>
  filter(rho == 0.99)
fig_e <- ggplot(fig_e_data, aes(x = factor(n_cells), y = delta, colour = G)) +
  geom_hline(yintercept = 0, colour = "grey50") +
  ggdist::geom_pointinterval(aes(ymin = lo95, ymax = hi95), position = position_dodge(0.6),
    interval_size_range = c(0.5, 0.5)) +
  ggdist::geom_pointinterval(aes(ymin = lo50, ymax = hi50), position = position_dodge(0.6),
    interval_size_range = c(1.4, 1.4), point_size = 1.6) +
  facet_grid(cov_family + target ~ composition, scales = "free_y") +
  scale_colour_manual(values = c("40" = "#9ECAE1", "80" = "#4292C6", "160" = "#08519C")) +
  labs(x = "cells per bulk n", y = "RMSE(DeCovarT) - RMSE(GLS oracle)",
    title = "The full likelihood beats oracle GLS along CT1 - CT2 under EEV, and only there",
    caption = "Paired over the same 1,000 bulks; 50% (thick) and 95% Monte Carlo intervals (delta method). rho = 0.99.") +
  theme_fig()
ggsave(file.path(out_dir, "fig07e_paired_rmse.svg"), fig_e, device = svglite::svglite,
  width = 11, height = 10)

fig_f_data <- rmse |>
  filter(algorithm %in% setdiff(ladder, "Barycentre (constant)"), target %in% targets,
    rho == 0.99, n_genes == 80) |>
  mutate(ratio = rmse / rmse_ref,
    algorithm = factor(algorithm, rev(ladder)),
    target = factor(target, targets))
fig_f <- ggplot(fig_f_data, aes(ratio, algorithm, colour = factor(n_cells))) +
  geom_vline(xintercept = 1, colour = "grey50") +
  geom_point(position = position_dodge(0.5)) +
  scale_x_log10() +
  facet_grid(cov_family + composition ~ target) +
  scale_colour_manual("n", values = c("250" = "#FDAE6B", "1000" = "#E6550D", "4000" = "#A63603")) +
  labs(x = "RMSE / RMSE of GLS (oracle), log scale", y = NULL,
    title = "Each rung of the ladder, relative to oracle GLS",
    caption = "G = 80, rho = 0.99; 1,000 bulks per point.") +
  theme_fig()
ggsave(file.path(out_dir, "fig07f_ladder.svg"), fig_f, device = svglite::svglite,
  width = 11, height = 14)
cat("\nFigures written to", out_dir, "\n")
