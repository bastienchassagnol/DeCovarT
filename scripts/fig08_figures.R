# Figures and numbers of the reference-estimation experiment (vignette
# R4-reference-estimation) from output/fig08/fig08_results.rds.
# Usage: Rscript scripts/fig08_figures.R [output/fig08]
#
# RMSE per task is over the J proportions and the N shared bulks; summaries
# are medians over the R_MC reference panels with the interquartile range.
suppressMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(DeCovarT)
})
options(width = 200, pillar.sigfig = 3, dplyr.summarise.inform = FALSE)
args <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args)) args[[1]] else file.path("output", "fig08")
x <- readRDS(file.path(out_dir, "fig08_results.rds"))
res <- x$results
set <- x$settings
show <- function(d, digits = 3) print(as.data.frame(d), digits = digits)
cat("meta:", x$meta$date, "kappa =", signif(x$meta$kappa, 4), "R_MC =",
    x$meta$n_replicates, "N =", x$meta$n_bulks, "\n")

oracle <- res |>
  filter(estimator == "oracle") |>
  select(truth, n_genes, arm, rmse_oracle = rmse_decovart)
est <- res |>
  filter(estimator != "oracle") |>
  left_join(oracle, by = c("truth", "n_genes", "arm")) |>
  left_join(set, by = c("truth", "n_genes", "arm"))

cat("\n== Covariance share of the truth (f_cov) and information trace ==\n")
show(set |> select(truth, n_genes, arm, f_cov_truth, information_trace) |>
  pivot_wider(names_from = arm, values_from = c(f_cov_truth, information_trace)))

cat("\n== Estimator failures (fraction of panels) ==\n")
show(est |> summarise(fail = mean(failed), .by = c(truth, estimator, n_reference)) |>
  filter(fail > 0) |> arrange(desc(fail)))

cat("\n== Oracle family: failures predicted by family_minimum_cells() vs observed ==\n")
show(est |>
  filter(estimator == "oracle family", !is.na(family_exists)) |>
  summarise(predicted_fail = mean(!family_exists), observed_fail = mean(failed),
            .by = c(truth, n_genes, n_reference)) |>
  filter(predicted_fail > 0 | observed_fail > 0) |>
  arrange(truth, n_reference, n_genes))
cat("\nCells where the condition holds but the fit failed:\n")
show(est |>
  filter(estimator == "oracle family", family_exists %in% TRUE) |>
  summarise(fail = mean(failed), .by = c(truth, n_genes, n_reference)) |>
  filter(fail > 0))

cat("\n== EDDA (BIC): family chosen (share of panels) ==\n")
show(est |>
  filter(estimator == "EDDA (BIC)", !failed) |>
  count(truth, n_reference, chosen_family) |>
  mutate(share = n / sum(n), .by = c(truth, n_reference)) |>
  slice_max(share, n = 2, by = c(truth, n_reference)) |>
  arrange(truth, n_reference, desc(share)))

summ <- est |>
  filter(!failed) |>
  summarise(
    frobenius = median(frobenius),
    frobenius_lo = quantile(frobenius, 0.25, names = FALSE),
    frobenius_hi = quantile(frobenius, 0.75, names = FALSE),
    rmse = median(rmse_decovart), rmse_lo = quantile(rmse_decovart, 0.25),
    rmse_hi = quantile(rmse_decovart, 0.75),
    rmse_gls = median(rmse_gls),
    rmse_oracle = first(rmse_oracle), rmse_nnls = first(rmse_nnls),
    angle = median(type_angle), true_angle = first(true_type_angle),
    participation = median(participation_rank),
    .by = c(truth, n_genes, arm, estimator, n_reference)
  )

cat("\n== RMSE of DeCovarT with the estimate, relative to the oracle (median ratio) ==\n")
show(summ |>
  mutate(ratio = rmse / rmse_oracle) |>
  summarise(ratio = median(ratio), .by = c(arm, estimator, n_reference)) |>
  pivot_wider(names_from = n_reference, values_from = ratio))

cat("\n== Share of settings where DeCovarT with the estimate beats NNLS ==\n")
show(summ |>
  summarise(beats_nnls = mean(rmse < rmse_nnls), .by = c(arm, estimator, n_reference)) |>
  pivot_wider(names_from = n_reference, values_from = beats_nnls))

theme_set(theme_decovart_facets())
est_colours <- c(
  "isotropic shrinkage" = "#1D4E89",
  "diagonal shrinkage" = "#7A7A7A",
  "oracle family" = "#D55E00",
  "EDDA (BIC)" = "#009E73"
)

cat("\n== Relative Frobenius error, median over truths and G ==\n")
show(summ |> summarise(frobenius = median(frobenius), .by = c(arm, estimator, n_reference)) |>
  filter(arm == "single_cell") |> select(-arm) |>
  pivot_wider(names_from = n_reference, values_from = frobenius))

est_shapes <- c(
  "isotropic shrinkage" = 16,
  "diagonal shrinkage" = 15,
  "oracle family" = 17,
  "EDDA (BIC)" = 18
)

# Single-cell arm only: the population panels follow the same law up to a
# scale, and the relative Frobenius error does not depend on the scale.
p_a <- ggplot(filter(summ, arm == "single_cell"),
              aes(n_reference, frobenius, colour = estimator, shape = estimator)) +
  geom_ribbon(aes(ymin = frobenius_lo, ymax = frobenius_hi, fill = estimator),
              alpha = 0.15, colour = NA) +
  geom_line() +
  geom_point(size = 1.6) +
  facet_grid(rows = vars(truth), cols = vars(n_genes), scales = "free_y",
             labeller = labeller(n_genes = function(g) paste0("G = ", g))) +
  scale_x_log10(breaks = x$meta$references) +
  scale_y_log10() +
  scale_colour_manual(values = est_colours, name = NULL) +
  scale_shape_manual(values = est_shapes, name = NULL) +
  scale_fill_manual(values = est_colours, guide = "none") +
  labs(x = "Reference cells per type C_j (log scale)",
       y = "Relative Frobenius error, mean over types (log scale)",
       title = "Shrinkage has the smaller covariance error on small panels; the oracle family from C_j = 50") +
  theme(legend.position = "top")

p_b <- ggplot(summ, aes(n_reference, rmse, colour = estimator, shape = estimator)) +
  geom_hline(aes(yintercept = rmse_oracle), linetype = 2, colour = "black") +
  geom_hline(aes(yintercept = rmse_nnls), linetype = 3, colour = "grey40") +
  geom_line() +
  geom_point(size = 1.4) +
  facet_grid(rows = vars(truth), cols = vars(arm, n_genes), scales = "free_y",
             labeller = labeller(arm = function(a) sub("_", " ", a, fixed = TRUE),
                                 n_genes = function(g) paste0("G = ", g))) +
  scale_x_log10(breaks = x$meta$references) +
  scale_colour_manual(values = est_colours, name = NULL) +
  scale_shape_manual(values = est_shapes, name = NULL) +
  labs(x = "Reference cells (or purified profiles) per type C_j (log scale)",
       y = "RMSE of DeCovarT with the estimated covariance",
       title = "RMSE approaches the oracle (dashed) as C_j grows; dotted: NNLS") +
  theme(legend.position = "top")

# EDDA (BIC) is left out: the families it selects (EII, VII, EEI, EVE) have
# a shared, axis-aligned or undefined orientation, so its angle is 0, 90 or
# missing by construction. Isotropic shrinkage and the oracle family (PPCA)
# keep the eigenvectors of S and give the same angle: dodged apart.
p_c <- summ |>
  filter(!is.na(true_angle), !is.na(angle), estimator != "EDDA (BIC)") |>
  ggplot(aes(true_angle, angle, colour = estimator, shape = estimator)) +
  geom_abline(slope = 1, intercept = 0, colour = "grey50", linetype = 2) +
  geom_point(size = 1.8, position = position_dodge(width = 6)) +
  facet_grid(rows = vars(n_reference), cols = vars(n_genes),
             labeller = labeller(n_reference = function(c) paste0("C_j = ", c),
                                 n_genes = function(g) paste0("G = ", g))) +
  scale_colour_manual(values = est_colours, name = NULL) +
  scale_shape_manual(values = est_shapes, name = NULL) +
  labs(x = "True angle between the type-1 and type-2 subspaces (degrees)",
       y = "Angle between the estimated subspaces (degrees)",
       title = "Small reference panels blur the angle between cell types") +
  theme(legend.position = "top")

for (fig in list(list("fig08a_frobenius_reference", p_a, 12, 16),
                 list("fig08b_rmse_reference", p_b, 16, 16),
                 list("fig08c_latent_angle", p_c, 10, 8))) {
  ggsave(file.path(out_dir, paste0(fig[[1]], ".svg")), fig[[2]],
         device = svglite::svglite, width = fig[[3]], height = fig[[4]])
}
target <- file.path("vignettes", "figures", "fig08")
if (!grepl("smoke", out_dir)) {
  dir.create(target, showWarnings = FALSE, recursive = TRUE)
  file.copy(list.files(out_dir, pattern = "^fig08[a-z]_.*\\.svg$", full.names = TRUE),
            target, overwrite = TRUE)
}
cat("\nFigures written to", out_dir, "\n")
