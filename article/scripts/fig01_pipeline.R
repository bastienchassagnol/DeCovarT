#!/usr/bin/env Rscript
# Figure 1 of article/main_layout.tex: the DeCovarT pipeline, as a diagnostic
# of organoids whose cell composition diverges from normal development. This
# script draws the ggplot2 glyphs only; the layout, the workflow, the
# schematic shapes and the graphical model are drawn by
# article/scripts/fig01_pipeline.tex, which includes these glyphs.
#
# Every glyph is symbolic: seeded toy data, no axis values, nothing read from
# a study (the Suppinger application is Figure 4).
#
#   a1  presence gate          genes x types tile, a marker and a null gene
#   a2  one-way ANOVA          a gene that fails and a gene that passes, with
#                              the split of the sum of squares (SS_B, SS_W)
#   a3  unadjusted p-values    histogram, flat null part and a spike near 0
#   c1  bulk log-likelihood    summed profile log-likelihood against lambda
#   c2  RMSE                   per type, against lambda (needs the true p)
#   c3  effective rank         per type, exact for three toy R_j
#   c4-c6 regularised R        correlation tiles at lambda 0, 1 and hat
#   e1  omnibus test           compositions of a normal and a test group
#   e2  contrasts              log-ratio per type with an interval
#   e3  presence of a type     boundary LRT, null 1/2 chi2_0 + 1/2 chi2_1
#
# Build, from the DeCovarT repository root:
#   Rscript --no-save --no-restore article/scripts/fig01_pipeline.R
#   cd article/scripts && latexmk -lualatex -outdir=../figs fig01_pipeline.tex
#   latexmk -c -outdir=../figs fig01_pipeline.tex
#   cd ../figs && pdftocairo -svg fig01_pipeline.pdf fig01_pipeline.svg
#
# Outputs: article/figs/fig01_pipeline/panel_*.{svg,pdf} (svglite, then
# Inkscape for the PDF that LuaLaTeX includes). Each glyph is written at the
# size of its slot in the .tex, in mm, so the type stays 7 pt on the A4 page.

library(ggplot2)

out_dir <- file.path("article", "figs", "fig01_pipeline")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# --- House style -----------------------------------------------------------

colour_series <- "#1d4e89"
colour_mark <- "#c45c26"
colour_ink <- "#1c2b24"
colour_grid <- "#e6e1d8"
colour_bar <- "#d9d3c7"
font_family <- "Noto Sans"
pt <- 7

theme_slide <- function(base_size = pt) {
  ggplot2::theme_minimal(base_size = base_size, base_family = font_family) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major = ggplot2::element_line(colour = colour_grid, linewidth = 0.25),
      axis.title = ggplot2::element_text(colour = colour_ink, size = base_size),
      axis.text = ggplot2::element_text(colour = colour_ink, size = base_size),
      strip.text = ggplot2::element_text(
        face = "bold", colour = "#0e4d3a", size = base_size, margin = ggplot2::margin(0, 0, 1, 0)
      ),
      legend.position = "none",
      plot.margin = ggplot2::margin(1, 1, 1, 1),
      plot.background = ggplot2::element_rect(fill = NA, colour = NA),
      panel.background = ggplot2::element_rect(fill = NA, colour = NA)
    )
}
mm_text <- pt / ggplot2::.pt # geom_text size giving 7 pt

save_panel <- function(plot, name, width_mm, height_mm) {
  svg <- file.path(out_dir, paste0("panel_", name, ".svg"))
  pdf <- sub("\\.svg$", ".pdf", svg)
  ggplot2::ggsave(
    svg, plot,
    device = svglite::svglite,
    width = width_mm, height = height_mm, units = "mm",
    bg = "transparent"
  )
  inkscape <- Sys.which("inkscape")
  if (!nzchar(inkscape)) stop("Inkscape is needed to turn ", svg, " into PDF.")
  status <- system2(
    inkscape,
    c(shQuote(svg), "--export-type=pdf", paste0("--export-filename=", shQuote(pdf))),
    stdout = FALSE, stderr = FALSE
  )
  if (status != 0L || !file.exists(pdf)) stop("Inkscape failed on ", svg)
  invisible(pdf)
}

# Generic cell types of panel e; off-target in the accent colour.
generic_types <- c("progenitors", "lineage A", "lineage B", "off-target")
generic_colours <- stats::setNames(
  c("#9183E6", "#00AD9A", "#909800", colour_mark), generic_types
)

# --- a1: presence gate ------------------------------------------------------
# Eight genes in four cell types. Gene 3 is a perfect marker (zero outside
# one type) and gene 6 is null everywhere: both fail the gate.

a1_data <- withr::with_seed(20261123L, {
  grid <- expand.grid(type = 1:4, gene = 1:8)
  grid$value <- stats::rgamma(nrow(grid), shape = 2, rate = 1.2)
  grid$value[grid$gene == 3 & grid$type != 2] <- 0
  grid$value[grid$gene == 3 & grid$type == 2] <- 4
  grid$value[grid$gene == 6] <- 0
  grid$fails <- grid$gene %in% c(3, 6)
  grid
})
a1_crosses <- data.frame(gene = c(3, 6), label = c("marker", "null"))

panel_a1 <- ggplot(a1_data, aes(gene, type)) +
  geom_tile(aes(fill = value), colour = "white", linewidth = 0.4) +
  geom_tile(
    data = a1_data[a1_data$fails, ], fill = NA,
    colour = colour_mark, linewidth = 0.25, linetype = "22"
  ) +
  annotate(
    "segment",
    x = a1_crosses$gene - 0.45, xend = a1_crosses$gene + 0.45,
    y = 0.5, yend = 4.5, colour = colour_mark, linewidth = 0.5
  ) +
  geom_text(
    data = a1_crosses, aes(x = gene, y = 4.95, label = label),
    inherit.aes = FALSE, size = mm_text, colour = colour_mark,
    family = font_family, vjust = 0
  ) +
  scale_fill_gradient(low = "#f4f1ea", high = colour_series) +
  scale_x_continuous(expand = c(0, 0)) +
  scale_y_continuous(expand = expansion(add = c(0, 0.9))) +
  labs(x = "genes", y = "cell types") +
  theme_slide() +
  theme(axis.text = element_blank(), panel.grid.major = element_blank())

# --- a2: one-way ANOVA of the cell-type effect, two toy genes ----------------
# Gene 1: close type means and a wide spread within types (small F, dropped).
# Gene 2: distant type means and tight types (large F, kept). Thin grey lines
# are the deviations from the type mean (SS_W); thick orange bars are the type
# mean minus the overall mean (SS_B, each counted once per cell). The bar on
# the right splits the total sum of squares into SS_B and SS_W.

a2_n <- 8L
a2_spec <- list(
  `1` = list(mean = c(5.0, 5.4, 4.7), sd = 1.0),
  `2` = list(mean = c(3.0, 6.4, 4.6), sd = 0.35)
)
a2_cells <- withr::with_seed(20261202L, do.call(rbind, lapply(names(a2_spec), function(g) {
  data.frame(
    gene = g,
    type = rep(1:3, each = a2_n),
    x = rep(1:3, each = a2_n) + rep(seq(-0.27, 0.27, length.out = a2_n), 3L),
    value = stats::rnorm(3L * a2_n, rep(a2_spec[[g]]$mean, each = a2_n), a2_spec[[g]]$sd)
  )
})))
a2_cells$type_mean <- stats::ave(a2_cells$value, a2_cells$gene, a2_cells$type)
a2_cells$grand <- stats::ave(a2_cells$value, a2_cells$gene)
a2_ss <- data.frame(
  gene = names(a2_spec),
  ss_b = as.vector(tapply((a2_cells$type_mean - a2_cells$grand)^2, a2_cells$gene, sum)),
  ss_w = as.vector(tapply((a2_cells$value - a2_cells$type_mean)^2, a2_cells$gene, sum))
)
a2_df <- c(3L - 1L, 3L * a2_n - 3L)
a2_ss$f <- (a2_ss$ss_b / a2_df[1]) / (a2_ss$ss_w / a2_df[2])
a2_ss$p <- stats::pf(a2_ss$f, a2_df[1], a2_df[2], lower.tail = FALSE)
# self-check: the hand-made split matches R's one-way ANOVA, and the toy genes
# fall on the intended sides of the test
for (g in a2_ss$gene) {
  one <- a2_cells[a2_cells$gene == g, ]
  ref <- stats::oneway.test(value ~ factor(type), data = one, var.equal = TRUE)
  stopifnot(isTRUE(all.equal(unname(ref$statistic), a2_ss$f[a2_ss$gene == g])))
}
stopifnot(a2_ss$p[1] > 0.1, a2_ss$p[2] < 0.001)

a2_ss$label <- sprintf(
  "gene %s: %s, F = %s", a2_ss$gene, c("dropped", "kept"),
  ifelse(a2_ss$f < 10, sprintf("%.1f", a2_ss$f), sprintf("%.0f", a2_ss$f))
)
a2_label <- function(gene) factor(a2_ss$label[match(gene, a2_ss$gene)], levels = a2_ss$label)
a2_cells$label <- a2_label(a2_cells$gene)
a2_means <- unique(a2_cells[c("gene", "label", "type", "type_mean", "grand")])

# the decomposition bar spans the shared y range: SS_B at the bottom, SS_W on top
a2_lo <- min(a2_cells$value)
a2_hi <- max(a2_cells$value)
a2_ss$share_b <- a2_ss$ss_b / (a2_ss$ss_b + a2_ss$ss_w)
a2_ss$split <- a2_lo + a2_ss$share_b * (a2_hi - a2_lo)
a2_bar <- data.frame(
  label = a2_label(rep(a2_ss$gene, 2L)),
  part = rep(c("between", "within"), each = nrow(a2_ss)),
  ymin = c(rep(a2_lo, nrow(a2_ss)), a2_ss$split),
  ymax = c(a2_ss$split, rep(a2_hi, nrow(a2_ss)))
)
a2_bar_text <- data.frame(
  label = a2_bar$label,
  part = a2_bar$part,
  y = c(pmax((a2_lo + a2_ss$split) / 2, a2_lo + 0.06 * (a2_hi - a2_lo)), (a2_ss$split + a2_hi) / 2),
  text = sprintf(
    "SS[%s]*': '*%s*'%%'", rep(c("B", "W"), each = nrow(a2_ss)),
    round(100 * c(a2_ss$share_b, 1 - a2_ss$share_b))
  )
)
colour_within <- "#a39e93"

panel_a2 <- ggplot() +
  geom_segment(
    data = a2_cells, aes(x = x, xend = x, y = value, yend = type_mean),
    colour = colour_within, linewidth = 0.3
  ) +
  geom_segment(
    data = a2_means, aes(x = 0.6, xend = 3.6, y = grand, yend = grand),
    colour = colour_ink, linetype = "22", linewidth = 0.35
  ) +
  geom_segment(
    data = a2_means, aes(x = type + 0.4, xend = type + 0.4, y = grand, yend = type_mean),
    colour = colour_mark, linewidth = 1.1
  ) +
  geom_segment(
    data = a2_means, aes(x = type - 0.32, xend = type + 0.32, y = type_mean, yend = type_mean),
    colour = colour_ink, linewidth = 0.5
  ) +
  geom_point(data = a2_cells, aes(x, value, colour = factor(type)), size = 0.7) +
  geom_rect(
    data = a2_bar, aes(xmin = 4.05, xmax = 4.4, ymin = ymin, ymax = ymax, fill = part),
    colour = "white", linewidth = 0.2
  ) +
  geom_text(
    data = a2_bar_text, aes(x = 4.5, y = y, label = text, colour = part),
    parse = TRUE, hjust = 0, size = mm_text * 6 / 7, family = font_family
  ) +
  facet_wrap(~label, ncol = 1L) +
  scale_colour_manual(values = c(
    stats::setNames(unname(generic_colours[1:3]), 1:3),
    between = colour_mark, within = "#6f6a61"
  )) +
  scale_fill_manual(values = c(between = colour_mark, within = colour_bar)) +
  scale_x_continuous(
    limits = c(0.55, 6.1), expand = c(0, 0), breaks = 1:3,
    labels = sprintf("{%s **CT%d**}", generic_colours[1:3], 1:3)
  ) +
  labs(x = NULL, y = "expression") +
  theme_slide() +
  theme(
    axis.text.y = element_blank(), panel.grid.major = element_blank(),
    axis.text.x = marquee::element_marquee(size = pt, family = font_family, hjust = 0.5),
    strip.text = element_text(hjust = 0, face = "bold", colour = colour_ink, size = pt),
    panel.spacing = unit(1.5, "mm")
  )

# --- a3: histogram of the unadjusted p-values -------------------------------
# 85 % null genes (uniform p) and 15 % genes with a cell-type effect (p near
# 0). Bins of 0.05; dashed line at pi0 m / 20, the height of the null part.

a2_p <- withr::with_seed(20261124L, c(stats::runif(1700L), stats::rbeta(300L, 0.15, 6)))
a2_pi0 <- min(1, mean(a2_p > 0.5) / 0.5)
a2_line <- a2_pi0 * length(a2_p) / 20
a2_bins <- data.frame(lower = seq(0, 0.95, by = 0.05))
a2_bins$count <- as.vector(table(cut(a2_p, seq(0, 1, by = 0.05), include.lowest = TRUE)))
a2_bins$signal <- a2_bins$count > 1.5 * a2_line

panel_a3 <- ggplot(a2_bins) +
  geom_rect(
    aes(xmin = lower, xmax = lower + 0.05, ymin = 0, ymax = count, fill = signal),
    colour = "white", linewidth = 0.25
  ) +
  geom_hline(yintercept = a2_line, linetype = "dashed", colour = colour_ink, linewidth = 0.4) +
  annotate(
    "text", x = 0.075, y = max(a2_bins$count), hjust = 0, vjust = 1,
    label = "genes with a\ncell-type effect", lineheight = 0.9,
    size = mm_text, colour = colour_mark, family = font_family
  ) +
  scale_fill_manual(values = c(`FALSE` = colour_bar, `TRUE` = colour_mark)) +
  scale_x_continuous(breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1"), expand = c(0, 0)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(x = "unadjusted p-value", y = "genes") +
  theme_slide() +
  theme(axis.text.y = element_blank(), panel.grid.major = element_blank())

# --- c: the regularisation path, three toy cell types -----------------------
# R_j: correlation of G = 40 genes from k_j latent factors plus noise. The
# effective rank (sum nu)^2 / sum nu^2 of (1 - lambda) R_j + lambda I is exact;
# the log-likelihood and the RMSE curves are symbolic shapes.

c_genes <- 40L
c_types <- stats::setNames(sprintf("CT%d", 1:3), sprintf("CT%d", 1:3))
c_colours <- stats::setNames(unname(generic_colours[1:3]), c_types)
c_r <- withr::with_seed(20261126L, lapply(c(CT1 = 2L, CT2 = 3L, CT3 = 5L), function(k) {
  loadings <- matrix(stats::rnorm(c_genes * k), c_genes, k)
  stats::cov2cor(tcrossprod(loadings) + diag(stats::runif(c_genes, 0.05, 0.3)))
}))
c_lambda <- seq(0, 1, by = 0.01)
shrink <- function(r, lam) (1 - lam) * r + lam * diag(nrow(r))
eff_rank <- function(m) {
  nu <- eigen(m, symmetric = TRUE, only.values = TRUE)$values
  sum(nu)^2 / sum(nu^2) / nrow(m)
}

c_loglik <- data.frame(lambda = c_lambda, ll = -(1.6 * (c_lambda - 0.5)^2 + 2.2 * exp(-18 * c_lambda)))
lambda_hat <- c_lambda[which.max(c_loglik$ll)]
c_rmse <- do.call(rbind, Map(function(type, centre, depth) {
  data.frame(
    type = type, lambda = c_lambda,
    rmse = depth + 1.2 * (c_lambda - centre)^2 + 0.6 * exp(-14 * c_lambda)
  )
}, c_types, c(0.45, 0.52, 0.62), c(0.05, 0.1, 0.16)))
c_eff <- do.call(rbind, lapply(c_types, function(type) {
  data.frame(
    type = type, lambda = c_lambda,
    rank = vapply(c_lambda, function(l) eff_rank(shrink(c_r[[type]], l)), numeric(1))
  )
}))
stopifnot(
  all(c_eff$rank >= 1 / c_genes - 1e-9, c_eff$rank <= 1 + 1e-9),
  isTRUE(all.equal(c_eff$rank[c_eff$lambda == 1], rep(1, 3L))),
  lambda_hat == c_loglik$lambda[which.max(c_loglik$ll)]
)
message("lambda_hat = ", lambda_hat)

c_theme <- function() {
  theme_slide() +
    theme(axis.text.y = element_blank(), axis.title = element_blank(), panel.grid.major.x = element_blank())
}
c_x <- scale_x_continuous(breaks = c(0, lambda_hat, 1), labels = c("0", "hat(lambda)", "1") |> parse(text = _), expand = expansion(add = 0.02))
c_vline <- geom_vline(xintercept = lambda_hat, colour = colour_mark, linetype = "dashed", linewidth = 0.4)

panel_c1 <- ggplot(c_loglik, aes(lambda, ll)) +
  c_vline +
  geom_line(colour = colour_ink, linewidth = 0.6) +
  annotate("point", x = lambda_hat, y = max(c_loglik$ll), colour = colour_mark, size = 1.6) +
  c_x + c_theme()
panel_c2 <- ggplot(c_rmse, aes(lambda, rmse, colour = type)) +
  c_vline +
  geom_line(linewidth = 0.6) +
  scale_colour_manual(values = c_colours) +
  scale_y_continuous(limits = c(0, NA)) +
  c_x + c_theme()
panel_c3 <- ggplot(c_eff, aes(lambda, rank, colour = type)) +
  c_vline +
  geom_line(linewidth = 0.6) +
  scale_colour_manual(values = c_colours) +
  scale_y_continuous(limits = c(0, 1)) +
  c_x + c_theme()

# Correlation tiles of CT1 (first 10 genes) at one regularisation level
c_tiles <- function(lam, genes = 10L) {
  r <- shrink(c_r$CT1, lam)[seq_len(genes), seq_len(genes)]
  d <- expand.grid(row = seq_len(genes), col = seq_len(genes))
  d$value <- r[cbind(d$row, d$col)]
  ggplot(d, aes(col, -row, fill = value)) +
    geom_tile(colour = "white", linewidth = 0.2) +
    scale_fill_gradient2(low = colour_series, mid = "#f7f5f0", high = colour_mark, midpoint = 0, limits = c(-1, 1)) +
    coord_equal(expand = FALSE) +
    theme_void() +
    theme(legend.position = "none", plot.margin = margin(0, 0, 0, 0))
}

# --- e1: omnibus test, compositions of a normal and a test group ------------

e1_data <- data.frame(
  group = factor(rep(c("normal", "test"), each = 4L), levels = c("test", "normal")),
  type = factor(rep(generic_types, 2L), levels = rev(generic_types)),
  share = c(0.30, 0.38, 0.30, 0.02, 0.36, 0.20, 0.24, 0.20)
)
e1_data$letter <- c("P", "A", "B", "O")[match(as.character(e1_data$type), generic_types)]
panel_e1 <- ggplot(e1_data, aes(share, group, fill = type)) +
  geom_col(width = 0.7, colour = "white", linewidth = 0.3) +
  geom_text(
    aes(label = ifelse(share >= 0.1, letter, "")),
    position = position_stack(vjust = 0.5),
    size = mm_text, colour = "white", family = font_family, fontface = "bold"
  ) +
  scale_fill_manual(values = generic_colours) +
  scale_x_continuous(expand = c(0, 0)) +
  labs(x = "composition", y = NULL) +
  theme_slide() +
  theme(axis.text.x = element_blank(), panel.grid.major = element_blank())

# --- e2: contrasts, log-ratio test / normal per type with an interval -------

e2_data <- data.frame(
  type = factor(generic_types, levels = rev(generic_types)),
  estimate = c(0.25, -0.9, -0.2, 1.6),
  half = c(0.45, 0.4, 0.4, 0.5)
)
panel_e2 <- ggplot(e2_data, aes(estimate, type, colour = type)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = colour_ink, linewidth = 0.35) +
  geom_errorbar(
    aes(xmin = estimate - half, xmax = estimate + half),
    width = 0, linewidth = 0.6, orientation = "y"
  ) +
  geom_point(size = 1.4) +
  scale_colour_manual(values = generic_colours) +
  labs(x = "log-ratio", y = NULL) +
  theme_slide() +
  theme(axis.text.x = element_blank(), panel.grid.major.y = element_blank())

# --- e3: presence of a type, boundary likelihood-ratio test -----------------
# Under H0: p_j = 0 (on the boundary), the LRT is 1/2 chi2_0 + 1/2 chi2_1:
# a point mass of 1/2 at 0 (arrow) and half a chi-squared(1) density.

e3_curve <- data.frame(x = seq(0.08, 8, length.out = 300L))
e3_curve$density <- 0.5 * stats::dchisq(e3_curve$x, df = 1)
e3_observed <- 5.8
panel_e3 <- ggplot(e3_curve, aes(x, density)) +
  geom_area(
    data = e3_curve[e3_curve$x >= e3_observed, ], fill = colour_mark, alpha = 0.35
  ) +
  geom_line(colour = colour_series, linewidth = 0.6) +
  annotate(
    "segment", x = 0, xend = 0, y = 0, yend = max(e3_curve$density),
    colour = colour_series, linewidth = 0.9,
    arrow = grid::arrow(length = unit(1.2, "mm"), type = "closed")
  ) +
  annotate(
    "text", x = 0.35, y = max(e3_curve$density), hjust = 0, vjust = 1,
    label = "1/2 at 0", size = mm_text, colour = colour_series, family = font_family
  ) +
  geom_vline(xintercept = e3_observed, colour = colour_mark, linewidth = 0.5) +
  annotate(
    "text", x = e3_observed - 0.2, y = max(e3_curve$density) * 0.45, hjust = 1,
    label = "observed", size = mm_text, colour = colour_mark, family = font_family
  ) +
  scale_x_continuous(expand = expansion(add = c(0.1, 0.2))) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(x = "likelihood-ratio statistic", y = NULL) +
  theme_slide() +
  theme(axis.text = element_blank(), panel.grid.major = element_blank())

# --- Write the glyphs at their slot sizes (mm) ------------------------------

save_panel(panel_a1, "a1_presence", 33, 28)
save_panel(panel_a2, "a2_anova", 38, 36)
save_panel(panel_a3, "a3_pvalues", 31, 28)
save_panel(panel_c1, "c1_loglik", 34, 24)
save_panel(panel_c2, "c2_rmse", 34, 24)
save_panel(panel_c3, "c3_effrank", 34, 24)
save_panel(c_tiles(0), "c4_cov0", 17, 17)
save_panel(c_tiles(1), "c5_cov1", 17, 17)
save_panel(c_tiles(lambda_hat), "c6_cov_hat", 15, 15)
save_panel(panel_e1, "e1_composition", 32, 17)
save_panel(panel_e2, "e2_contrast", 32, 17)
save_panel(panel_e3, "e3_boundary", 32, 17)

sessioninfo::session_info(pkgs = "attached")
