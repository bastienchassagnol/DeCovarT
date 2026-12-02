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
#   a2  unadjusted p-values    histogram, flat null part and a spike near 0
#   b1  regularised R_j        correlation tiles at three shrinkage levels
#   b2  bulk log-likelihood    profile log-likelihood against lambda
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

# --- a2: histogram of the unadjusted p-values -------------------------------
# 85 % null genes (uniform p) and 15 % genes with a cell-type effect (p near
# 0). Bins of 0.05; dashed line at pi0 m / 20, the height of the null part.

a2_p <- withr::with_seed(20261124L, c(stats::runif(1700L), stats::rbeta(300L, 0.15, 6)))
a2_pi0 <- min(1, mean(a2_p > 0.5) / 0.5)
a2_line <- a2_pi0 * length(a2_p) / 20
a2_bins <- data.frame(lower = seq(0, 0.95, by = 0.05))
a2_bins$count <- as.vector(table(cut(a2_p, seq(0, 1, by = 0.05), include.lowest = TRUE)))
a2_bins$signal <- a2_bins$count > 1.5 * a2_line

panel_a2 <- ggplot(a2_bins) +
  geom_rect(
    aes(xmin = lower, xmax = lower + 0.05, ymin = 0, ymax = count, fill = signal),
    colour = "white", linewidth = 0.25
  ) +
  geom_hline(yintercept = a2_line, linetype = "dashed", colour = colour_ink, linewidth = 0.4) +
  annotate(
    "text", x = 1, y = a2_line, hjust = 1, vjust = -0.5,
    label = "hat(pi)[0] * m / 20", parse = TRUE,
    size = mm_text, colour = colour_ink, family = font_family
  ) +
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

# --- b1: regularisation of a correlation matrix -----------------------------

b1_r <- withr::with_seed(20261126L, {
  g <- 8L
  loadings <- matrix(stats::rnorm(g * 2L), g, 2L)
  s <- tcrossprod(loadings) + diag(stats::runif(g, 0.3, 0.8))
  stats::cov2cor(s)
})
lambdas <- c(0, 0.5, 1)
b1_data <- do.call(rbind, lapply(lambdas, function(lam) {
  r <- (1 - lam) * b1_r + lam * diag(nrow(b1_r))
  d <- expand.grid(row = seq_len(nrow(r)), col = seq_len(ncol(r)))
  d$value <- r[cbind(d$row, d$col)]
  d$lambda <- lam
  d
}))
b1_data$lambda <- factor(
  b1_data$lambda, levels = lambdas,
  labels = paste0("lambda == ", lambdas)
)
panel_b1 <- ggplot(b1_data, aes(col, -row, fill = value)) +
  geom_tile(colour = "white", linewidth = 0.2) +
  facet_wrap(~lambda, nrow = 1L, labeller = label_parsed) +
  scale_fill_gradient2(
    low = colour_series, mid = "#f7f5f0", high = colour_mark,
    midpoint = 0, limits = c(-1, 1)
  ) +
  coord_equal() +
  labs(x = NULL, y = NULL) +
  theme_slide() +
  theme(axis.text = element_blank(), panel.grid.major = element_blank(), panel.spacing = unit(2, "mm"))

# --- b2: profile log-likelihood of the bulk against lambda ------------------
# Shape only: a concave curve with its maximum inside (0, 1). The grid of
# points mimics the swept levels; the y axis carries no values.

b2_grid <- c(0, 0.1, 0.25, 0.375, 0.5, 0.625, 0.75, 0.9, 1)
b2_fun <- function(lam) -(1.6 * (lam - 0.5)^2 + 2.2 * exp(-18 * lam))
b2_curve <- data.frame(lambda = seq(0, 1, length.out = 201L))
b2_curve$ll <- b2_fun(b2_curve$lambda)
b2_points <- data.frame(lambda = b2_grid, ll = b2_fun(b2_grid))
lambda_hat <- b2_points$lambda[which.max(b2_points$ll)]

panel_b2 <- ggplot(b2_curve, aes(lambda, ll)) +
  geom_vline(xintercept = lambda_hat, colour = colour_mark, linetype = "dashed", linewidth = 0.4) +
  geom_line(colour = colour_series, linewidth = 0.6) +
  geom_point(data = b2_points, colour = colour_series, size = 1) +
  geom_point(
    data = b2_points[b2_points$lambda == lambda_hat, ],
    colour = colour_mark, size = 1.8
  ) +
  annotate(
    "text", x = lambda_hat + 0.03, y = min(b2_curve$ll), hjust = 0, vjust = 0,
    label = "hat(lambda)", parse = TRUE, size = mm_text * 1.15,
    colour = colour_mark, family = font_family
  ) +
  scale_x_continuous(breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1"), expand = expansion(add = 0.02)) +
  labs(
    x = expression(paste("regularisation level ", lambda)),
    y = "profile log-likelihood\nof the bulk samples"
  ) +
  theme_slide() +
  theme(axis.text.y = element_blank())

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

save_panel(panel_a1, "a1_presence", 50, 28)
save_panel(panel_a2, "a2_pvalues", 50, 28)
save_panel(panel_b1, "b1_shrinkage", 60, 24)
save_panel(panel_b2, "b2_loglik", 50, 34)
save_panel(panel_e1, "e1_composition", 32, 17)
save_panel(panel_e2, "e2_contrast", 32, 17)
save_panel(panel_e3, "e3_boundary", 32, 17)

sessioninfo::session_info(pkgs = "attached")
