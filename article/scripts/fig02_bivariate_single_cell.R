#!/usr/bin/env Rscript
# Figure 2 of article/main_layout.tex: the bivariate toy on the single-cell
# law (vignettes/R3-bivariate-single-cell.qmd). This script draws the ggplot2
# glyphs only; the layout, the pipeline and the coloured zoom links are drawn
# by article/scripts/fig02_bivariate_single_cell.tex.
#
#   b_*, c_*   small centroid gap, balanced (b) and moderately unbalanced (c):
#     heat     L-BFGS-B RMSE of p_1 on the (rho_1, rho_2) grid, panel only
#              (axes drawn in TikZ), colour limits of that panel
#     heatbar  its colour bar
#     dens_*   per-cell density sum_j p_j N(mu_j, R_j) at four tiles, with
#              the 95 % ellipses of the two types (clipped to a circle in TikZ)
#     pan_*    interval forest (top, labels coloured with marquee, bias at the
#              right) and 50 quantile dots of p_1 hat (bottom), one scenario
#   d1         log2(RMSE L-BFGS-B / RMSE lsei), small gap, three compositions
#   e1         median of that ratio against |rho_1 - rho_2|
#   e2         the ratio of each scenario against the MixSim overlap
#   e_dual     rejected variant (e1 with the overlap on a second axis), kept
#              for the roast record, not placed on the page
#
# Data: output/fig05/fig05_benchmark.rds written by
# scripts/fig05_bivariate_single_cell.R (N = 2000 bulks per scenario).
# FIG02_BENCHMARK overrides the path; FIG02_DEV=1 accepts a smaller run.
#
# Build, from the DeCovarT repository root:
#   Rscript --no-save --no-restore article/scripts/fig02_bivariate_single_cell.R
#   cd article/scripts && latexmk -lualatex -outdir=../figs fig02_bivariate_single_cell.tex
#   latexmk -c -outdir=../figs fig02_bivariate_single_cell.tex
#   cd ../figs && pdftocairo -svg fig02_bivariate_single_cell.pdf fig02_bivariate_single_cell.svg

library(ggplot2)
source(file.path("scripts", "visualisation", "load_visualisation.R"))

out_dir <- file.path("article", "figs", "fig02_bivariate_single_cell")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# --- House style (as article/scripts/fig01_pipeline.R) ----------------------

colour_ink <- "#1c2b24"
colour_grid <- "#e6e1d8"
colour_mark <- "#c45c26"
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
        face = "bold", colour = colour_ink, size = base_size, margin = ggplot2::margin(0, 0, 1, 0)
      ),
      legend.position = "none",
      plot.margin = ggplot2::margin(1, 1, 1, 1),
      plot.background = ggplot2::element_rect(fill = NA, colour = NA),
      panel.background = ggplot2::element_rect(fill = NA, colour = NA)
    )
}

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

# --- Data ---------------------------------------------------------------------

benchmark_file <- Sys.getenv("FIG02_BENCHMARK", file.path("output", "fig05", "fig05_benchmark.rds"))
benchmark <- readRDS(benchmark_file)
if (!all(c("correlation_celltype1", "centroids") %in% names(benchmark$config))) {
  stop(
    benchmark_file, " is not the bivariate single-cell benchmark; copy ",
    "output/fig05/fig05_benchmark.rds from the machine that ran ",
    "scripts/fig05_bivariate_single_cell.R."
  )
}
if (benchmark$meta$n_replicates < 2000L && !identical(Sys.getenv("FIG02_DEV"), "1")) {
  stop("Only ", benchmark$meta$n_replicates, " bulks per scenario; set FIG02_DEV=1 for a draft.")
}

layout <- .scenario_layout(benchmark$config, "fig05")
layout$p1_star <- vapply(benchmark$theta_true[layout$ID], function(th) th$p[[1L]], numeric(1))
small <- layout[layout$centroids == "small_CLD", ]
rows <- c(b = "balanced", c = "moderately unbalanced")

# RMSE of p_1 per scenario and method, as scripts/fig05_summary_numbers.R
opt <- benchmark$optimisation[benchmark$optimisation$ID %in% small$ID, ]
opt$p1_star <- small$p1_star[match(opt$ID, small$ID)]
rmse <- opt |>
  dplyr::summarise(
    rmse = sqrt(mean((.data$celltype_1 - .data$p1_star)^2, na.rm = TRUE)),
    .by = c("ID", "algorithm")
  ) |>
  dplyr::left_join(small, by = "ID")

# Zoomed tiles and the corner of the inset each one feeds.
zooms <- tibble::tribble(
  ~zoom, ~correlation_celltype1, ~correlation_celltype2,
  "nw", -0.8, 0.8,
  "ne", 0.8, 0.8,
  "sw", -0.8, -0.8,
  "se", 0, 0
)

shown_methods <- c("lsei", "NNLS", "Newton-Raphson", "L-BFGS-B", "Marquardt-Levenberg")
method_short <- c(
  "lsei" = "lsei", "NNLS" = "NNLS", "Newton-Raphson" = "NR",
  "L-BFGS-B" = "L-BFGS-B", "Marquardt-Levenberg" = "ML"
)
# Forest rows: the intervals to read (LR inversion, bootstrap) and the Wald
# and ILR diagnostics of the solvers. Labels are marquee text: the interval
# method in its .ci_palette colour, the solver in its .base_method_palette one.
forest_rows <- tibble::tribble(
  ~algorithm, ~ci_method, ~ci_name,
  "Newton-Raphson", "profile", "LR inversion",
  "Newton-Raphson", "bootstrap", "bootstrap",
  "Newton-Raphson", "wald", "Wald",
  "L-BFGS-B", "wald", "Wald",
  "L-BFGS-B", "ilr", "ILR",
  "Marquardt-Levenberg", "wald", "Wald"
)
forest_rows$colour <- unname(.ci_palette[ifelse(
  forest_rows$ci_method == "profile", "LR inversion, known scales", .ci_labels[forest_rows$ci_method]
)])
forest_rows$label <- sprintf(
  "{%s %s} \u00b7 {%s %s}", forest_rows$colour, forest_rows$ci_name,
  .base_method_palette[forest_rows$algorithm], method_short[forest_rows$algorithm]
)
stopifnot(!anyNA(forest_rows$colour), !anyDuplicated(forest_rows$label))
# marquee label of a solver short name, in its method colour
method_label <- function(short) {
  sprintf("{%s %s}", .base_method_palette[names(method_short)[match(short, method_short)]], short)
}
# One border colour per zoomed covariance configuration, shared with the TikZ
# zoom links (colorspace "Dark 3"; keep in step with zoomnw..zoomse in the .tex).
zoom_colours <- c(nw = "#E16A86", ne = "#909800", sw = "#00AD9A", se = "#9183E6")
x_range <- c(-0.25, 1.25) # the simplex [0, 1] is the white band; arrows: bound cut

simplex_band <- function() {
  list(
    ggplot2::annotate("rect", xmin = -Inf, xmax = 0, ymin = -Inf, ymax = Inf, fill = "grey93"),
    ggplot2::annotate("rect", xmin = 1, xmax = Inf, ymin = -Inf, ymax = Inf, fill = "grey93")
  )
}

# --- b, c: heatmap, colour bar, densities, forest + dots ------------------------

densities <- .data_gene_densities(benchmark, layout, figure = "fig05")

for (row in names(rows)) {
  page <- paste("small centroid gap", rows[[row]], sep = " / ")
  heat <- rmse[rmse$algorithm == "L-BFGS-B" & rmse$proportions == rows[[row]], ]
  limits <- range(heat$rmse)
  fill_scale <- colorspace::scale_fill_continuous_sequential(
    palette = "Plasma", rev = FALSE, limits = limits
  )
  panel_heat <- ggplot(heat, aes(correlation_celltype1, correlation_celltype2, fill = rmse)) +
    geom_tile(width = 0.2, height = 0.2, colour = "white", linewidth = 0.25) +
    fill_scale +
    coord_equal(xlim = c(-0.9, 0.9), ylim = c(-0.9, 0.9), expand = FALSE) +
    theme_void() +
    theme(legend.position = "none", plot.margin = margin(0, 0, 0, 0))
  save_panel(panel_heat, paste0(row, "_heat"), 36, 36)

  bar <- tibble::tibble(x = seq(limits[[1L]], limits[[2L]], length.out = 200L))
  panel_bar <- ggplot(bar, aes(x, 1, fill = x)) +
    geom_raster() +
    fill_scale +
    scale_x_continuous(
      breaks = scales::breaks_pretty(3L), labels = scales::label_number(accuracy = 0.01),
      expand = c(0, 0)
    ) +
    scale_y_continuous(expand = c(0, 0)) +
    labs(x = NULL, y = NULL) +
    theme_slide() +
    theme(
      axis.text.y = element_blank(), panel.grid.major = element_blank(),
      axis.ticks.x = element_line(colour = colour_ink, linewidth = 0.25),
      axis.ticks.length.x = unit(0.8, "mm"),
      plot.margin = margin(0.5, 2.5, 0.5, 2.5, "mm")
    )
  save_panel(panel_bar, paste0(row, "_heatbar"), 30, 6.5)

  ids <- dplyr::inner_join(layout[layout$page == page, ], zooms, by = c("correlation_celltype1", "correlation_celltype2"))
  dens <- densities$densities[densities$densities$layer == "purified" & densities$densities$ID %in% ids$ID, ]
  types <- densities$types[densities$types$ID %in% ids$ID, ]
  dens_limits <- c(0, max(dens$density))
  for (k in seq_len(nrow(ids))) {
    id <- ids$ID[[k]]
    panel_dens <- ggplot(dens[dens$ID == id, ], aes(gene_1, gene_2)) +
      geom_raster(aes(fill = density), interpolate = TRUE) +
      geom_path(
        data = types[types$ID == id, ],
        aes(gene_1, gene_2, colour = cell_type, linetype = cell_type, group = cell_type),
        linewidth = 0.45
      ) +
      geom_point(
        data = dplyr::distinct(types[types$ID == id, ], cell_type, centre_1, centre_2),
        aes(centre_1, centre_2, colour = cell_type, shape = cell_type), size = 0.9
      ) +
      scale_fill_viridis_c(limits = dens_limits) +
      scale_colour_manual(values = .celltype_palette) +
      scale_linetype_manual(values = c("Cell type 1" = "solid", "Cell type 2" = "22")) +
      scale_shape_manual(values = c("Cell type 1" = 16, "Cell type 2" = 17)) +
      coord_equal(expand = FALSE) +
      theme_void() +
      theme(legend.position = "none", plot.margin = margin(0, 0, 0, 0))
    save_panel(panel_dens, paste0(row, "_dens_", ids$zoom[[k]]), 24, 24)
  }

  # Interval forest over the Monte Carlo law of p_1 hat, one scenario.
  intervals <- benchmark$intervals[
    benchmark$intervals$ID %in% ids$ID & benchmark$intervals$parameter == "celltype_1",
  ] |>
    dplyr::inner_join(forest_rows, by = c("algorithm", "ci_method"))
  for (k in seq_len(nrow(ids))) {
    id <- ids$ID[[k]]
    p1_star <- ids$p1_star[[k]]
    ci <- intervals[intervals$ID == id, ]
    ci$label <- factor(ci$label, rev(forest_rows$label))
    ci$bias <- ci$mean_estimate - ci$mean_truth
    ci$lo <- pmax(ci$mean_lower, x_range[[1L]])
    ci$hi <- pmin(ci$mean_upper, x_range[[2L]])
    cut_arrow <- grid::arrow(length = unit(0.9, "mm"), type = "closed")
    forest <- ggplot(ci, aes(y = label, colour = colour)) +
      simplex_band() +
      geom_vline(xintercept = p1_star, linetype = "22", linewidth = 0.3, colour = colour_ink) +
      geom_segment(aes(x = lo, xend = hi, yend = label), linewidth = 0.6) +
      geom_segment(
        data = ci[ci$mean_lower < x_range[[1L]], ],
        aes(x = mean_estimate, xend = lo, yend = label), linewidth = 0.6, arrow = cut_arrow
      ) +
      geom_segment(
        data = ci[ci$mean_upper > x_range[[2L]], ],
        aes(x = mean_estimate, xend = hi, yend = label), linewidth = 0.6, arrow = cut_arrow
      ) +
      geom_point(aes(x = mean_estimate), size = 0.9) +
      # bias of the point estimate, mean p_1 hat - p_1*, right of the panel
      geom_text(
        aes(x = x_range[[2L]], label = sprintf("%+.3f", bias)),
        hjust = -0.15, size = 6 / .pt, family = font_family, colour = colour_ink
      ) +
      annotate(
        "text", x = x_range[[2L]], y = Inf, label = "bias", hjust = -0.6, vjust = -0.3,
        size = 6 / .pt, family = font_family, colour = colour_ink, fontface = "italic"
      ) +
      scale_colour_identity() +
      scale_x_continuous(expand = c(0, 0)) +
      scale_y_discrete(expand = expansion(add = c(0.6, 1.1))) +
      coord_cartesian(xlim = x_range, clip = "off") +
      labs(x = NULL, y = NULL) +
      theme_slide(6) +
      theme(
        axis.text.x = element_blank(), panel.grid.major = element_blank(),
        axis.text.y = marquee::element_marquee(
          family = font_family, size = 6, colour = colour_ink, margin = margin(0, 0.8, 0, 0, "mm")
        )
      )
    est <- opt[opt$ID == id & opt$algorithm %in% shown_methods, ]
    est$method <- factor(method_short[est$algorithm], rev(method_short))
    dots <- ggplot(est, aes(celltype_1, method, fill = algorithm, colour = algorithm)) +
      simplex_band() +
      geom_vline(xintercept = p1_star, linetype = "22", linewidth = 0.3, colour = colour_ink) +
      ggdist::stat_dots(
        quantiles = 50L, side = "top", scale = 0.95, linewidth = 0,
        binwidth = unit(1.1, "mm"), overflow = "compress"
      ) +
      scale_fill_manual(values = .base_method_palette) +
      scale_colour_manual(values = .base_method_palette) +
      scale_x_continuous(breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1")) +
      scale_y_discrete(labels = method_label) +
      coord_cartesian(xlim = x_range, expand = FALSE) +
      labs(x = expression(hat(p)[1]), y = NULL) +
      theme_slide(6) +
      theme(
        panel.grid.major.y = element_blank(),
        axis.text.y = marquee::element_marquee(
          family = font_family, size = 6, colour = colour_ink, margin = margin(0, 0.8, 0, 0, "mm")
        ),
        axis.title.x = element_text(size = 6, margin = margin(0, 0, 0, 0))
      )
    no_fill <- theme(plot.background = element_rect(fill = NA, colour = NA))
    panel <- patchwork::wrap_plots(forest, dots, ncol = 1L, heights = c(1.25, 1)) +
      patchwork::plot_annotation(theme = no_fill) &
      theme(plot.margin = margin(1.6, 7, 0.3, 0.3, "mm"))
    save_panel(panel, paste0(row, "_pan_", ids$zoom[[k]]), 62, 44)
  }

  cat(sprintf(
    "%s: median L-BFGS-B RMSE %.3f, range [%.3f, %.3f]; LR-inversion coverage at the corners: %s\n",
    page, stats::median(heat$rmse), limits[[1L]], limits[[2L]],
    paste(sprintf("%.2f", intervals$coverage[intervals$ci_method == "profile"]), collapse = ", ")
  ))
}

# --- d, e: L-BFGS-B against lsei on the same bulks ---------------------------------

ratio <- rmse[rmse$algorithm == "L-BFGS-B", ] |>
  dplyr::left_join(
    rmse[rmse$algorithm == "lsei", c("ID", "rmse")] |> dplyr::rename(rmse_lsei = "rmse"),
    by = "ID"
  ) |>
  dplyr::mutate(
    log2_ratio = log2(.data$rmse / .data$rmse_lsei),
    composition = factor(.data$proportions, levels(layout$proportions), c("balanced", "moderately unbalanced", "highly unbalanced"))
  )
bound <- max(abs(ratio$log2_ratio))
panel_d1 <- ggplot(ratio, aes(correlation_celltype1, correlation_celltype2)) +
  geom_tile(aes(fill = log2_ratio), width = 0.2, height = 0.2, colour = "white", linewidth = 0.2) +
  geom_contour(aes(z = overlap), bins = 5L, colour = "grey35", linewidth = 0.25) +
  facet_wrap(~composition, nrow = 1L, labeller = as_labeller(function(x) sub(" unbalanced", "\nunbalanced", x))) +
  colorspace::scale_fill_continuous_diverging(
    palette = "Blue-Red 3", limits = c(-bound, bound),
    name = "log2\nratio",
    guide = guide_colourbar(barheight = unit(20, "mm"), barwidth = unit(2, "mm"))
  ) +
  scale_x_continuous(breaks = c(-0.8, 0, 0.8)) +
  scale_y_continuous(breaks = c(-0.8, 0, 0.8)) +
  coord_equal(expand = FALSE) +
  labs(x = expression("Correlation, cell type 1 " * (rho[1])), y = expression(rho[2])) +
  theme_slide() +
  theme(legend.position = "right", panel.grid.major = element_blank(), panel.spacing.x = unit(2.5, "mm"))
save_panel(panel_d1, "d1_ratio", 100, 40)

composition_colours <- c("balanced" = "grey60", "moderately unbalanced" = "grey40", "highly unbalanced" = colour_mark)
two_lines <- function(x) sub(" unbalanced", "\nunbalanced", x)
contrast <- ratio |>
  # round: |rho_1 - rho_2| carries floating-point noise (0.4 vs 0.4000001)
  dplyr::mutate(contrast = round(.data$covariance_contrast, 1)) |>
  dplyr::summarise(
    log2_ratio = stats::median(.data$log2_ratio), overlap = stats::median(.data$overlap),
    .by = c("composition", "contrast")
  ) |>
  dplyr::arrange(.data$contrast)
ends <- contrast[contrast$contrast == max(contrast$contrast), ]
e_limits <- range(ratio$log2_ratio) # e1 and e2 share the y scale (#47)
panel_e1 <- ggplot(contrast, aes(contrast, log2_ratio, colour = composition)) +
  geom_hline(yintercept = 0, linetype = "22", linewidth = 0.3, colour = colour_ink) +
  geom_line(linewidth = 0.6) +
  geom_point(size = 0.8) +
  geom_text(
    data = ends, aes(label = two_lines(composition)),
    hjust = 0, nudge_x = 0.06, size = pt / .pt, family = font_family, lineheight = 0.85
  ) +
  scale_colour_manual(values = composition_colours) +
  scale_x_continuous(breaks = seq(0, 1.6, 0.4)) +
  coord_cartesian(ylim = e_limits, clip = "off") +
  labs(x = expression("Covariance contrast " * group("|", rho[1] - rho[2], "|")), y = "median log2 RMSE ratio") +
  theme_slide() +
  theme(plot.margin = margin(1, 15, 1, 1, "mm"))
save_panel(panel_e1, "e1_contrast", 53, 40)

# e2: one point per (rho_1, rho_2) pair; the loess line per composition guides
# the eye, the points carry the data.
e2_lines <- ratio |>
  dplyr::mutate(log_overlap = log10(.data$overlap)) |>
  dplyr::group_by(.data$composition) |>
  dplyr::group_modify(function(d, key) {
    fit <- stats::loess(log2_ratio ~ log_overlap, data = d, span = 0.9)
    grid <- seq(min(d$log_overlap), max(d$log_overlap), length.out = 60L)
    tibble::tibble(overlap = 10^grid, log2_ratio = stats::predict(fit, data.frame(log_overlap = grid)))
  }) |>
  dplyr::ungroup()
# labels at the line ends, pushed apart vertically so they do not overlap
e2_ends <- e2_lines |>
  dplyr::slice_max(.data$overlap, by = "composition") |>
  dplyr::arrange(.data$log2_ratio) |>
  dplyr::mutate(overlap = 1.25 * max(ratio$overlap)) # right of every point
for (i in seq_len(nrow(e2_ends))[-1L]) {
  e2_ends$log2_ratio[[i]] <- max(e2_ends$log2_ratio[[i]], e2_ends$log2_ratio[[i - 1L]] + 0.13)
}
e2_ends$log2_ratio <- e2_ends$log2_ratio - max(0, max(e2_ends$log2_ratio) - max(ratio$log2_ratio))
panel_e2 <- ggplot(ratio, aes(overlap, log2_ratio, colour = composition)) +
  geom_hline(yintercept = 0, linetype = "22", linewidth = 0.3, colour = colour_ink) +
  geom_point(size = 0.55, alpha = 0.55, stroke = 0) +
  geom_line(data = e2_lines, linewidth = 0.6) +
  geom_text(
    data = e2_ends, aes(label = two_lines(composition)),
    hjust = 0, size = pt / .pt, family = font_family, lineheight = 0.85
  ) +
  scale_colour_manual(values = composition_colours) +
  scale_x_log10(labels = scales::label_log()) +
  coord_cartesian(ylim = e_limits, clip = "off") +
  labs(x = "MixSim overlap (log scale)", y = "log2 RMSE ratio") +
  theme_slide() +
  theme(plot.margin = margin(1, 15, 1, 1, "mm"))
save_panel(panel_e2, "e2_overlap", 53, 40)

# Rejected variant for the roast record: e1 with the median overlap on a
# second y axis (dual axis, caveat #05). Not placed on the page.
k <- diff(range(contrast$log2_ratio)) / diff(range(log10(contrast$overlap)))
b0 <- min(contrast$log2_ratio) - k * min(log10(contrast$overlap))
panel_e_dual <- ggplot(contrast, aes(contrast, colour = composition)) +
  geom_line(aes(y = log2_ratio), linewidth = 0.6) +
  geom_line(aes(y = b0 + k * log10(overlap)), linewidth = 0.4, linetype = "22") +
  scale_colour_manual(values = composition_colours) +
  scale_y_continuous(
    name = "median log2 RMSE ratio (solid)",
    sec.axis = sec_axis(~ 10^((. - b0) / k), name = "median MixSim overlap (dashed)", labels = scales::label_log())
  ) +
  labs(x = expression(group("|", rho[1] - rho[2], "|"))) +
  theme_slide() +
  theme(legend.position = "bottom")
save_panel(panel_e_dual, "e_dual_rejected", 70, 45)

hi <- ratio[ratio$proportions == "highly unbalanced", ]
cat(sprintf(
  "highly unbalanced, L-BFGS-B / lsei RMSE ratio: [%.2f, %.2f], gain > 5%% in %.0f%% of scenarios\n",
  min(2^hi$log2_ratio), max(2^hi$log2_ratio), 100 * mean(2^hi$log2_ratio < 0.95)
))
