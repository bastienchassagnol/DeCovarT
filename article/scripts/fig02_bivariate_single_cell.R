#!/usr/bin/env Rscript
# Figure 2 of article/main_layout.tex: the bivariate toy on the single-cell
# law (vignettes/R1-bivariate-single-cell.qmd). This script draws the ggplot2
# glyphs only; the layout, the pipeline and the coloured zoom links are drawn
# by article/scripts/fig02_bivariate_single_cell.tex.
#
#   b_*, c_*   small centroid separation, balanced (b) and moderately
#              unbalanced (c):
#     heat     L-BFGS-B RMSE of p_1 on the (rho_1, rho_2) grid, panel only
#              (axes drawn in TikZ), colour limits shared by b and c
#     heatbar  its colour bar
#     dens_*   per-cell density sum_j p_j N(mu_j, R_j) at four tiles, with
#              the 95 % ellipses of the two types (clipped to a circle in TikZ)
#     pan_*    50 quantile dots of p_1 hat for lsei, NR and L-BFGS-B (top)
#              and the three L-BFGS-B intervals (bottom: LR inversion,
#              bootstrap, Wald, by increasing width), one scenario
#   d_i..d_iv  small separation, L-BFGS-B, p_1* = 0.5 and 0.85, one point
#              per (rho_1, rho_2) pair: RMSE against rho_1 (i) and the
#              MixSim overlap (ii), LR-inversion width against the
#              information with the iso-rho_1 paths (iii), RMSE against the
#              Cramer-Rao SD (iv)
#   d_key      the composition key
#
# Two steps, both run by default (step=data,draw; panel_data.R):
#   data  reads output/fig02_bivariate_single_cell/
#         fig02_bivariate_single_cell_benchmark.rds (DVC, written by
#         scripts/fig02_bivariate_single_cell.R, N = 2000 bulks per scenario;
#         benchmark=<path> for another file, dev=yes to accept a smaller run)
#         and writes article/figs/fig02_bivariate_single_cell/data/<table>.csv:
#         scenarios  one row per scenario at the small separation: design,
#                    MixSim overlap, Fisher information, RMSE of L-BFGS-B, mean
#                    width and coverage of the LR interval
#         estimates  p_1 hat of every bulk at the eight zoomed scenarios
#         intervals  mean 95 % intervals at the same scenarios
#         density    per-cell density on a grid; ellipses: its 95 % ellipses
#   draw  reads these tables only (Git)
#
# Build, from the DeCovarT repository root:
#   Rscript --no-save --no-restore article/scripts/fig02_bivariate_single_cell.R
#   cd article/scripts && latexmk -lualatex -outdir=../figs fig02_bivariate_single_cell.tex
#   latexmk -c -outdir=../figs fig02_bivariate_single_cell.tex
#   cd ../figs && pdftocairo -svg fig02_bivariate_single_cell.pdf fig02_bivariate_single_cell.svg

library(ggplot2)
source(file.path("scripts", "visualisation", "load_visualisation.R"))
source(file.path("article", "scripts", "panel_data.R"))

steps <- arg_value("step", c("data", "draw"))
out_dir <- file.path("article", "figs", "fig02_bivariate_single_cell")
data_dir <- file.path(out_dir, "data")
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)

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
      panel.grid.major = ggplot2::element_line(
        colour = colour_grid,
        linewidth = 0.25
      ),
      axis.title = ggplot2::element_text(colour = colour_ink, size = base_size),
      axis.text = ggplot2::element_text(colour = colour_ink, size = base_size),
      strip.text = ggplot2::element_text(
        face = "bold",
        colour = colour_ink,
        size = base_size,
        margin = ggplot2::margin(0, 0, 1, 0)
      ),
      legend.position = "none",
      plot.margin = ggplot2::margin(1, 1, 1, 1),
      plot.background = ggplot2::element_rect(fill = NA, colour = NA),
      panel.background = ggplot2::element_rect(fill = NA, colour = NA)
    )
}

save_panel <- function(plot, name, width_mm, height_mm) {
  save_svg_pdf(plot, name, width_mm, height_mm, dir = out_dir)
}

# --- Design of the figure -----------------------------------------------------

rows <- c(b = "balanced", c = "moderately unbalanced")

# Zoomed tiles and the corner of the inset each one feeds.
zooms <- tibble::tribble(
  ~zoom , ~correlation_celltype1 , ~correlation_celltype2 ,
  "nw"  , -0.8                   ,  0.8                   ,
  "ne"  ,  0.8                   ,  0.8                   ,
  "sw"  , -0.8                   , -0.8                   ,
  "se"  ,  0                     ,  0
)

shown_methods <- c("lsei", "Newton-Raphson", "L-BFGS-B")
method_short <- c(
  "lsei" = "lsei",
  "Newton-Raphson" = "NR",
  "L-BFGS-B" = "L-BFGS-B"
)
# Forest rows: three intervals of the L-BFGS-B fit. The benchmark ran LR
# inversion and the bootstrap with the Newton-Raphson fit only; both solvers
# reach the same maximiser (checked below), so those rows are reused as is.
forest_rows <- tibble::tribble(
  ~source_algorithm , ~ci_method  , ~ci_name       ,
  "Newton-Raphson"  , "profile"   , "LR inversion" ,
  "Newton-Raphson"  , "bootstrap" , "bootstrap"    ,
  "L-BFGS-B"        , "wald"      , "Wald"
)
# yellow to red by increasing mean width (the row order)
forest_rows$colour <- colorspace::sequential_hcl(
  7L,
  palette = "YlOrRd",
  rev = TRUE
)[c(3L, 5L, 6L)]
forest_rows$label <- sprintf(
  "{%s %s}",
  colorspace::darken(forest_rows$colour, 0.3),
  forest_rows$ci_name
) # marquee, interval colour darkened for text contrast
stopifnot(!anyNA(forest_rows$colour), !anyDuplicated(forest_rows$label))
# marquee label of a solver short name, in its method colour
method_label <- function(short) {
  sprintf(
    "{%s %s}",
    .base_method_palette[names(method_short)[match(short, method_short)]],
    short
  )
}
# One border colour per zoomed covariance configuration, shared with the TikZ
# zoom links (colorspace "Dark 3"; keep in step with zoomnw..zoomse in the .tex).
zoom_colours <- c(
  nw = "#E16A86",
  ne = "#909800",
  sw = "#00AD9A",
  se = "#9183E6"
)
x_range <- c(-0.25, 1.25) # arrows: interval cut at the panel edge

# --- data: the tables of the panels --------------------------------------------

if ("data" %in% steps) {
  benchmark_file <- arg_value(
    "benchmark",
    file.path(
      "output",
      "fig02_bivariate_single_cell",
      "fig02_bivariate_single_cell_benchmark.rds"
    )
  )
  benchmark <- readRDS(benchmark_file)
  if (
    !all(c("correlation_celltype1", "centroids") %in% names(benchmark$config))
  ) {
    stop(benchmark_file, " is not the bivariate single-cell benchmark.")
  }
  if (benchmark$meta$n_replicates < 2000L && arg_value("dev", "no") != "yes") {
    stop(
      "Only ",
      benchmark$meta$n_replicates,
      " bulks per scenario; dev=yes for a draft."
    )
  }
  layout <- .scenario_layout(benchmark$config, "fig05")
  layout$p1_star <- vapply(
    benchmark$theta_true[layout$ID],
    function(th) th$p[[1L]],
    numeric(1)
  )
  small <- layout[layout$centroids == "small_CLD", ]
  opt <- benchmark$optimisation[
    benchmark$optimisation$ID %in%
      small$ID &
      benchmark$optimisation$algorithm %in% shown_methods,
    c("ID", "sample_id", "algorithm", "celltype_1")
  ]
  # RMSE of p_1, as scripts/fig02_bivariate_single_cell_summary_numbers.R
  rmse <- opt[opt$algorithm == "L-BFGS-B", ] |>
    dplyr::left_join(small[c("ID", "p1_star")], by = "ID") |>
    dplyr::summarise(
      rmse = sqrt(mean((.data$celltype_1 - .data$p1_star)^2, na.rm = TRUE)),
      .by = "ID"
    )
  p1 <- benchmark$intervals[benchmark$intervals$parameter == "celltype_1", ]
  lr <- p1[
    p1$algorithm == "Newton-Raphson" & p1$ci_method == "profile",
    c("ID", "mean_width", "coverage")
  ]
  design <- c(
    "ID",
    "proportions",
    "p1_star",
    "correlation_celltype1",
    "correlation_celltype2",
    "overlap",
    "fisher_mean_sc",
    "fisher_cov_sc"
  )
  scenarios <- small[design] |>
    dplyr::left_join(rmse, by = "ID") |>
    dplyr::left_join(lr, by = "ID")
  write_table(scenarios, "scenarios")

  zoomed <- scenarios[scenarios$proportions %in% rows, ] |>
    dplyr::inner_join(
      zooms,
      by = c("correlation_celltype1", "correlation_celltype2")
    )
  stopifnot(nrow(zoomed) == length(rows) * nrow(zooms))
  write_table(opt[opt$ID %in% zoomed$ID, ], "estimates", digits = 5)
  write_table(
    p1[
      p1$ID %in% zoomed$ID,
      c(
        "ID",
        "algorithm",
        "ci_method",
        "mean_estimate",
        "mean_lower",
        "mean_upper",
        "coverage"
      )
    ],
    "intervals"
  )
  densities <- .data_gene_densities(benchmark, layout, figure = "fig05")
  density <- densities$densities[
    densities$densities$layer == "purified" &
      densities$densities$ID %in% zoomed$ID,
    c("ID", "gene_1", "gene_2", "density")
  ]
  # Far tails: the same colour as zero.
  density$density[density$density < 1e-6 * max(density$density)] <- 0
  density$density <- signif(density$density, 4)
  # The grid stays regular: geom_raster() needs equal steps.
  density[c("gene_1", "gene_2")] <- round(density[c("gene_1", "gene_2")], 9)
  write_table(density, "density")
  write_table(
    densities$types[
      densities$types$ID %in% zoomed$ID,
      c("ID", "cell_type", "gene_1", "gene_2", "centre_1", "centre_2")
    ],
    "ellipses",
    digits = 5
  )
  rm(benchmark, densities)
}
if (!"draw" %in% steps) {
  quit("no")
}

# --- draw ----------------------------------------------------------------------

scenarios <- read_table("scenarios")
composition_levels <- c(
  "balanced",
  "moderately unbalanced",
  "highly unbalanced"
)
stopifnot(scenarios$proportions %in% composition_levels)
estimates <- read_table("estimates")
interval_table <- read_table("intervals")
density_table <- read_table("density")
ellipses <- read_table("ellipses")

# --- b, c: heatmap, colour bar, densities, forest + dots ------------------------

# one RMSE colour scale for both heatmaps (b and c)
limits <- range(scenarios$rmse[scenarios$proportions %in% rows])
for (row in names(rows)) {
  page <- paste("small centroid gap", rows[[row]], sep = " / ")
  heat <- scenarios[scenarios$proportions == rows[[row]], ]
  fill_scale <- colorspace::scale_fill_continuous_sequential(
    palette = "Plasma",
    rev = FALSE,
    limits = limits
  )
  panel_heat <- ggplot(
    heat,
    aes(correlation_celltype1, correlation_celltype2, fill = rmse)
  ) +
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
      breaks = scales::breaks_pretty(3L),
      labels = scales::label_number(accuracy = 0.01),
      expand = c(0, 0)
    ) +
    scale_y_continuous(expand = c(0, 0)) +
    labs(x = NULL, y = NULL) +
    theme_slide() +
    theme(
      axis.text.y = element_blank(),
      panel.grid.major = element_blank(),
      axis.ticks.x = element_line(colour = colour_ink, linewidth = 0.25),
      axis.ticks.length.x = unit(0.8, "mm"),
      plot.margin = margin(0.5, 2.5, 0.5, 2.5, "mm")
    )
  save_panel(panel_bar, paste0(row, "_heatbar"), 30, 6.5)

  ids <- dplyr::inner_join(
    heat,
    zooms,
    by = c("correlation_celltype1", "correlation_celltype2")
  )
  dens <- density_table[density_table$ID %in% ids$ID, ]
  types <- ellipses[ellipses$ID %in% ids$ID, ]
  dens_limits <- c(0, max(dens$density))
  for (k in seq_len(nrow(ids))) {
    id <- ids$ID[[k]]
    panel_dens <- ggplot(dens[dens$ID == id, ], aes(gene_1, gene_2)) +
      geom_raster(aes(fill = density), interpolate = TRUE) +
      geom_path(
        data = types[types$ID == id, ],
        aes(
          gene_1,
          gene_2,
          colour = cell_type,
          linetype = cell_type,
          group = cell_type
        ),
        linewidth = 0.45
      ) +
      geom_point(
        data = dplyr::distinct(
          types[types$ID == id, ],
          cell_type,
          centre_1,
          centre_2
        ),
        aes(centre_1, centre_2, colour = cell_type, shape = cell_type),
        size = 0.9
      ) +
      scale_fill_viridis_c(limits = dens_limits) +
      scale_colour_manual(values = .celltype_palette) +
      scale_linetype_manual(
        values = c("Cell type 1" = "solid", "Cell type 2" = "22")
      ) +
      scale_shape_manual(values = c("Cell type 1" = 16, "Cell type 2" = 17)) +
      coord_equal(expand = FALSE) +
      theme_void() +
      theme(legend.position = "none", plot.margin = margin(0, 0, 0, 0))
    save_panel(panel_dens, paste0(row, "_dens_", ids$zoom[[k]]), 24, 24)
  }

  # L-BFGS-B intervals, one scenario (LR inversion and bootstrap from the NR
  # fit at the same maximiser, see forest_rows).
  # Paired per bulk: the median |difference| tests the shared maximiser; the
  # mean gap and the share of bulks apart by > 0.01 are printed (local maxima).
  solver_gap <- estimates[
    estimates$ID %in% ids$ID & estimates$algorithm != "lsei",
  ] |>
    tidyr::pivot_wider(names_from = "algorithm", values_from = "celltype_1") |>
    dplyr::mutate(d = .data[["L-BFGS-B"]] - .data[["Newton-Raphson"]]) |>
    dplyr::summarise(
      median_abs = stats::median(abs(.data$d)),
      mean_gap = mean(.data$d),
      apart = mean(abs(.data$d) > 0.01),
      .by = "ID"
    )
  cat(sprintf(
    "%s, L-BFGS-B - NR per bulk at the zoomed tiles: median |d| <= %.1e, mean gap in [%.4f, %.4f], bulks apart by > 0.01: up to %.1f%%\n",
    rows[[row]],
    max(solver_gap$median_abs),
    min(solver_gap$mean_gap),
    max(solver_gap$mean_gap),
    100 * max(solver_gap$apart)
  ))
  if (any(solver_gap$median_abs > 0.01)) {
    stop(
      "NR and L-BFGS-B reach different maximisers; the NR intervals cannot stand for L-BFGS-B."
    )
  }
  intervals <- interval_table[interval_table$ID %in% ids$ID, ] |>
    dplyr::inner_join(
      forest_rows,
      by = c(algorithm = "source_algorithm", "ci_method")
    )
  stopifnot(all(table(intervals$ID) == nrow(forest_rows)))
  for (k in seq_len(nrow(ids))) {
    id <- ids$ID[[k]]
    p1_star <- ids$p1_star[[k]]
    true_line <- geom_vline(
      xintercept = p1_star,
      linetype = "22",
      linewidth = 0.35,
      colour = colour_ink
    )
    est <- estimates[estimates$ID == id, ]
    est$method <- factor(method_short[est$algorithm], rev(method_short))
    dots <- ggplot(est, aes(celltype_1, method, fill = algorithm)) +
      true_line +
      ggdist::stat_dots(
        quantiles = 50L,
        side = "top",
        scale = 0.95,
        linewidth = 0.15,
        colour = "white",
        binwidth = unit(0.85, "mm"),
        overflow = "compress"
      ) +
      # the value to reach, named above the dots in the colour of its line
      annotate(
        "text",
        x = p1_star,
        y = Inf,
        label = "p[1]^'*'",
        parse = TRUE,
        vjust = -0.15,
        size = 6.5 / .pt,
        family = font_family,
        colour = colour_ink
      ) +
      scale_fill_manual(values = .base_method_palette) +
      scale_x_continuous(expand = c(0, 0)) +
      scale_y_discrete(labels = method_label) +
      coord_cartesian(xlim = x_range, expand = FALSE, clip = "off") +
      labs(x = NULL, y = NULL) +
      theme_slide(6) +
      theme(
        axis.text.x = element_blank(),
        panel.grid.major = element_blank(),
        axis.text.y = marquee::element_marquee(
          family = font_family,
          size = 6,
          colour = colour_ink,
          margin = margin(0, 0.8, 0, 0, "mm")
        )
      )
    ci <- intervals[intervals$ID == id, ]
    ci$label <- factor(ci$label, rev(forest_rows$label))
    ci$lo <- pmax(ci$mean_lower, x_range[[1L]])
    ci$hi <- pmin(ci$mean_upper, x_range[[2L]])
    cut_arrow <- grid::arrow(length = unit(0.9, "mm"), type = "closed")
    forest <- ggplot(ci, aes(y = label, colour = colour)) +
      true_line +
      geom_segment(
        data = ci[ci$mean_lower < x_range[[1L]], ],
        aes(x = mean_estimate, xend = lo, yend = label),
        linewidth = 0.6,
        arrow = cut_arrow
      ) +
      geom_segment(
        data = ci[ci$mean_upper > x_range[[2L]], ],
        aes(x = mean_estimate, xend = hi, yend = label),
        linewidth = 0.6,
        arrow = cut_arrow
      ) +
      # shortcut: only the 95% bounds are stored; nest a 50% interval (.width) once the benchmark saves it
      ggdist::geom_pointinterval(
        aes(x = mean_estimate, xmin = lo, xmax = hi),
        linewidth = 0.6,
        point_size = 1.5,
        shape = 21,
        stroke = 0.5,
        point_fill = "white",
        point_colour = colour_ink
      ) +
      scale_colour_identity() +
      scale_fill_identity() +
      scale_x_continuous(
        breaks = c(0, 0.5, 1),
        labels = c("0", "0.5", "1"),
        expand = c(0, 0)
      ) +
      scale_y_discrete(expand = expansion(add = c(0.6, 0.9))) +
      coord_cartesian(xlim = x_range, clip = "off") +
      labs(x = expression(hat(p)[1] * ", L-BFGS-B intervals"), y = NULL) +
      theme_slide(6) +
      theme(
        panel.grid.major = element_blank(),
        axis.line.x = element_line(colour = colour_ink, linewidth = 0.25),
        axis.ticks.x = element_line(colour = colour_ink, linewidth = 0.25),
        axis.ticks.length.x = unit(0.6, "mm"),
        axis.text.y = marquee::element_marquee(
          family = font_family,
          size = 6,
          colour = colour_ink,
          margin = margin(0, 0.8, 0, 0, "mm")
        ),
        axis.title.x = element_text(size = 6, margin = margin(0, 0, 0, 0))
      )
    no_fill <- theme(plot.background = element_rect(fill = NA, colour = NA))
    panel <- patchwork::wrap_plots(
      dots,
      forest,
      ncol = 1L,
      heights = c(1.6, 1)
    ) +
      patchwork::plot_annotation(theme = no_fill) &
      theme(plot.margin = margin(2.8, 1, 0.3, 0.3, "mm"))
    save_panel(panel, paste0(row, "_pan_", ids$zoom[[k]]), 62, 47)
  }

  cat(sprintf(
    "%s: median L-BFGS-B RMSE %.3f, range [%.3f, %.3f]; LR-inversion coverage at the corners: %s\n",
    page,
    stats::median(heat$rmse),
    limits[[1L]],
    limits[[2L]],
    paste(
      sprintf("%.2f", intervals$coverage[intervals$ci_method == "profile"]),
      collapse = ", "
    )
  ))
}

# --- d: error and width against scenario descriptors, small separation ------

geo_all <- scenarios |>
  dplyr::mutate(
    composition = factor(.data$proportions, composition_levels),
    fisher_total = .data$fisher_mean_sc + .data$fisher_cov_sc,
    cr_sd = 1 / sqrt(.data$fisher_total)
  )
# The config columns match the closed form of the vignette (d = (-2, 2)).
rho_bar <- geo_all$p1_star *
  geo_all$correlation_celltype1 +
  (1 - geo_all$p1_star) * geo_all$correlation_celltype2
closed_mean <- 8 / (1 - rho_bar)
closed_cov <- 0.5 *
  (geo_all$correlation_celltype1 - geo_all$correlation_celltype2)^2 *
  ((1 + rho_bar)^-2 + (1 - rho_bar)^-2)
stopifnot(
  nrow(geo_all) == 243L,
  all(abs(closed_mean - geo_all$fisher_mean_sc) <= 1e-6 * geo_all$fisher_total),
  all(abs(closed_cov - geo_all$fisher_cov_sc) <= 1e-6 * geo_all$fisher_total)
)
# p_1* = 0.99 is left out: it sits 0.01 from the bound, so the Gaussian limit
# N(p_1*, 1 / I) puts about half its mass above 1 (ledger V59d).
geo <- droplevels(geo_all[geo_all$proportions != "highly unbalanced", ])
stopifnot(nrow(geo) == 162L, !anyNA(geo$mean_width))

composition_label <- c(
  "balanced" = "p[1]^'*' == 0.5",
  "moderately unbalanced" = "p[1]^'*' == 0.85"
)
composition_colour <- c(
  "balanced" = "#6A3D9A",
  "moderately unbalanced" = "#8C510A"
)
composition_shape <- c("balanced" = 16, "moderately unbalanced" = 17)
rmse_y <- scale_y_log10(
  limits = range(geo$rmse) * c(0.9, 1.1),
  breaks = c(0.15, 0.2, 0.3)
) # shared by d_i, d_ii, d_iv (#47)
# points: colour = rho_2 (diverging, centred at 0), shape = composition;
# fitted lines carry the composition colour (constant per layer, no second colour scale)
rho2_scale <- colorspace::scale_colour_continuous_diverging(
  palette = "Blue-Red 3",
  mid = 0,
  limits = c(-0.8, 0.8),
  guide = "none"
)
composition_scales <- list(
  rho2_scale,
  scale_shape_manual(values = composition_shape, guide = "none")
)
geo_points <- function(position = "identity", alpha = 0.85) {
  geom_point(
    aes(colour = correlation_celltype2, shape = composition),
    size = 0.8,
    alpha = alpha,
    stroke = 0,
    position = position
  )
}
# One least-squares line per composition on the plotted (log) scales, with its
# R^2 printed in the composition colour at (label_x, label_y[k]) in data units.
# x_fun is the transform of the x scale (identity or log10); formulas per composition.
geo_fits <- function(x, x_fun, formulas, label_x, label_y, hjust = 0) {
  layers <- list()
  r2 <- c()
  for (k in names(formulas)) {
    d <- geo[geo$composition == k, ]
    fit_data <- data.frame(x = x_fun(d[[x]]), y = log10(d$rmse))
    r2[[k]] <- summary(stats::lm(formulas[[k]], data = fit_data))$r.squared
    layers <- c(
      layers,
      list(
        geom_smooth(
          data = d,
          aes(.data[[x]], rmse),
          method = "lm",
          formula = formulas[[k]],
          se = FALSE,
          colour = composition_colour[[k]],
          linewidth = 0.55
        ),
        annotate(
          "text",
          x = label_x,
          y = label_y[[k]],
          label = sprintf("R^2 == '%.2f'", r2[[k]]),
          parse = TRUE,
          hjust = hjust,
          size = 6 / .pt,
          family = font_family,
          colour = composition_colour[[k]]
        )
      )
    )
  }
  cat(sprintf(
    "d fit on %s: %s\n",
    x,
    paste(sprintf("%s R2 = %.3f", names(r2), unlist(r2)), collapse = "; ")
  ))
  layers
}
linear <- y ~ x
geo_theme <- function() {
  theme_slide(6) +
    theme(
      plot.title = element_text(
        size = 6.5,
        face = "bold",
        colour = colour_ink,
        hjust = 0,
        margin = margin(0, 0, 1, 0)
      ),
      plot.title.position = "plot",
      plot.margin = margin(0.5, 3, 0.5, 0.5, "mm")
    )
}
y_rmse <- expression("RMSE of " * hat(p)[1])

# d_i: RMSE against rho_1; linear fit when balanced, quadratic at p_1* = 0.85
panel_d_i <- ggplot(geo, aes(correlation_celltype1, rmse)) +
  geo_points(position_jitter(width = 0.03, height = 0, seed = 1L)) + # 9 pairs share each rho_1 (#61)
  geo_fits(
    "correlation_celltype1",
    identity,
    list("balanced" = linear, "moderately unbalanced" = y ~ poly(x, 2)),
    label_x = -0.85,
    label_y = c("balanced" = 0.155, "moderately unbalanced" = 0.135)
  ) +
  composition_scales +
  scale_x_continuous(
    breaks = seq(-0.8, 0.8, 0.4),
    labels = scales::label_number(drop0trailing = TRUE)
  ) +
  rmse_y +
  labs(
    title = expression(bold("i  RMSE against " * rho[1])),
    x = expression(rho[1] * ", correlation in cell type 1"),
    y = y_rmse
  ) +
  geo_theme()
save_panel(panel_d_i, "d_i", 50, 34)

# d_ii: RMSE against the MixSim overlap, one straight line per composition (log-log)
panel_d_ii <- ggplot(geo, aes(overlap, rmse)) +
  geo_points() +
  geo_fits(
    "overlap",
    log10,
    list("balanced" = linear, "moderately unbalanced" = linear),
    label_x = min(geo$overlap),
    label_y = c("balanced" = 0.36, "moderately unbalanced" = 0.31)
  ) +
  composition_scales +
  scale_x_log10(labels = scales::label_number(drop0trailing = TRUE)) +
  rmse_y +
  labs(
    title = "ii  RMSE against the MixSim overlap",
    x = "MixSim overlap (log scale)",
    y = y_rmse
  ) +
  geo_theme()
save_panel(panel_d_ii, "d_ii", 50, 34)

# d_iii: LR-inversion width against the information. Each path is one rho_1
# (labelled at its high-rho_2 end), walked by increasing rho_2 (point colour):
# I is U-shaped along it, the width monotone (V59b).
paths <- dplyr::arrange(
  geo,
  .data$composition,
  .data$correlation_celltype1,
  .data$correlation_celltype2
)
path_ends <- paths[
  paths$correlation_celltype2 == max(paths$correlation_celltype2) &
    paths$composition == "moderately unbalanced" &
    paths$correlation_celltype1 >= 0.4,
] # lower rho_1 ends crowd at I ~ 9
panel_d_iii <- ggplot(geo, aes(fisher_total, mean_width)) +
  geom_path(
    data = paths,
    aes(
      group = interaction(composition, correlation_celltype1),
      linetype = composition
    ),
    colour = "grey55",
    linewidth = 0.3
  ) +
  geo_points(alpha = 0.95) +
  geom_text(
    data = path_ends,
    aes(
      label = scales::label_number(drop0trailing = TRUE)(correlation_celltype1)
    ),
    hjust = -0.25,
    size = 5 / .pt,
    family = font_family,
    colour = composition_colour[["moderately unbalanced"]]
  ) +
  composition_scales +
  scale_linetype_manual(
    values = c("balanced" = "solid", "moderately unbalanced" = "22"),
    guide = "none"
  ) +
  scale_x_log10(expand = expansion(mult = c(0.03, 0.1))) +
  scale_y_log10() +
  labs(
    title = expression(bold("iii  LR-interval width against " * I(p[1]))),
    x = expression("Fisher information " * I(p[1]) * " (log scale)"),
    y = "mean LR-interval width"
  ) +
  geo_theme()
save_panel(panel_d_iii, "d_iii", 50, 34)

# d_iv: RMSE against the Cramer-Rao SD 1 / sqrt(I); dashed: identity; one line per composition
panel_d_iv <- ggplot(geo, aes(cr_sd, rmse)) +
  geom_abline(
    slope = 1,
    intercept = 0,
    linetype = "22",
    linewidth = 0.4,
    colour = colour_ink
  ) +
  geo_points() +
  geo_fits(
    "cr_sd",
    log10,
    list("balanced" = linear, "moderately unbalanced" = linear),
    label_x = max(geo$cr_sd),
    label_y = c("balanced" = 0.155, "moderately unbalanced" = 0.135),
    hjust = 1
  ) +
  composition_scales +
  scale_x_log10() +
  rmse_y +
  labs(
    title = "iv  RMSE against the Cramér–Rao SD",
    x = "Cramér–Rao SD (log scale)",
    y = y_rmse
  ) +
  geo_theme()
save_panel(panel_d_iv, "d_iv", 50, 34)

# d_key: composition = shape + line colour; rho_2 colour bar
key <- tibble::tibble(
  composition = factor(names(composition_label), names(composition_label)),
  x = c(0, 1.3)
)
panel_d_key <- ggplot(key, aes(x, 0)) +
  geom_segment(
    aes(x = x - 0.02, xend = x + 0.28, yend = 0, colour = composition),
    linewidth = 0.55
  ) +
  geom_point(
    aes(x = x + 0.13, shape = composition),
    size = 1.2,
    stroke = 0,
    colour = colour_ink
  ) +
  geom_text(
    aes(x = x + 0.34, label = composition_label[as.character(composition)]),
    parse = TRUE,
    hjust = 0,
    size = 6 / .pt,
    family = font_family,
    colour = colour_ink
  ) +
  scale_colour_manual(values = composition_colour) +
  scale_shape_manual(values = composition_shape) +
  scale_x_continuous(limits = c(-0.05, 2.4), expand = c(0, 0)) +
  theme_void() +
  theme(legend.position = "none", plot.margin = margin(0, 0, 0, 0))
save_panel(panel_d_key, "d_key", 34, 4)
bar <- tibble::tibble(rho_2 = seq(-0.8, 0.8, length.out = 81L))
panel_d_rho2 <- ggplot(bar, aes(rho_2, 0, fill = rho_2)) +
  geom_raster() +
  colorspace::scale_fill_continuous_diverging(
    palette = "Blue-Red 3",
    mid = 0,
    guide = "none"
  ) +
  scale_x_continuous(
    breaks = c(-0.8, 0, 0.8),
    labels = c("−0.8", "0", "0.8"),
    expand = c(0, 0)
  ) +
  labs(x = expression("point colour: " * rho[2]), y = NULL) +
  theme_void() +
  theme(
    axis.text.x = element_text(
      size = 5.5,
      family = font_family,
      colour = colour_ink,
      margin = margin(0.4, 0, 0, 0, "mm")
    ),
    axis.title.x = element_text(
      size = 5.5,
      family = font_family,
      colour = colour_ink,
      margin = margin(0.3, 0, 0, 0, "mm")
    ),
    plot.margin = margin(0, 2, 0, 2, "mm")
  )
save_panel(panel_d_rho2, "d_rho2", 26, 8)

geo_all |>
  dplyr::mutate(rho_1 = .data$correlation_celltype1) |>
  dplyr::summarise(
    spearman_rho1 = stats::cor(.data$rmse, .data$rho_1, method = "spearman"),
    spearman_overlap = stats::cor(
      .data$rmse,
      .data$overlap,
      method = "spearman"
    ),
    r2_log_I_mean = summary(stats::lm(
      log(rmse) ~ log(fisher_mean_sc)
    ))$r.squared,
    r2_log_I = summary(stats::lm(log(rmse) ~ log(fisher_total)))$r.squared,
    rmse_over_cr = sprintf(
      "[%.2f, %.2f]",
      min(.data$rmse / .data$cr_sd),
      max(.data$rmse / .data$cr_sd)
    ),
    .by = "composition"
  ) |>
  as.data.frame() |>
  print(digits = 3)
cat(sprintf(
  "LR-inversion coverage, d: [%.3f, %.3f]\n",
  min(geo$coverage),
  max(geo$coverage)
))
