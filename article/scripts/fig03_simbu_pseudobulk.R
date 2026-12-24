#!/usr/bin/env Rscript
# Figure 3 of article/decovart.tex: pseudo-bulk samples that sum annotated cells
# of tumours (scripts/fig03_simbu_pseudobulk.R,
# vignettes/R4-simbu-pseudobulk.qmd).
# This script draws the ggplot2 glyphs only; the design (panel a), the headers
# and the layout are drawn by article/scripts/fig03_simbu_pseudobulk.tex.
#
#   a_pools.tex   cells of the reference and of the three compositions, one
#                 disc per cell on a hexagonal grid (TikZ)
#   b_<res>       tree and Pearson correlation of the mean residual profiles
#   c             RMSE of every method in the 18 scenarios
#   de            fine types, sister composition, n = 1000: 50 quantile dots of
#                 the estimates (d) above the mean 95% intervals (e)
#   f             coverage against mean width, one point per scenario
#   tab_*.tex     the tables of SI Appendix D2: RMSE, coverage and mean width
#
# Two steps, both run by default (step=data,draw):
#   data  reads the global results of the figure,
#         output/fig03_simbu_pseudobulk/fig03_benchmark.rds (DVC), and writes
#         one small table per panel in article/figs/fig03_simbu_pseudobulk/data
#   draw  reads these tables only (git)
#
# Build, from the DeCovarT repository root (marquee is in the renv library of
# DeCovarT_reproducibility):
#   R_LIBS=$(cd ../DeCovarT_reproducibility && Rscript -e 'cat(.libPaths()[1])' | tail -n 1) \
#     Rscript --no-save --no-restore article/scripts/fig03_simbu_pseudobulk.R
#   cd article/scripts && latexmk -lualatex -outdir=../figs fig03_simbu_pseudobulk.tex
#   latexmk -c -outdir=../figs fig03_simbu_pseudobulk.tex
#   cd ../figs && pdftocairo -svg fig03_simbu_pseudobulk.pdf fig03_simbu_pseudobulk.svg
#   # Two decimals, except in the transforms: under the 2 MB limit of the hook.
#   perl -pi -e 's/(matrix\([^)]*\))|(\.\d\d)\d+/$1 \/\/ $2/ge' fig03_simbu_pseudobulk.svg

source(file.path("article", "scripts", "fig03_simbu_style.R"))
steps <- arg_value("step", c("data", "draw"))
benchmark_file <- arg_value(
  "benchmark",
  file.path("output", "fig03_simbu_pseudobulk", "fig03_benchmark.rds")
)
out_dir <- arg_value(
  "out",
  file.path("article", "figs", "fig03_simbu_pseudobulk")
)
data_dir <- file.path(out_dir, "data")
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)

# --- Vocabulary of this figure -------------------------------------------------

composition_labels <- c(
  balanced = "balanced",
  independent = "tumour at 0.70",
  sister = "CD4 T at 0.70"
)
shown <- list(
  scenario = "fine_sister_1000",
  cell_types = c("CD4+ T", "T helper 17", "Regulatory T", "CD8+ T"),
  methods = c(
    "DeCovarT",
    "GLS",
    "WLS",
    "ReDeconv",
    "RNA-Sieve",
    "DWLS",
    "MuSiC",
    "MEAD",
    "BayesPrism",
    "lsei, DECALS"
  )
)

# --- data: one minimal table per panel ----------------------------------------

if ("data" %in% steps) {
  bench <- readRDS(benchmark_file)
  design <- bench$design[c("scenario", "resolution", "composition", "n_cells")]
  est <- one_least_squares_row(bench$estimates)
  est$error <- est$proportion - est$truth

  # a: compositions and the cells of the reference
  write_table(
    merge(
      design[design$n_cells == max(design$n_cells), ],
      bench$truth,
      by = "scenario"
    )[c("resolution", "composition", "cell_type", "truth")],
    "a_composition"
  )
  write_table(
    do.call(
      rbind,
      lapply(names(bench$cells), function(res) {
        n <- bench$cells[[res]]
        data.frame(
          resolution = res,
          cell_type = colnames(n),
          cells = colSums(n),
          patients = colSums(n > 0)
        )
      })
    ),
    "a_reference"
  )
  # b: correlations
  for (res in names(bench$residual_correlation)) {
    r <- bench$residual_correlation[[res]]
    write_table(
      data.frame(cell_type = rownames(r), round(r, 4), check.names = FALSE),
      paste0("b_correlation_", res)
    )
  }
  # c: RMSE over the cell types and the pseudo-bulks, with its Monte Carlo
  # standard error (delta method on the mean squared error of a pseudo-bulk)
  per_bulk <- stats::aggregate(
    error ~ scenario + method + sample_id,
    est,
    function(e) mean(e^2)
  )
  rmse <- stats::aggregate(
    error ~ scenario + method,
    per_bulk,
    function(m) {
      c(
        sqrt(mean(m)),
        stats::sd(m) / sqrt(length(m)) / (2 * sqrt(mean(m))),
        length(m)
      )
    }
  )
  rmse <- data.frame(
    rmse[c("scenario", "method")],
    rmse = signif(rmse$error[, 1], 5),
    se = signif(rmse$error[, 2], 3),
    bulks = rmse$error[, 3]
  )
  write_table(merge(design, rmse, by = "scenario"), "c_rmse")
  # d: every estimate of the shown scenario
  one <- est[
    est$scenario == shown$scenario &
      est$cell_type %in% shown$cell_types,
  ]
  d <- one[one$method %in% shown$methods, ]
  write_table(
    data.frame(
      d[c("method", "cell_type", "sample_id")],
      proportion = signif(d$proportion, 5),
      truth = d$truth
    ),
    "d_estimates"
  )
  # e: mean bounds and coverage in that scenario
  covers <- function(x) x$lower <= x$truth & x$truth <= x$upper
  has_ci <- est$method %in%
    interval_methods &
    !is.na(est$lower) &
    !is.na(est$upper)
  ci <- est[has_ci, ]
  ci$covered <- covers(ci)
  ci$width <- ci$upper - ci$lower
  e <- ci[
    ci$scenario == shown$scenario & ci$cell_type %in% shown$cell_types,
  ]
  e <- do.call(
    rbind,
    lapply(split(e, list(e$method, e$cell_type), drop = TRUE), function(x) {
      w <- wilson(sum(x$covered), nrow(x))
      data.frame(
        method = x$method[[1L]],
        cell_type = x$cell_type[[1L]],
        truth = x$truth[[1L]],
        estimate = mean(x$proportion),
        lower = mean(x$lower),
        upper = mean(x$upper),
        coverage = mean(x$covered),
        coverage_lower = w$lower,
        coverage_upper = w$upper,
        bulks = nrow(x)
      )
    })
  )
  num <- vapply(e, is.numeric, logical(1))
  e[num] <- lapply(e[num], signif, 5)
  write_table(e, "e_intervals")
  # f: coverage and mean width of each scenario, over the types and the
  # pseudo-bulks; the standard error is clustered by pseudo-bulk
  by_bulk <- stats::aggregate(
    cbind(covered, width) ~ scenario + method + sample_id,
    ci,
    mean
  )
  f <- do.call(
    rbind,
    lapply(
      split(by_bulk, list(by_bulk$scenario, by_bulk$method), drop = TRUE),
      function(x) {
        data.frame(
          scenario = x$scenario[[1L]],
          method = x$method[[1L]],
          width = signif(mean(x$width), 4),
          coverage = signif(mean(x$covered), 5),
          coverage_se = signif(stats::sd(x$covered) / sqrt(nrow(x)), 3),
          bulks = nrow(x)
        )
      }
    )
  )
  write_table(merge(design, f, by = "scenario"), "f_calibration")
}

if (!"draw" %in% steps) {
  quit("no")
}

# --- a: cells on a hexagonal grid (TikZ) ---------------------------------------

# Discs of a hexagonal packing inside the unit disc, ordered from the centre.
hex_grid <- function(rings) {
  g <- expand.grid(q = -rings:rings, r = -rings:rings)
  g <- g[abs(g$q + g$r) <= rings, ]
  xy <- data.frame(x = g$q + g$r / 2, y = g$r * sqrt(3) / 2)
  xy <- xy / (rings + 0.75)
  xy[order(xy$x^2 + xy$y^2, atan2(xy$y, xy$x)), ]
}
# Largest-remainder rounding of `size` discs to the shares `p`.
allocate <- function(p, size) {
  quota <- size * p / sum(p)
  n <- floor(quota)
  left <- size - sum(n)
  if (left > 0) {
    top <- order(quota - n, decreasing = TRUE)[seq_len(left)]
    n[top] <- n[top] + 1
  }
  n
}
pool_macro <- function(name, p, rings) {
  xy <- hex_grid(rings)
  n <- allocate(p, nrow(xy))
  type <- rep(names(p), n)
  # Shuffled once, so that no type sits at the centre by construction.
  type <- withr::with_seed(3L, sample(type))
  radius <- 0.46 / (rings + 0.75)
  c(
    sprintf("\\newcommand{\\pool%s}{%%", name),
    sprintf(
      "  \\fill[ct%s] (%.3f,%.3f) circle (%.3f);%%",
      gsub("[^A-Za-z]", "", type),
      xy$x,
      xy$y,
      radius
    ),
    "}"
  )
}
reference <- read_table("a_reference")
composition <- read_table("a_composition")
broad <- reference[reference$resolution == "broad", ]
broad_share <- stats::setNames(broad$cells, broad$cell_type)[names(
  lineage_colours
)]
tex <- c(
  "% Written by article/scripts/fig03_simbu_pseudobulk.R; do not edit.",
  sprintf(
    "\\definecolor{ct%s}{HTML}{%s}",
    gsub("[^A-Za-z]", "", names(lineage_colours)),
    sub("#", "", lineage_colours)
  ),
  sprintf(
    "\\newcommand{\\nCells}{%s}",
    format(sum(broad$cells), big.mark = ",")
  ),
  pool_macro("reference", broad_share, 6L)
)
for (k in names(composition_labels)) {
  d <- composition[
    composition$resolution == "broad" & composition$composition == k,
  ]
  p <- stats::setNames(d$truth, d$cell_type)[names(lineage_colours)]
  tex <- c(tex, pool_macro(k, p, 4L))
}
writeLines(tex, file.path(out_dir, "a_pools.tex"))

# --- b: tree and correlation of the mean profiles ------------------------------

correlation_panel <- function(res, tile_mm, digits_size) {
  x <- read_table(paste0("b_correlation_", res))
  r <- as.matrix(x[-1L])
  rownames(r) <- x$cell_type
  n <- nrow(r)
  hc <- stats::hclust(stats::as.dist(1 - r), method = "average")
  ord <- hc$labels[hc$order]
  seg <- ggdendro::segment(ggdendro::dendro_data(hc, type = "rectangle"))
  top <- max(hc$height)
  dendro <- ggplot(seg) +
    geom_segment(
      aes(x = x, y = y, xend = xend, yend = yend),
      colour = colour_ink,
      linewidth = 0.3
    ) +
    scale_x_continuous(limits = c(0.5, n + 0.5), expand = c(0, 0)) +
    scale_y_reverse(limits = c(top * 1.02, 0), expand = c(0, 0)) +
    coord_flip(clip = "off") +
    theme_void() +
    # The right margin keeps the tree off the longest label.
    theme(plot.margin = margin(0, 1.5, 0, 1, "mm"))
  d <- data.frame(
    a = factor(rep(rownames(r), n), levels = ord),
    b = factor(rep(colnames(r), each = n), levels = ord),
    r = as.vector(r)
  )
  # Outline of the lineages with several fine types.
  box <- NULL
  if (res == "fine") {
    pos <- stats::setNames(seq_along(ord), ord)
    box <- do.call(
      rbind,
      lapply(split(names(lineage_of), lineage_of), function(m) {
        k <- range(pos[m])
        if (length(m) > 1L && diff(k) == length(m) - 1L) {
          data.frame(lo = k[[1L]] - 0.5, hi = k[[2L]] + 0.5)
        }
      })
    )
  }
  heat <- ggplot(d, aes(b, a)) +
    geom_tile(aes(fill = r), colour = "white", linewidth = 0.3) +
    geom_text(
      aes(
        label = ifelse(
          a == b,
          "1",
          sub("^(-?)0", "\\1", sprintf("%.2f", r))
        ),
        colour = abs(r) > 0.6
      ),
      size = mm_text(digits_size),
      family = font_family
    ) +
    colorspace::scale_fill_continuous_diverging(
      "Blue-Red 3",
      mid = 0,
      limits = c(-1, 1)
    ) +
    scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = colour_ink)) +
    scale_y_discrete(labels = type_label, expand = c(0, 0)) +
    scale_x_discrete(labels = NULL, expand = c(0, 0)) +
    coord_cartesian(clip = "off") +
    labs(x = NULL, y = NULL) +
    theme_slide() +
    theme(
      panel.grid = element_blank(),
      axis.text.y = marquee_text(margin = margin(0, 0.8, 0, 0, "mm")),
      plot.margin = margin(0, 0.5, 0, 1, "mm")
    )
  if (!is.null(box)) {
    heat <- heat +
      geom_rect(
        data = box,
        aes(xmin = lo, xmax = hi, ymin = lo, ymax = hi),
        inherit.aes = FALSE,
        fill = NA,
        colour = colour_ink,
        linewidth = 0.55
      )
  }
  side <- n * tile_mm
  panel <- patchwork::wrap_plots(
    dendro,
    heat,
    nrow = 1L,
    widths = unit(c(11, side), "mm"),
    heights = unit(side, "mm")
  ) +
    patchwork::plot_annotation(
      theme = theme(
        plot.background = element_rect(fill = NA, colour = NA),
        plot.margin = margin(0, 0, 0, 0)
      )
    )
  save_panel(panel, paste0("b_", res), side + 11 + 27.5, side + 1)
  cat(sprintf(
    "b %s: order %s; highest off-diagonal r = %.2f\n",
    res,
    toString(ord),
    max(r[upper.tri(r)])
  ))
}
correlation_panel("broad", 5.6, 5)
correlation_panel("fine", 3.7, 4.2)
bar <- data.frame(r = seq(-1, 1, length.out = 101L))
save_panel(
  ggplot(bar, aes(r, 0, fill = r)) +
    geom_raster() +
    colorspace::scale_fill_continuous_diverging("Blue-Red 3", mid = 0) +
    scale_x_continuous(
      breaks = c(-1, 0, 1),
      labels = c("\u22121", "0", "1"),
      expand = c(0, 0)
    ) +
    scale_y_continuous(expand = c(0, 0)) +
    labs(x = "Pearson correlation", y = NULL) +
    theme_slide(small) +
    theme(
      axis.text.y = element_blank(),
      panel.grid = element_blank(),
      axis.title.x = element_text(margin = margin(0.4, 0, 0, 0, "mm")),
      plot.margin = margin(0.2, 2, 0.2, 2, "mm")
    ),
  "b_key",
  30,
  8.5
)

# --- c: RMSE of every method, 18 scenarios --------------------------------------

rmse <- read_table("c_rmse")
rmse$model <- factor(
  method_model[rmse$method],
  levels = rev(names(model_short))
)
# Methods ordered inside their group by their mean log error.
method_order <- names(sort(
  tapply(log(rmse$rmse), rmse$method, mean),
  decreasing = TRUE
))
rmse$method <- factor(rmse$method, method_order)
rmse$column <- factor(
  paste(rmse$resolution, rmse$composition),
  paste(
    rep(c("broad", "fine"), each = 3L),
    names(composition_labels)
  )
)
rmse$cells <- factor(rmse$n_cells, c(250, 1000, 4000))
cells_colours <- stats::setNames(
  c("#9DB4C0", "#4F7C94", "#12324A"),
  levels(rmse$cells)
)
cells_shapes <- stats::setNames(c(16, 17, 15), levels(rmse$cells))
span <- stats::aggregate(
  rmse ~ method + model + column,
  rmse,
  range
)
span <- data.frame(span[1:3], lo = span$rmse[, 1], hi = span$rmse[, 2])
best <- rmse[rmse$method == "DeCovarT" & rmse$n_cells == 1000, ]
panel_c <- ggplot(rmse, aes(rmse, method)) +
  geom_rect(
    data = data.frame(model = factor(names(model_short), levels(rmse$model))),
    aes(xmin = I(0), xmax = I(1), ymin = -Inf, ymax = Inf, fill = model),
    inherit.aes = FALSE,
    alpha = 0.13
  ) +
  geom_vline(
    data = best[c("column", "rmse")],
    aes(xintercept = rmse),
    linetype = "22",
    linewidth = 0.3,
    colour = colour_ink
  ) +
  geom_segment(
    data = span,
    aes(x = lo, xend = hi, yend = method),
    colour = "#bdb6a8",
    linewidth = 0.6
  ) +
  geom_point(aes(colour = cells, shape = cells), size = 1.15, stroke = 0) +
  scale_fill_manual(values = model_colours, guide = "none") +
  scale_colour_manual(values = cells_colours) +
  scale_shape_manual(values = cells_shapes) +
  scale_y_discrete(labels = method_label) +
  scale_x_log10(
    breaks = c(0.003, 0.01, 0.03, 0.1, 0.3),
    labels = c(".003", ".01", ".03", ".1", ".3"),
    expand = expansion(mult = c(0.03, 0.05))
  ) +
  facet_grid(
    model ~ column,
    scales = "free_y",
    space = "free_y",
    labeller = labeller(
      model = model_short,
      column = function(x) composition_labels[sub("^\\S+ ", "", x)]
    )
  ) +
  labs(x = "RMSE of the proportions (log scale)", y = NULL) +
  theme_slide() +
  theme(
    axis.text.y = marquee_text(margin = margin(0, 0.8, 0, 0, "mm")),
    panel.grid.major.y = element_blank(),
    strip.text.y = element_text(
      angle = 0,
      hjust = 0,
      size = small,
      lineheight = 0.95
    ),
    strip.clip = "off",
    strip.text.x = element_text(face = "plain"),
    panel.spacing.y = unit(0.5, "mm"),
    panel.spacing.x = unit(c(1.5, 1.5, 4, 1.5, 1.5), "mm"),
    plot.margin = margin(0.5, 0.5, 0.5, 2, "mm")
  )
save_panel(panel_c, "c", 202, 74)
key_c <- data.frame(
  cells = factor(levels(rmse$cells), levels(rmse$cells)),
  x = c(0, 1, 2.1)
)
save_panel(
  ggplot(key_c, aes(x, 0)) +
    geom_point(aes(colour = cells, shape = cells), size = 1.4, stroke = 0) +
    geom_text(
      aes(x = x + 0.09, label = paste("n =", cells)),
      hjust = 0,
      size = mm_text(small),
      family = font_family,
      colour = colour_ink
    ) +
    scale_colour_manual(values = cells_colours) +
    scale_shape_manual(values = cells_shapes) +
    scale_x_continuous(limits = c(-0.1, 3.2), expand = c(0, 0)) +
    theme_void() +
    theme(legend.position = "none"),
  "c_key",
  44,
  4
)

# --- d, e: estimates and intervals of four T cell types --------------------------

dots <- read_table("d_estimates")
ints <- read_table("e_intervals")
type_levels <- shown$cell_types
truth <- unique(dots[c("cell_type", "truth")])
strip <- stats::setNames(
  sprintf(
    "**{%s %s}**",
    lineage_colours[lineage_label(truth$cell_type)],
    truth$cell_type
  ),
  truth$cell_type
)
dots$cell_type <- factor(dots$cell_type, type_levels)
ints$cell_type <- factor(ints$cell_type, type_levels)
truth$cell_type <- factor(truth$cell_type, type_levels)
dots$method <- factor(dots$method, rev(shown$methods))
ints$method <- factor(ints$method, rev(interval_methods))
# One x range per cell type, shared by d and e: the central 98% of the
# estimates and every mean bound; an interval beyond it ends in an arrow.
limits <- do.call(
  rbind,
  lapply(type_levels, function(j) {
    v <- c(
      stats::quantile(dots$proportion[dots$cell_type == j], c(0.01, 0.99)),
      truth$truth[truth$cell_type == j]
    )
    pad <- 0.06 * diff(range(v))
    data.frame(
      cell_type = factor(j, type_levels),
      lo = max(0, min(v) - pad),
      hi = min(1, max(v) + pad)
    )
  })
)
lim <- function(x, side) limits[[side]][match(x, limits$cell_type)]
kept <- dots$proportion >= lim(dots$cell_type, "lo") &
  dots$proportion <= lim(dots$cell_type, "hi")
cat(sprintf(
  "d: %d of %d estimates beyond the drawn range\n",
  sum(!kept),
  length(kept)
))
blank <- geom_blank(
  data = rbind(
    data.frame(cell_type = limits$cell_type, x = limits$lo),
    data.frame(cell_type = limits$cell_type, x = limits$hi)
  ),
  aes(x = x),
  inherit.aes = FALSE
)
truth_line <- geom_vline(
  data = truth,
  aes(xintercept = truth),
  linetype = "22",
  linewidth = 0.35,
  colour = colour_ink
)
x_scale <- scale_x_continuous(
  breaks = scales::breaks_extended(3L),
  labels = scales::label_number(drop0trailing = TRUE),
  expand = expansion(mult = 0.02)
)
panel_d <- ggplot(
  dots[kept, ],
  aes(proportion, method, fill = method)
) +
  blank +
  truth_line +
  ggdist::stat_dots(
    quantiles = 50L,
    side = "top",
    scale = 0.9,
    linewidth = 0,
    binwidth = unit(0.8, "mm"),
    overflow = "compress",
    # The dots rise from their row: lower them to face its label.
    position = position_nudge(y = -0.25)
  ) +
  scale_fill_manual(values = method_colours) +
  scale_y_discrete(labels = method_label) +
  x_scale +
  facet_wrap(
    ~cell_type,
    nrow = 1L,
    scales = "free_x",
    labeller = labeller(cell_type = strip)
  ) +
  labs(x = NULL, y = NULL) +
  theme_slide() +
  theme(
    axis.text.x = element_blank(),
    axis.text.y = marquee_text(margin = margin(0, 0.8, 0, 0, "mm")),
    strip.text = marquee_text(margin = margin(0, 0, 0.6, 0, "mm")),
    panel.grid.major.y = element_blank(),
    panel.spacing.x = unit(3, "mm")
  )
ints$lo <- pmax(ints$lower, lim(ints$cell_type, "lo"))
ints$hi <- pmin(ints$upper, lim(ints$cell_type, "hi"))
ints$text_x <- lim(ints$cell_type, "hi")
cut_arrow <- grid::arrow(length = unit(0.9, "mm"), type = "closed")
panel_e <- ggplot(ints, aes(y = method, colour = method)) +
  blank +
  truth_line +
  geom_segment(
    data = ints[ints$lower < ints$lo, ],
    aes(x = estimate, xend = lo, yend = method),
    linewidth = 0.6,
    arrow = cut_arrow
  ) +
  geom_segment(
    data = ints[ints$upper > ints$hi, ],
    aes(x = estimate, xend = hi, yend = method),
    linewidth = 0.6,
    arrow = cut_arrow
  ) +
  ggdist::geom_pointinterval(
    aes(x = estimate, xmin = lo, xmax = hi),
    linewidth = 0.6,
    point_size = 1.3,
    shape = 21,
    stroke = 0.45,
    point_fill = "white",
    point_colour = colour_ink
  ) +
  geom_text(
    aes(x = text_x, label = sprintf("%.2f", coverage)),
    hjust = 1,
    vjust = -0.55,
    size = mm_text(5),
    family = font_family,
    colour = colour_ink
  ) +
  scale_colour_manual(values = method_colours) +
  scale_y_discrete(labels = method_label, limits = rev(interval_methods)) +
  x_scale +
  facet_wrap(~cell_type, nrow = 1L, scales = "free_x") +
  labs(x = "estimated proportion", y = NULL) +
  theme_slide() +
  theme(
    axis.text.y = marquee_text(margin = margin(0, 0.8, 0, 0, "mm")),
    strip.text = element_blank(),
    panel.grid.major.y = element_blank(),
    panel.spacing.x = unit(3, "mm")
  )
panel_de <- patchwork::wrap_plots(
  panel_d,
  panel_e,
  ncol = 1L,
  heights = c(length(shown$methods), 1.25 * length(interval_methods))
) +
  patchwork::plot_annotation(
    theme = theme(plot.background = element_rect(fill = NA, colour = NA))
  ) &
  theme(plot.margin = margin(0.6, 1, 0.3, 2, "mm"))
# Room for the title of panel e, typeset by TikZ.
panel_de[[2L]] <- panel_de[[2L]] +
  theme(plot.margin = margin(4, 1, 0.3, 2, "mm"))
save_panel(panel_de, "de", 142, 76)

# --- f: coverage against mean width ---------------------------------------------

# One facet per method on shared axes; the points of the other methods are
# repeated in grey. Number of cells as in c; open symbols, the broad types.
cal <- read_table("f_calibration")
cal$method <- factor(cal$method, interval_methods)
cal$cells <- factor(cal$n_cells, c(250, 1000, 4000))
cal$symbol <- paste(cal$resolution, cal$n_cells)
cal_shapes <- c(
  `broad 250` = 1,
  `broad 1000` = 2,
  `broad 4000` = 0,
  `fine 250` = 16,
  `fine 1000` = 17,
  `fine 4000` = 15
)
cal$lo <- pmax(0, cal$coverage - 1.96 * cal$coverage_se)
cal$hi <- pmin(1, cal$coverage + 1.96 * cal$coverage_se)
panel_f <- ggplot(cal, aes(width, coverage)) +
  geom_point(
    data = cal[c("width", "coverage")],
    colour = "#ddd7cb",
    size = 0.7,
    stroke = 0
  ) +
  geom_hline(
    yintercept = 0.95,
    linetype = "22",
    linewidth = 0.35,
    colour = colour_ink
  ) +
  geom_linerange(
    aes(ymin = lo, ymax = hi, colour = cells),
    linewidth = 0.3
  ) +
  geom_point(aes(colour = cells, shape = symbol), size = 1.1, stroke = 0.35) +
  scale_colour_manual(values = cells_colours) +
  scale_shape_manual(values = cal_shapes) +
  scale_x_log10(
    breaks = c(0.01, 0.1, 1),
    labels = c(".01", ".1", "1"),
    expand = expansion(mult = 0.08)
  ) +
  scale_y_continuous(
    limits = c(0, 1),
    breaks = c(0, 0.25, 0.5, 0.75, 0.95),
    labels = c("0", ".25", ".50", ".75", ".95"),
    expand = expansion(mult = c(0.05, 0.04))
  ) +
  facet_wrap(
    ~method,
    nrow = 2L,
    labeller = labeller(
      method = function(x) sprintf("**{%s %s}**", method_colours[x], x)
    )
  ) +
  labs(x = "mean width of the 95% interval (log scale)", y = "coverage") +
  theme_slide() +
  theme(
    strip.text = marquee_text(margin = margin(0, 0, 0.6, 0, "mm")),
    panel.spacing = unit(2, "mm"),
    plot.margin = margin(0.5, 1, 0.5, 0.5, "mm")
  )
save_panel(panel_f, "f", 60, 72)
key_f <- data.frame(shape = c(16, 1), x = c(0, 1.25))
save_panel(
  ggplot(key_f, aes(x, 0)) +
    geom_point(aes(shape = shape), size = 1.2, colour = colour_ink) +
    geom_text(
      aes(x = x + 0.09, label = c("16 fine types", "8 broad types")),
      hjust = 0,
      size = mm_text(small),
      family = font_family,
      colour = colour_ink
    ) +
    scale_shape_identity() +
    scale_x_continuous(limits = c(-0.1, 2.5), expand = c(0, 0)) +
    theme_void(),
  "f_key",
  44,
  4
)

# --- SI Appendix D2: the numbers behind panels c and f ---------------------------

# One row per method, one column per composition and number of cells, one block
# per resolution. `cell` holds the printed entries, `method` is ordered.
write_tabular <- function(x, name) {
  columns <- expand.grid(
    n = c(250, 1000, 4000),
    composition = names(composition_labels),
    stringsAsFactors = FALSE
  )
  block <- function(res, title) {
    y <- x[x$resolution == res, ]
    rows <- vapply(
      levels(x$method),
      function(m) {
        z <- y[y$method == m, ]
        at <- match(
          paste(columns$composition, columns$n),
          paste(z$composition, z$n_cells)
        )
        name <- if (m %in% c("NNLS", "WLS", "GLS", "Diagonal likelihood")) {
          m
        } else if (m == "RLM") {
          "Robust regression"
        } else if (m == "lsei, DECALS") {
          "\\texttt{lsei}, \\texttt{DECALS}"
        } else {
          sprintf("\\texttt{%s}", m)
        }
        paste0("    ", paste(c(name, z$cell[at]), collapse = " & "), "\\\\")
      },
      ""
    )
    c(sprintf("    \\multicolumn{10}{@{}l}{\\emph{%s}}\\\\", title), rows)
  }
  writeLines(
    c(
      "% Written by article/scripts/fig03_simbu_pseudobulk.R; do not edit.",
      "\\begin{tabular}{@{}l*{9}{r}@{}}",
      "    \\toprule",
      sprintf(
        "    & %s\\\\",
        paste(
          sprintf(
            "\\multicolumn{3}{c}{%s}",
            c("Balanced", "Tumour at 0.70", "CD4 T at 0.70")
          ),
          collapse = " & "
        )
      ),
      "    \\cmidrule(lr){2-4}\\cmidrule(lr){5-7}\\cmidrule(l){8-10}",
      sprintf(
        "    Method & %s\\\\",
        paste(paste0("\\(", columns$n, "\\)"), collapse = " & ")
      ),
      "    \\midrule",
      block("broad", "8 broad cell types"),
      "    \\addlinespace",
      block("fine", "16 fine cell types"),
      "    \\bottomrule",
      "\\end{tabular}"
    ),
    file.path(out_dir, paste0("tab_", name, ".tex"))
  )
}
tab_rmse <- read_table("c_rmse")
tab_rmse$method <- factor(tab_rmse$method, rev(method_order))
lowest <- stats::ave(tab_rmse$rmse, tab_rmse$scenario, FUN = min)
x1000 <- 1000 * tab_rmse$rmse
tab_rmse$cell <- sprintf(ifelse(x1000 < 10, "%.2f", "%.1f"), x1000)
is_lowest <- tab_rmse$rmse == lowest
tab_rmse$cell[is_lowest] <- sprintf("\\textbf{%s}", tab_rmse$cell[is_lowest])
write_tabular(tab_rmse, "rmse")
tab_intervals <- cal
tab_intervals$cell <- sprintf(
  "%.2f (%s)",
  cal$coverage,
  sub("^0", "", sprintf("%.3f", cal$width))
)
write_tabular(tab_intervals, "intervals")
