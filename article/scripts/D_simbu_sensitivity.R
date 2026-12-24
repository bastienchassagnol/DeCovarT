#!/usr/bin/env Rscript
# Supplementary figure of the pseudo-bulk simulation (Appendix D of
# article/decovart-appendix.tex): what changes when the reference is not made
# of the cells of the bulk samples (scripts/D_simbu_sensitivity.R). This script
# draws the ggplot2 glyphs; the split of the patients (panel a), the headers
# and the layout are drawn by article/scripts/D_simbu_sensitivity.tex.
#
#   a_rmse   nested cross-validation: RMSE on the test patients
#   a_calib  coverage and mean width on the test patients, before and after the
#            intervals are stretched by a factor set on the calibration patients
#   b        signatures from raw, normalised and corrected cells
#   c        RMSE on the pseudo-bulks of another cohort (KUL3)
#   d        boundary test of absent cell types: level and power
#   e        interval width with profiled and with oracle scale factors
#
# Two steps, both run by default (step=data,draw), as in
# article/scripts/fig03_simbu_pseudobulk.R:
#   data  reads output/D_simbu_sensitivity/D_benchmark.rds (DVC) and writes one
#         small table per panel in article/figs/D_simbu_sensitivity/data
#   draw  reads these tables only (git)
#
# Build, from the DeCovarT repository root:
#   R_LIBS=$(cd ../DeCovarT_reproducibility && Rscript -e 'cat(.libPaths()[1])' | tail -n 1) \
#     Rscript --no-save --no-restore article/scripts/D_simbu_sensitivity.R
#   cd article/scripts && latexmk -lualatex -outdir=../figs D_simbu_sensitivity.tex
#   latexmk -c -outdir=../figs D_simbu_sensitivity.tex
#   cd ../figs && pdftocairo -svg D_simbu_sensitivity.pdf D_simbu_sensitivity.svg
#   # Two decimals, except in the transforms: under the 2 MB limit of the hook.
#   perl -pi -e 's/(matrix\([^)]*\))|(\.\d\d)\d+/$1 \/\/ $2/ge' D_simbu_sensitivity.svg

source(file.path("article", "scripts", "fig03_simbu_style.R"))
steps <- arg_value("step", c("data", "draw"))
benchmark_file <- arg_value(
  "benchmark",
  file.path("output", "D_simbu_sensitivity", "D_benchmark.rds")
)
out_dir <- arg_value("out", file.path("article", "figs", "D_simbu_sensitivity"))
data_dir <- file.path(out_dir, "data")
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)

by_calibration <- "DeCovarT, intensity from the calibration patients"
resolution_labels <- c(broad = "8 broad types", fine = "16 fine types")

rmse <- function(estimate, truth) sqrt(mean((estimate - truth)^2))
# `f(x)` on every group of the data frame `d`, bound with its keys.
by_group <- function(d, keys, f) {
  parts <- split(d, d[keys], drop = TRUE)
  out <- do.call(
    rbind,
    lapply(parts, function(x) {
      data.frame(x[1L, keys, drop = FALSE], f(x), row.names = NULL)
    })
  )
  rownames(out) <- NULL
  out
}

# Smallest factor by which the intervals must be stretched around the estimate
# to cover 95% of the calibration proportions: the ceiling(0.95 (m + 1))-th
# smallest score, as in split-conformal prediction.
stretch_factor <- function(d, level = 0.95) {
  score <- ifelse(
    d$truth > d$estimate,
    (d$truth - d$estimate) / (d$upper - d$estimate),
    (d$estimate - d$truth) / (d$estimate - d$lower)
  )
  score[d$truth == d$estimate] <- 0
  k <- ceiling((length(score) + 1) * level)
  if (k > length(score)) Inf else sort(score)[[k]]
}
stretch <- function(d, factor) {
  move <- function(bound) {
    half <- abs(bound - d$estimate)
    ifelse(half == 0, 0, factor * half)
  }
  d$lower <- pmax(0, d$estimate - move(d$lower))
  d$upper <- pmin(1, d$estimate + move(d$upper))
  d
}
stopifnot(
  # Ten truths, one of them 3 half-widths away: only the maximum covers 95%.
  stretch_factor(data.frame(
    estimate = 0.5,
    lower = 0.4,
    upper = 0.6,
    truth = c(rep(0.55, 19), 0.8)
  )) -
    3 <
    1e-12
)

# --- data: one minimal table per panel ----------------------------------------

if ("data" %in% steps) {
  bench <- readRDS(benchmark_file)
  sizes <- bench$exact$design[c("scenario", "resolution", "composition")]
  exact <- merge(
    sizes,
    one_least_squares_row(bench$exact$estimates),
    by = "scenario"
  )
  external <- merge(
    sizes,
    one_least_squares_row(bench$external$estimates),
    by = "scenario"
  )
  # RMSE over the types, the pseudo-bulks and the three compositions, without
  # the failed fits, which are counted.
  pooled <- function(d) {
    by_group(d, c("resolution", "method"), function(x) {
      ok <- !is.na(x$proportion)
      data.frame(
        rmse = signif(rmse(x$proportion[ok], x$truth[ok]), 4),
        missing = sum(!ok)
      )
    })
  }

  # a: nested cross-validation
  nested <- bench$nested
  cat(sprintf(
    "a: %d of %d nested estimates missing\n",
    sum(is.na(nested$estimate)),
    nrow(nested)
  ))
  nested <- nested[!is.na(nested$estimate), ]
  split_keys <- c("resolution", "partition", "fold", "method")
  a <- by_group(nested[nested$set == "test", ], split_keys, function(x) {
    data.frame(rmse = signif(rmse(x$estimate, x$truth), 4))
  })
  write_table(a, "a_rmse")
  write_table(
    pooled(exact[exact$method %in% interval_methods, ]),
    "a_rmse_exact"
  )
  ci <- nested[
    !is.na(nested$lower) &
      nested$method %in% c(interval_methods, by_calibration),
  ]
  per_split <- by_group(ci, split_keys, function(x) {
    factor <- stretch_factor(x[x$set == "calibration", ])
    test <- x[x$set == "test", ]
    summarise <- function(d, stage) {
      data.frame(
        stage = stage,
        factor = factor,
        coverage = mean(d$lower <= d$truth & d$truth <= d$upper),
        width = mean(d$upper - d$lower)
      )
    }
    rbind(
      summarise(test, "before"),
      summarise(stretch(test, factor), "after")
    )
  })
  num <- vapply(per_split, is.double, logical(1))
  per_split[num] <- lapply(per_split[num], signif, 4)
  write_table(per_split, "a_calibration")

  # c: the reference of one cohort on the bulk samples of another
  write_table(
    rbind(
      data.frame(bulk = "same cells", pooled(exact)),
      data.frame(bulk = "other cohort", pooled(external))
    ),
    "c_external"
  )

  # b: mean estimate per type, balanced composition, broad types
  size <- bench$cell_size
  size <- size[size$scenario == "broad_balanced_1000", ]
  write_table(
    by_group(size, c("signature", "cell_type"), function(x) {
      data.frame(
        estimate = signif(mean(x$DeCovarT), 4),
        sd = signif(stats::sd(x$DeCovarT), 3),
        truth = x$truth[[1L]],
        rna_share = signif(x$rna_share[[1L]], 4),
        bulks = nrow(x)
      )
    }),
    "b_cell_size"
  )

  # d: share of the pseudo-bulks in which absence is rejected at 5%
  write_table(
    by_group(bench$absent, c("resolution", "absent", "share"), function(x) {
      p <- x$p_value[!is.na(x$p_value)]
      w <- wilson(sum(p < 0.05), length(p))
      data.frame(
        rejected = mean(p < 0.05),
        lower = signif(w$lower, 4),
        upper = signif(w$upper, 4),
        bulks = length(p)
      )
    }),
    "d_absent"
  )

  # e: mean width and coverage, clustered by pseudo-bulk
  write_table(
    by_group(
      bench$scales[!is.na(bench$scales$lower), ],
      c("n_cells", "dispersion", "scales"),
      function(x) {
        covered <- x$lower <= x$truth & x$truth <= x$upper
        per_bulk <- tapply(covered, x$bulk, mean)
        data.frame(
          width = signif(mean(x$upper - x$lower), 4),
          coverage = signif(mean(covered), 4),
          coverage_se = signif(
            stats::sd(per_bulk) / sqrt(length(per_bulk)),
            3
          ),
          bulks = length(per_bulk)
        )
      }
    ),
    "e_scales"
  )
}

if (!"draw" %in% steps) {
  quit("no")
}

resolution_facet <- function(x) resolution_labels[x]
log_scale <- function(...) {
  scale_x_log10(
    breaks = c(0.001, 0.003, 0.01, 0.03, 0.1, 0.3, 1),
    labels = c(".001", ".003", ".01", ".03", ".1", ".3", "1"),
    ...
  )
}

# --- a: nested cross-validation ------------------------------------------------

row_labels <- c(
  DeCovarT = "DeCovarT, \u03bb from the bulk samples",
  "DeCovarT, \u03bb from the calibration patients",
  `RNA-Sieve` = "RNA-Sieve",
  MEAD = "MEAD",
  BayesPrism = "BayesPrism"
)
names(row_labels)[[2L]] <- by_calibration
row_colours <- c(method_colours, method_colours[["DeCovarT"]])
names(row_colours)[[length(row_colours)]] <- by_calibration
a <- read_table("a_rmse")
a_exact <- read_table("a_rmse_exact")
a$method <- factor(a$method, rev(names(row_labels)))
a_exact$method <- factor(a_exact$method, levels(a$method))
a_mean <- by_group(a, c("resolution", "method"), function(x) {
  data.frame(rmse = sqrt(mean(x$rmse^2)))
})
panel_a <- ggplot(a, aes(rmse, method, colour = method)) +
  geom_point(
    position = position_jitter(height = 0.16, width = 0, seed = 1L),
    size = 0.8,
    stroke = 0,
    alpha = 0.55
  ) +
  geom_segment(
    data = a_mean,
    aes(
      x = rmse,
      xend = rmse,
      y = as.integer(method) - 0.3,
      yend = as.integer(method) + 0.3
    ),
    linewidth = 0.6
  ) +
  geom_point(
    data = a_exact,
    shape = 23,
    fill = "white",
    size = 1.3,
    stroke = 0.4
  ) +
  scale_colour_manual(values = row_colours) +
  scale_y_discrete(
    labels = function(x) sprintf("{%s %s}", row_colours[x], row_labels[x])
  ) +
  log_scale(expand = expansion(mult = 0.06)) +
  facet_wrap(
    ~resolution,
    nrow = 1L,
    labeller = labeller(resolution = resolution_facet)
  ) +
  labs(x = "RMSE of the proportions (log scale)", y = NULL) +
  theme_slide() +
  theme(
    axis.text.y = marquee_text(margin = margin(0, 0.8, 0, 0, "mm")),
    strip.text = element_text(face = "plain"),
    panel.grid.major.y = element_blank(),
    panel.spacing.x = unit(2.5, "mm"),
    plot.margin = margin(0.5, 1, 0.5, 0.5, "mm")
  )
save_panel(panel_a, "a_rmse", 92, 34)

calib <- read_table("a_calibration")
calib <- by_group(calib, c("resolution", "method", "stage"), function(x) {
  data.frame(coverage = mean(x$coverage), width = mean(x$width))
})
wide <- merge(
  calib[calib$stage == "before", ],
  calib[calib$stage == "after", ],
  by = c("resolution", "method"),
  suffixes = c("", "_after")
)
wide$label <- ifelse(
  wide$method == by_calibration,
  "\u03bb calibrated",
  wide$method
)
# Side of the open circle on which each name leaves the arrows free.
name_side <- list(
  broad = list(
    DeCovarT = c(0.3, 1.35),
    calibrated = c(1.06, -0.1),
    `RNA-Sieve` = c(1.15, 0.4),
    BayesPrism = c(0.35, 1.35)
  ),
  fine = list(
    DeCovarT = c(1.3, 1),
    calibrated = c(1.06, -0.1),
    `RNA-Sieve` = c(-0.05, 1.2),
    BayesPrism = c(0.35, 1.35)
  )
)
side <- Map(
  function(resolution, method) {
    key <- if (method == by_calibration) "calibrated" else method
    name_side[[resolution]][[key]] %||% c(0.5, 1.35)
  },
  wide$resolution,
  wide$method
)
wide$hjust <- vapply(side, `[[`, 0, 1L)
wide$vjust <- vapply(side, `[[`, 0, 2L)
panel_calib <- ggplot(wide, aes(colour = method)) +
  geom_hline(
    yintercept = 0.95,
    linetype = "22",
    linewidth = 0.35,
    colour = colour_ink
  ) +
  geom_segment(
    aes(x = width, y = coverage, xend = width_after, yend = coverage_after),
    linewidth = 0.4,
    linetype = ifelse(wide$method == by_calibration, "32", "solid"),
    arrow = grid::arrow(length = unit(1.1, "mm"), type = "closed")
  ) +
  geom_point(
    aes(width, coverage),
    shape = 21,
    fill = "white",
    size = 1.3,
    stroke = 0.45
  ) +
  marquee::geom_marquee(
    aes(width, coverage, label = label, hjust = hjust, vjust = vjust),
    size = mm_text(small),
    family = font_family
  ) +
  scale_colour_manual(values = row_colours) +
  log_scale(expand = expansion(mult = c(0.18, 0.12))) +
  scale_y_continuous(
    limits = c(-0.08, 1),
    breaks = c(0, 0.25, 0.5, 0.75, 0.95),
    labels = c("0", ".25", ".50", ".75", ".95"),
    expand = expansion(mult = c(0.02, 0.04))
  ) +
  facet_wrap(
    ~resolution,
    nrow = 1L,
    labeller = labeller(resolution = resolution_facet)
  ) +
  labs(x = "mean width of the 95% interval (log scale)", y = "coverage") +
  theme_slide() +
  theme(
    strip.text = element_text(face = "plain"),
    panel.spacing.x = unit(2.5, "mm"),
    plot.margin = margin(0.5, 1, 0.5, 0.5, "mm")
  )
save_panel(panel_calib, "a_calib", 84, 44)

# --- c: another cohort ---------------------------------------------------------

cohort <- read_table("c_external")
other <- cohort[cohort$bulk == "other cohort", ]
cohort$method <- factor(
  cohort$method,
  names(sort(tapply(log(other$rmse), other$method, mean), decreasing = TRUE))
)
span <- stats::reshape(
  cohort[c("bulk", "resolution", "method", "rmse")],
  idvar = c("resolution", "method"),
  timevar = "bulk",
  direction = "wide"
)
panel_c <- ggplot(cohort, aes(rmse, method, colour = method)) +
  geom_segment(
    data = span,
    aes(x = `rmse.same cells`, xend = `rmse.other cohort`, yend = method),
    linewidth = 0.5,
    alpha = 0.6
  ) +
  geom_point(aes(shape = bulk), size = 1.3, stroke = 0.4, fill = "white") +
  scale_colour_manual(values = method_colours) +
  scale_shape_manual(values = c(`same cells` = 23, `other cohort` = 16)) +
  scale_y_discrete(labels = method_label) +
  log_scale(expand = expansion(mult = 0.05)) +
  facet_wrap(
    ~resolution,
    nrow = 1L,
    labeller = labeller(resolution = resolution_facet)
  ) +
  labs(x = "RMSE of the proportions (log scale)", y = NULL) +
  theme_slide() +
  theme(
    axis.text.y = marquee_text(margin = margin(0, 0.8, 0, 0, "mm")),
    strip.text = element_text(face = "plain"),
    panel.grid.major.y = element_line(linewidth = 0.2),
    panel.spacing.x = unit(2.5, "mm"),
    plot.margin = margin(0.5, 1, 0.5, 0.5, "mm")
  )
save_panel(panel_c, "c", 96, 76)

# --- b: cell size --------------------------------------------------------------

size <- read_table("b_cell_size")
truth <- unique(size[c("cell_type", "truth", "rna_share")])
levels_b <- truth$cell_type[order(truth$rna_share)]
size$cell_type <- factor(size$cell_type, levels_b)
truth$cell_type <- factor(truth$cell_type, levels_b)
signature_shapes <- c(raw = 21, corrected = 4, normalised = 16)
size$signature <- factor(size$signature, names(signature_shapes))
nudge <- c(raw = 0.2, corrected = -0.2, normalised = 0)
panel_b <- ggplot(size, aes(estimate, as.integer(cell_type))) +
  geom_vline(
    xintercept = truth$truth[[1L]],
    linetype = "22",
    linewidth = 0.35,
    colour = colour_ink
  ) +
  geom_segment(
    data = truth,
    aes(
      x = rna_share,
      xend = rna_share,
      y = as.integer(cell_type) - 0.38,
      yend = as.integer(cell_type) + 0.38
    ),
    linewidth = 1.3,
    colour = "#cfc6b4"
  ) +
  geom_point(
    aes(
      y = as.integer(cell_type) + nudge[as.character(signature)],
      shape = signature,
      colour = cell_type
    ),
    fill = "white",
    size = 1.4,
    stroke = 0.45
  ) +
  scale_shape_manual(values = signature_shapes) +
  scale_colour_manual(values = lineage_colours) +
  scale_y_continuous(
    breaks = seq_along(levels_b),
    labels = type_label(levels_b),
    expand = expansion(add = 0.6)
  ) +
  scale_x_continuous(
    breaks = scales::breaks_extended(4L),
    labels = scales::label_number(drop0trailing = TRUE),
    limits = c(0, NA),
    expand = expansion(mult = c(0.02, 0.05))
  ) +
  labs(x = "mean estimated proportion", y = NULL) +
  theme_slide() +
  theme(
    axis.text.y = marquee_text(margin = margin(0, 0.8, 0, 0, "mm")),
    panel.grid.major.y = element_blank(),
    plot.margin = margin(0.5, 2, 0.5, 0.5, "mm")
  )
save_panel(panel_b, "b", 76, 44)

# --- d: absent types -----------------------------------------------------------

resolution_colours <- c(broad = "#4F7C94", fine = "#12324A")
absent <- read_table("d_absent")
absent$x <- 100 *
  absent$share +
  ifelse(absent$resolution == "fine", 0.09, -0.09) +
  ifelse(absent$absent == 2, -0.36, 0)
one <- absent[absent$absent == 1, ]
panel_d <- ggplot(absent, aes(x, rejected, colour = resolution)) +
  geom_hline(
    yintercept = 0.05,
    linetype = "22",
    linewidth = 0.35,
    colour = colour_ink
  ) +
  geom_line(data = one, linewidth = 0.45) +
  geom_linerange(aes(ymin = lower, ymax = upper), linewidth = 0.35) +
  geom_point(
    aes(shape = factor(absent)),
    fill = "white",
    size = 1.3,
    stroke = 0.45
  ) +
  geom_text(
    data = one[one$share == max(one$share), ],
    aes(
      x = 5.2,
      y = ifelse(resolution == "broad", 0.9, 0.8),
      label = resolution_labels[resolution]
    ),
    hjust = 1,
    size = mm_text(small),
    family = font_family
  ) +
  scale_colour_manual(values = resolution_colours) +
  scale_shape_manual(values = c(`1` = 16, `2` = 21)) +
  scale_x_continuous(breaks = c(0, 0.5, 1, 2, 5)) +
  scale_y_continuous(
    limits = c(0, 1),
    breaks = c(0.05, 0.25, 0.5, 0.75, 1),
    labels = c(".05", ".25", ".50", ".75", "1")
  ) +
  labs(
    x = "true proportion of the tested type (%)",
    y = "share rejected at 5%"
  ) +
  theme_slide() +
  theme(plot.margin = margin(0.5, 1, 0.5, 0.5, "mm"))
save_panel(panel_d, "d", 74, 33)

# --- e: scale factors ------------------------------------------------------------

scales_d <- read_table("e_scales")
scales_d$cells <- factor(scales_d$n_cells)
dodge <- position_dodge(width = 0.55)
scale_shapes <- c(oracle = 21, profiled = 16)
facet_dispersion <- function(x) {
  ifelse(x == "1", "\u03c6 = n", sprintf("\u03c6 = %s n", x))
}
base_e <- list(
  scale_shape_manual(values = scale_shapes),
  facet_wrap(
    ~dispersion,
    nrow = 1L,
    labeller = labeller(dispersion = facet_dispersion)
  ),
  theme_slide(),
  theme(
    strip.text = element_text(face = "plain"),
    panel.grid.major.x = element_blank(),
    panel.spacing.x = unit(2.5, "mm"),
    plot.margin = margin(0.5, 1, 0.3, 0.5, "mm")
  )
)
panel_width <- ggplot(scales_d, aes(cells, width, shape = scales)) +
  geom_point(
    position = dodge,
    fill = "white",
    colour = method_colours[["DeCovarT"]],
    size = 1.4,
    stroke = 0.45
  ) +
  scale_y_log10(
    breaks = c(0.01, 0.03, 0.1, 0.3),
    labels = c(".01", ".03", ".1", ".3"),
    expand = expansion(mult = 0.12)
  ) +
  labs(x = NULL, y = "mean width") +
  base_e +
  theme(axis.text.x = element_blank())
panel_cover <- ggplot(scales_d, aes(cells, coverage, shape = scales)) +
  geom_hline(
    yintercept = 0.95,
    linetype = "22",
    linewidth = 0.35,
    colour = colour_ink
  ) +
  geom_linerange(
    aes(
      ymin = pmax(0, coverage - 1.96 * coverage_se),
      ymax = pmin(1, coverage + 1.96 * coverage_se)
    ),
    position = dodge,
    colour = method_colours[["DeCovarT"]],
    linewidth = 0.35
  ) +
  geom_point(
    position = dodge,
    fill = "white",
    colour = method_colours[["DeCovarT"]],
    size = 1.4,
    stroke = 0.45
  ) +
  labs(x = "cells per bulk sample", y = "coverage") +
  base_e +
  theme(strip.text = element_blank())
save_panel(
  patchwork::wrap_plots(panel_width, panel_cover, ncol = 1L) +
    patchwork::plot_annotation(
      theme = theme(plot.background = element_rect(fill = NA, colour = NA))
    ),
  "e",
  74,
  36
)
