#!/usr/bin/env Rscript
# Supplementary figure, advanced simulation (article/decovart-appendix.tex,
# Appendix C): the hierarchical advanced simulation, J = 4 cell types in two lineages, single-cell law (vignettes/R3-advanced-simulation.qmd).
# This script draws the ggplot2 glyphs and writes values.tex; the lineage
# tree, the boxes, the gauges and the layout are drawn by
# article/scripts/C_advanced_simulation.tex.
#
#   b_prof_<k>   expected profile log-likelihood along balance k (full
#                model, GLS frozen at p*), anchor scenario
#   c_proj_<k>   MclustDR projection of purified profiles, only the pair (or
#                the two lineages, b3) compared by contrast k in colour
#   c_dots_<k>   Monte Carlo estimates of the contrast for 14 methods, those
#                of Figures 3 and 4 that need neither donors nor counts (quantile
#                dot plots, 50 dots), RMSE at right
#   c_ci_<k>     mean 95% intervals of DeCovarT (LR inversion, bootstrap,
#                Wald), coverage at right
#   d            RMSE relative to DeCovarT, per contrast and method, at the
#                three numbers of cells
#   e            RMSE of the two child contrasts against their Cramer-Rao SD
#   f            DeCovarT interval calibration on the child contrasts: mean
#                width / Cramer-Rao width against coverage, coloured by the
#                entropy of the composition, one facet per interval
#
# Anchor of panels b and c: EEV, rho_12 = 0.90, G = 80, n = 250,
# composition C3 = (0.45, 0.10, 0.35, 0.10). Panels d-f: the 36 EEV
# scenarios with rho_12 = 0.90. WLS and GLS take their covariance at the lsei
# estimate, as in Figures 3 and 4; the GLS of panels b and e takes it at the true
# composition.
#
# Two steps, both run by default (step=data,draw; panel_data.R):
#   data  reads output/C_advanced_simulation/C_advanced_simulation_benchmark.rds
#         and C_advanced_simulation_lr_contrasts.rds (DVC; scripts/
#         C_advanced_simulation.R, 1,000 bulks per scenario; LR intervals of the
#         contrasts on the same bulks) and writes the tables of
#         article/figs/C_advanced_simulation/data (Git). Those of the appendix
#         figure (C_advanced_simulation_appendix.R) come from here too:
#         scenarios (design, information, Cramer-Rao widths), rmse, estimates
#         and truth (scenario of panels b, c), intervals (mean bounds, coverage),
#         projection, directions, correlation, profiles
#   draw  reads these tables only
#
# Build, from the DeCovarT repository root:
#   Rscript --no-save --no-restore article/scripts/C_advanced_simulation.R
#   cd article/scripts && latexmk -lualatex -outdir=../figs C_advanced_simulation.tex
#   latexmk -c -outdir=../figs C_advanced_simulation.tex
#   cd ../figs && pdftocairo -svg C_advanced_simulation.pdf C_advanced_simulation.svg

source(file.path("article", "scripts", "fig03_simbu_style.R"))

steps <- arg_value("step", c("data", "draw"))
out_dir <- file.path("article", "figs", "C_advanced_simulation")
data_dir <- file.path(out_dir, "data")
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)

# --- Design of the figure -------------------------------------------------------

anchor <- list(
  cov_family = "EEV",
  rho = 0.90,
  n_genes = 80L,
  n_cells = 250L,
  composition = "C3"
)
contrasts <- c(b3 = "parents", b2 = "CT3 - CT4", b1 = "CT1 - CT2") # row order
contrast_tex <- c(b3 = "parents", b2 = "CT3−CT4", b1 = "CT1−CT2")
# Shown methods: names, order and colours of Figures 3 and 4.
shown <- c(
  lsei = "lsei",
  DECALS = "DECALS",
  NNLS = "NNLS",
  `WLS (feasible)` = "WLS",
  `GLS (feasible)` = "GLS",
  RLM = "RLM",
  DWLS = "DWLS",
  `DeMixSC (wNNLS)` = "DeMixSC",
  SCDC = "SCDC",
  CIBERSORT = "CIBERSORT",
  `RNA-Sieve` = "RNA-Sieve",
  ReDeconv = "ReDeconv",
  `Diagonal likelihood` = "Diagonal likelihood",
  `DeCovarT (L-BFGS-B)` = "DeCovarT"
)
method_order <- in_order(shown)
n_cells <- c(250L, 1000L, 4000L)
# Cell types and lineages (after inspiration/cell_lauout_scehma.svg).
type_colours <- c(
  CT1 = "#D55E00",
  CT2 = "#F2A65A",
  CT3 = "#2B5C8A",
  CT4 = "#8DB7DE",
  `lineage A` = "#D55E00",
  `lineage B` = "#497DAD",
  other = "#C9C9C9"
)
# Interval rows as fig02 (forest_rows): yellow to red, LR inversion first.
ci_rows <- tibble::tibble(
  method = c("profile", "bootstrap", "wald"),
  ci = c("LR inversion", "bootstrap", "Wald"),
  colour = colorspace::sequential_hcl(7L, palette = "YlOrRd", rev = TRUE)[c(
    3L,
    5L,
    6L
  )]
)
ci_rows$text <- colorspace::darken(ci_rows$colour, 0.3)
ci_colours <- stats::setNames(ci_rows$colour, ci_rows$ci)

# --- data: the tables of the panels ---------------------------------------------

if ("data" %in% steps) {
  pkgload::load_all(".", quiet = TRUE)
  # Builders and C_* constants only (guarded main).
  source(file.path("scripts", "C_advanced_simulation.R"))
  b <- readRDS(file.path(
    "output",
    "C_advanced_simulation",
    "C_advanced_simulation_benchmark.rds"
  ))
  lr <- readRDS(file.path(
    "output",
    "C_advanced_simulation",
    "C_advanced_simulation_lr_contrasts.rds"
  ))
  stopifnot(nrow(b$config) == 144L, b$meta$n_replicates == 1000L)
  cfg <- b$config[b$config$rho == anchor$rho, ]
  eev <- cfg$ID[cfg$cov_family == "EEV"]
  id_anchor <- cfg$ID[
    cfg$cov_family == anchor$cov_family &
      cfg$n_genes == anchor$n_genes &
      cfg$n_cells == anchor$n_cells &
      cfg$composition == anchor$composition
  ]
  stopifnot(length(id_anchor) == 1L)
  cfg$anchor <- cfg$ID == id_anchor
  write_table(cfg, "scenarios", digits = 8)

  # Every algorithm and both families (EEE feeds the appendix figure).
  rmse <- C_rmse(list(
    optimisation = b$optimisation[b$optimisation$ID %in% cfg$ID, ],
    theta_true = b$theta_true[cfg$ID],
    config = cfg
  ))
  write_table(
    rmse[
      rmse$target %in% contrasts,
      c("ID", "algorithm", "target", "bias", "rmse", "rmse_ref", "mcse")
    ],
    "rmse",
    digits = 8
  )

  # Contrast estimates at the anchor, every bulk.
  opt <- b$optimisation[
    b$optimisation$ID == id_anchor &
      b$optimisation$algorithm %in% names(shown),
  ]
  write_table(
    data.frame(
      algorithm = rep(opt$algorithm, length(contrasts)),
      sample_id = rep(opt$sample_id, length(contrasts)),
      target = rep(contrasts, each = nrow(opt)),
      estimate = as.numeric(
        as.matrix(opt[C_TYPES]) %*% t(C_TARGETS[contrasts, ])
      )
    ),
    "estimates",
    digits = 5
  )
  th <- b$theta_true[[id_anchor]]
  write_table(
    data.frame(
      target = unname(contrasts),
      truth = drop(C_TARGETS[contrasts, ] %*% th$p[C_TYPES])
    ),
    "truth"
  )

  # Contrast intervals of DeCovarT: Wald and bootstrap from the benchmark, LR
  # inversion from the second file (same bulks). Means over the bulks where the
  # interval exists.
  cols <- c("ID", "method", "target", "estimate", "truth", "lower", "upper")
  ci <- b$contrast_intervals
  ci <- ci[
    ci$ID %in%
      eev &
      ci$target %in% contrasts &
      ci$method %in% c("wald", "bootstrap"),
    cols
  ]
  stopifnot(setequal(unique(lr$ID), eev), all(table(lr$ID) == 3000L))
  ci <- dplyr::bind_rows(ci, lr[, cols])
  ci <- ci[is.finite(ci$lower) & is.finite(ci$upper), ]
  write_table(
    dplyr::summarise(
      ci,
      bulks = dplyr::n(),
      coverage = mean(.data$lower <= .data$truth & .data$truth <= .data$upper),
      estimate = mean(.data$estimate),
      lower = mean(.data$lower),
      upper = mean(.data$upper),
      .by = c("ID", "method", "target")
    ),
    "intervals",
    digits = 8
  )

  # MclustDR projection of purified profiles at the anchor (independent of
  # the composition and of n under EEV).
  draws <- withr::with_seed(
    20261211L,
    do.call(
      rbind,
      lapply(1:4, function(j) {
        MASS::mvrnorm(400L, th$mu[, j], th$sigma[,, j])
      })
    )
  )
  class <- factor(rep(C_TYPES, each = 400L))
  dr <- withr::with_package("mclust", {
    da <- mclust::MclustDA(
      draws,
      class,
      modelType = "EDDA",
      modelNames = "VVV",
      verbose = FALSE
    )
    mclust::MclustDR(da, lambda = 1)
  })
  write_table(
    data.frame(
      cell_type = class,
      dim_1 = dr$dir[, 1L],
      dim_2 = dr$dir[, 2L]
    ),
    "projection",
    digits = 6
  )
  write_table(
    data.frame(
      direction = seq_along(dr$evalues),
      share = dr$evalues / sum(dr$evalues)
    ),
    "directions",
    digits = 6
  )

  # Centred Pearson correlation of the mean profiles (tree labels of panel a).
  corr <- stats::cor(th$mu)
  dimnames(corr) <- list(C_TYPES, C_TYPES)
  write_table(
    data.frame(cell_type = C_TYPES, corr, check.names = FALSE),
    "correlation",
    digits = 8
  )

  rm(b, lr, ci, opt, rmse)
  invisible(gc())

  # Expected profile log-likelihoods along each balance: several minutes, so
  # only when the table does not exist (delete it to compute it again).
  if (!file.exists(file.path(data_dir, "profiles.csv"))) {
    profiles <- profile_scenario(
      g = anchor$n_genes,
      rho = anchor$rho,
      comp = anchor$composition,
      n = anchor$n_cells
    )
    write_table(
      profiles[
        profiles$surface == "expected" & profiles$model != "diagonal",
        c("model", "balance", "z", "z_star", "total")
      ],
      "profiles",
      digits = 12
    )
  }
}
if (!"draw" %in% steps) {
  quit("no")
}

# --- draw ------------------------------------------------------------------------

cfg <- read_table("scenarios")
anc <- cfg[cfg$anchor, ]
rmse <- read_table("rmse")
corr <- as.matrix(read_table("correlation")[-1L])
rownames(corr) <- colnames(corr)
directions <- read_table("directions")
cat(sprintf(
  "a: centred Pearson correlation of the mean profiles: CT1-CT2 %.3f, CT3-CT4 %.3f, between lineages [%.3f, %.3f]\n",
  corr["CT1", "CT2"],
  corr["CT3", "CT4"],
  min(corr[1:2, 3:4]),
  max(corr[1:2, 3:4])
))
cat(sprintf(
  "c: MclustDR direction shares %s\n",
  paste(sprintf("%.3f", directions$share[1:3]), collapse = ", ")
))

# --- b: profile log-likelihood along each balance ------------------------------

prof <- read_table("profiles")
prof$value <- prof$total -
  stats::ave(prof$total, prof$balance, prof$model, FUN = max)
prof$model <- factor(
  prof$model,
  c("GLS (frozen at p*)", "full"),
  c("GLS, frozen at p*", "full likelihood")
)
for (k in names(contrasts)) {
  pk <- prof[prof$balance == k, ]
  pk$dz <- pk$z - pk$z_star
  panel <- ggplot(pk, aes(dz, value, colour = model, linetype = model)) +
    geom_vline(
      xintercept = 0,
      colour = colour_ink,
      linewidth = 0.25,
      linetype = "22"
    ) +
    geom_line(linewidth = 0.6) +
    scale_colour_manual(
      values = c(
        `GLS, frozen at p*` = "#4D4D4D",
        `full likelihood` = method_colours[["DeCovarT"]]
      )
    ) +
    scale_linetype_manual(
      values = c(`GLS, frozen at p*` = "42", `full likelihood` = "solid")
    ) +
    coord_cartesian(ylim = c(-6, 0.2), expand = FALSE) +
    scale_y_continuous(breaks = c(-6, -3, 0)) +
    labs(
      x = sprintf("balance %s, distance to the truth", k),
      y = "log-lik. (nats)"
    ) +
    theme_slide(5.5) +
    theme(
      axis.title = element_text(size = 5.5),
      panel.grid.major.x = element_blank()
    )
  save_panel(panel, paste0("b_prof_", k), 36, 18)
}

# --- c: projections, estimates, intervals ------------------------------------------

projection <- read_table("projection")
groups <- list(
  b3 = c(
    CT1 = "lineage A",
    CT2 = "lineage A",
    CT3 = "lineage B",
    CT4 = "lineage B"
  ),
  b2 = c(CT1 = "other", CT2 = "other", CT3 = "CT3", CT4 = "CT4"),
  b1 = c(CT1 = "CT1", CT2 = "CT2", CT3 = "other", CT4 = "other")
)
for (k in names(contrasts)) {
  pr <- projection
  pr$group <- unname(groups[[k]][as.character(pr$cell_type)])
  pr$shown <- pr$group != "other"
  pr <- pr[order(pr$shown), ]
  # one 95% ellipse per compared group: per cell type for b1, b2, per lineage for b3
  panel <- ggplot(pr, aes(dim_1, dim_2)) +
    geom_point(aes(colour = group), size = 0.25, alpha = 0.55, stroke = 0) +
    stat_ellipse(
      data = pr[pr$shown, ],
      aes(colour = group, group = group),
      level = 0.95,
      linewidth = 0.5
    ) +
    scale_colour_manual(values = type_colours) +
    coord_cartesian(expand = TRUE) +
    theme_void() +
    theme(legend.position = "none", plot.margin = margin(0, 0, 0, 0))
  save_panel(panel, paste0("c_proj_", k), 32, 32)
}

est <- read_table("estimates")
est$method <- factor(shown[est$algorithm], rev(method_order))
truth <- read_table("truth")
anchor_rmse <- rmse[rmse$ID == anc$ID, ]
intervals <- read_table("intervals")
ci_anchor <- intervals[intervals$ID == anc$ID, ]
anchor_ci <- list()
for (k in names(contrasts)) {
  tgt <- contrasts[[k]]
  tr <- truth$truth[truth$target == tgt]
  ek <- est[est$target == tgt, ]
  rk <- anchor_rmse[
    anchor_rmse$target == tgt & anchor_rmse$algorithm %in% names(shown),
  ]
  rk <- stats::setNames(rk$rmse, shown[rk$algorithm])
  # 50 quantile dots per method. Window: outermost dots of every method but the
  # two with the largest errors (CIBERSORT, SCDC), widened to hold the truth;
  # the dots beyond it are not drawn.
  dk <- do.call(
    rbind,
    lapply(split(ek, ek$method), function(x) {
      data.frame(
        method = x$method[[1L]],
        estimate = stats::quantile(
          x$estimate,
          stats::ppoints(50L),
          names = FALSE
        )
      )
    })
  )
  lim <- range(dk$estimate[!dk$method %in% c("CIBERSORT", "SCDC")], tr)
  lim <- lim + c(-1, 1) * 0.06 * diff(lim)
  kept <- dk$estimate >= lim[[1L]] & dk$estimate <= lim[[2L]]
  cat("c", tgt, "- dots beyond the window:\n")
  print(table(droplevels(dk$method[!kept])))
  true_line <- geom_vline(
    xintercept = tr,
    linetype = "22",
    linewidth = 0.35,
    colour = colour_ink
  )
  x_axis <- theme(
    axis.line.x = element_line(colour = colour_ink, linewidth = 0.25),
    axis.ticks.x = element_line(colour = colour_ink, linewidth = 0.25),
    axis.ticks.length.x = unit(0.6, "mm"),
    axis.title.x = element_text(size = 5.5, margin = margin(0.5, 0, 0, 0))
  )
  dots <- ggplot(dk[kept, ], aes(estimate, method, fill = method)) +
    true_line +
    ggdist::geom_dots(
      side = "top",
      scale = 0.95,
      linewidth = 0,
      binwidth = unit(0.62, "mm"),
      overflow = "compress",
      na.rm = TRUE,
      # The dots rise from their row: lower them to face its label.
      position = position_nudge(y = -0.3)
    ) +
    annotate(
      "text",
      x = tr,
      y = Inf,
      label = "truth",
      vjust = -0.2,
      size = 5.5 / .pt,
      family = font_family,
      colour = colour_ink
    ) +
    scale_fill_manual(values = method_colours) +
    scale_y_discrete(
      labels = method_label,
      expand = expansion(add = c(0.6, 0.8)),
      sec.axis = dup_axis(
        name = NULL,
        labels = sprintf("%.3f", rk[rev(method_order)])
      )
    ) +
    scale_x_continuous(expand = c(0, 0)) +
    coord_cartesian(xlim = lim, clip = "off") +
    labs(
      x = sprintf("estimate of %s", contrast_tex[[k]]),
      y = NULL,
      subtitle = "RMSE"
    ) +
    theme_slide(5.5) +
    x_axis +
    theme(
      panel.grid.major = element_blank(),
      plot.title.position = "plot",
      plot.subtitle = element_text(
        hjust = 1,
        face = "bold",
        size = 5.5,
        margin = margin(0, 0, 0.3, 0, "mm")
      ),
      axis.text.y.left = marquee_text(
        size = 5.5,
        margin = margin(0, 0.8, 0, 0, "mm")
      ),
      axis.text.y.right = element_text(colour = colour_ink, hjust = 0),
      plot.margin = margin(0.3, 0.3, 0.3, 0.3, "mm")
    )
  save_panel(dots, paste0("c_dots_", k), 72, 44)

  # Mean 95% intervals of DeCovarT over the bulks where the interval exists.
  ck <- ci_anchor[ci_anchor$target == tgt, ]
  rows <- dplyr::inner_join(ck, ci_rows, by = "method") |>
    dplyr::rename(est = "estimate", lo = "lower", hi = "upper", n = "bulks")
  rows$ci <- factor(rows$ci, rev(ci_rows$ci))
  anchor_ci[[k]] <- dplyr::mutate(rows, target = tgt)
  cat(sprintf(
    "c %s: truth %.3f; %s\n",
    tgt,
    tr,
    paste(
      sprintf(
        "%s width %.3f cov %.3f (n %d)",
        rows$ci,
        rows$hi - rows$lo,
        rows$coverage,
        rows$n
      ),
      collapse = "; "
    )
  ))
  cut_arrow <- grid::arrow(length = unit(0.8, "mm"), type = "closed")
  rows$lo_c <- pmax(rows$lo, lim[[1L]])
  rows$hi_c <- pmin(rows$hi, lim[[2L]])
  forest <- ggplot(rows, aes(y = ci, colour = colour)) +
    true_line +
    geom_segment(
      data = rows[rows$lo < lim[[1L]], ],
      aes(x = est, xend = lo_c, yend = ci),
      linewidth = 0.6,
      arrow = cut_arrow
    ) +
    geom_segment(
      data = rows[rows$hi > lim[[2L]], ],
      aes(x = est, xend = hi_c, yend = ci),
      linewidth = 0.6,
      arrow = cut_arrow
    ) +
    # shortcut: only the 95% bounds are stored, so one level is drawn
    ggdist::geom_pointinterval(
      aes(x = est, xmin = lo_c, xmax = hi_c),
      linewidth = 0.7,
      point_size = 1.4,
      shape = 21,
      stroke = 0.5,
      point_fill = "white",
      point_colour = colour_ink
    ) +
    scale_colour_identity() +
    scale_y_discrete(
      expand = expansion(add = c(0.6, 0.6)),
      sec.axis = dup_axis(
        name = NULL,
        labels = sprintf(
          "%.0f%%",
          100 * rows$coverage[match(levels(rows$ci), as.character(rows$ci))]
        )
      )
    ) +
    coord_cartesian(xlim = lim, expand = FALSE, clip = "off") +
    labs(
      x = sprintf("DeCovarT interval of %s", contrast_tex[[k]]),
      y = NULL,
      subtitle = "coverage"
    ) +
    theme_slide(5.5) +
    x_axis +
    theme(
      panel.grid.major = element_blank(),
      plot.title.position = "plot",
      plot.subtitle = element_text(
        hjust = 1,
        face = "bold",
        size = 5.5,
        margin = margin(0, 0, 0.3, 0, "mm")
      ),
      axis.text.y.left = element_text(
        colour = rev(ci_rows$text),
        face = "bold"
      ),
      axis.text.y.right = element_text(colour = colour_ink, hjust = 0),
      plot.margin = margin(0.3, 0.3, 0.3, 0.3, "mm")
    )
  save_panel(forest, paste0("c_ci_", k), 50, 22)
}
anchor_ci <- dplyr::bind_rows(anchor_ci)

# --- d: RMSE relative to DeCovarT --------------------------------------------------

# As Figure 3c: one row per method, one symbol per number of cells. Symbol:
# geometric mean of the ratio over the 12 scenarios with that number of cells
# (3 numbers of genes, 4 compositions); segment: range over the 36 scenarios.
rel <- rmse[
  rmse$ID %in%
    cfg$ID[cfg$cov_family == "EEV"] &
    rmse$algorithm %in% names(shown),
]
rel$method <- shown[rel$algorithm]
rel <- merge(
  rel[c("ID", "target", "method", "rmse")],
  stats::setNames(
    rel[rel$method == "DeCovarT", c("ID", "target", "rmse")],
    c("ID", "target", "rmse_dc")
  )
)
rel <- merge(rel[rel$method != "DeCovarT", ], cfg[c("ID", "n_cells")])
rel$ratio <- rel$rmse / rel$rmse_dc
rel$contrast <- factor(rel$target, rev(contrasts), rev(contrast_tex))
rel$model <- factor(method_model[rel$method], rev(names(model_short)))
rel$method <- factor(rel$method, rev(method_order))
rel$cells <- factor(rel$n_cells, n_cells)
by_n <- dplyr::summarise(
  rel,
  scenarios = dplyr::n(),
  ratio = exp(mean(log(.data$ratio))),
  .by = c("contrast", "model", "method", "cells")
)
span <- dplyr::summarise(
  rel,
  lo = min(.data$ratio),
  hi = max(.data$ratio),
  .by = c("contrast", "model", "method")
)
stopifnot(nrow(rel) == 36L * 3L * 13L, by_n$scenarios == 12L)
cat("d: ratio by method and contrast (range over the 36 scenarios):\n")
print(as.data.frame(span[order(span$contrast, span$method), ]), digits = 3)
# Beyond this ratio the axis is cut: an arrow, and the range of the symbols.
cut_at <- 12
span$cut <- span$hi > cut_at
beyond <- dplyr::summarise(
  by_n[by_n$ratio > cut_at, ],
  label = if (dplyr::n() == 1L) {
    sprintf("%.0f", .data$ratio)
  } else {
    sprintf("%.0f to %.0f", min(.data$ratio), max(.data$ratio))
  },
  .by = c("contrast", "model", "method")
)
cells_colours <- stats::setNames(c("#9DB4C0", "#4F7C94", "#12324A"), n_cells)
cells_shapes <- stats::setNames(c(16, 17, 15), n_cells)
panel <- ggplot(by_n[by_n$ratio <= cut_at, ], aes(ratio, method)) +
  geom_rect(
    data = data.frame(
      model = factor(unique(as.character(rel$model)), levels(rel$model))
    ),
    aes(xmin = I(0), xmax = I(1), ymin = -Inf, ymax = Inf, fill = model),
    inherit.aes = FALSE,
    alpha = 0.13
  ) +
  geom_vline(
    xintercept = 1,
    linetype = "22",
    linewidth = 0.35,
    colour = colour_ink
  ) +
  geom_segment(
    data = span[!span$cut, ],
    aes(x = lo, xend = hi, yend = method),
    colour = "#bdb6a8",
    linewidth = 0.6
  ) +
  geom_segment(
    data = span[span$cut, ],
    aes(x = pmin(lo, cut_at * 0.8), xend = cut_at, yend = method),
    colour = "#bdb6a8",
    linewidth = 0.6,
    arrow = grid::arrow(length = unit(0.9, "mm"), type = "closed")
  ) +
  geom_point(aes(colour = cells, shape = cells), size = 1.15, stroke = 0) +
  geom_text(
    data = beyond,
    aes(x = cut_at * 0.72, label = label),
    hjust = 1,
    size = mm_text(5.5),
    family = font_family,
    colour = colour_ink
  ) +
  scale_fill_manual(values = model_colours, guide = "none") +
  scale_colour_manual("n", values = cells_colours) +
  scale_shape_manual("n", values = cells_shapes) +
  scale_y_discrete(labels = method_label) +
  scale_x_log10(
    limits = c(min(span$lo) * 0.95, cut_at),
    breaks = c(1, 2, 5, 10),
    expand = c(0, 0)
  ) +
  facet_grid(model ~ contrast, scales = "free_y", space = "free_y") +
  labs(x = "RMSE / RMSE of DeCovarT (log scale)", y = NULL) +
  theme_slide(6) +
  theme(
    axis.text.y = marquee_text(size = 5.5, margin = margin(0, 0.8, 0, 0, "mm")),
    strip.text.x = element_text(size = 5.5),
    strip.text.y = element_blank(),
    panel.grid.major.y = element_blank(),
    panel.spacing.y = unit(0.4, "mm"),
    panel.spacing.x = unit(1.5, "mm"),
    legend.position = "bottom",
    legend.key.size = unit(2.6, "mm"),
    legend.text = element_text(size = 5.5),
    legend.title = element_text(size = 5.5, face = "italic"),
    legend.margin = margin(-1, 0, 0, 0, "mm")
  )
save_panel(panel, "d", 78, 61)

# --- e: RMSE against the contrast-specific Cramer-Rao SD -----------------------------

z <- stats::qnorm(0.975)
child <- c("CT3 - CT4", "CT1 - CT2")
rm_ <- rmse[
  rmse$target %in%
    child &
    rmse$algorithm %in% c("DeCovarT (L-BFGS-B)", "GLS (oracle)"),
]
rm_ <- merge(rm_, cfg[cfg$cov_family == "EEV", ], by = "ID")
rm_$cr_sd <- vapply(
  seq_len(nrow(rm_)),
  function(i) {
    bound <- if (rm_$algorithm[[i]] == "GLS (oracle)") {
      "cr_width_gls_"
    } else {
      "cr_width_"
    }
    rm_[[paste0(bound, rm_$target[[i]])]][[i]]
  },
  numeric(1)
) /
  (2 * z)
rm_$contrast <- factor(rm_$target, child, c("CT3−CT4", "CT1−CT2"))
rm_$method <- factor(
  ifelse(
    rm_$algorithm == "GLS (oracle)",
    "GLS, Mahalanobis-term bound",
    "DeCovarT, full bound"
  ),
  c("DeCovarT, full bound", "GLS, Mahalanobis-term bound")
)
cat("e: RMSE / CR SD, range by method and contrast:\n")
print(
  as.data.frame(dplyr::summarise(
    rm_,
    lo = min(rmse / cr_sd),
    hi = max(rmse / cr_sd),
    .by = c("method", "contrast")
  )),
  digits = 3
)
panel <- ggplot(
  rm_,
  aes(cr_sd, rmse, colour = factor(n_cells), shape = method)
) +
  geom_abline(
    slope = 1,
    intercept = 0,
    linetype = "22",
    colour = colour_ink,
    linewidth = 0.35
  ) +
  geom_point(size = 1.1, stroke = 0.45) +
  scale_x_log10() +
  scale_y_log10() +
  scale_colour_manual(
    "cells per bulk n",
    values = colorspace::sequential_hcl(4, "Blues 3")[3:1]
  ) +
  scale_shape_manual(NULL, values = c(16, 2)) +
  facet_wrap(~contrast, ncol = 1, scales = "free") +
  labs(
    x = "Cramér–Rao SD of the contrast",
    y = "RMSE",
    caption = "dashed: RMSE = Cramér–Rao SD"
  ) +
  theme_slide(6) +
  theme(
    legend.position = "bottom",
    legend.box = "vertical",
    legend.spacing.y = unit(0, "mm"),
    legend.key.size = unit(2.6, "mm"),
    legend.margin = margin(0, 0, 0, 0),
    legend.text = element_text(size = 5.5),
    legend.title = element_text(size = 5.5),
    strip.text = element_text(size = 5.5),
    panel.spacing = unit(1.2, "mm"),
    plot.caption = element_text(size = 5.5, colour = colour_ink, hjust = 0.5),
    panel.border = element_rect(
      fill = NA,
      colour = colour_grid,
      linewidth = 0.3
    )
  ) +
  guides(shape = guide_legend(nrow = 2), colour = guide_legend(nrow = 1))
save_panel(panel, "e", 52, 59)

# --- f: DeCovarT interval calibration on the child contrasts ------------------------

cal <- intervals[intervals$target %in% child, ] |>
  dplyr::rename(n = "bulks") |>
  dplyr::inner_join(cfg, by = "ID")
cal$width <- cal$upper - cal$lower
cal$cr <- vapply(
  seq_len(nrow(cal)),
  function(i) cal[[paste0("cr_width_", cal$target[[i]])]][[i]],
  numeric(1)
)
w <- wilson(cal$coverage * cal$n, cal$n)
cal$nominal <- w$lower <= 0.95 & 0.95 <= w$upper
cal$ci <- factor(cal$method, ci_rows$method, ci_rows$ci)
cal$contrast <- factor(cal$target, rev(child), c("CT1−CT2", "CT3−CT4"))
cal$ratio <- cal$width / cal$cr
cal$glyph <- factor(
  paste(cal$contrast, ifelse(cal$nominal, "filled", "open")),
  c("CT1−CT2 filled", "CT1−CT2 open", "CT3−CT4 filled", "CT3−CT4 open")
)
cat(
  "f: by interval and composition (child contrasts, mean over the 9 G x n scenarios):\n"
)
print(
  as.data.frame(dplyr::summarise(
    cal,
    coverage = mean(coverage),
    ratio = mean(ratio),
    n_bulks = mean(n),
    .by = c("ci", "composition", "entropy")
  )[order(cal$ci[!duplicated(cal[c("ci", "composition")])]), ]),
  digits = 3
)
cat(sprintf(
  "f: %d points; nominal within Wilson: %s\n",
  nrow(cal),
  paste(
    sprintf(
      "%s %d/%d",
      levels(cal$ci),
      tapply(cal$nominal, cal$ci, sum),
      tapply(cal$nominal, cal$ci, length)
    ),
    collapse = ", "
  )
))
cat("f: coverage range by interval:\n")
print(
  as.data.frame(dplyr::summarise(
    cal,
    lo = min(coverage),
    hi = max(coverage),
    ratio_lo = min(ratio),
    ratio_hi = max(ratio),
    .by = "ci"
  )),
  digits = 3
)
# Reading key (ggarrow), in the empty lower left of the Wald facet (Wald
# widths are all at or above the bound): arrows from a centre point, one per
# direction, each labelled at its tip.
key_facet <- factor("Wald", levels(cal$ci))
key_x <- 0.875
key_y <- 0.885
arrows <- tibble::tibble(
  ci = key_facet,
  x = key_x,
  y = key_y,
  xend = c(key_x * 0.89, key_x / 0.89, key_x, key_x),
  yend = c(key_y, key_y, key_y + 0.02, key_y - 0.02)
)
arrow_labels <- tibble::tibble(
  ci = key_facet,
  x = c(key_x * 0.89, key_x / 0.89, key_x, key_x),
  y = c(key_y + 0.003, key_y - 0.003, key_y + 0.022, key_y - 0.022),
  label = c("narrower", "wider", "over-covers", "under-covers"),
  hjust = 0.5,
  vjust = c(0, 1, 0, 1)
) # horizontal labels on two rows: the facet is too narrow for one
cal$nominal_glyph <- ifelse(cal$contrast == "CT1−CT2", 1, 2)
cal <- cal[order(cal$entropy, decreasing = TRUE), ]
panel <- ggplot(cal, aes(ratio, coverage)) +
  geom_hline(
    yintercept = 0.95,
    colour = colour_ink,
    linewidth = 0.3,
    linetype = "22"
  ) +
  geom_vline(
    xintercept = 1,
    colour = colour_ink,
    linewidth = 0.3,
    linetype = "22"
  ) +
  ggarrow::geom_arrow_segment(
    data = arrows,
    aes(x = x, y = y, xend = xend, yend = yend),
    inherit.aes = FALSE,
    linewidth = 0.45,
    colour = "grey35",
    arrow_head = ggarrow::arrow_head_wings(),
    length_head = 1.4
  ) +
  geom_text(
    data = arrow_labels,
    aes(x = x, y = y, label = label, hjust = hjust, vjust = vjust),
    inherit.aes = FALSE,
    size = 4.8 / .pt,
    family = font_family,
    colour = "grey25"
  ) +
  # open symbols for every point, filled on top where 0.95 lies in the Wilson interval
  geom_point(
    aes(colour = entropy, shape = I(nominal_glyph)),
    size = 1.2,
    stroke = 0.5
  ) +
  geom_point(
    data = cal[cal$nominal, ],
    aes(colour = entropy, shape = contrast),
    size = 1.2,
    stroke = 0.5
  ) +
  colorspace::scale_colour_continuous_sequential(
    name = "composition entropy",
    palette = "Viridis",
    rev = FALSE,
    breaks = c(0.557, 0.618, 0.721),
    labels = c("C4 0.56", "C3 0.62", "C1 0.72")
  ) +
  scale_shape_manual(NULL, values = c(`CT1−CT2` = 16, `CT3−CT4` = 17)) +
  scale_x_log10(breaks = c(0.8, 1), labels = c("0.8", "1")) +
  coord_cartesian(clip = "off") +
  facet_wrap(~ci, nrow = 1) +
  labs(
    x = "mean width / Cramér–Rao width",
    y = "coverage of the 95% interval",
    caption = "open: 0.95 outside the Wilson 95% interval"
  ) +
  theme_slide(6) +
  theme(
    legend.position = "bottom",
    legend.box = "vertical",
    legend.key.size = unit(2.6, "mm"),
    legend.margin = margin(0, 0, 0, 0),
    legend.spacing.y = unit(0, "mm"),
    legend.text = element_text(size = 5.5),
    legend.title = element_text(size = 5.5),
    strip.text = element_text(size = 5.5),
    panel.spacing = unit(2, "mm"),
    plot.caption = element_text(size = 5.5, colour = colour_ink, hjust = 0.5),
    plot.margin = margin(1, 1, 1, 1, "mm"),
    panel.border = element_rect(
      fill = NA,
      colour = colour_grid,
      linewidth = 0.3
    )
  ) +
  guides(
    colour = guide_colourbar(
      barwidth = unit(30, "mm"),
      barheight = unit(1.6, "mm"),
      title.vjust = 0.9
    ),
    shape = guide_legend(nrow = 1, override.aes = list(size = 1.3))
  )
save_panel(panel, "f", 64, 61)

# --- values.tex -------------------------------------------------------------------

fmt <- function(x, digits = 2) {
  formatC(x, format = "f", digits = digits, big.mark = "{,}")
}
values <- c(
  fcovbone = fmt(anc$f_cov_b1),
  fcovbtwo = fmt(anc$f_cov_b2),
  fcovbthree = fmt(max(anc$f_cov_b3, 0)),
  infomeanbone = fmt(anc$info_mean_b1, 1),
  infocovbone = fmt(anc$info_cov_b1, 1),
  infomeanbtwo = fmt(anc$info_mean_b2, 1),
  infocovbtwo = fmt(anc$info_cov_b2, 1),
  infomeanbthree = fmt(anc$info_mean_b3, 0),
  corrwithin = fmt(mean(c(corr["CT1", "CT2"], corr["CT3", "CT4"]))),
  corrbetween = fmt(mean(corr[1:2, 3:4]))
)
values <- sprintf("\\newcommand{\\%s}{%s}", names(values), values)
writeLines(
  c(
    "% Written by article/scripts/C_advanced_simulation.R; do not edit.",
    values
  ),
  file.path(out_dir, "values.tex")
)
cat(values, sep = "\n")
