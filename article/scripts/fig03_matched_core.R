#!/usr/bin/env Rscript
# Figure 3 of article/main_layout.tex: the hierarchical matched core, J = 4
# cell types in two lineages, single-cell law (vignettes/R2-matched-core.qmd).
# This script draws the ggplot2 glyphs and writes values.tex; the lineage
# tree, the boxes, the road, the gauges, the pins and the layout are drawn by
# article/scripts/fig03_matched_core.tex.
#
#   b_prof_<k>   expected profile log-likelihood along balance k (full
#                model, GLS frozen at p*), anchor scenario
#   c_proj_<k>   MclustDR projection of purified profiles, only the pair (or
#                the two lineages, b3) compared by contrast k in colour
#   c_dots_<k>   Monte Carlo estimates of the contrast for the seven shown
#                methods (quantile dot plots, 50 dots, as fig02), RMSE at right
#   c_ci_<k>     mean 95% intervals of DeCovarT (LR inversion, bootstrap,
#                Wald), coverage at right
#   d            RMSE relative to DeCovarT, per contrast and composition,
#                against n
#   e            RMSE of the two child contrasts against their Cramer-Rao SD
#   f            DeCovarT interval calibration on the child contrasts: mean
#                width / Cramer-Rao width against coverage, coloured by the
#                entropy of the composition, one facet per interval
#
# Anchor of panels b and c: EEV, rho_12 = 0.90, G = 80, n = 250,
# composition C3 = (0.45, 0.10, 0.35, 0.10). Panels d-f: the 36 EEV
# scenarios with rho_12 = 0.90. DECALS is left out (its RMSE equals that of
# DWLS to four digits; appendix figure).
# Data: output/fig07/fig07_benchmark.rds (scripts/fig07_matched_core.R,
# 1,000 bulks per scenario) and output/fig07/fig07_lr_contrasts.rds
# (scripts/fig07_lr_contrasts.R, LR intervals of the contrasts on the same
# bulks); the derived tables are cached in output/fig07/fig03_panel_data.rds
# (FIG03_REFRESH=1 rebuilds them).
#
# Build, from the DeCovarT repository root:
#   Rscript --no-save --no-restore article/scripts/fig03_matched_core.R
#   cd article/scripts && latexmk -lualatex -outdir=../figs fig03_matched_core.tex
#   latexmk -c -outdir=../figs fig03_matched_core.tex
#   cd ../figs && pdftocairo -svg fig03_matched_core.pdf fig03_matched_core.svg

suppressMessages({
  library(ggplot2)
  library(DeCovarT)
})
source(file.path("scripts", "visualisation", "load_visualisation.R"))
source(file.path("scripts", "fig07_matched_core.R")) # builders only (guarded main)

out_dir <- file.path("article", "figs", "fig03_matched_core")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# --- House style (as article/scripts/fig02_bivariate_single_cell.R) -----------

colour_ink <- "#1c2b24"
colour_grid <- "#e6e1d8"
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
  svg <- file.path(out_dir, paste0("panel_", name, ".svg"))
  pdf <- sub("\\.svg$", ".pdf", svg)
  ggplot2::ggsave(
    svg,
    plot,
    device = svglite::svglite,
    width = width_mm,
    height = height_mm,
    units = "mm",
    bg = "transparent"
  )
  inkscape <- Sys.which("inkscape")
  if (!nzchar(inkscape)) {
    stop("Inkscape is needed to turn ", svg, " into PDF.")
  }
  status <- system2(
    inkscape,
    c(
      shQuote(svg),
      "--export-type=pdf",
      paste0("--export-filename=", shQuote(pdf))
    ),
    stdout = FALSE,
    stderr = FALSE
  )
  if (status != 0L || !file.exists(pdf)) {
    stop("Inkscape failed on ", svg)
  }
  invisible(pdf)
}

# --- Design of the figure -------------------------------------------------------

anchor <- list(
  cov_family = "EEV",
  rho = 0.90,
  n_genes = 80L,
  n_cells = 250L,
  composition = "C3"
)
contrasts <- c(b3 = "parents", b2 = "CT3 - CT4", b1 = "CT1 - CT2") # road order
contrast_tex <- c(b3 = "parents", b2 = "CT3−CT4", b1 = "CT1−CT2")
# Shown methods. lsei and DeCovarT (L-BFGS-B) keep their fig02 colours
# (.base_method_palette: lsei, and L-BFGS-B, the DeCovarT solver); the
# competitors keep the fig04 family hues ("Dark 3"); GLS, the benchmark,
# in ink grey.
shown <- tibble::tribble(
  ~algorithm            , ~short      , ~colour                                    ,
  "lsei"                , "lsei"      , unname(.base_method_palette[["lsei"]])     ,
  "DWLS"                , "DWLS"      , "#C7821C"                                  ,
  "RNA-Sieve"           , "RNA-Sieve" , "#00AD9A"                                  ,
  "ReDeconv"            , "ReDeconv"  , "#006B5F"                                  ,
  "MEAD"                , "MEAD"      , "#9183E6"                                  ,
  "GLS (oracle)"        , "GLS"       , "#4D4D4D"                                  ,
  "DeCovarT (L-BFGS-B)" , "DeCovarT"  , unname(.base_method_palette[["L-BFGS-B"]])
)
shown$text <- colorspace::darken(shown$colour, 0.25) # labels: darker for contrast on white
method_colours <- stats::setNames(shown$colour, shown$short)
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

# --- Data (cached) ----------------------------------------------------------------

cache_file <- file.path("output", "fig07", "fig03_panel_data.rds")
lr_file <- file.path("output", "fig07", "fig07_lr_contrasts.rds")
if (!file.exists(cache_file) || identical(Sys.getenv("FIG03_REFRESH"), "1")) {
  if (!file.exists(lr_file)) {
    stop("Run scripts/fig07_lr_contrasts.R first: ", lr_file, " is missing.")
  }
  b <- readRDS(file.path("output", "fig07", "fig07_benchmark.rds"))
  stopifnot(nrow(b$config) == 144L, b$meta$n_replicates == 1000L)
  cfg <- b$config
  eev <- cfg$ID[cfg$cov_family == "EEV" & cfg$rho == anchor$rho]
  keep <- cfg$ID[cfg$rho == anchor$rho]
  id_anchor <- cfg$ID[
    cfg$cov_family == anchor$cov_family &
      cfg$rho == anchor$rho &
      cfg$n_genes == anchor$n_genes &
      cfg$n_cells == anchor$n_cells &
      cfg$composition == anchor$composition
  ]
  stopifnot(length(id_anchor) == 1L)
  sub <- list(
    optimisation = b$optimisation[b$optimisation$ID %in% keep, ],
    theta_true = b$theta_true[keep],
    config = cfg[cfg$ID %in% keep, ]
  )
  # every algorithm and both families (EEE feeds the appendix figure)
  rmse <- fig07_rmse(sub)
  rmse <- rmse[rmse$target %in% contrasts, ]

  # Contrast estimates at the anchor, every bulk.
  opt <- b$optimisation[
    b$optimisation$ID == id_anchor &
      b$optimisation$algorithm %in% shown$algorithm,
  ]
  est <- as.matrix(opt[FIG07_TYPES]) %*% t(FIG07_TARGETS[contrasts, ])
  estimates <- tibble::tibble(
    algorithm = rep(opt$algorithm, length(contrasts)),
    sample_id = rep(opt$sample_id, length(contrasts)),
    target = rep(contrasts, each = nrow(opt)),
    estimate = as.numeric(est)
  )
  truth <- drop(
    FIG07_TARGETS[contrasts, ] %*% b$theta_true[[id_anchor]]$p[FIG07_TYPES]
  )
  names(truth) <- contrasts

  # Contrast intervals of DeCovarT, EEV, rho = 0.90: Wald and bootstrap from
  # the benchmark, LR inversion from fig07_lr_contrasts.rds (same bulks).
  cols <- c(
    "ID",
    "sample",
    "method",
    "target",
    "estimate",
    "truth",
    "lower",
    "upper"
  )
  ci <- b$contrast_intervals
  ci <- ci[
    ci$ID %in%
      eev &
      ci$target %in% contrasts &
      ci$method %in% c("wald", "bootstrap"),
    cols
  ]
  lr <- readRDS(lr_file)
  stopifnot(setequal(unique(lr$ID), eev), all(table(lr$ID) == 3000L))
  ci <- dplyr::bind_rows(ci, lr[, cols])
  ci$finite <- is.finite(ci$lower) & is.finite(ci$upper)

  # MclustDR projection of purified profiles at the anchor (independent of
  # the composition and of n under EEV).
  th <- b$theta_true[[id_anchor]]
  draws <- withr::with_seed(
    20261211L,
    do.call(
      rbind,
      lapply(1:4, function(j) {
        MASS::mvrnorm(400L, th$mu[, j], th$sigma[,, j])
      })
    )
  )
  class <- factor(rep(FIG07_TYPES, each = 400L))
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
  projection <- tibble::tibble(
    cell_type = class,
    dim_1 = dr$dir[, 1L],
    dim_2 = dr$dir[, 2L]
  )
  scree <- tibble::tibble(
    direction = seq_along(dr$evalues),
    share = dr$evalues / sum(dr$evalues)
  )

  # Centred Pearson correlation of the mean profiles (tree labels of panel a).
  m <- th$mu
  colnames(m) <- FIG07_TYPES
  corr <- stats::cor(m)

  # Expected profile log-likelihoods along each balance (profile_scenario()
  # of scripts/fig07_information_mosaic.R, evaluated without its plots).
  mosaic <- parse(file.path("scripts", "fig07_information_mosaic.R"))
  wanted <- c(".mixture", "balance_labels", "profile_scenario")
  for (e in mosaic) {
    if (
      is.call(e) &&
        identical(e[[1L]], as.name("<-")) &&
        is.name(e[[2L]]) &&
        as.character(e[[2L]]) %in% wanted
    ) {
      eval(e)
    }
  }
  profiles <- profile_scenario(
    g = anchor$n_genes,
    rho = anchor$rho,
    comp = anchor$composition,
    n = anchor$n_cells
  )
  profiles <- profiles[
    profiles$surface == "expected" & profiles$model != "diagonal",
  ]

  saveRDS(
    list(
      id_anchor = id_anchor,
      config = cfg,
      rmse = rmse,
      estimates = estimates,
      truth = truth,
      ci = ci,
      projection = projection,
      scree = scree,
      corr = corr,
      profiles = profiles,
      meta = b$meta[c(
        "date",
        "git_commit",
        "n_replicates",
        "n_boot",
        "n_boot_bulks"
      )]
    ),
    cache_file
  )
  rm(b)
}
d <- readRDS(cache_file)
cfg <- d$config
anc <- cfg[cfg$ID == d$id_anchor, ]
cat("Anchor:", d$id_anchor, "; benchmark", d$meta$date, d$meta$git_commit, "\n")
cat(sprintf(
  "a: centred Pearson correlation of the mean profiles: CT1-CT2 %.3f, CT3-CT4 %.3f, between lineages [%.3f, %.3f]\n",
  d$corr["CT1", "CT2"],
  d$corr["CT3", "CT4"],
  min(d$corr[1:2, 3:4]),
  max(d$corr[1:2, 3:4])
))
cat(sprintf(
  "c: MclustDR direction shares %s\n",
  paste(sprintf("%.3f", d$scree$share[1:3]), collapse = ", ")
))

# --- b: profile log-likelihood along each balance ------------------------------

prof <- d$profiles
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
  pr <- d$projection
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

est <- dplyr::inner_join(d$estimates, shown, by = "algorithm")
anchor_rmse <- d$rmse[d$rmse$ID == d$id_anchor, ]
ci_anchor <- d$ci[d$ci$ID == d$id_anchor & d$ci$finite, ]
ci_level <- function(lo, hi, truth) mean(lo <= truth & truth <= hi)
anchor_ci <- list()
for (k in names(contrasts)) {
  tgt <- contrasts[[k]]
  tr <- d$truth[[tgt]]
  ek <- est[est$target == tgt, ]
  rk <- anchor_rmse[anchor_rmse$target == tgt, c("algorithm", "rmse")]
  rk <- dplyr::inner_join(rk, shown, by = "algorithm")
  ek$short <- factor(ek$short, rev(shown$short))
  # window: outermost of the 50 quantile dots of every method (levels 0.01 to
  # 0.99), widened to hold the truth, so no dot is drawn over the labels
  lim <- range(c(
    unlist(tapply(
      ek$estimate,
      ek$short,
      stats::quantile,
      probs = c(0.01, 0.99),
      na.rm = TRUE
    )),
    tr
  ))
  lim <- lim + c(-1, 1) * 0.06 * diff(lim)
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
  # Quantile dot plots of the 1,000 estimates (50 dots per method), as fig02.
  dots <- ggplot(ek, aes(estimate, short, fill = short)) +
    true_line +
    ggdist::stat_dots(
      quantiles = 50L,
      side = "top",
      scale = 0.95,
      linewidth = 0.15,
      colour = "white",
      binwidth = unit(0.85, "mm"),
      overflow = "compress",
      na.rm = TRUE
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
      sec.axis = dup_axis(
        name = NULL,
        labels = sprintf("%.3f", rk$rmse[match(levels(ek$short), rk$short)])
      )
    ) +
    coord_cartesian(xlim = lim, expand = FALSE, clip = "off") +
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
      axis.text.y.left = element_text(colour = rev(shown$text), face = "bold"),
      axis.text.y.right = element_text(colour = colour_ink, hjust = 0),
      plot.margin = margin(0.3, 0.3, 0.3, 0.3, "mm")
    )
  save_panel(dots, paste0("c_dots_", k), 62, 36)

  # Mean 95% intervals of DeCovarT over the bulks where the interval exists.
  ck <- ci_anchor[ci_anchor$target == tgt, ]
  rows <- dplyr::summarise(
    ck,
    est = mean(estimate),
    lo = mean(lower),
    hi = mean(upper),
    coverage = ci_level(lower, upper, truth),
    n = dplyr::n(),
    .by = "method"
  ) |>
    dplyr::inner_join(ci_rows, by = "method")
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

rel <- d$rmse[
  d$rmse$cov_family == "EEV" & d$rmse$composition %in% c("C1", "C3", "C4"),
]
ref <- rel[rel$algorithm == "DeCovarT (L-BFGS-B)", c("ID", "target", "rmse")]
rel <- dplyr::inner_join(
  rel,
  dplyr::rename(ref, rmse_dc = "rmse"),
  by = c("ID", "target")
) |>
  dplyr::inner_join(shown, by = "algorithm")
rel <- rel[rel$algorithm != "DeCovarT (L-BFGS-B)", ]
rel$ratio <- rel$rmse / rel$rmse_dc
rel$contrast <- factor(rel$target, rev(contrasts), rev(contrast_tex))
rel$composition <- factor(
  rel$composition,
  c("C1", "C3", "C4"),
  c("C1, balanced", "C3", "C4")
)
rel$short <- factor(rel$short, shown$short)
cat("d: ratio range by contrast:\n")
print(
  as.data.frame(dplyr::summarise(
    rel,
    lo = min(ratio),
    hi = max(ratio),
    .by = c("contrast", "composition")
  )),
  digits = 3
)
panel <- ggplot(rel, aes(n_cells, ratio, colour = short)) +
  geom_hline(yintercept = 1, colour = colour_ink, linewidth = 0.35) +
  geom_line(
    data = rel[rel$n_genes == 80L, ],
    aes(group = short),
    linewidth = 0.35,
    alpha = 0.8
  ) +
  geom_point(
    aes(shape = factor(n_genes)),
    size = 0.9,
    stroke = 0.35,
    position = position_dodge(width = 0.12)
  ) +
  scale_x_log10(breaks = FIG07_N, labels = c("250", "1k", "4k")) +
  scale_y_log10(
    breaks = c(0.5, 1, 2, 5, 10),
    labels = c("0.5", "1", "2", "5", "10")
  ) +
  scale_colour_manual(NULL, values = method_colours) +
  scale_shape_manual("G", values = c(`40` = 1, `80` = 16, `160` = 2)) +
  facet_grid(composition ~ contrast) +
  labs(x = "cells per bulk n", y = "RMSE / RMSE of DeCovarT") +
  theme_slide(6) +
  theme(
    legend.position = "bottom",
    legend.box = "vertical",
    legend.spacing.y = unit(0, "mm"),
    legend.key.size = unit(2.6, "mm"),
    legend.text = element_text(size = 5.5),
    legend.title = element_text(size = 5.5),
    legend.margin = margin(0, 0, 0, 0),
    panel.spacing = unit(1.2, "mm"),
    strip.text = element_text(size = 5.5),
    panel.border = element_rect(
      fill = NA,
      colour = colour_grid,
      linewidth = 0.3
    )
  ) +
  guides(
    colour = guide_legend(nrow = 2, override.aes = list(size = 1.2)),
    shape = guide_legend(nrow = 1)
  )
save_panel(panel, "d", 78, 68)

# --- e: RMSE against the contrast-specific Cramer-Rao SD -----------------------------

z <- stats::qnorm(0.975)
child <- c("CT3 - CT4", "CT1 - CT2")
rm_ <- d$rmse[
  d$rmse$cov_family == "EEV" &
    d$rmse$target %in% child &
    d$rmse$algorithm %in% c("DeCovarT (L-BFGS-B)", "GLS (oracle)"),
]
rm_$cr_sd <- vapply(
  seq_len(nrow(rm_)),
  function(i) {
    col <- if (rm_$algorithm[[i]] == "GLS (oracle)") {
      "cr_width_gls_"
    } else {
      "cr_width_"
    }
    rm_[[paste0(col, rm_$target[[i]])]][[i]]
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
save_panel(panel, "e", 52, 68)

# --- f: DeCovarT interval calibration on the child contrasts ------------------------

cal <- d$ci[d$ci$finite & d$ci$target %in% child, ] |>
  dplyr::summarise(
    coverage = mean(lower <= truth & truth <= upper),
    width = mean(upper - lower),
    n = dplyr::n(),
    .by = c("ID", "method", "target")
  ) |>
  dplyr::inner_join(cfg, by = "ID")
cal$cr <- vapply(
  seq_len(nrow(cal)),
  function(i) cal[[paste0("cr_width_", cal$target[[i]])]][[i]],
  numeric(1)
)
wilson <- function(x, n, z = 1.96) {
  centre <- (x + z^2 / 2) / (n + z^2)
  half <- z * sqrt(x * (n - x) / n + z^2 / 4) / (n + z^2)
  cbind(centre - half, centre + half)
}
w <- wilson(cal$coverage * cal$n, cal$n)
cal$nominal <- w[, 1] <= 0.95 & 0.95 <= w[, 2]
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
key_x <- 0.85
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
save_panel(panel, "f", 64, 68)

# --- values.tex -------------------------------------------------------------------

fmt <- function(x, digits = 2) formatC(x, format = "f", digits = digits)
rm_anchor <- function(alg, tgt) {
  anchor_rmse$rmse[anchor_rmse$algorithm == alg & anchor_rmse$target == tgt]
}
values <- c(
  sprintf("\\newcommand{\\fcovbone}{%s}", fmt(anc$f_cov_b1)),
  sprintf("\\newcommand{\\fcovbtwo}{%s}", fmt(anc$f_cov_b2)),
  sprintf("\\newcommand{\\fcovbthree}{%s}", fmt(max(anc$f_cov_b3, 0))),
  sprintf("\\newcommand{\\gainbone}{%s}", fmt(anc$gain_b1)),
  sprintf("\\newcommand{\\infomeanbone}{%s}", fmt(anc$info_mean_b1, 1)),
  sprintf("\\newcommand{\\infocovbone}{%s}", fmt(anc$info_cov_b1, 1)),
  sprintf("\\newcommand{\\infomeanbtwo}{%s}", fmt(anc$info_mean_b2, 1)),
  sprintf("\\newcommand{\\infocovbtwo}{%s}", fmt(anc$info_cov_b2, 1)),
  sprintf(
    "\\newcommand{\\infomeanbthree}{%s}",
    formatC(anc$info_mean_b3, format = "f", digits = 0, big.mark = "{,}")
  ),
  sprintf("\\newcommand{\\gainbtwo}{%s}", fmt(anc$gain_b2)),
  sprintf(
    "\\newcommand{\\corrwithin}{%s}",
    fmt(mean(c(d$corr["CT1", "CT2"], d$corr["CT3", "CT4"])))
  ),
  sprintf("\\newcommand{\\corrbetween}{%s}", fmt(mean(d$corr[1:2, 3:4]))), # used in maths mode
  sprintf(
    "\\newcommand{\\rmseDCbone}{%s}",
    fmt(rm_anchor("DeCovarT (L-BFGS-B)", "CT1 - CT2"), 3)
  ),
  sprintf(
    "\\newcommand{\\rmseGLSbone}{%s}",
    fmt(rm_anchor("GLS (oracle)", "CT1 - CT2"), 3)
  ),
  sprintf(
    "\\newcommand{\\rmseDCbtwo}{%s}",
    fmt(rm_anchor("DeCovarT (L-BFGS-B)", "CT3 - CT4"), 3)
  ),
  sprintf(
    "\\newcommand{\\rmseGLSbtwo}{%s}",
    fmt(rm_anchor("GLS (oracle)", "CT3 - CT4"), 3)
  ),
  sprintf(
    "\\newcommand{\\rmseDCbthree}{%s}",
    fmt(rm_anchor("DeCovarT (L-BFGS-B)", "parents"), 3)
  ),
  sprintf(
    "\\newcommand{\\rmseGLSbthree}{%s}",
    fmt(rm_anchor("GLS (oracle)", "parents"), 3)
  ),
  sprintf("\\newcommand{\\screeone}{%s}", fmt(100 * d$scree$share[[1L]], 0)),
  # method label colours of panel a (the darkened `text` colours of `shown`)
  sprintf(
    "\\definecolor{m%s}{HTML}{%s}",
    c("lsei", "dwls", "sieve", "redeconv", "mead", "gls", "decovart"),
    sub("^#", "", toupper(shown$text))
  )
)
writeLines(
  c("% Written by article/scripts/fig03_matched_core.R; do not edit.", values),
  file.path(out_dir, "values.tex")
)
cat(values, sep = "\n")
