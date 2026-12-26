#!/usr/bin/env Rscript
# Figure 4 of article/main_layout.tex: DeCovarT on the Suppinger gastruloids.
# This script draws the ggplot2 panels and arranges them with
# cowplot::plot_grid() into one block; article/scripts/fig04_suppinger.tex
# draws the gastruloid protocol (a), the design timeline (b, with the
# organoids of organoids.tex written here) and the lineage-route schematic (g)
# in TikZ, and includes the block, on one portrait page 210 mm wide (taller
# than A4).
#
#   c  Suppinger, every single-cell slot (alluvial) compositions_all_times.csv
#      outlined: the slots matched by a bulk time
#   d  genes kept per time (dumbbell)             gene_filter_summary.csv, selected_<time>.csv
#   e  correlation of NB Pearson residuals        scored_slots.rds, selected_<time>.csv
#   f  proportions of each bulk, Suppinger        output/early_wnt_inference/estimates_newton.csv
#      reference (the ILR effect with three       output/early_wnt_inference/references/suppinger/contrasts_ilr.csv
#      intervals goes to figS_gastruloid_appendix)
#   h  ps2024 atlas, every stage (alluvial)       compositions_all_times.csv
#   j  RMSE of the proportions, dumbbell of   output/references/pijuan_sala/misspecification_summary.csv
#      the 3 references, by error model
#   k  ILR effect, early - standard, 3 references output/early_wnt_inference/references/<ref>/contrasts_ilr.csv
#
# Supplementary figure (same folder): profile_correlation_three_ways.{svg,pdf},
# the correlation between cell-type profiles on mean raw counts (Pearson,
# Kendall tau) and on mean NB Pearson residuals (panel e), per time.
#
# Dropped from the figure, written to article/figs/fig04_suppinger/archive/
# (git-ignored): enrichment themes, pooled UMAP, matched-slot mosaic, Kendall
# tau of the mean profiles, the pre-set CLR contrast, Suppinger against the
# atlas windows (ps2019 and ps2024), the two-strategy ILR effect, the gate and
# rank plot, the UpSet of the confirmed genes, the RMSE by error model, the
# proportion-scale early-Wnt contrasts (former f) and the RMSE with
# replicate ranges (former j, for the supplement). The TikZ panels dropped
# from the page (Waddington landscape, design with the cell-line layer, atlas
# mapping i) are in article/scripts/archive/.
#
# Chart review (roast-my-chart, 2026-12-09), deliberate exceptions:
#   c, h  stacked alluvials (#57) because the question is the composition and
#         its flows; about 20 classes (#23) in lineage hue families with a
#         grouped legend (#41), since thin strata leave no room for direct
#         labels. The slots of c are evenly spaced although the gaps are not
#         (#09); the axis title says so.
#   e     columns in the reverse order of the rows (the 1s on the
#         anti-diagonal), as in the earlier panel; same in the supplement.
# Chart review of j and k (2026-12-10, revised 2026-12-11): j is a dumbbell
# of the three references per method (the replicate ranges moved to the
# supplement), bands and label colours by error model ordered by complexity,
# the atlas bound LB as a dashed grey line (RMSE not corrected); k
# separates the type rows with white rules, labels the red crosses directly
# (#41), uses round breaks (#43), and shares one reference key with j (#46).
# f marks the types without an interval with glyphs (skull, half disc, disc)
# keyed under the panel and repeated in g.
# Deliberate exceptions:
#   f, k  one 95 % interval per method, not nested 50/90/95 %: the profile is
#         computed at 95 % only (scripts/04_07_stats_reference_ilr.R).
#   e,f,k cell-type labels keep the colours of c, so the light ones (primitive
#         streak, gut) have low contrast on white (#20) for consistency (#46).
#
# Every panel is drawn from the outputs of the reproducibility repository
# (sibling folder, or DECOVART_REPRO); nothing is typed by hand. The
# Pijuan-Sala panels reuse its plotting helpers (R/02_07_vis_pijuan_reference.R).
#
# Build, from the DeCovarT repository root, with the reproducibility renv
# library (marquee, legendry, ggalluvial):
#   R_LIBS=$(cd ../DeCovarT_reproducibility && Rscript -e 'cat(.libPaths()[1])' | tail -n 1) \
#     Rscript --no-save --no-restore article/scripts/fig04_suppinger.R
#   cd article/scripts && latexmk -lualatex -outdir=../figs fig04_suppinger.tex
#   latexmk -c -outdir=../figs fig04_suppinger.tex
#   cd ../figs && pdftocairo -svg fig04_suppinger.pdf fig04_suppinger.svg
#
# Outputs: output/fig04_suppinger/fig04_inputs.rds (every table read here, one
# named list, tracked by DVC), article/figs/fig04_suppinger/data/<panel>.csv
# (the columns each panel maps) and
# article/figs/fig04_suppinger/panel_block.{svg,pdf} (svglite, then
# Inkscape for the PDF that LuaLaTeX includes), values.tex (cell-type and
# time colours, and the slot of panel g, for TikZ), organoids.tex (panel b) and
# residual_correlation_<time>.csv (cache of panel e). The block is written
# at the size of its slot in the .tex, in mm, so the 7 pt type stays 7 pt on
# the page. Needs ggalluvial, legendry, ggarrow, marquee, ComplexUpset,
# ggdist, ggdendro and glmGamPoi.

library(ggplot2)

# cowplot measures the grobs on a null device; the default pdf() one has no
# Noto Sans, so use ragg, which finds fonts through systemfonts like svglite.
cowplot::set_null_device("agg")

repro <- Sys.getenv(
  "DECOVART_REPRO",
  file.path("..", "DeCovarT_reproducibility")
)
if (!dir.exists(repro)) {
  stop(
    "Reproducibility repository not found at ",
    repro,
    "; set DECOVART_REPRO to its path."
  )
}
# Every table read below, by its path in the reproducibility repository: the
# global RDS of the figure (DVC), which also replaces a file that is missing
# there because `dvc pull` was not run.
inputs_file <- file.path("output", "fig04_suppinger", "fig04_inputs.rds")
inputs <- if (file.exists(inputs_file)) readRDS(inputs_file) else list()
available <- function(path) {
  file.exists(file.path(repro, path)) || !is.null(inputs[[path]])
}
fetch <- function(path, reader) {
  file <- file.path(repro, path)
  if (file.exists(file)) {
    inputs[[path]] <<- reader(file)
  }
  if (is.null(inputs[[path]])) {
    stop("Neither ", file, " nor its copy in ", inputs_file, "; run dvc pull.")
  }
  inputs[[path]]
}
read_repro <- function(...) {
  fetch(file.path(...), function(file) {
    utils::read.csv(
      file,
      stringsAsFactors = FALSE,
      fileEncoding = "UTF-8",
      check.names = FALSE,
      na.strings = c("", "NA")
    )
  })
}
rds_repro <- function(...) fetch(file.path(...), readRDS)

source(file.path("article", "scripts", "panel_data.R"))
out_dir <- file.path("article", "figs", "fig04_suppinger")
archive_dir <- file.path(out_dir, "archive")
dir.create(archive_dir, recursive = TRUE, showWarnings = FALSE)

# Plotting helpers of the reproducibility repository, kept in their own
# environment so that their theme_slide() does not replace the one below.
pj <- new.env()
for (f in c(
  "02_00_utils.R",
  "02_01_vis_quality_control.R",
  "02_07_stats_pijuan_reference.R",
  "02_07_vis_pijuan_reference.R"
)) {
  sys.source(file.path(repro, "R", f), envir = pj)
}

# --- House style (as article/scripts/fig01_pipeline.R) ---------------------

colour_series <- "#1d4e89"
colour_mark <- "#c45c26"
colour_ink <- "#1c2b24"
colour_grid <- "#e6e1d8"
colour_context <- "#9a9286"
font_family <- "Noto Sans"
pt <- 7
small <- 6

theme_slide <- function(base_size = pt) {
  ggplot2::theme_minimal(base_size = base_size, base_family = font_family) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major = ggplot2::element_line(
        colour = colour_grid,
        linewidth = 0.25
      ),
      axis.title = ggplot2::element_text(colour = colour_ink, size = base_size),
      axis.text = ggplot2::element_text(colour = colour_ink, size = small),
      strip.text = ggplot2::element_text(
        face = "bold",
        colour = "#0e4d3a",
        size = base_size,
        margin = ggplot2::margin(0, 0, 1, 0)
      ),
      legend.position = "none",
      legend.text = ggplot2::element_text(size = small),
      legend.key.size = ggplot2::unit(2.5, "mm"),
      legend.margin = ggplot2::margin(0, 0, 0, 0),
      panel.spacing = ggplot2::unit(1.5, "mm"),
      plot.margin = ggplot2::margin(4, 2, 1, 2),
      plot.background = ggplot2::element_rect(fill = NA, colour = NA),
      panel.background = ggplot2::element_rect(fill = NA, colour = NA)
    )
}
mm_text <- function(size_pt) size_pt / ggplot2::.pt # geom_text size in pt
# Axis text that reads marquee markup: cell-type names in their colour.
marquee_text <- function(size = small, ...) {
  marquee::element_marquee(
    size = size,
    colour = colour_ink,
    family = font_family,
    ...
  )
}

save_panel <- function(plot, name, width_mm, height_mm, dir = out_dir) {
  svg <- file.path(dir, paste0("panel_", name, ".svg"))
  pdf <- sub("\\.svg$", ".pdf", svg)
  save_svg(svg, plot, width_mm, height_mm)
  inkscape <- Sys.which("inkscape")
  if (!nzchar(inkscape)) {
    stop("Inkscape is needed to turn ", svg, " into PDF.")
  }
  # One retry: a detached Inkscape occasionally exits early on a busy host.
  for (attempt in 1:2) {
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
    if (status == 0L && file.exists(pdf)) break
  }
  if (status != 0L || !file.exists(pdf)) {
    stop("Inkscape failed on ", svg)
  }
  invisible(pdf)
}

times <- c("48h", "72h", "96h")
pretty_time <- function(x) sub("h$", " h", x)

# Cell types in the dictionary (developmental) order, with their colours
# (data/dictionaries/suppinger_celltype_colours.csv).
dict <- read_repro("data", "dictionaries", "suppinger_celltype_colours.csv")
all_colours <- stats::setNames(dict$colour, dict$celltypeannotation)
scored <- c(
  "Naïve pluripotency",
  "Exiting naïve pluripotency",
  "Ectopic pluripotency",
  "Epiblast",
  "Primitive streak",
  "Caudal mesoderm",
  "Pre-somitic mesoderm",
  "Somite differentiation front",
  "Gut"
)
scored <- dict$celltypeannotation[dict$celltypeannotation %in% scored]
stopifnot(length(scored) == 9L)
type_colours <- all_colours[scored]
type_number <- stats::setNames(seq_along(scored), scored) # archived UMAP only
# Marquee span: the name written in its dictionary colour.
ct_label <- function(x) {
  x <- as.character(x)
  stopifnot(all(x %in% names(all_colours)))
  sprintf("{%s %s}", all_colours[x], x)
}

# --- Time colours, shared by panel b (TikZ design) --------------------------
# Ordered multi-hue ramp (colorspace "Plasma"); its light yellow end is
# dropped, it has no contrast on white.
time_colours <- stats::setNames(
  colorspace::sequential_hcl(4L, "Plasma")[1:3],
  times
)

# --- d-e: Pijuan-Sala atlases against the Suppinger gastruloids -------------
# Same inputs and helpers as scripts/02_07_vis_composition_all_times.R and
# scripts/02_07_vis_pijuan_reference.R of the reproducibility repository.

dict_dir <- file.path(repro, "data", "dictionaries")
pal <- pj$pijuan_colours(dict_dir)
read_pijuan <- function(file) {
  read_repro("output", "references", "pijuan_sala", file)
}
comp_all <- read_pijuan("compositions_all_times.csv")
stopifnot(all(comp_all$class %in% names(pal$colours)))
windows <- pj$pijuan_stage_windows()
win_lab <- vapply(
  windows,
  function(s) paste0(s[1L], "–", sub("^E", "", s[length(s)])),
  ""
)

# scripts/02_07_vis_composition_all_times.R, lines 43-64.
shares <- function(d, panel) {
  d$facet <- panel
  d <- stats::aggregate(
    cells ~ facet + time + time_value + class,
    data = d,
    FUN = sum
  )
  d$share <- d$cells / stats::ave(d$cells, d$facet, d$time, FUN = sum)
  d$reference <- d$facet
  d
}
order_time <- function(d) {
  d$time <- factor(d$time, levels = unique(d$time[order(d$time_value)]))
  d
}
# Restyle a reproducibility plot for the page: house theme, smaller text
# layers, no title or legend.
restyle <- function(p, text_pt = 5.5) {
  for (k in seq_along(p$layers)) {
    if (inherits(p$layers[[k]]$geom, "GeomText")) {
      p$layers[[k]]$aes_params$size <- mm_text(text_pt)
      p$layers[[k]]$aes_params$family <- font_family
    }
  }
  p +
    labs(title = NULL, subtitle = NULL, caption = NULL) +
    theme_slide() +
    theme(panel.grid.major.x = element_blank(), legend.position = "none")
}

# Stratum labels are switched off (label_share > 1): at this width they are
# clipped by the strata; the legends name the classes.
# h: the extended atlas (ps2024) at every stage.
h_data <- order_time(shares(
  comp_all[comp_all$dataset == "ps2024", ],
  "ps2024 embryos, every stage"
))
# Every stage labelled: the panel spans its row.
panel_h <- restyle(pj$plot_composition_alluvial(
  h_data,
  pal,
  min_share = 0,
  label_share = 2
)) +
  scale_x_discrete(labels = function(x) sub("^E", "", x)) +
  labs(x = "embryonic day (E)", y = "single-cell annotated composition") +
  theme(strip.text = element_text(margin = margin(t = 1, b = 4)))

# c: Suppinger, every single-cell slot of GSE229513. The two 48 h slots
# (one per series) are pooled, as in the deconvolution reference. Outlined:
# the three slots matched by a bulk time, in the colours of panel b.
sc_comp <- comp_all[comp_all$dataset == "Suppinger", , drop = FALSE]
c_data <- order_time(shares(
  sc_comp,
  "Cellular composition of Suppinger gastruloids"
))
stopifnot(!anyDuplicated(c_data[, c("time", "class")]))
c_slots <- data.frame(time = pretty_time(times), colour = unname(time_colours))
c_slots$x <- match(c_slots$time, levels(c_data$time))
stopifnot(!anyNA(c_slots$x))
# x labels: the slots matched by a bulk time in bold, in their colour (marquee).
c_tick <- function(x) {
  hit <- match(x, c_slots$time)
  ifelse(
    is.na(hit),
    sub(" h$", "", x),
    sprintf("{%s **%s**}", c_slots$colour[hit], sub(" h$", "", x))
  )
}
panel_c <- restyle(pj$plot_composition_alluvial(
  c_data,
  pal,
  min_share = 0,
  label_share = 2
)) +
  scale_x_discrete(labels = c_tick) +
  labs(
    x = "gastruloid time (h), slots evenly spaced",
    y = "single-cell annotated composition"
  )
# Half the stratum width of plot_composition_alluvial() (0.42) plus a margin.
panel_c <- panel_c +
  geom_rect(
    data = c_slots,
    aes(
      xmin = x - 0.27,
      xmax = x + 0.27,
      ymin = -0.015,
      ymax = 1.015,
      colour = colour
    ),
    inherit.aes = FALSE,
    fill = NA,
    linewidth = 0.8
  ) +
  scale_colour_identity() +
  coord_cartesian(clip = "off") +
  theme(
    plot.margin = margin(2, 2, 1, 2),
    strip.text = element_text(margin = margin(t = 1, b = 3)),
    axis.text.x = marquee_text()
  )

# Archive: Suppinger 48/72/96 h against the matched atlas windows (ps2019, ps2024).
atlas_comp <- read_pijuan("atlas_compositions.csv")
atlas_comp$class <- ifelse(
  is.na(atlas_comp$suppinger_type),
  atlas_comp$spillover_class,
  atlas_comp$suppinger_type
)
# The cells of the reference (665 MB): only their time and type go to the
# global RDS; panel e reads the counts when its cache is missing.
slots_file <- file.path(
  "output",
  "feature_selection",
  "tier_01",
  "scored_slots.rds"
)
sup_cv <- fetch(slots_file, function(file) {
  readRDS(file)$cell_values[c("time_point", "cell_type")]
})
d_comp <- rbind(
  data.frame(
    reference = "Suppinger",
    time = sup_cv$time_point,
    class = sup_cv$cell_type,
    cells = 1L
  ),
  data.frame(
    reference = atlas_comp$atlas,
    time = atlas_comp$time,
    class = atlas_comp$class,
    cells = atlas_comp$cells
  )
)
d_comp <- stats::aggregate(
  cells ~ reference + time + class,
  data = d_comp,
  FUN = sum
)
d_comp$share <- d_comp$cells /
  stats::ave(d_comp$cells, d_comp$reference, d_comp$time, FUN = sum)
stopifnot(
  all(d_comp$class %in% names(pal$colours)),
  all(d_comp$time %in% times)
)
win_lab2 <- stats::setNames(sub("\u2013", "\u2013\n", win_lab), names(win_lab))
d_comp$time <- factor(
  ifelse(
    d_comp$reference == "Suppinger",
    pretty_time(d_comp$time),
    win_lab2[d_comp$time]
  ),
  levels = c(pretty_time(times), win_lab2)
)
d_comp$facet <- factor(
  ifelse(d_comp$reference == "Suppinger", "Suppinger", d_comp$reference),
  levels = c("Suppinger", "ps2019", "ps2024")
)
archive_windows <- restyle(pj$plot_composition_alluvial(
  d_comp,
  pal,
  label_share = 2,
  scales = "free_x"
)) +
  labs(
    x = "gastruloid time | atlas stage window",
    y = "single-cell annotated composition"
  ) +
  theme(axis.text.x = element_text(size = 5.5, lineheight = 0.85))
save_panel(
  archive_windows,
  "suppinger_atlas_windows",
  110,
  55,
  dir = archive_dir
)

# Archive: matched slots, column width = cells (scripts/02_07_vis_composition_all_times.R, lines 130-175).
slot_of <- function(d) {
  ifelse(
    d$dataset == "Suppinger",
    ifelse(d$time %in% c("48 h", "72 h", "96 h"), sub(" h$", "h", d$time), NA),
    pj$stage_to_time(d$time)
  )
}
comp_all$slot_time <- slot_of(comp_all)
m <- comp_all[!is.na(comp_all$slot_time), ]
m$reference <- factor(
  ifelse(
    m$dataset == "Suppinger",
    "Suppinger gastruloids",
    paste(m$dataset, "embryos")
  ),
  c("Suppinger gastruloids", "ps2019 embryos", "ps2024 embryos")
)
m$slot <- ifelse(
  m$dataset == "Suppinger",
  sub("h$", " h", m$slot_time),
  win_lab[m$slot_time]
)
m$slot <- factor(m$slot, unique(c(c("48 h", "72 h", "96 h"), win_lab)))
archive_mosaic <- restyle(
  pj$plot_composition_mosaic(
    m[, c("reference", "slot", "class", "cells")],
    pal,
    label_share = 0.3
  ),
  text_pt = 4.5
) +
  scale_y_continuous(
    labels = function(x) paste0(round(100 * x), " %"),
    breaks = seq(0, 1, 0.5),
    expand = expansion(mult = c(0, 0.42))
  ) +
  labs(x = "column width: cells of the slot", y = "share of the cells") +
  theme(panel.grid = element_blank())

# Tile labels only on columns wider than a sixth of their facet.
facet_total <- stats::ave(
  archive_mosaic$data$xmax,
  archive_mosaic$data$reference,
  FUN = max
)
archive_mosaic$data$label[
  (archive_mosaic$data$xmax - archive_mosaic$data$xmin) < facet_total / 6
] <- ""
archive_mosaic$data$label <- sub("\n", " ", archive_mosaic$data$label)
save_panel(archive_mosaic, "mosaic_matched_slots", 150, 70, dir = archive_dir)

# One class legend per alluvial panel (c, h), grouped by lineage (legendry).
# Primordial germ cells (Germline), artefacts and Other are drawn (thin
# strata) but left out of the legend.
class_legend <- function(classes, ncol = 1L) {
  classes <- names(pal$colours)[names(pal$colours) %in% classes] # every plotted class, artefacts included
  p <- ggplot(
    data.frame(class = factor(classes, classes)),
    aes(1, class, fill = class)
  ) +
    geom_tile() +
    pj$celltype_scale(
      pal$colours,
      pal$lineages,
      classes,
      aesthetics = "fill",
      numbered = FALSE
    ) +
    pj$class_legend(pal, "fill", ncol = ncol) +
    labs(fill = NULL) +
    theme_slide() +
    theme(
      legend.position = "right",
      legend.text = element_text(size = 5.5),
      legend.title = element_text(size = 5.5, face = "bold"),
      legend.key.size = unit(1.9, "mm"),
      legend.key.spacing.y = unit(0, "mm")
    )
  cowplot::get_plot_component(p, "guide-box-right")
}
# Legends sit at the top left of their column.
top_left <- function(g) {
  cowplot::ggdraw() + cowplot::draw_grob(g, halign = 0, valign = 1)
}
legend_c <- top_left(class_legend(c_data$class))
# The ps2024 legend in two columns of lineage groups, so that it is shorter than the panel.
h_classes <- unique(as.character(h_data$class))
h_first <- h_classes[
  pal$lineages[h_classes] %in%
    c("Pluripotency", "Epiblast and streak", "Mesoderm")
]
legend_h <- cowplot::plot_grid(
  top_left(class_legend(h_first)),
  top_left(class_legend(setdiff(h_classes, h_first))),
  nrow = 1,
  rel_widths = c(0.51, 0.49)
)

# --- Archive: gastruloid-matched against full atlas (ps2024), early - standard
# DeCovarT shrinkage deconvolved with the ps2024 atlas as reference, twice:
# with the atlas classes that have a gastruloid counterpart only
# ("knowledge" in the book) and with every atlas class ("spillover").
# Per bulk sample, ILR pivot of each class against the others,
# sqrt(D / (D - 1)) * CLR, pseudo-count 1e-3 as in the pre-set CLR; the
# effect is the early mean minus the standard mean (0: no change), with the
# range of the nine early-standard pairs as a descriptive interval.

atlas_strategies <- c(
  ps2024_knowledge = "gastruloid-matched atlas",
  ps2024_spillover = "full atlas"
)
strategy_colours <- c(
  "gastruloid-matched atlas" = colour_series,
  "full atlas" = colour_mark
)
strategy_shapes <- c("gastruloid-matched atlas" = 16, "full atlas" = 17)
pseudo_count <- 1e-3
pe <- read_pijuan("pijuan_estimates.csv")
pe <- pe[
  pe$method == "DeCovarT shrinkage" &
    pe$reference %in% names(atlas_strategies) &
    pe$estimable %in% TRUE,
]
stopifnot(nrow(pe) > 0L, all(pe$cell_type %in% names(pal$colours)))
pe_key <- paste(pe$reference, pe$sample_id)
pe_log <- log(pe$proportion + pseudo_count)
pe_d <- stats::ave(pe_log, pe_key, FUN = length)
pe$ilr <- sqrt(pe_d / (pe_d - 1)) *
  (pe_log - stats::ave(pe_log, pe_key, FUN = mean))
f_data <- do.call(
  rbind,
  lapply(
    split(pe, list(pe$reference, pe$time, pe$cell_type), drop = TRUE),
    function(g) {
      e <- g$ilr[g$arm == "early"]
      st <- g$ilr[g$arm == "standard"]
      if (length(e) == 0L || length(st) == 0L) {
        return(NULL)
      }
      pairs <- outer(e, st, "-")
      data.frame(
        reference = g$reference[1L],
        time = g$time[1L],
        cell_type = g$cell_type[1L],
        estimate = mean(e) - mean(st),
        lower = min(pairs),
        upper = max(pairs),
        max_share = max(stats::aggregate(proportion ~ arm, g, mean)$proportion)
      )
    }
  )
)
# Classes estimated at 1 % or more in some arm, time or strategy (as in the book figure).
f_keep <- unique(f_data$cell_type[f_data$max_share >= 0.01])
f_data <- f_data[f_data$cell_type %in% f_keep, ]
f_classes <- names(pal$colours)[names(pal$colours) %in% f_keep]
f_data$strategy <- factor(
  atlas_strategies[f_data$reference],
  levels = atlas_strategies
)
f_data$lineage <- factor(
  as.character(pal$lineages[f_data$cell_type]),
  levels = levels(pal$lineages)
)
f_data$lineage <- droplevels(f_data$lineage)
f_data$time <- pretty_time(f_data$time)
# Numeric rows (top = first class of the dictionary), dodged by strategy.
f_row <- stats::setNames(rev(seq_along(f_classes)), f_classes)
f_data$y <- f_row[f_data$cell_type] +
  ifelse(f_data$strategy == atlas_strategies[[1L]], 0.17, -0.17)
pal_label <- function(x) sprintf("{%s %s}", pal$colours[x], x)
f_lim <- max(abs(c(f_data$lower, f_data$upper))) * 1.05
lineage_short <- c(
  "Pluripotency" = "pluri-\npotency",
  "Epiblast and streak" = "epiblast,\nstreak",
  "Mesoderm" = "meso-\nderm",
  "Endoderm" = "endo-\nderm",
  "Neuromesodermal" = "NMP",
  "Ectoderm" = "ecto-\nderm",
  "Extra-embryonic" = "extra-\nembryonic"
)

archive_ilr <- ggplot(
  f_data,
  aes(
    x = estimate,
    xmin = lower,
    xmax = upper,
    y = y,
    colour = strategy,
    shape = strategy
  )
) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    colour = colour_ink,
    linewidth = 0.3
  ) +
  ggdist::geom_pointinterval(point_size = 1.1, linewidth = 0.45) +
  scale_colour_manual(values = strategy_colours, name = NULL) +
  scale_shape_manual(values = strategy_shapes, name = NULL) +
  scale_y_continuous(
    breaks = f_row,
    labels = pal_label(names(f_row)),
    expand = expansion(add = 0.45)
  ) +
  scale_x_continuous(limits = c(-f_lim, f_lim)) +
  facet_grid(
    lineage ~ time,
    scales = "free_y",
    space = "free_y",
    labeller = labeller(lineage = function(x) {
      ifelse(x %in% names(lineage_short), lineage_short[x], x)
    })
  ) +
  labs(x = "ILR pivot, early pulse − control (0: no change)", y = NULL) +
  theme_slide() +
  theme(
    axis.text.y = marquee_text(size = 5.5),
    panel.grid.major.y = element_blank(),
    panel.spacing.y = unit(0.5, "mm"),
    strip.text.y = element_text(angle = 0, hjust = 0, size = 5.5),
    legend.position = "top",
    legend.margin = margin(0, 0, -3, 0)
  )
save_panel(archive_ilr, "ilr_two_strategies", 150, 70, dir = archive_dir)

# --- d: genes kept per time (dumbbell) ---------------------------------------

filters <- read_repro(
  "output",
  "feature_selection",
  "tier_01",
  "gene_filter_summary.csv"
)
n_deposited <- unique(filters$genes[filters$rule == "deposited genes"])
stopifnot(length(n_deposited) == 1L)
n_presence <- vapply(
  times,
  function(tm) {
    filters$genes[filters$time_point == tm & filters$rule == "enters tier (ii)"]
  },
  numeric(1)
)
n_welch <- vapply(
  times,
  function(tm) {
    nrow(read_repro(
      "output",
      "feature_selection",
      "tier_02",
      paste0("selected_", tm, ".csv")
    ))
  },
  numeric(1)
)
db_data <- data.frame(
  time = factor(pretty_time(times), levels = rev(pretty_time(times))),
  presence = n_presence,
  welch = n_welch
)
stage_colours <- c(presence = colour_context, welch = colour_series)
db_stage <- data.frame(
  time = db_data$time[nrow(db_data)],
  x = c(n_presence[nrow(db_data)], 0),
  label = c("present in every type", "Welch G, BH 0.05"),
  colour = stage_colours
)

panel_d <- ggplot(db_data, aes(y = time)) +
  geom_segment(
    aes(x = welch, xend = presence, yend = time),
    colour = "#d9d3c7",
    linewidth = 1.4
  ) +
  geom_point(
    aes(x = presence),
    colour = stage_colours[["presence"]],
    size = 2
  ) +
  geom_point(aes(x = welch), colour = stage_colours[["welch"]], size = 2) +
  geom_text(
    aes(x = presence, label = scales::comma(presence)),
    nudge_y = 0.42,
    size = mm_text(small),
    family = font_family,
    colour = colour_ink
  ) +
  geom_text(
    aes(x = welch, label = scales::comma(welch)),
    nudge_y = 0.42,
    size = mm_text(small),
    family = font_family,
    colour = colour_ink
  ) +
  geom_text(
    data = db_stage,
    aes(x = x, y = time, label = label, colour = colour),
    nudge_y = -0.45,
    hjust = c(1, 0),
    size = mm_text(small),
    family = font_family,
    fontface = "bold"
  ) +
  scale_colour_identity() +
  scale_x_continuous(
    limits = c(0, max(n_presence) * 1.12),
    breaks = seq(0, 9000, 3000), # no tick at the clipped right edge
    labels = scales::label_comma(),
    expand = expansion(mult = c(0, 0.02))
  ) +
  scale_y_discrete(expand = expansion(add = c(0.8, 0.7))) +
  labs(x = "genes", y = NULL) +
  theme_slide() +
  theme(panel.grid.major.y = element_blank(), plot.margin = margin(2, 2, 9, 2)) # clear of the arrows above f

# --- Archive: gate and rank -----------------------------------------------------------

n_perm <- 2000L # B of the permuted Welch G (docs/02-feature-selection.qmd)
# Two classes: genes at the floor 1/(B+1) pass BH too. The fail grey is
# light so that it differs from the green in luminance (deuteranopia).
gate_colours <- c("Fails BH" = "#cdc8bd", "Passes BH 0.05" = "#2e9e5b")
ranked <- rds_repro(
  "output",
  "feature_selection",
  "tier_02",
  "figures",
  "fs_tier2_gate_rank.rds"
)
stopifnot(identical(names(ranked), times))
floor_p <- 1 / (n_perm + 1)
g_data <- do.call(
  rbind,
  lapply(times, function(tm) {
    r <- ranked[[tm]]
    data.frame(
      time = pretty_time(tm),
      gene = r$gene,
      mlog_p = -log10(r$pval),
      at_floor = r$pass_fdr %in% TRUE & r$pval <= floor_p + 1e-12,
      # 4 genes have R2_D of -1e-4 to -1e-5 (fit tolerance); drawn at 0, not dropped.
      r2 = pmax(r$deviance_r2, 0),
      status = factor(
        ifelse(r$pass_fdr %in% TRUE, "Passes BH 0.05", "Fails BH"),
        levels = names(gate_colours)
      )
    )
  })
)
g_cuts <- data.frame(
  time = pretty_time(times),
  cut = vapply(
    times,
    function(tm) {
      -log10(max(ranked[[tm]]$pval[ranked[[tm]]$pass_fdr %in% TRUE]))
    },
    numeric(1)
  )
)
floor_x <- -log10(floor_p)
g_data <- g_data[order(-table(g_data$status)[g_data$status]), , drop = FALSE]
g_data$x <- withr::with_seed(20261123L, jitter(g_data$mlog_p, amount = 0.04))
g_top <- max(g_data$r2)
g_counts <- stats::aggregate(r2 ~ time + status, g_data, length)
g_counts$y <- g_top * c(1, 0.86)[as.integer(g_counts$status)]^2
g_counts$label <- paste0(
  sub(" 0.05", "", g_counts$status),
  ": ",
  scales::comma(g_counts$r2)
)
g_lines <- data.frame(
  time = pretty_time(times[1L]),
  x = g_cuts$cut[1L],
  y = g_top * 0.22^2,
  label = "BH"
)
# The three genes at the floor with the largest deviance share, per time;
# names stacked to the left of the floor stripe, arrows to their points.
g_top3 <- do.call(
  rbind,
  lapply(
    split(g_data[g_data$at_floor, ], g_data$time[g_data$at_floor]),
    function(d) {
      d <- d[order(-d$r2), ][1:3, ]
      d$y_lab <- (sqrt(g_top) * c(0.66, 0.53, 0.40))^2
      d
    }
  )
)
g_top3$x_lab <- floor_x - 0.55

archive_gate <- ggplot(g_data, aes(x, r2, colour = status)) +
  geom_point(size = 0.15, alpha = 0.4, stroke = 0) +
  geom_vline(
    data = g_cuts,
    aes(xintercept = cut),
    linetype = "dashed",
    colour = colour_ink,
    linewidth = 0.3
  ) +
  geom_text(
    data = g_lines,
    aes(x, y, label = label),
    inherit.aes = FALSE,
    hjust = 1.1,
    size = mm_text(small),
    family = font_family,
    colour = colour_ink
  ) +
  geom_text(
    data = g_counts,
    aes(0, y, label = label),
    inherit.aes = FALSE,
    hjust = 0,
    vjust = 1,
    # darker than the light fail grey of the points, for contrast on white (#20)
    colour = c(
      "Fails BH" = "#7d776c",
      "Passes BH 0.05" = gate_colours[["Passes BH 0.05"]]
    )[as.character(g_counts$status)],
    size = mm_text(small),
    family = font_family
  ) +
  ggarrow::geom_arrow_segment(
    data = g_top3,
    aes(x = x_lab + 0.03, y = y_lab, xend = x, yend = r2),
    inherit.aes = FALSE,
    colour = colour_ink,
    linewidth = 0.3,
    arrow_head = ggarrow::arrow_head_wings(),
    length_head = 1.2
  ) +
  geom_text(
    data = g_top3,
    aes(x = x_lab, y = y_lab, label = gene),
    inherit.aes = FALSE,
    hjust = 1,
    size = mm_text(small),
    family = font_family,
    fontface = "italic",
    colour = colour_ink
  ) +
  scale_colour_manual(values = gate_colours) +
  scale_y_sqrt(breaks = c(0, 0.05, 0.2, 0.4, 0.6)) +
  facet_wrap(~time, nrow = 1) +
  labs(
    x = expression(
      "−" * log[10] ~ italic(p) ~ "(permuted Welch" ~ italic(G) * ")"
    ),
    y = expression("deviance share" ~ italic(R)[D]^2)
  ) +
  theme_slide()
save_panel(archive_gate, "gate_rank", 125, 32, dir = archive_dir)

# --- Archive: UpSet of the confirmed genes (hypothesis A), coloured by time ------

upset <- rds_repro(
  "output",
  "feature_selection",
  "deg",
  "figures",
  "fs_deg_superiority_upset.rds"
)
sets <- setdiff(names(upset), "gene")
stopifnot(length(sets) == 11L, all(vapply(upset[sets], is.logical, TRUE)))
set_time <- stats::setNames(sub(":.*$", "", sets), sets)
set_type <- stats::setNames(sub("^\\d+h: ", "", sets), sets)
stopifnot(all(set_type %in% scored), all(set_time %in% times))
set_size <- colSums(upset[sets])
# Sets: by time, then by decreasing size within a time (ranked, #50).
sets <- sets[order(match(set_time[sets], times), -set_size[sets])]
set_marquee <- stats::setNames(
  sprintf(
    "{%s %s}  {%s %s}",
    time_colours[set_time[sets]],
    pretty_time(set_time[sets]),
    all_colours[set_type[sets]],
    set_type[sets]
  ),
  sets
)
# ComplexUpset writes "-" as "_" in set names it builds; key the labels both ways.
set_marquee <- c(
  set_marquee,
  stats::setNames(set_marquee, gsub("-", "_", names(set_marquee)))
)
# Intersections: the 25 largest with at least 5 genes (as scripts/02_04_vis_deg.R:86),
# single-set (exclusive) intersections on the left, then by degree; within a
# degree, by decreasing size.
pattern <- apply(upset[sets], 1L, function(r) paste(sets[r], collapse = "\r"))
pattern_size <- sort(table(pattern[pattern != ""]), decreasing = TRUE)
pattern_size <- utils::head(pattern_size[pattern_size >= 5L], 25L)
inter <- strsplit(names(pattern_size), "\r", fixed = TRUE)
inter_degree <- lengths(inter)
inter <- inter[order(inter_degree, -as.integer(pattern_size))]
inter_colour <- vapply(
  inter,
  function(x) {
    tm <- unique(set_time[x])
    if (length(tm) == 1L) time_colours[[tm]] else colour_context # spans several times
  },
  ""
)
queries <- c(
  Map(
    function(x, col) {
      ComplexUpset::upset_query(intersect = x, color = col, fill = col)
    },
    inter,
    inter_colour
  ),
  lapply(sets, function(x) {
    ComplexUpset::upset_query(set = x, fill = time_colours[[set_time[[x]]]])
  })
)
archive_upset <- ComplexUpset::upset(
  upset,
  intersect = rev(sets),
  intersections = inter,
  sort_intersections = FALSE,
  sort_sets = FALSE,
  width_ratio = 0.18,
  height_ratio = 1,
  name = NULL,
  labeller = function(x) set_marquee[x],
  queries = queries,
  base_annotations = list(
    "Intersection size" = ComplexUpset::intersection_size(
      text = list(size = 0),
      text_colors = c(on_background = NA, on_bar = NA)
    )
  ),
  set_sizes = ComplexUpset::upset_set_size(geom = geom_bar()) +
    scale_y_continuous(breaks = c(0, 2000), labels = c("0", "2k")),
  stripes = ComplexUpset::upset_stripes(colors = NA),
  matrix = ComplexUpset::intersection_matrix(geom = geom_point(size = 1.1)),
  themes = ComplexUpset::upset_modify_themes(list(
    default = theme_slide(),
    "Intersection size" = theme_slide() +
      theme(
        axis.text.x = element_blank(),
        axis.title.x = element_blank(),
        panel.grid.major.x = element_blank()
      ),
    intersections_matrix = theme_slide() +
      theme(
        axis.text.x = element_blank(),
        axis.title = element_blank(),
        axis.text.y = marquee_text(size = 5.5),
        panel.grid = element_blank()
      ),
    overall_sizes = theme_slide() +
      theme(
        axis.text.y = element_blank(),
        axis.title.y = element_blank(),
        panel.grid.major.y = element_blank()
      )
  ))
)
# ComplexUpset returns a patchwork: its outer layout and spacer carry a white
# background of their own, removed here so the panel stays transparent.
transparent <- theme(plot.background = element_rect(fill = NA, colour = NA))
archive_upset <- (archive_upset & transparent) +
  patchwork::plot_annotation(theme = transparent)
save_panel(archive_upset, "upset_confirmed", 120, 66, dir = archive_dir)

# --- Archive: Kendall tau between the mean profiles, Welch panel ------------
# tau between the mean raw-count profiles of two types (not Pearson
# residuals); branches: average linkage on 1 - tau, so they match the tiles.

cors <- read_repro("output", "deconvolution", "profile_correlation.csv")
cors <- cors[cors$gene_set == "welch", , drop = FALSE]
stopifnot(all(cors$type_a %in% scored), all(times %in% cors$time))
tau_limits <- c(floor(min(cors$kendall) * 10) / 10, 1)
kendall_one <- function(tm) {
  x <- cors[cors$time == tm, ]
  types <- scored[scored %in% x$type_a]
  tau <- matrix(
    NA_real_,
    length(types),
    length(types),
    dimnames = list(types, types)
  )
  tau[cbind(x$type_a, x$type_b)] <- x$kendall
  stopifnot(!anyNA(tau))
  hc <- stats::hclust(stats::as.dist(1 - tau), method = "average")
  d <- data.frame(a = x$type_a, b = x$type_b, tau = x$kendall)
  ggplot(d, aes(a, b, fill = tau)) +
    geom_tile(colour = "white", linewidth = 0.4) +
    geom_text(
      aes(
        label = ifelse(
          tau == 1,
          "1",
          sub("^0", "", formatC(tau, format = "f", digits = 2))
        ),
        colour = tau > mean(tau_limits)
      ),
      size = mm_text(4.5),
      family = font_family
    ) +
    scale_fill_gradient(
      low = "#f3f1ec",
      high = colour_series,
      limits = tau_limits,
      breaks = tau_limits,
      name = expression("Kendall" ~ tau),
      guide = guide_colourbar(display = "rectangles", nbin = 40)
    ) +
    scale_colour_manual(
      values = c(`TRUE` = "white", `FALSE` = colour_ink),
      guide = "none"
    ) +
    legendry::scale_y_dendro(clust = hc, labels = ct_label) +
    # x in the same order as the branches; the diagonal runs bottom-left to top-right.
    scale_x_discrete(limits = hc$labels[hc$order], labels = NULL) +
    coord_fixed() +
    labs(title = pretty_time(tm), x = NULL, y = NULL) +
    theme_slide() +
    theme(
      panel.grid = element_blank(),
      axis.text.y = marquee_text(),
      # legendry draws the branches with the tick element.
      axis.ticks = element_line(colour = colour_ink, linewidth = 0.25),
      axis.ticks.length = unit(0.6, "mm"),
      axis.ticks.x = element_blank(),
      plot.title = element_text(
        face = "bold",
        colour = "#0e4d3a",
        size = pt,
        hjust = 0.5
      ),
      legend.position = "bottom",
      legend.title = element_text(size = small),
      legend.title.position = "left",
      legend.key.width = unit(6, "mm"),
      legend.key.height = unit(1.6, "mm"),
      legend.margin = margin(0, 6, 0, 0)
    )
}
archive_kendall <- patchwork::wrap_plots(
  lapply(times, kendall_one),
  ncol = 1,
  heights = c(3, 3, 5),
  guides = "collect"
) &
  theme(legend.position = "bottom")
save_panel(archive_kendall, "kendall_profiles", 75, 110, dir = archive_dir)

# --- e: correlation of the NB Pearson residuals between cell types -----------
# Per time: null NB model M0 (log m_gc = beta_0g + log s_c, no cell type;
# pearson_residuals_m0() of the reproducibility repository, glmGamPoi) on
# the Welch-panel genes; per cell type, the mean Pearson residual of each
# gene; Pearson r between the cell types' mean-residual profiles across
# genes. With thousands of cells the leverage is ~0, so Pearson and
# studentised residuals coincide. Branches: average linkage on 1 - r, the
# merge height printed at each node. Cached in residual_correlation_<time>.csv.

residual_correlation <- function(tm) {
  cache <- file.path(out_dir, paste0("residual_correlation_", tm, ".csv"))
  if (file.exists(cache)) {
    return(as.matrix(utils::read.csv(
      cache,
      row.names = 1,
      check.names = FALSE,
      fileEncoding = "UTF-8"
    )))
  }
  requireNamespace("Matrix", quietly = TRUE) # dgCMatrix dimnames
  sl <- readRDS(file.path(repro, slots_file))$slots[[tm]]
  genes <- read_repro(
    "output",
    "feature_selection",
    "tier_02",
    paste0("selected_", tm, ".csv")
  )$gene
  genes <- intersect(genes, rownames(sl$counts)) # a few fractional-count genes are not in the slot
  keep <- sl$cell_type %in% sl$scored_types
  size_factors <- sl$library_size[keep] / stats::median(sl$library_size[keep])
  res <- pj$pearson_residuals_m0(
    sl$counts[genes, keep, drop = FALSE],
    size_factors
  )
  types <- scored[scored %in% sl$scored_types]
  profile <- vapply(
    types,
    function(t) rowMeans(res[, sl$cell_type[keep] == t, drop = FALSE]),
    numeric(length(genes))
  )
  r <- stats::cor(profile)
  utils::write.csv(r, cache, fileEncoding = "UTF-8")
  r
}
res_cor <- stats::setNames(lapply(times, residual_correlation), times)
stopifnot(all(vapply(res_cor, function(r) all(abs(diag(r) - 1) < 1e-12), TRUE)))
cor_limits <- c(-1, 1)

# One dendrogram + heatmap pair: average linkage on 1 - r, merge heights
# printed at the nodes, tiles in the branch order.
correlation_pair <- function(
  r,
  title,
  title_colour,
  legend_name = "Pearson r"
) {
  n <- nrow(r)
  hc <- stats::hclust(stats::as.dist(1 - r), method = "average")
  ord <- hc$labels[hc$order]
  dd <- ggdendro::dendro_data(hc, type = "rectangle")
  seg <- ggdendro::segment(dd)
  # One label per merge: the horizontal segment at the merge height.
  nodes <- unique(seg[seg$y == seg$yend & seg$y > 0, c("x", "xend", "y")])
  nodes <- stats::aggregate(cbind(x, xend) ~ y, nodes, function(v) {
    c(min(v), max(v))
  })
  nodes <- data.frame(y = nodes$y, x = (nodes$x[, 1] + nodes$xend[, 2]) / 2)
  top <- max(hc$height)
  dendro <- ggplot(seg) +
    geom_segment(
      aes(x = x, y = y, xend = xend, yend = yend),
      colour = colour_ink,
      linewidth = 0.3
    ) +
    geom_point(
      data = nodes,
      aes(x = x, y = y),
      shape = 21,
      size = 0.9,
      stroke = 0.25,
      fill = "white",
      colour = colour_ink
    ) +
    geom_text(
      data = nodes,
      aes(x = x, y = y, label = sub("^0", "", sprintf("%.2f", y))),
      hjust = 1.25,
      vjust = 0.5,
      size = mm_text(5.5),
      family = font_family,
      colour = colour_ink
    ) +
    scale_x_continuous(limits = c(0.5, n + 0.5), expand = c(0, 0)) +
    scale_y_reverse(limits = c(top * 1.35, 0), expand = c(0, 0)) +
    coord_flip(clip = "off") +
    labs(x = NULL, y = NULL) +
    theme_void(base_family = font_family) +
    theme(plot.margin = margin(4, 0, 1, 2))
  d <- data.frame(
    a = factor(rep(rownames(r), n), levels = ord),
    b = factor(rep(colnames(r), each = n), levels = ord),
    r = as.vector(r)
  )
  heat <- ggplot(d, aes(b, a, fill = r)) +
    geom_tile(colour = "white", linewidth = 0.4) +
    geom_text(
      aes(
        label = ifelse(r == 1, "1", sub("^(-?)0", "\\1", sprintf("%.2f", r))),
        colour = abs(r) > 0.6
      ),
      size = mm_text(4.5),
      family = font_family
    ) +
    colorspace::scale_fill_continuous_diverging(
      "Blue-Red 3",
      mid = 0,
      limits = cor_limits,
      breaks = c(-1, 0, 1),
      name = legend_name,
      guide = guide_colourbar(display = "rectangles", nbin = 40)
    ) +
    scale_colour_manual(
      values = c(`TRUE` = "white", `FALSE` = colour_ink),
      guide = "none"
    ) +
    scale_y_discrete(labels = ct_label, expand = c(0, 0)) +
    scale_x_discrete(labels = NULL, expand = c(0, 0)) +
    labs(title = title, x = NULL, y = NULL) +
    theme_slide() +
    theme(
      panel.grid = element_blank(),
      axis.text.y = marquee_text(),
      plot.title = element_text(
        face = "bold",
        colour = title_colour,
        size = pt,
        hjust = 0.5,
        margin = margin(0, 0, 1, 0)
      ),
      legend.position = "bottom",
      legend.title = element_text(size = small),
      legend.title.position = "left",
      legend.key.width = unit(6, "mm"),
      legend.key.height = unit(1.6, "mm")
    )
  list(dendro, heat)
}
residual_pair <- function(tm) {
  correlation_pair(res_cor[[tm]], pretty_time(tm), time_colours[[tm]])
}
panel_e <- patchwork::wrap_plots(
  unlist(lapply(times, residual_pair), recursive = FALSE),
  ncol = 2,
  widths = c(1.2, 2.2),
  heights = vapply(res_cor, nrow, 1L),
  guides = "collect"
) &
  theme(legend.position = "bottom")
panel_e <- (panel_e & transparent) +
  patchwork::plot_annotation(theme = transparent)

# --- Supplementary: three correlations between the cell-type profiles ---------
# Rows: times. Columns: Pearson r and Kendall tau between the mean raw-count
# profiles (output/deconvolution/profile_correlation.csv, Welch panel), and
# Pearson r between the mean NB Pearson-residual profiles (panel e). Each
# measure is clustered on its own, so the row order can differ by column.
# Caption note: the residuals come from one intercept per gene fitted on all
# cells, so for each gene the cell-weighted mean of the type means is close
# to 0; this centring alone pulls the residual correlations negative
# (-1/(J - 1) for J equally weighted types), whereas raw-count profiles share
# the gene abundance and correlate positively. Per-type size factors do not
# change either Pearson or Kendall (both are scale-invariant).
raw_matrix <- function(tm, measure) {
  x <- cors[cors$time == tm, ]
  types <- scored[scored %in% x$type_a]
  m <- matrix(
    NA_real_,
    length(types),
    length(types),
    dimnames = list(types, types)
  )
  m[cbind(x$type_a, x$type_b)] <- x[[measure]]
  stopifnot(!anyNA(m), isSymmetric(m))
  m
}
three_measures <- c(
  pearson = "Pearson r, mean raw counts",
  kendall = "Kendall \u03c4, mean raw counts",
  residual = "Pearson r, mean NB residuals"
)
supp_cell <- function(tm, measure) {
  r <- if (measure == "residual") res_cor[[tm]] else raw_matrix(tm, measure)
  stopifnot(setequal(rownames(r), rownames(res_cor[[tm]])))
  pair <- correlation_pair(
    r,
    pretty_time(tm),
    time_colours[[tm]],
    legend_name = "correlation"
  )
  pair[[2L]] <- pair[[2L]] + theme(legend.position = "none")
  patchwork::wrap_plots(pair, ncol = 2, widths = c(1.2, 2.2))
}
supp_columns <- lapply(names(three_measures), function(ms) {
  cells <- lapply(times, supp_cell, measure = ms)
  header <- cowplot::ggdraw() +
    cowplot::draw_label(
      three_measures[[ms]],
      fontfamily = font_family,
      fontface = "bold",
      size = pt,
      colour = colour_ink
    )
  cowplot::plot_grid(
    plotlist = c(list(header), cells),
    ncol = 1,
    rel_heights = c(1.2, vapply(res_cor, nrow, 1L) + 1.2),
    align = "v",
    axis = "lr"
  )
})
supp_legend <- cowplot::get_plot_component(
  correlation_pair(res_cor[[1L]], "", colour_ink, legend_name = "correlation")[[
    2L
  ]],
  "guide-box-bottom"
)
supp_figure <- cowplot::plot_grid(
  cowplot::plot_grid(
    plotlist = supp_columns,
    nrow = 1,
    labels = c("a", "b", "c"),
    label_fontfamily = font_family,
    label_size = 8,
    label_fontface = "bold",
    label_x = 0,
    hjust = 0
  ),
  supp_legend,
  ncol = 1,
  rel_heights = c(1, 0.07)
)
save_panel(supp_figure, "profile_correlation_three_ways", 194, 120)
file.rename(
  file.path(
    out_dir,
    paste0("panel_profile_correlation_three_ways.", c("svg", "pdf"))
  ),
  file.path(out_dir, paste0("profile_correlation_three_ways.", c("svg", "pdf")))
)

# --- Archive: benchmark, by error model ------------------------------------------------

bench <- read_repro("output", "deconvolution", "benchmark_metrics.csv")
bench <- bench[
  bench$gene_set == "welch" & bench$family != "DeCovarT sweep",
  ,
  drop = FALSE
]
# Error model of each method's point estimate (vignettes/05-1, fig-ladder),
# from the least to the most structured; DeCovarT is its own class.
model_names <- c(
  ls = "least squares",
  wls = "weighted least squares",
  ul = "univariate likelihood",
  hvr = "heteroscedastic variance regression",
  gee = "sandwich / GEE",
  bayes = "Bayesian model"
)
model_short <- c(
  ls = "LS",
  wls = "WLS",
  ul = "univariate\nlikelihood",
  hvr = "heterosc.\nvariance\nregression",
  gee = "sandwich\n/ GEE",
  bayes = "Bayesian"
)
comparator_model <- c(
  NNLS = "ls",
  RLM = "wls",
  DWLS = "wls",
  SCDC = "wls",
  DeMixSC = "wls",
  `RNA-Sieve` = "ul",
  ReDeconv = "ul",
  MEAD = "gee",
  DECALS = "gee",
  BayesPrism = "bayes"
)
model_colours <- stats::setNames(
  colorspace::qualitative_hcl(6, "Dark 3"),
  names(model_names)
)
model_shapes <- c(ls = 16, wls = 17, ul = 15, hvr = 18, gee = 3, bayes = 8)
decovart_rows <- c(
  "DeCovarT shrinkage, bulk likelihood | welch" = "DeCovarT, raw, free scales (final)",
  # The size-normalised variant is no longer in the full run of 1 Dec 2026.
  "DeCovarT cell CV: factor, per type | welch" = "DeCovarT, factor, held-out cells"
)
comp <- bench[bench$family == "comparator", , drop = FALSE]
comp$base <- sub(" .*$", "", comp$algorithm)
# The archive panel keeps the ten comparators of 1 Dec 2026; CIBERSORT and
# DICEPro (added 9 Dec 2026) are drawn in panel j only.
stopifnot(all(names(comparator_model) %in% comp$base))
comp <- comp[comp$base %in% names(comparator_model), , drop = FALSE]
# Several versions of one method (DeMixSC): keep the one with the lowest
# mean RMSE over the nine standard-Wnt replicates.
pooled <- tapply(comp$rmse, comp$method, mean)
best <- vapply(
  split(comp$method, comp$base),
  function(m) {
    m <- unique(m)
    m[which.min(pooled[m])]
  },
  ""
)
comp <- comp[comp$method %in% best, , drop = FALSE]
comp$label <- ifelse(
  comp$base == "DeMixSC",
  "DeMixSC (weights)",
  ifelse(comp$base == "MEAD", "MEAD", comp$algorithm)
)
comp$model <- comparator_model[comp$base]
deco <- bench[bench$method %in% names(decovart_rows), , drop = FALSE]
deco$label <- unname(decovart_rows[deco$method])
deco$model <- "hvr"
j_data <- rbind(
  comp[, c("label", "model", "time", "replicate", "rmse")],
  deco[, c("label", "model", "time", "replicate", "rmse")]
)
stopifnot(all(table(j_data$label) == 9L), length(unique(j_data$label)) == 12L)
j_data$model <- factor(j_data$model, levels = rev(names(model_names)))
j_data$time <- pretty_time(j_data$time)
j_order <- names(sort(
  tapply(j_data$rmse, j_data$label, mean),
  decreasing = TRUE
))
j_data$label <- factor(j_data$label, levels = j_order)
j_mean <- stats::aggregate(rmse ~ label + model + time, j_data, mean)
j_bands <- data.frame(
  model = factor(names(model_names), levels = levels(j_data$model))
)

archive_rmse_model <- ggplot(
  j_data,
  aes(rmse, label, colour = model, shape = model)
) +
  geom_rect(
    data = j_bands,
    aes(xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf, fill = model),
    inherit.aes = FALSE,
    alpha = 0.15
  ) +
  geom_point(size = 0.6, alpha = 0.6, stroke = 0.3) +
  # mean of the three replicates: a small cross, so its position can be read
  geom_point(data = j_mean, shape = 3, size = 1.4, stroke = 0.6) +
  scale_colour_manual(
    values = model_colours,
    aesthetics = c("colour", "fill")
  ) +
  scale_shape_manual(values = model_shapes) +
  scale_x_continuous(
    limits = c(0, NA),
    breaks = c(0, 0.2, 0.4),
    labels = c("0", ".2", ".4"),
    expand = expansion(mult = c(0.02, 0.06))
  ) +
  facet_grid(
    model ~ time,
    scales = "free_y",
    space = "free_y",
    labeller = labeller(model = model_short)
  ) +
  labs(x = "RMSE of the proportions, control replicates", y = NULL) +
  theme_slide() +
  theme(
    panel.grid.major.y = element_blank(),
    strip.text.y = element_text(angle = 0, hjust = 0, size = 5.5),
    panel.spacing.y = unit(0.6, "mm")
  )
save_panel(archive_rmse_model, "rmse_by_error_model", 70, 60, dir = archive_dir)

# --- Archive: early against standard Wnt, pre-set CLR contrast --------------

final_model <- "DeCovarT shrinkage, bulk likelihood | welch"
props <- read_repro("output", "deconvolution", "proportions_long.csv")
props <- props[props$method == final_model, , drop = FALSE]
stopifnot(
  all(props$cell_type %in% scored),
  all(
    table(props$time, props$arm, props$cell_type)[
      table(props$time, props$arm, props$cell_type) > 0
    ] ==
      3L
  ),
  all(abs(tapply(props$proportion, props$sample_id, sum) - 1) < 1e-6)
)
# Analysis fixed before any estimate was seen, in
# DeCovarT_reproducibility/scripts/06_01_plot_early_wnt_compositions.R
# (lines 67-69 and 247-275): centred log-ratio within each sample over the
# types of its reference, pseudo-count 1e-3; estimate = mean early CLR minus
# mean standard CLR; 95 % percentile bootstrap that resamples replicates
# within each arm (2,000 draws); range of the nine pairwise differences.
seed <- 20261101L
n_boot <- 2000L
pseudo_count <- 1e-3
log_p <- log(props$proportion + pseudo_count)
props$clr <- log_p - stats::ave(log_p, props$sample_id, FUN = mean)
resample <- function(v) v[sample.int(length(v), replace = TRUE)]
contrast_one <- function(clr_early, clr_standard) {
  boot <- replicate(
    n_boot,
    mean(resample(clr_early)) - mean(resample(clr_standard))
  )
  pairs <- outer(clr_early, clr_standard, "-")
  c(
    estimate = mean(clr_early) - mean(clr_standard),
    boot_lower = stats::quantile(boot, 0.025, names = FALSE),
    boot_upper = stats::quantile(boot, 0.975, names = FALSE),
    pair_min = min(pairs),
    pair_max = max(pairs)
  )
}
props$cell_type <- factor(props$cell_type, levels = scored)
withr::local_seed(seed)
l_data <- do.call(
  rbind,
  lapply(
    split(props, list(props$time, props$cell_type), drop = TRUE),
    function(g) {
      data.frame(
        time = g$time[1L],
        cell_type = g$cell_type[1L],
        t(contrast_one(g$clr[g$arm == "early"], g$clr[g$arm == "standard"]))
      )
    }
  )
)
rownames(l_data) <- NULL
utils::write.csv(
  l_data[order(l_data$time, l_data$cell_type), ],
  file.path(archive_dir, "da_contrasts.csv"),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)
unlink(file.path(out_dir, "da_contrasts.csv"))
log2_cols <- c("estimate", "boot_lower", "boot_upper", "pair_min", "pair_max")
l_data[log2_cols] <- l_data[log2_cols] / log(2) # natural-log CLR to log2 units
l_data$time <- pretty_time(l_data$time)
l_data$cell_type <- factor(l_data$cell_type, levels = rev(scored))
l_lim <- max(abs(unlist(l_data[log2_cols]))) * 1.05
l_arrows <- data.frame(
  time = pretty_time(times[1L]),
  x = c(-0.12, 0.12) * l_lim,
  xend = c(-0.55, 0.55) * l_lim,
  label = c("higher in\ncontrol", "higher in\nearly pulse"),
  hjust = c(1, 0)
)

l_bands <- data.frame(time = pretty_time(times), fill = unname(time_colours))
archive_clr <- ggplot(l_data, aes(y = cell_type, colour = cell_type)) +
  # light band in the time colour (as in panel b) sets the three slots apart
  geom_rect(
    data = l_bands,
    aes(xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf, fill = fill),
    alpha = 0.15,
    inherit.aes = FALSE
  ) +
  scale_fill_identity() +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    colour = colour_ink,
    linewidth = 0.3
  ) +
  geom_linerange(
    aes(xmin = pair_min, xmax = pair_max),
    colour = "#d9d3c7",
    linewidth = 2.2
  ) +
  geom_errorbar(
    aes(xmin = boot_lower, xmax = boot_upper),
    width = 0.35,
    orientation = "y",
    linewidth = 0.45
  ) +
  geom_point(aes(x = estimate), size = 1.6) +
  geom_segment(
    data = l_arrows,
    aes(x = x, xend = xend, y = Inf, yend = Inf),
    inherit.aes = FALSE,
    arrow = grid::arrow(length = unit(1.2, "mm"), type = "closed"),
    colour = colour_ink,
    linewidth = 0.3
  ) +
  geom_text(
    data = l_arrows,
    aes(x = xend, y = Inf, label = label, hjust = hjust),
    inherit.aes = FALSE,
    vjust = -0.4,
    lineheight = 0.9,
    size = mm_text(small),
    family = font_family,
    colour = colour_ink
  ) +
  scale_colour_manual(values = type_colours) +
  scale_y_discrete(labels = ct_label) +
  scale_x_continuous(limits = c(-l_lim, l_lim)) +
  facet_grid(
    time ~ .,
    scales = "free_y",
    space = "free_y",
    labeller = as_labeller(function(x) {
      sprintf("{%s %s}", time_colours[sub(" h$", "h", x)], x)
    })
  ) +
  coord_cartesian(clip = "off") +
  labs(x = expression(log[2] ~ "CLR ratio, early pulse / control"), y = NULL) +
  theme_slide() +
  theme(
    axis.text.y = marquee_text(),
    panel.grid.major.y = element_blank(),
    strip.text.y = marquee::element_marquee(
      size = pt,
      family = font_family,
      angle = 0,
      hjust = 0,
      style = marquee::modify_style(
        marquee::classic_style(),
        "body",
        weight = "bold"
      )
    ),
    plot.margin = margin(14, 2, 1, 2)
  )

save_panel(archive_clr, "clr_preset", 70, 60, dir = archive_dir)

# --- Archive: early against standard Wnt, proportions, three inferential tests
# (panel f before 11 Dec 2026, kept for the supplement). After fig_ewnt_contrasts of the reproducibility book
# (scripts/05_04_vis_early_wnt_inference.R, lines 147-205): early minus
# standard mean proportion, in percentage points, per cell type and time,
# with three 95 % intervals: profile of the integrated likelihood
# (nodes|spherical_group|ilr), percentile bootstrap of the Gaussian sub-composition
# model, and Welch t on the Newton proportions. A red cross marks a part at 0
# or 1 in one arm (boundary null not rejected, or Newton estimate at 0): no
# interval is drawn there. A time where one arm is a single type (48 h) has
# no model-based interval. The fixed nodes of the first interval miss part of
# the integral: the changes quoted in the article come from
# article/scripts/E_arm_comparison_table.R instead.

read_ewnt <- function(file) read_repro("output", "early_wnt_inference", file)
ew_raw <- read_ewnt("contrasts_light.csv")
ew_boot <- read_ewnt("contrasts_bootstrap.csv")
ew_est <- read_ewnt("estimates_newton.csv")
ew_boundary <- read_ewnt("boundary_lrt.csv")
crosses <- do.call(
  rbind,
  lapply(
    split(
      ew_boundary,
      paste(ew_boundary$time, ew_boundary$arm, ew_boundary$cell_type)
    ),
    function(g) if (all(g$p_value >= 0.05)) g[1L, c("time", "arm", "cell_type")]
  )
)
zero_parts <- unique(ew_est[
  ew_est$p_newton < 1e-6,
  c("time", "arm", "cell_type")
])
crosses <- unique(rbind(crosses, zero_parts))
vertex_times <- unique(ew_est$time[ew_est$p_newton > 1 - 1e-6])
cols <- c("time", "cell_type", "estimate", "lower", "upper")
route_levels <- c("profile likelihood", "bootstrap", "Welch t")
m_ci <- rbind(
  cbind(
    ew_raw[
      ew_raw$model == "nodes|spherical_group|ilr" &
        ew_raw$estimand == "proportion" &
        ew_raw$method == "profile" &
        !ew_raw$time %in% vertex_times,
      cols
    ],
    route = route_levels[1L]
  ),
  cbind(ew_boot[ew_boot$method == "bootstrap", cols], route = route_levels[2L]),
  cbind(
    ew_raw[
      ew_raw$model == "baseline_welch" &
        ew_raw$estimand == "proportion" &
        ew_raw$method == "welch",
      cols
    ],
    route = route_levels[3L]
  )
)
m_ci <- m_ci[
  is.finite(m_ci$estimate) & is.finite(m_ci$lower) & is.finite(m_ci$upper),
]
cross_key <- unique(paste(crosses$time, crosses$cell_type))
m_ci <- m_ci[!paste(m_ci$time, m_ci$cell_type) %in% cross_key, ]
# Rows: per time, cell types by early-arm mean Newton proportion, largest at the top.
early_mean <- stats::aggregate(
  p_newton ~ time + cell_type,
  ew_est[ew_est$arm == "early", ],
  mean
)
early_mean <- early_mean[
  order(match(early_mean$time, rev(times)), early_mean$p_newton),
]
early_mean$row <- seq_len(nrow(early_mean))
row_of <- stats::setNames(
  early_mean$row,
  paste(early_mean$time, early_mean$cell_type)
)
m_ci$route <- factor(m_ci$route, levels = route_levels)
m_ci$y <- row_of[paste(m_ci$time, m_ci$cell_type)] +
  c(0.25, 0, -0.25)[as.integer(m_ci$route)]
newton_diff <- stats::aggregate(p_newton ~ time + cell_type + arm, ew_est, mean)
newton_diff <- stats::reshape(
  newton_diff,
  idvar = c("time", "cell_type"),
  timevar = "arm",
  direction = "wide"
)
m_cross <- newton_diff[
  paste(newton_diff$time, newton_diff$cell_type) %in% cross_key,
]
m_cross$x <- 100 * (m_cross$p_newton.early - m_cross$p_newton.standard)
m_cross$y <- row_of[paste(m_cross$time, m_cross$cell_type)]
m_cross$route <- "at 0 or 1 in an arm"
for (d in c("m_ci", "m_cross")) {
  assign(d, transform(get(d), time = pretty_time(time)))
}
route_colours <- c(
  "profile likelihood" = colour_series,
  "bootstrap" = "#009E73",
  "Welch t" = colour_mark,
  "at 0 or 1 in an arm" = "#b00020"
)
route_shapes <- c(
  "profile likelihood" = 16,
  "bootstrap" = 15,
  "Welch t" = 17,
  "at 0 or 1 in an arm" = 4
)
m_lim <- max(abs(c(100 * m_ci$lower, 100 * m_ci$upper, m_cross$x))) * 1.08
m_bands <- data.frame(time = pretty_time(times), fill = unname(time_colours))
m_arrows <- data.frame(
  time = pretty_time(times[1L]),
  x = c(-0.1, 0.1) * m_lim,
  xend = c(-0.5, 0.5) * m_lim,
  label = c("higher in\ncontrol", "higher in\nearly pulse"),
  hjust = c(1, 0)
)

archive_f_proportion <- ggplot(m_ci, aes(y = y)) +
  geom_rect(
    data = m_bands,
    aes(xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf, fill = fill),
    alpha = 0.15,
    inherit.aes = FALSE
  ) +
  scale_fill_identity() +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    colour = colour_ink,
    linewidth = 0.3
  ) +
  ggdist::geom_pointinterval(
    aes(
      x = 100 * estimate,
      xmin = 100 * lower,
      xmax = 100 * upper,
      colour = route,
      shape = route
    ),
    point_size = 0.9,
    linewidth = 0.5
  ) +
  geom_point(
    data = m_cross,
    aes(x = x, colour = route, shape = route),
    size = 1.8,
    stroke = 0.7
  ) +
  geom_segment(
    data = m_arrows,
    aes(x = x, xend = xend, y = Inf, yend = Inf),
    inherit.aes = FALSE,
    arrow = grid::arrow(length = unit(1.2, "mm"), type = "closed"),
    colour = colour_ink,
    linewidth = 0.3
  ) +
  geom_text(
    data = m_arrows,
    aes(x = xend, y = Inf, label = label, hjust = hjust),
    inherit.aes = FALSE,
    vjust = -0.4,
    lineheight = 0.9,
    size = mm_text(small),
    family = font_family,
    colour = colour_ink
  ) +
  scale_colour_manual(values = route_colours, name = NULL) +
  scale_shape_manual(values = route_shapes, name = NULL) +
  scale_y_continuous(
    breaks = early_mean$row,
    labels = ct_label(early_mean$cell_type),
    expand = expansion(add = 0.5)
  ) +
  scale_x_continuous(limits = c(-m_lim, m_lim)) +
  facet_grid(
    time ~ .,
    scales = "free_y",
    space = "free_y",
    labeller = as_labeller(function(x) {
      sprintf("{%s %s}", time_colours[sub(" h$", "h", x)], x)
    })
  ) +
  coord_cartesian(clip = "off") +
  guides(colour = guide_legend(ncol = 2), shape = guide_legend(ncol = 2)) +
  labs(x = "early pulse − control (percentage points)", y = NULL) +
  theme_slide() +
  theme(
    axis.text.y = marquee_text(),
    panel.grid.major.y = element_blank(),
    strip.text.y = marquee::element_marquee(
      size = pt,
      family = font_family,
      angle = 0,
      hjust = 0,
      style = marquee::modify_style(
        marquee::classic_style(),
        "body",
        weight = "bold"
      )
    ),
    legend.position = "bottom",
    legend.text = element_text(size = 5.5),
    legend.margin = margin(-3, 0, 0, 0),
    plot.margin = margin(14, 2, 1, 2)
  )
save_panel(
  archive_f_proportion,
  "early_wnt_proportion_routes",
  97,
  62,
  dir = archive_dir
)

# --- f: early against standard Wnt, Suppinger reference, ILR scale -------------
# Same effect as k (scripts/04_07_stats_reference_ilr.R, reference=suppinger):
# per Suppinger type, the ILR pivot contrast of the group model, rescaled to
# the change of log(p_j / geometric mean of the parts), with three 95 %
# intervals: Wald (Gaussian route), profile likelihood (hybrid route, the
# interval of k), and a Welch t-test (unequal variances) on the per-bulk CLR
# of the Newton proportions over the same parts, 3 bulks per arm. Types
# without an interval get a marker, from the per-arm mean of the Newton
# proportions with an ad hoc 1 % detection threshold:
#   skull  below 1 % in both arms, drawn at 0;
#   half   one arm only: the other arm below 1 %, or this arm the only type
#          (p = 1, epiblast 48 h); the filled half and the edge give that arm.
f_methods <- c(
  "gaussian wald" = "Wald CI",
  "hybrid profile" = "profile likelihood"
)
fc <- read_repro(
  "output",
  "early_wnt_inference",
  "references",
  "suppinger",
  "contrasts_ilr.csv"
)
fc$interval <- paste(fc$route, fc$method)
fc <- fc[
  fc$estimand == "ilr_pivot" & fc$interval %in% names(f_methods),
  ,
  drop = FALSE
]
stopifnot(
  nrow(fc) > 0L,
  all(fc$cell_type %in% scored),
  all(fc$lower_type == fc$method)
)
fc_parts <- lengths(strsplit(fc$parts, "; ", fixed = TRUE))
fc[c("estimate", "lower", "upper")] <- fc[c("estimate", "lower", "upper")] /
  sqrt(fc_parts / (fc_parts - 1))
fc$interval <- f_methods[fc$interval]
# Welch t on the per-bulk CLR coefficient over the parts of the group model.
welch_rows <- do.call(
  rbind,
  lapply(
    split(
      fc[fc$interval == "profile likelihood", ],
      seq_len(sum(fc$interval == "profile likelihood"))
    ),
    function(r) {
      parts <- strsplit(r$parts, "; ", fixed = TRUE)[[1L]]
      e <- ew_est[ew_est$time == r$time & ew_est$cell_type %in% parts, ]
      stopifnot(all(e$p_newton > 0), all(table(e$sample_id) == length(parts)))
      clr <- vapply(
        split(e, e$sample_id),
        function(g) {
          lp <- log(g$p_newton)
          lp[g$cell_type == r$cell_type] - mean(lp)
        },
        numeric(1)
      )
      arm <- vapply(split(e$arm, e$sample_id), `[`, "", 1L)
      tt <- stats::t.test(
        clr[arm == "early"],
        clr[arm == "standard"],
        var.equal = FALSE
      )
      data.frame(
        r[, c("time", "cell_type")],
        estimate = unname(diff(rev(tt$estimate))),
        lower = tt$conf.int[1L],
        upper = tt$conf.int[2L],
        interval = "Welch t-test"
      )
    }
  )
)
interval_levels <- c("Wald CI", "profile likelihood", "Welch t-test")
fc <- rbind(
  fc[, c("time", "cell_type", "estimate", "lower", "upper", "interval")],
  welch_rows
)
fc$interval <- factor(fc$interval, levels = interval_levels)
fc$y <- row_of[paste(fc$time, fc$cell_type)] +
  c(0.25, 0, -0.25)[as.integer(fc$interval)]
stopifnot(!anyNA(fc$y))
arm_mean <- stats::reshape(
  stats::aggregate(p_newton ~ time + cell_type + arm, ew_est, mean),
  idvar = c("time", "cell_type"),
  timevar = "arm",
  direction = "wide"
)
f_marks <- arm_mean[
  !paste(arm_mean$time, arm_mean$cell_type) %in% paste(fc$time, fc$cell_type),
]
f_sole <- pmax(f_marks$p_newton.standard, f_marks$p_newton.early) > 1 - 1e-6
f_n_detected <- (f_marks$p_newton.standard >= 0.01) +
  (f_marks$p_newton.early >= 0.01)
f_marks$kind <- ifelse(
  f_n_detected == 0L,
  "absent",
  ifelse(f_n_detected == 1L | f_sole, "one arm", NA)
)
stopifnot(!anyNA(f_marks$kind))
# side: -1 the standard arm, +1 the early arm (the arm at p = 1, else the arm where it is detected)
f_marks$side <- ifelse(
  f_marks$kind == "absent",
  0,
  ifelse(
    f_sole,
    ifelse(f_marks$p_newton.standard > 1 - 1e-6, -1, 1),
    ifelse(f_marks$p_newton.early >= 0.01, 1, -1)
  )
)
# Left half filled: standard; right half filled: early (the side of its arrow).
f_marks$glyph <- ifelse(
  f_marks$side == 0,
  "\u2620",
  ifelse(f_marks$side < 0, "\u25d0", "\u25d1")
)
f_glyph_colour <- c(absent = colour_ink, "one arm" = "#b00020")
glyph_family <- "DejaVu Sans" # monochrome skull and half disc; Noto Sans has neither
f_lim <- max(abs(c(fc$lower, fc$upper))) * 1.12
f_marks$x <- f_marks$side * 0.9 * f_lim
f_marks$y <- row_of[paste(f_marks$time, f_marks$cell_type)]
fc$time <- pretty_time(fc$time)
f_marks$time <- pretty_time(f_marks$time)
f_rows <- early_mean
f_rows$time <- pretty_time(f_rows$time)
# Green and red arrows: which arm a positive or negative value favours.
arm_colours <- c(standard = colour_series, early = colour_mark) # control, early pulse (panel a)
lfc_arrows <- function(lim, time, reach = 0.55) {
  data.frame(
    time = time,
    x = c(-0.1, 0.1) * lim,
    xend = c(-reach, reach) * lim,
    label = c("higher in\ncontrol", "higher in\nearly pulse"),
    hjust = c(1, 0),
    colour = unname(arm_colours)
  )
}
lfc_title <- "log fold change, early pulse vs control"
f_arrows <- lfc_arrows(f_lim, pretty_time(times[1L]))
interval_colours <- stats::setNames(
  c(colour_context, colour_series, colour_mark),
  interval_levels
)
interval_shapes <- stats::setNames(c(17, 16, 15), interval_levels)
time_strip <- function() {
  marquee::element_marquee(
    size = pt,
    family = font_family,
    angle = 0,
    hjust = 0,
    style = marquee::modify_style(
      marquee::classic_style(),
      "body",
      weight = "bold"
    )
  )
}
time_strip_label <- as_labeller(function(x) {
  sprintf("{%s %s}", time_colours[sub(" h$", "h", x)], x)
})
arrow_layers <- function(arrows) {
  list(
    geom_segment(
      data = arrows,
      aes(x = x, xend = xend, y = Inf, yend = Inf, colour = I(colour)),
      inherit.aes = FALSE,
      arrow = grid::arrow(length = unit(1.2, "mm"), type = "closed"),
      linewidth = 0.4,
      show.legend = FALSE
    ),
    geom_text(
      data = arrows,
      aes(x = xend, y = Inf, label = label, hjust = hjust, colour = I(colour)),
      inherit.aes = FALSE,
      vjust = -0.4,
      lineheight = 0.9,
      size = mm_text(small),
      family = font_family,
      fontface = "bold",
      show.legend = FALSE
    )
  )
}

panel_f <- ggplot(fc, aes(y = y)) +
  geom_rect(
    data = m_bands,
    aes(xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf, fill = fill),
    alpha = 0.15,
    inherit.aes = FALSE
  ) +
  scale_fill_identity() +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    colour = colour_ink,
    linewidth = 0.3
  ) +
  ggdist::geom_pointinterval(
    aes(
      x = estimate,
      xmin = lower,
      xmax = upper,
      colour = interval,
      shape = interval
    ),
    point_size = 0.9,
    linewidth = 0.5
  ) +
  geom_text(
    data = f_marks,
    aes(x = x, y = y, label = glyph, colour = I(f_glyph_colour[kind])),
    inherit.aes = FALSE,
    family = glyph_family,
    size = mm_text(10),
    show.legend = FALSE
  ) +
  arrow_layers(f_arrows) +
  scale_colour_manual(values = interval_colours, name = NULL) +
  scale_shape_manual(values = interval_shapes, name = NULL) +
  scale_y_continuous(
    breaks = f_rows$row,
    labels = ct_label(f_rows$cell_type),
    expand = expansion(add = 0.5)
  ) +
  scale_x_continuous(
    limits = c(-f_lim, f_lim),
    breaks = seq(-4, 4, 2),
    labels = scales::label_number(style_negative = "minus")
  ) +
  facet_grid(
    time ~ .,
    scales = "free_y",
    space = "free_y",
    labeller = time_strip_label
  ) +
  coord_cartesian(clip = "off") +
  guides(colour = guide_legend(nrow = 1), shape = guide_legend(nrow = 1)) +
  labs(x = lfc_title, y = NULL) +
  theme_slide() +
  theme(
    axis.text.y = marquee_text(),
    panel.grid.major.y = element_blank(),
    strip.text.y = time_strip(),
    legend.position = "bottom",
    legend.text = element_text(size = 5.5),
    legend.margin = margin(-3, 0, 0, 0),
    plot.margin = margin(18, 2, 1, 2) # room for the arrows
  )

# Key of the markers, under the interval legend.
f_key <- data.frame(
  kind = c("absent", "one arm"),
  x = c(0.2, 1.75),
  glyph = c("\u2620", "\u25d0\u25d1"),
  label = c(
    "below 1 % (ad hoc) in both arms",
    "one arm only; filled half: control | early pulse"
  )
)
f_key_plot <- ggplot(f_key) +
  geom_text(
    aes(x = x, y = 0, label = glyph, colour = I(f_glyph_colour[kind])),
    family = glyph_family,
    size = mm_text(8),
    hjust = 0
  ) +
  geom_text(
    aes(x = x + c(0.12, 0.24), y = 0, label = label),
    hjust = 0,
    family = font_family,
    size = mm_text(5.5),
    colour = colour_ink
  ) +
  scale_x_continuous(limits = c(-0.1, 3.6)) +
  theme_void()

# The two 96 h outcomes of panel a (\trunklike and \ovoid of fig04_suppinger.tex),
# redrawn from the same control points as vector grobs: TikZ smooth curves
# are close to the interpolating X-splines of grid (shape -0.6).
mix_colour <- function(col, p, with = "white") {
  m <- p * grDevices::col2rgb(col) + (1 - p) * grDevices::col2rgb(with)
  grDevices::rgb(t(m), maxColorValue = 255)
}
tikz_spline <- function(xy, open = FALSE, ...) {
  grid::xsplineGrob(
    xy[, 1],
    xy[, 2],
    default.units = "native",
    open = open,
    shape = -0.6,
    ...
  )
}
pts <- function(...) matrix(c(...), ncol = 2, byrow = TRUE)
organoid_grob <- function(kind) {
  cc <- all_colours
  if (kind == "trunk") {
    outline <- pts(
      -17,
      -1.5,
      -14,
      3.6,
      -6,
      6,
      4,
      6.2,
      12,
      5,
      17.5,
      1.8,
      18,
      -2.4,
      13,
      -5,
      4,
      -4.8,
      -6,
      -5.6,
      -14,
      -5.2
    )
    body <- tikz_spline(
      outline,
      gp = grid::gpar(
        fill = grid::linearGradient(
          c(
            mix_colour(cc[["Pre-somitic mesoderm"]], 0.4),
            mix_colour(cc[["Caudal mesoderm"]], 0.85)
          ),
          x1 = 0,
          y1 = 0.5,
          x2 = 1,
          y2 = 0.5
        ),
        col = mix_colour(cc[["Pre-somitic mesoderm"]], 0.7, "black"),
        lwd = 0.6
      )
    )
    gut <- tikz_spline(
      pts(-12, -0.6, -4, 0.6, 5, 0.2, 12, -0.4),
      open = TRUE,
      gp = grid::gpar(col = cc[["Gut"]], lwd = 1.4, lineend = "round")
    )
    somites <- grid::circleGrob(
      rep(c(-13, -9.6, -6.2), 2),
      rep(c(3, -3.6), each = 3),
      r = 1.1,
      default.units = "native",
      gp = grid::gpar(
        fill = mix_colour(cc[["Somite differentiation front"]], 0.4),
        col = mix_colour(cc[["Somite differentiation front"]], 0.8, "black"),
        lwd = 0.4
      )
    )
    parts <- list(body, gut, somites)
    xs <- c(-18.5, 19.5)
    ys <- c(-7, 7.5)
  } else {
    outline <- pts(
      -12,
      0,
      -9,
      5.4,
      0,
      7,
      9,
      5.6,
      12.4,
      0.4,
      9,
      -5.4,
      0,
      -6.6,
      -9,
      -5.2
    )
    body <- tikz_spline(
      outline,
      gp = grid::gpar(
        fill = grid::radialGradient(c(
          mix_colour(cc[["Pre-somitic mesoderm"]], 0.3),
          mix_colour(cc[["Caudal mesoderm"]], 0.75)
        )),
        col = mix_colour(cc[["Pre-somitic mesoderm"]], 0.7, "black"),
        lwd = 0.6
      )
    )
    core <- tikz_spline(
      pts(-7, 0.6, -4.6, 4.4, 1.4, 4.8, 5.6, 2, 5, -2.8, 0.4, -4.4, -5, -3),
      gp = grid::gpar(
        fill = mix_colour(cc[["Ectopic pluripotency"]], 0.85),
        col = mix_colour(cc[["Ectopic pluripotency"]], 0.7, "black"),
        lwd = 0.4
      )
    )
    gut <- tikz_spline(
      pts(6.4, 3.4, 8.6, 0.4, 7.4, -3),
      open = TRUE,
      gp = grid::gpar(col = cc[["Gut"]], lwd = 1.2, lineend = "round")
    )
    parts <- list(body, core, gut)
    xs <- c(-13.5, 14)
    ys <- c(-7.5, 8)
  }
  list(
    grob = grid::gTree(
      children = do.call(grid::gList, parts),
      vp = grid::viewport(xscale = xs, yscale = ys)
    ),
    aspect = diff(xs) / diff(ys)
  )
}
# Placed in mm on the slot of the panel (f: left half of row 2, minus the
# marker key; k: right half of row 4, minus the reference key).
f_slot <- c(w = 97, h = 68 * (1 - 0.05 / 1.05))
k_slot <- c(w = 97, h = 72 * 66 / 70)
place_organoid <- function(kind, x_mm, top_mm, height_mm, slot = f_slot) {
  o <- organoid_grob(kind)
  w <- height_mm * o$aspect
  cowplot::draw_grob(
    o$grob,
    x = (x_mm - w / 2) / slot[["w"]],
    y = 1 - top_mm / slot[["h"]],
    width = w / slot[["w"]],
    height = height_mm / slot[["h"]],
    vjust = 1
  )
}
# Beside the outer end of each arrow label; mm from the slot's top left corner, tuned by eye.
panel_f_full <- cowplot::plot_grid(
  cowplot::ggdraw(panel_f) +
    place_organoid("trunk", 28, 2.2, 4.4) +
    place_organoid("ovoid", 92, 2.2, 4.4),
  f_key_plot,
  ncol = 1,
  rel_heights = c(1, 0.05)
)
# The log fold changes of the matched reference under three intervals now form
# panel b of the gastruloid supplementary figure (figS_gastruloid_appendix.tex).
supp_dir <- file.path("article", "figs", "figS_gastruloid_appendix")
dir.create(supp_dir, recursive = TRUE, showWarnings = FALSE)
save_panel(panel_f_full, "b_lfc_three_intervals", 97, 68, dir = supp_dir)

# --- f: composition of each bulk sample, per arm (descriptive) -------------------
# DeCovarT Newton proportions with the matched (Suppinger) reference, one point
# per bulk sample: three replicates per arm, dodged by arm, coloured by arm.
# No interval: the change between arms and its intervals are in k.
arm_labels <- c(
  standard = "control (Chir pulse at 48 h)",
  early = "early pulse (Chir pulse at 24 h)"
)
f_comp <- ew_est[paste(ew_est$time, ew_est$cell_type) %in% names(row_of), ]
f_comp$replicate <- as.integer(sub("^.*rep", "", f_comp$sample_id))
stopifnot(!anyNA(f_comp$replicate), all(f_comp$arm %in% names(arm_labels)))
arm_offset <- c(standard = 0.2, early = -0.2)
f_comp$y <- row_of[paste(f_comp$time, f_comp$cell_type)] +
  arm_offset[f_comp$arm] +
  (f_comp$replicate - 2) * 0.09
f_comp$arm <- factor(f_comp$arm, levels = names(arm_labels))
f_comp$time <- pretty_time(f_comp$time)
# Plain panels: the strips carry the time, so colour codes the arm only
# (roast-my-chart, 2026-12-15).
panel_f_comp <- ggplot(f_comp, aes(x = p_newton, y = y, colour = arm)) +
  geom_point(size = 1.3, alpha = 0.9, stroke = 0) +
  scale_colour_manual(values = arm_colours, labels = arm_labels, name = NULL) +
  scale_y_continuous(
    breaks = f_rows$row,
    labels = ct_label(f_rows$cell_type),
    expand = expansion(add = 0.5)
  ) +
  scale_x_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, 0.25),
    labels = scales::label_percent(),
    expand = expansion(mult = c(0.01, 0.02))
  ) +
  facet_grid(
    time ~ .,
    scales = "free_y",
    space = "free_y",
    labeller = time_strip_label
  ) +
  labs(x = "estimated proportion in each bulk sample", y = NULL) +
  theme_slide() +
  theme(
    axis.text.y = marquee_text(),
    panel.grid.major.y = element_blank(),
    strip.text.y = time_strip(),
    legend.position = "bottom",
    legend.text = element_text(size = 5.5),
    legend.margin = margin(-3, 0, 0, 0)
  )

# --- Archive: curated enrichment themes and pooled UMAP (not in the figure) ---

lolli <- rds_repro(
  "output",
  "feature_selection",
  "enrichment",
  "figures",
  "fs_enrichment_lollipop.rds"
)
keys <- c("time_point", "cell_type", "method", "database", "id")
en_data <- merge(
  lolli$themes[, c("theme", keys)],
  lolli$terms[, c(keys, "description", "padj")],
  by = keys
)
stopifnot(
  nrow(en_data) == nrow(lolli$themes),
  all(en_data$cell_type %in% scored)
)
short_terms <- c(
  "Regulation of Insulin-like Growth Factor (IGF) transport and uptake by Insulin-like Growth Factor Binding Proteins (IGFBPs)" = "IGF transport and uptake by IGFBPs",
  "cellular response to leukemia inhibitory factor" = "cellular response to LIF"
)
en_data$term <- ifelse(
  en_data$description %in% names(short_terms),
  short_terms[en_data$description],
  sub("^HALLMARK_", "", en_data$description)
)
en_data$term <- ifelse(
  grepl("^[A-Z0-9_]+$", en_data$term),
  gsub("_", " ", en_data$term),
  en_data$term
)
en_data$mlog <- -log10(en_data$padj)
en_data$label <- paste0(
  en_data$term,
  " (",
  en_data$cell_type,
  ", ",
  pretty_time(en_data$time_point),
  ")"
)
en_data <- en_data[order(en_data$theme, en_data$mlog), , drop = FALSE]
en_data$label <- factor(en_data$label, levels = unique(en_data$label))
wrap16 <- function(s) {
  vapply(s, function(x) paste(strwrap(x, 16), collapse = "\n"), "")
}
en_data$theme <- factor(
  wrap16(en_data$theme),
  levels = wrap16(unique(lolli$themes$theme))
)
db_colours <- c(
  "GO BP" = colour_series,
  "Reactome" = colour_mark,
  "Hallmark" = "#5b8c5a"
)

archive_enrichment <- ggplot(en_data, aes(mlog, label, colour = database)) +
  geom_segment(aes(x = 0, xend = mlog, yend = label), linewidth = 0.4) +
  geom_point(aes(shape = method), size = 1.3) +
  geom_vline(
    xintercept = -log10(0.05),
    linetype = "dashed",
    colour = colour_ink,
    linewidth = 0.3
  ) +
  scale_colour_manual(values = db_colours, name = NULL) +
  scale_shape_manual(values = c(ORA = 16, GSEA = 17), name = NULL) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.05))) +
  facet_grid(theme ~ ., scales = "free_y", space = "free_y", switch = "y") +
  labs(x = expression("−" * log[10] ~ "BH-adjusted" ~ italic(p)), y = NULL) +
  theme_slide() +
  theme(
    strip.placement = "outside",
    strip.text.y.left = element_text(
      angle = 0,
      hjust = 1,
      size = small,
      face = "bold",
      colour = "#0e4d3a"
    ),
    panel.grid.major.y = element_blank(),
    panel.spacing = unit(0.8, "mm"),
    legend.position = "bottom"
  )
save_panel(archive_enrichment, "enrichment_themes", 140, 110, dir = archive_dir)

umap <- rds_repro(
  "output",
  "feature_selection",
  "tier_01",
  "figures",
  "fs_tier1_umap_pooled.rds"
)
scores <- umap$scores
stopifnot(all(scores$cell_type %in% scored))
# Grey context (all times) drawn from a seeded sample of 5,000 cells, the
# same in every facet; the coloured cells of each time are all drawn.
bg_cells <- withr::with_seed(20261123L, sample.int(nrow(scores), 5000L))
u_bg <- do.call(
  rbind,
  lapply(times, function(tm) {
    data.frame(
      umap1 = scores$umap1[bg_cells],
      umap2 = scores$umap2[bg_cells],
      time = pretty_time(tm)
    )
  })
)
u_fg <- data.frame(
  umap1 = scores$umap1,
  umap2 = scores$umap2,
  time = pretty_time(scores$time_point),
  cell_type = factor(scores$cell_type, levels = scored)
)
u_fg <- u_fg[order(-table(u_fg$cell_type)[u_fg$cell_type]), , drop = FALSE]
u_med <- stats::aggregate(
  cbind(umap1, umap2) ~ cell_type + time,
  u_fg,
  stats::median
)
u_med$number <- type_number[as.character(u_med$cell_type)]

archive_umap <- ggplot(u_fg, aes(umap1, umap2)) +
  geom_point(data = u_bg, colour = "#d9d5cc", size = 0.3, stroke = 0) +
  geom_point(aes(colour = cell_type), size = 0.18, alpha = 0.6, stroke = 0) +
  geom_label(
    data = u_med,
    aes(label = number),
    size = mm_text(small),
    family = font_family,
    label.padding = unit(0.6, "pt"),
    linewidth = 0.15,
    colour = colour_ink,
    fill = "white",
    alpha = 0.85
  ) +
  scale_colour_manual(
    values = type_colours,
    labels = paste(type_number, scored),
    drop = FALSE,
    name = NULL
  ) +
  facet_wrap(~time, nrow = 1) +
  coord_equal() +
  labs(x = "UMAP 1", y = "UMAP 2") +
  guides(
    colour = guide_legend(ncol = 3, override.aes = list(size = 1.6, alpha = 1))
  ) +
  theme_slide() +
  theme(
    axis.text = element_blank(),
    panel.grid.major = element_blank(),
    panel.border = element_rect(
      colour = colour_grid,
      fill = NA,
      linewidth = 0.3
    ),
    legend.position = "bottom"
  )
save_panel(archive_umap, "umap_pooled", 120, 60, dir = archive_dir)

# --- Arrange the block (cowplot) and write it --------------------------------

block_width <- 194
labelled <- function(..., labels, rel_widths) {
  cowplot::plot_grid(
    ...,
    nrow = 1,
    labels = labels,
    rel_widths = rel_widths,
    label_fontfamily = font_family,
    label_size = 8,
    label_fontface = "bold",
    label_x = 0,
    label_y = 1,
    hjust = 0,
    vjust = 1,
    align = "h",
    axis = "tb"
  )
}
# Placeholders for the panels that need the atlas reruns (avoidable RMSE,
# ILR effect across the three references).
pending_panel <- function(what) {
  ggplot() +
    annotate(
      "text",
      x = 0,
      y = 0,
      label = what,
      family = font_family,
      size = mm_text(small),
      colour = colour_context,
      lineheight = 0.9
    ) +
    theme_void() +
    theme(
      panel.border = element_rect(
        colour = colour_grid,
        fill = NA,
        linewidth = 0.4
      )
    )
}

# --- j, k: the three references ------------------------------------------------
# Suppinger reference (matched), and the ps2024 atlas drawn to the Suppinger
# cell numbers, with the Suppinger gene gate re-run on it (wg): knowledge
# classes only, and every atlas class (spill-over).
ref_labels <- c(
  suppinger = "Suppinger (matched)",
  ps2024_knowledge_wg = "ps2024, knowledge classes",
  ps2024_spillover_wg = "ps2024, all classes"
)
ref_colours <- stats::setNames(
  c(colour_series, "#E69F00", "#CC79A7"),
  ref_labels
)
ref_shapes <- stats::setNames(c(16, 17, 15), ref_labels)

# j: RMSE of the proportions of the standard-Wnt replicates, against the atlas lower bound LB
# (scripts/04_07_stats_reference_misspecification.R). Classes: scored
# Suppinger types, the pluripotency states merged (no atlas class carries
# them), and every other class at truth 0.
mis_file <- "output/references/pijuan_sala/misspecification_summary.csv"
mis <- if (available(mis_file)) read_repro(mis_file)
j_ready <- !is.null(mis) && all(names(ref_labels) %in% mis$reference)
if (j_ready) {
  mis <- mis[mis$reference %in% names(ref_labels), , drop = FALSE]
  # Only methods run on all three references (no DeCovarT factor sweep on the atlas draws).
  n_ref <- tapply(mis$reference, mis$method, function(r) length(unique(r)))
  mis <- mis[
    mis$method %in% names(n_ref)[n_ref == length(ref_labels)],
    ,
    drop = FALSE
  ]
  # MEAD needs several reference donors, which these references do not have;
  # its stored fits used pseudo-individuals and stay out of the figure.
  mis <- mis[mis$method != "MEAD (pseudo-individuals)", , drop = FALSE]
  # DECALS and lsei solve the same constrained least squares: one row.
  pair <- merge(
    mis[mis$method == "LSEI", c("reference", "time", "rmse")],
    mis[mis$method == "DECALS", c("reference", "time", "rmse")],
    by = c("reference", "time")
  )
  stopifnot(nrow(pair) == 9L, abs(pair$rmse.x - pair$rmse.y) < 1e-2)
  mis <- mis[mis$method != "DECALS", , drop = FALSE]
  method_short <- c(
    LSEI = "lsei, DECALS",
    `WLS (feasible)` = "WLS",
    `GLS (feasible)` = "GLS",
    `DeMixSC wNNLS` = "DeMixSC",
    `DICEPro (K + 1)` = "DICEPro",
    `DeCovarT shrinkage` = "DeCovarT"
  )
  # Error model of each method and its hue, from the simplest (bottom) to the
  # most structured (top): the groups of Figure 3.
  f3 <- new.env()
  sys.source(
    file.path("article", "scripts", "fig03_simbu_style.R"),
    envir = f3
  )
  j_model_short <- f3$model_short[names(f3$model_short) != "gee"]
  j_model_colours <- f3$model_colours[names(j_model_short)]
  mis$label <- ifelse(
    mis$method %in% names(method_short),
    method_short[mis$method],
    mis$method
  )
  stopifnot(mis$label %in% names(f3$method_model))
  mis$model <- factor(
    f3$method_model[mis$label],
    levels = rev(names(j_model_short))
  )
  j_order <- names(sort(tapply(mis$rmse, mis$label, mean), decreasing = TRUE))
  mis$label <- factor(mis$label, levels = j_order)
  mis$ref <- factor(ref_labels[mis$reference], levels = ref_labels)
  mis$time <- pretty_time(mis$time)
  label_model <- unique(mis[, c("label", "model")])
  stopifnot(!anyDuplicated(label_model$label))
  j_label <- stats::setNames(
    sprintf(
      "{%s %s}",
      j_model_colours[as.character(label_model$model)],
      label_model$label
    ),
    label_model$label
  )
  # Bound of the atlas references (the merged pluripotency share), per time.
  atlas_rows <- mis$reference != "suppinger" & mis$method != "DICEPro (K + 1)"
  j_lb <- stats::aggregate(lower_bound ~ time, mis[atlas_rows, ], max)
  # Dumbbell: the three references of one method and time, joined from the lowest to the highest.
  j_span <- stats::aggregate(rmse ~ label + model + time, mis, range)
  j_span <- data.frame(
    j_span[1:3],
    lo = j_span$rmse[, 1],
    hi = j_span$rmse[, 2]
  )
  j_bands <- data.frame(
    model = factor(names(j_model_short), levels = levels(mis$model))
  )
  panel_j <- ggplot(mis, aes(rmse, label)) +
    geom_rect(
      data = j_bands,
      aes(xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf, fill = model),
      inherit.aes = FALSE,
      alpha = 0.15
    ) +
    scale_fill_manual(values = j_model_colours, guide = "none") +
    # The bound itself, on the RMSE scale (the RMSE is not corrected by it).
    geom_vline(
      data = j_lb,
      aes(xintercept = lower_bound, linetype = "atlas lower bound (LB)"),
      colour = colour_context,
      linewidth = 0.3,
      key_glyph = "path"
    ) +
    scale_linetype_manual(
      values = c("atlas lower bound (LB)" = "dashed"),
      name = NULL
    ) +
    geom_segment(
      data = j_span,
      aes(x = lo, xend = hi, y = label, yend = label),
      colour = "#bdb6a8",
      linewidth = 0.7
    ) +
    geom_point(aes(colour = ref, shape = ref), size = 1.2, stroke = 0.3) +
    scale_colour_manual(values = ref_colours, name = NULL) +
    scale_shape_manual(values = ref_shapes, name = NULL) +
    scale_y_discrete(labels = j_label) +
    scale_x_continuous(
      limits = c(0, NA),
      breaks = seq(0, 1, 0.2),
      labels = c("0", ".2", ".4", ".6", ".8", "1"),
      expand = expansion(mult = c(0.02, 0.06))
    ) +
    facet_grid(
      model ~ time,
      scales = "free_y",
      space = "free_y",
      labeller = labeller(model = j_model_short)
    ) +
    labs(x = "RMSE of the proportions", y = NULL) +
    theme_slide() +
    theme(
      axis.text.y = marquee_text(),
      panel.grid.major.y = element_blank(),
      strip.text.y = element_text(
        angle = 0,
        hjust = 0,
        size = 5.5,
        lineheight = 0.8
      ),
      strip.clip = "off",
      strip.text.x = element_text(size = 6),
      panel.spacing.y = unit(0.6, "mm"),
      panel.spacing.x = unit(3, "mm"),
      legend.position = "bottom",
      legend.text = element_text(size = 5.5),
      legend.key.width = unit(5, "mm"),
      legend.margin = margin(-3, 0, 0, 0)
    )
  # Archive (supplement): the same panel with the range of the three replicates behind each mean.
  reps <- read_pijuan("misspecification_metrics.csv")
  rng <- stats::aggregate(rmse ~ method + reference + time, reps, range)
  rng <- data.frame(rng[1:3], rep_min = rng$rmse[, 1], rep_max = rng$rmse[, 2])
  rng$time <- pretty_time(rng$time)
  mis_rng <- merge(
    mis,
    rng,
    by = c("method", "reference", "time"),
    all.x = TRUE
  )
  stopifnot(!anyNA(mis_rng$rep_min))
  j_dodge <- position_dodge(width = 0.55, orientation = "y", reverse = TRUE)
  archive_j_ranges <- ggplot(
    mis_rng,
    aes(rmse, label, colour = ref, shape = ref)
  ) +
    geom_linerange(
      aes(xmin = rep_min, xmax = rep_max),
      orientation = "y",
      linewidth = 0.35,
      alpha = 0.7,
      position = j_dodge,
      show.legend = FALSE
    ) +
    geom_point(size = 1.1, alpha = 0.9, stroke = 0.3, position = j_dodge) +
    scale_colour_manual(values = ref_colours, name = NULL) +
    scale_shape_manual(values = ref_shapes, name = NULL) +
    scale_y_discrete(labels = j_label) +
    scale_x_continuous(
      limits = c(0, NA),
      breaks = seq(0, 1, 0.2),
      labels = c("0", ".2", ".4", ".6", ".8", "1"),
      expand = expansion(mult = c(0.02, 0.06))
    ) +
    facet_grid(
      model ~ time,
      scales = "free_y",
      space = "free_y",
      labeller = labeller(model = j_model_short)
    ) +
    labs(
      x = "RMSE of the proportions; mean and range of 3 control replicates",
      y = NULL
    ) +
    theme_slide() +
    theme(
      axis.text.y = marquee_text(),
      panel.grid.major.y = element_blank(),
      strip.text.y = element_text(angle = 0, hjust = 0, size = 5.5),
      panel.spacing.y = unit(0.6, "mm"),
      legend.position = "bottom"
    )
  save_panel(
    archive_j_ranges,
    "rmse_replicate_ranges",
    110,
    80,
    dir = archive_dir
  )
} else {
  panel_j <- pending_panel(
    "j: avoidable RMSE, 3 times x 3 references\n(pending: atlas reruns)"
  )
}

# k: early - standard Wnt, per Suppinger type, from the group model of each
# reference with one between-bulk variance per arm (spherical_group;
# scripts/04_07_stats_reference_ilr.R): hybrid route,
# profile 95 % interval of the ILR pivot, rescaled to the change of
# log(p_j / geometric mean of the reference's parts). A type that every
# reference holding it estimates in one arm only is a red cross at the edge
# of that arm; parts outside the Suppinger types count in the geometric mean
# but are not drawn.
k_dir <- file.path(
  "output/early_wnt_inference/references",
  names(ref_labels)
)
k_ready <- all(vapply(
  file.path(
    rep(k_dir, 2L),
    rep(c("contrasts_ilr.csv", "parts.csv"), each = 3L)
  ),
  available,
  logical(1)
))
if (k_ready) {
  kc <- do.call(
    rbind,
    lapply(names(ref_labels), function(r) {
      read_repro(
        "output",
        "early_wnt_inference",
        "references",
        r,
        "contrasts_ilr.csv"
      )
    })
  )
  kp <- do.call(
    rbind,
    lapply(names(ref_labels), function(r) {
      read_repro("output", "early_wnt_inference", "references", r, "parts.csv")
    })
  )
  kc <- kc[
    kc$route == "hybrid" & kc$method == "profile" & kc$cell_type %in% scored,
    ,
    drop = FALSE
  ]
  n_parts <- lengths(strsplit(kc$parts, "; ", fixed = TRUE))
  clr_scale <- sqrt(n_parts / (n_parts - 1))
  kc[c("estimate", "lower", "upper")] <- kc[c("estimate", "lower", "upper")] /
    clr_scale
  kp <- kp[kp$cell_type %in% scored, , drop = FALSE]
  k_cross <- do.call(
    rbind,
    lapply(split(kp, paste(kp$time, kp$cell_type)), function(g) {
      oa <- !g$kept & xor(g$standard >= 1e-6, g$early >= 1e-6)
      if (all(oa)) {
        data.frame(
          time = g$time[1L],
          cell_type = g$cell_type[1L],
          side = if (all(g$early >= 1e-6)) 1 else -1
        )
      }
    })
  )
  k_rows <- unique(rbind(
    kc[, c("time", "cell_type")],
    k_cross[, c("time", "cell_type")]
  ))
  k_rows <- k_rows[
    order(match(k_rows$time, rev(times)), -match(k_rows$cell_type, scored)),
  ]
  k_rows$row <- seq_len(nrow(k_rows))
  k_row_of <- stats::setNames(k_rows$row, paste(k_rows$time, k_rows$cell_type))
  kc$ref <- factor(ref_labels[kc$reference], levels = ref_labels)
  kc$y <- k_row_of[paste(kc$time, kc$cell_type)] +
    c(0.25, 0, -0.25)[as.integer(kc$ref)]
  # The range follows the profile ends; an end where the profile stays under
  # the cut-off (type "boundary") is open and drawn as an arrow at the edge.
  k_lim <- max(
    abs(c(
      kc$estimate,
      kc$lower[kc$lower_type == "profile"],
      kc$upper[kc$upper_type == "profile"]
    )),
    na.rm = TRUE
  ) *
    1.08
  lo_open <- !(kc$lower_type %in% "profile") | kc$lower < -k_lim
  hi_open <- !(kc$upper_type %in% "profile") | kc$upper > k_lim
  k_open <- rbind(
    cbind(kc[lo_open, ], end = rep(-k_lim, sum(lo_open))),
    cbind(kc[hi_open, ], end = rep(k_lim, sum(hi_open)))
  )
  kc$lower <- pmax(kc$lower, -k_lim)
  kc$upper <- pmin(kc$upper, k_lim)
  if (!is.null(k_cross)) {
    k_cross$x <- k_cross$side * k_lim
    k_cross$y <- k_row_of[paste(k_cross$time, k_cross$cell_type)]
    k_cross$label <- ifelse(
      k_cross$side > 0,
      "early pulse only",
      "control only"
    )
    k_cross$time <- pretty_time(k_cross$time)
  }
  # Thin rules between the types of one time, so that each dodged point reads
  # against its own label.
  k_sep <- k_rows[c(k_rows$time[-1L] == k_rows$time[-nrow(k_rows)], FALSE), ]
  k_sep$y <- k_sep$row + 0.5
  k_sep$time <- pretty_time(k_sep$time)
  kc$time <- pretty_time(kc$time)
  if (nrow(k_open)) {
    k_open$time <- pretty_time(k_open$time)
  }
  k_rows$time <- pretty_time(k_rows$time)
  k_bands <- data.frame(time = pretty_time(times), fill = unname(time_colours))
  k_bands <- k_bands[k_bands$time %in% k_rows$time, ]
  # Underlined: a type of all three references at that time (a scored type
  # of the reference slot), whatever the deconvolution estimates. The scored
  # column of cell_counts.csv equals scored_slots.rds$slots[[t]]$scored_types
  # (checked on the Suppinger reference) and needs no large RDS. ps2024 all
  # classes has no caudal mesoderm at 96 h (fewer cells than the 20-cell
  # minimum of scored_types() in that draw).
  k_ref_types <- do.call(
    rbind,
    lapply(names(ref_labels), function(r) {
      cc <- read_repro(
        pj$reference_dirs(r, ".")$tier_01,
        "cell_counts.csv"
      )
      cc <- cc[cc$scored, ]
      data.frame(reference = r, time = cc$time_point, cell_type = cc$cell_type)
    })
  )
  k_in_all <- tapply(
    k_ref_types$reference,
    paste(k_ref_types$time, k_ref_types$cell_type),
    function(r) length(unique(r)) == length(ref_labels)
  )
  k_rows$label <- ifelse(
    k_in_all[paste(sub(" h$", "h", k_rows$time), k_rows$cell_type)] %in% TRUE,
    sprintf("{%s {.ul %s}}", all_colours[k_rows$cell_type], k_rows$cell_type),
    ct_label(k_rows$cell_type)
  )
  k_arrows <- lfc_arrows(k_lim, k_rows$time[nrow(k_rows)], reach = 0.3) # labels clear of the organoids
  panel_k <- ggplot(kc, aes(y = y)) +
    # Lighter than f (0.15): the pink 72 h band otherwise swallows the pink squares.
    geom_rect(
      data = k_bands,
      aes(xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf, fill = fill),
      alpha = 0.07,
      inherit.aes = FALSE
    ) +
    scale_fill_identity() +
    geom_hline(
      data = k_sep,
      aes(yintercept = y),
      colour = "white",
      linewidth = 0.4
    ) +
    geom_vline(
      xintercept = 0,
      linetype = "dashed",
      colour = colour_ink,
      linewidth = 0.3
    ) +
    ggdist::geom_pointinterval(
      aes(x = estimate, xmin = lower, xmax = upper, colour = ref, shape = ref),
      point_size = 0.9,
      linewidth = 0.5
    ) +
    {
      if (nrow(k_open)) {
        geom_segment(
          data = k_open,
          aes(
            x = end - sign(end) * 1e-3 * k_lim,
            xend = end,
            yend = y,
            colour = ref
          ),
          arrow = grid::arrow(length = unit(1.1, "mm"), type = "closed"),
          linewidth = 0.5
        )
      }
    } +
    {
      if (!is.null(k_cross)) {
        geom_point(
          data = k_cross,
          aes(x = x, y = y),
          inherit.aes = FALSE,
          shape = 4,
          size = 1.8,
          stroke = 0.7,
          colour = "#b00020"
        )
      }
    } +
    {
      if (!is.null(k_cross)) {
        geom_text(
          data = k_cross,
          aes(
            x = x - side * 0.06 * k_lim,
            y = y,
            label = label,
            hjust = ifelse(side > 0, 1, 0)
          ),
          inherit.aes = FALSE,
          family = font_family,
          size = mm_text(5.5),
          colour = "#b00020"
        )
      }
    } +
    scale_colour_manual(values = ref_colours, name = NULL, drop = FALSE) +
    scale_shape_manual(values = ref_shapes, name = NULL, drop = FALSE) +
    arrow_layers(k_arrows) +
    scale_y_continuous(
      breaks = k_rows$row,
      labels = k_rows$label,
      expand = expansion(add = 0.5)
    ) +
    scale_x_continuous(
      limits = c(-k_lim, k_lim),
      breaks = seq(-20, 20, 2),
      labels = scales::label_number(style_negative = "minus")
    ) +
    facet_grid(
      time ~ .,
      scales = "free_y",
      space = "free_y",
      labeller = as_labeller(function(x) {
        sprintf("{%s %s}", time_colours[sub(" h$", "h", x)], x)
      })
    ) +
    coord_cartesian(clip = "off") +
    labs(
      x = lfc_title,
      y = NULL,
      caption = "underlined: a cell type of all 3 references at that time"
    ) +
    theme_slide() +
    theme(
      plot.caption = element_text(
        size = 5.5,
        colour = colour_ink,
        hjust = 0,
        margin = margin(2, 0, 0, 0)
      ),
      plot.caption.position = "plot",
      axis.text.y = marquee_text(
        style = marquee::modify_style(
          marquee::classic_style(),
          "ul",
          marquee::style(underline = TRUE)
        )
      ),
      plot.margin = margin(16, 2, 1, 2), # room for the arrows
      panel.grid.major.y = element_blank(),
      strip.text.y = marquee::element_marquee(
        size = pt,
        family = font_family,
        angle = 0,
        hjust = 0,
        style = marquee::modify_style(
          marquee::classic_style(),
          "body",
          weight = "bold"
        )
      ),
      legend.position = "none"
    )
} else {
  panel_k <- pending_panel(
    "k: ILR effect, early pulse \u2212 control, 3 references\n(pending: group model per reference)"
  )
}

# Rows, top to bottom (the .tex draws a and b above the block):
#   1  c over d, the class legend of c beside both | e
#   2  f | slot for g (TikZ lineage routes)
#   3  h, its class legend (two columns)
#   4  j | k
row_1_left <- cowplot::plot_grid(
  cowplot::plot_grid(
    labelled(panel_c, labels = "c", rel_widths = 1),
    labelled(panel_d, labels = "d", rel_widths = 1),
    ncol = 1,
    rel_heights = c(48, 27)
  ),
  legend_c,
  nrow = 1,
  rel_widths = c(0.67, 0.33)
)
row_1 <- cowplot::plot_grid(
  row_1_left,
  labelled(panel_e, labels = "e", rel_widths = 1),
  nrow = 1,
  rel_widths = c(0.63, 0.37)
)
row_2_widths <- c(0.5, 0.5)
row_2 <- labelled(
  panel_f_comp,
  NULL,
  labels = c("f", ""),
  rel_widths = row_2_widths
)
row_3 <- cowplot::plot_grid(
  labelled(panel_h, labels = "h", rel_widths = 1),
  legend_h,
  nrow = 1,
  rel_widths = c(0.57, 0.43)
)
# One key of the three references under j and k (same colours and shapes).
legend_jk <- if (j_ready) {
  cowplot::get_plot_component(panel_j, "guide-box-bottom")
}
row_4 <- cowplot::plot_grid(
  labelled(
    panel_j + theme(legend.position = "none"),
    if (k_ready) {
      cowplot::ggdraw(panel_k) +
        place_organoid("trunk", 24, 0.6, 4.4, k_slot) +
        place_organoid("ovoid", 92, 0.6, 4.4, k_slot)
    } else {
      panel_k
    },
    labels = c("j", "k"),
    rel_widths = c(0.5, 0.5)
  ),
  legend_jk,
  ncol = 1,
  rel_heights = c(66, 4)
)
block_heights <- c(75, 68, 62, 72)
stopifnot(block_heights[2L] == 68) # the organoid placement in f assumes this slot height
block_height <- sum(block_heights)
block <- cowplot::plot_grid(
  row_1,
  row_2,
  row_3,
  row_4,
  ncol = 1,
  rel_heights = block_heights
)
save_panel(block, "block", block_width, block_height)
# Tables behind the panels (panel e: residual_correlation_<time>.csv).
drawn <- list(
  c = panel_c,
  d = panel_d,
  f = panel_f_comp,
  h = panel_h,
  j = panel_j,
  k = panel_k
)
for (panel in names(drawn)) {
  write_panel_data(drawn[[panel]], panel, file.path(out_dir, "data"))
}
dir.create(dirname(inputs_file), recursive = TRUE, showWarnings = FALSE)
saveRDS(inputs, inputs_file)
cat("block height (mm):", block_height, "\n")

# --- Values, colours and the slots of panels g and i for TikZ -----------------
# The block sits at (8 mm, 8 mm) on the page; rows are stacked top to bottom.

tikz_names <- c(
  "Naïve pluripotency" = "ctNaive",
  "Exiting naïve pluripotency" = "ctExit",
  "Ectopic pluripotency" = "ctEctopic",
  "Epiblast" = "ctEpi",
  "Primitive streak" = "ctPS",
  "Caudal mesoderm" = "ctCaudal",
  "Pre-somitic mesoderm" = "ctPSM",
  "Somite differentiation front" = "ctSomite",
  "Gut" = "ctGut"
)
stopifnot(all(names(tikz_names) %in% names(all_colours)))
# atlas classes with no gastruloid counterpart (archived panel i, box of classes kept out)
tikz_classes <- c(
  "Blood and endothelium" = "clBlood",
  "Lateral, intermediate and cardiac mesoderm" = "clLateral",
  "Neural ectoderm" = "clNeural",
  "Surface ectoderm" = "clSurface",
  "Extra-embryonic ectoderm" = "clExe",
  "Nascent and mixed mesoderm" = "clNascent",
  "Axial mesoderm" = "clAxial",
  "Primordial germ cells" = "clPGC"
)
stopifnot(all(names(tikz_classes) %in% names(pal$colours)))
row_bottom <- 8 + rev(cumsum(rev(block_heights)))[-1L]
row_bottom <- c(row_bottom, 8) # y of the bottom edge of rows 1-4
g_slot <- c(
  x = 8 + block_width * row_2_widths[1L],
  y = row_bottom[2L],
  w = block_width * row_2_widths[2L],
  h = block_heights[2L]
)
writeLines(
  c(
    "% Written by article/scripts/fig04_suppinger.R; do not edit by hand.",
    "% Cell types: data/dictionaries/suppinger_celltype_colours.csv (reproducibility repository).",
    sprintf(
      "\\definecolor{%s}{HTML}{%s}",
      tikz_names,
      sub("^#", "", all_colours[names(tikz_names)])
    ),
    "% Atlas classes: data/dictionaries/pijuan_sala_class_colours.csv.",
    sprintf(
      "\\definecolor{%s}{HTML}{%s}",
      tikz_classes,
      sub("^#", "", pal$colours[names(tikz_classes)])
    ),
    sprintf(
      "\\definecolor{t%s}{HTML}{%s}",
      sub("h$", "", times),
      sub("^#", "", time_colours)
    ),
    sprintf("\\newcommand{\\blockHeight}{%s}", block_height),
    sprintf(
      "\\newcommand{\\gslot%s}{%s}",
      c("X", "Y", "W", "H"),
      signif(g_slot, 6)
    )
  ),
  file.path(out_dir, "values.tex"),
  useBytes = TRUE
)

# --- Organoids of panel b (TikZ): one per single-cell slot ---------------------
# Cells on a hexagonal lattice inside a schematic outline (disc up to 60 h,
# then an egg that elongates; after the Suppinger stages of panel a), in a
# frame where the inner disc of the pin has radius 1. Each class gets
# round(share x cells) cells (largest remainder), stacked from the anterior
# (top) pole in the dictionary order, so pluripotency sits at the top and
# mesoderm at the bottom. Positions are schematic; counts follow c_data.
organoid_shape <- function(h) {
  if (h <= 60) {
    c(a = 0.8, b = 0.8, egg = 0)
  } else if (h <= 72) {
    c(a = 0.62, b = 0.88, egg = 0.15)
  } else if (h <= 84) {
    c(a = 0.55, b = 0.9, egg = 0.12)
  } else {
    c(a = 0.5, b = 0.92, egg = 0.1)
  }
}
organoid_tikz <- function(slot) {
  h <- as.numeric(sub(" h$", "", slot))
  sh <- organoid_shape(h)
  d <- 0.19 # lattice spacing; cell radius 0.085
  g <- expand.grid(i = -7:7, j = -7:7)
  x <- g$i * d + (g$j %% 2) * d / 2
  y <- g$j * d * sqrt(3) / 2
  half_w <- function(y) sh[["a"]] * (1 + sh[["egg"]] * y / sh[["b"]])
  inside <- (x / (half_w(y) - 0.08))^2 + (y / (sh[["b"]] - 0.08))^2 <= 1
  x <- x[inside]
  y <- y[inside]
  sl <- c_data[c_data$time == slot, ]
  sl <- sl[order(match(sl$class, names(pal$colours))), ]
  raw <- sl$share * length(x)
  n <- floor(raw)
  extra <- length(x) - sum(n)
  n[order(raw - n, decreasing = TRUE)[seq_len(extra)]] <- n[order(
    raw - n,
    decreasing = TRUE
  )[seq_len(extra)]] +
    1
  stopifnot(sum(n) == length(x), extra >= 0)
  cls <- rep(sl$class, n)
  ord <- order(-round(y, 6), x)
  t <- seq(0, 2 * pi, length.out = 33)[-33]
  my <- sh[["b"]] * sin(t)
  mx <- half_w(my) * cos(t)
  c(
    sprintf("\\expandafter\\def\\csname fourorg%s\\endcsname{%%", h),
    sprintf(
      "  \\filldraw[fill=white, draw=ink!35, line width=0.25pt] plot[smooth cycle] coordinates {%s};",
      paste(sprintf("(%.3f,%.3f)", mx, my), collapse = " ")
    ),
    sprintf(
      "  \\fill[%s] (%.3f,%.3f) circle (0.085);",
      organoid_colour_id[as.character(cls)],
      x[ord],
      y[ord]
    ),
    "}"
  )
}
organoid_classes <- names(pal$colours)[names(pal$colours) %in% c_data$class]
organoid_colour_id <- stats::setNames(
  sprintf("oc%02d", seq_along(organoid_classes)),
  organoid_classes
)
writeLines(
  c(
    "% Written by article/scripts/fig04_suppinger.R; do not edit by hand.",
    "% Organoids of panel b: cells in proportion to the single-cell shares of each slot",
    "% (compositions_all_times.csv); positions schematic. \\fourorg<hours> per slot.",
    sprintf(
      "\\definecolor{%s}{HTML}{%s}",
      organoid_colour_id,
      sub("^#", "", pal$colours[organoid_classes])
    ),
    unlist(lapply(levels(c_data$time), organoid_tikz))
  ),
  file.path(out_dir, "organoids.tex"),
  useBytes = TRUE
)

print(l_data[, c("time", "cell_type", log2_cols)], digits = 2)
print(g_top3[, c("time", "gene", "r2")])
sessioninfo::session_info(pkgs = "attached")
