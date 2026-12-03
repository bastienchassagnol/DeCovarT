#!/usr/bin/env Rscript
# Figure 4 of article/main_layout.tex: DeCovarT on the Suppinger gastruloids.
# This script draws the ggplot2 panels c-l and arranges them with
# cowplot::plot_grid() into one block; article/scripts/fig04_suppinger.tex
# draws the gastruloid timeline (a) and the design (b) in TikZ and includes
# the block below them, on one portrait page 210 mm wide (taller than A4).
#
#   c  ps2024 atlas, every stage (alluvial)     compositions_all_times.csv
#   d  Suppinger vs atlas windows (alluvial)    atlas_compositions.csv, scored_slots.rds
#   e  matched slots (mosaic)                   compositions_all_times.csv
#   f  genes kept per time (dumbbell)           gene_filter_summary.csv, selected_<time>.csv
#   g  gate and rank (permuted Welch G)         fs_tier2_gate_rank.rds
#   h  UpSet of the confirmed genes (A)         fs_deg_superiority_upset.rds
#   i  Kendall tau of the mean profiles         profile_correlation.csv (Welch)
#   j  benchmark by error model                 benchmark_metrics.csv (full run)
#   k  96 h compositions, two Wnt arms          proportions_long.csv (final model)
#   l  early against standard Wnt (CLR)         proportions_long.csv (final model)
#
# Dropped from the figure, written to article/figs/fig04_suppinger/archive/
# (git-ignored): the curated enrichment themes and the pooled UMAP.
#
# Every panel is drawn from the outputs of the reproducibility repository
# (sibling folder, or DECOVART_REPRO); nothing is typed by hand. The
# Pijuan-Sala panels reuse its plotting helpers (R/02_07_vis_pijuan_reference.R).
#
# Build, from the DeCovarT repository root:
#   Rscript --no-save --no-restore article/scripts/fig04_suppinger.R
#   cd article/scripts && latexmk -lualatex -outdir=../figs fig04_suppinger.tex
#   latexmk -c -outdir=../figs fig04_suppinger.tex
#   cd ../figs && pdftocairo -svg fig04_suppinger.pdf fig04_suppinger.svg
#
# Outputs: article/figs/fig04_suppinger/panel_block.{svg,pdf} (svglite, then
# Inkscape for the PDF that LuaLaTeX includes), values.tex (cell-type and
# time colours for TikZ) and da_contrasts.csv (the numbers of panel l). The
# block is written at the size of its slot in the .tex, in mm, so the 7 pt
# type stays 7 pt on the page. Needs ggalluvial, legendry, ggarrow, marquee
# and ComplexUpset.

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
    "Reproducibility repository not found at ", repro,
    "; set DECOVART_REPRO to its path."
  )
}
read_repro <- function(...) {
  utils::read.csv(
    file.path(repro, ...),
    stringsAsFactors = FALSE,
    fileEncoding = "UTF-8",
    check.names = FALSE,
    na.strings = c("", "NA")
  )
}
rds_repro <- function(...) readRDS(file.path(repro, ...))

out_dir <- file.path("article", "figs", "fig04_suppinger")
archive_dir <- file.path(out_dir, "archive")
dir.create(archive_dir, recursive = TRUE, showWarnings = FALSE)

# Plotting helpers of the reproducibility repository, kept in their own
# environment so that their theme_slide() does not replace the one below.
pj <- new.env()
for (f in c(
  "02_00_utils.R", "02_01_vis_quality_control.R",
  "02_07_stats_pijuan_reference.R", "02_07_vis_pijuan_reference.R"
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
      panel.grid.major = ggplot2::element_line(colour = colour_grid, linewidth = 0.25),
      axis.title = ggplot2::element_text(colour = colour_ink, size = base_size),
      axis.text = ggplot2::element_text(colour = colour_ink, size = small),
      strip.text = ggplot2::element_text(
        face = "bold", colour = "#0e4d3a", size = base_size, margin = ggplot2::margin(0, 0, 1, 0)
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
  marquee::element_marquee(size = size, colour = colour_ink, family = font_family, ...)
}

save_panel <- function(plot, name, width_mm, height_mm, dir = out_dir) {
  svg <- file.path(dir, paste0("panel_", name, ".svg"))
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

times <- c("48h", "72h", "96h")
pretty_time <- function(x) sub("h$", " h", x)

# Cell types in the dictionary (developmental) order, with their colours
# (data/dictionaries/suppinger_celltype_colours.csv).
dict <- read_repro("data", "dictionaries", "suppinger_celltype_colours.csv")
all_colours <- stats::setNames(dict$colour, dict$celltypeannotation)
scored <- c(
  "Naïve pluripotency", "Exiting naïve pluripotency", "Ectopic pluripotency",
  "Epiblast", "Primitive streak", "Caudal mesoderm", "Pre-somitic mesoderm",
  "Somite differentiation front", "Gut"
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
time_colours <- stats::setNames(colorspace::sequential_hcl(4L, "Plasma")[1:3], times)

# --- c-e: Pijuan-Sala atlases against the Suppinger gastruloids -------------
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
win_lab <- vapply(windows, function(s) paste0(s[1L], "–", sub("^E", "", s[length(s)])), "")

# scripts/02_07_vis_composition_all_times.R, lines 43-64.
shares <- function(d, panel) {
  d$facet <- panel
  d <- stats::aggregate(cells ~ facet + time + time_value + class, data = d, FUN = sum)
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
restyle <- function(p, text_pt = 5) {
  for (k in seq_along(p$layers)) {
    if (inherits(p$layers[[k]]$geom, "GeomText")) {
      p$layers[[k]]$aes_params$size <- mm_text(text_pt)
      p$layers[[k]]$aes_params$family <- font_family
    }
  }
  p + labs(title = NULL, subtitle = NULL, caption = NULL) + theme_slide() +
    theme(panel.grid.major.x = element_blank(), legend.position = "none")
}

# Stratum labels are switched off (label_share > 1): at this width they are
# clipped by the strata; the shared legend names the classes.
# c: the extended atlas (ps2024) at every stage.
c_data <- order_time(shares(comp_all[comp_all$dataset == "ps2024", ], "ps2024 embryos, every stage"))
panel_c <- restyle(pj$plot_composition_alluvial(c_data, pal, min_share = 0, label_share = 2)) +
  scale_x_discrete(labels = function(x) sub("^E", "", x)) +
  labs(x = "embryonic day (E)", y = "share of the cells of the stage")

# d: Suppinger 48/72/96 h against the matched atlas windows.
atlas_comp <- read_pijuan("atlas_compositions.csv")
atlas_comp$class <- ifelse(is.na(atlas_comp$suppinger_type), atlas_comp$spillover_class, atlas_comp$suppinger_type)
scored_slots <- readRDS(file.path(pj$reference_dirs("suppinger", repro)$tier_01, "scored_slots.rds"))
sup_cv <- scored_slots$cell_values
rm(scored_slots)
d_comp <- rbind(
  data.frame(reference = "Suppinger", time = sup_cv$time_point, class = sup_cv$cell_type, cells = 1L),
  data.frame(reference = atlas_comp$atlas, time = atlas_comp$time, class = atlas_comp$class, cells = atlas_comp$cells)
)
d_comp <- stats::aggregate(cells ~ reference + time + class, data = d_comp, FUN = sum)
d_comp$share <- d_comp$cells / stats::ave(d_comp$cells, d_comp$reference, d_comp$time, FUN = sum)
stopifnot(all(d_comp$class %in% names(pal$colours)), all(d_comp$time %in% times))
win_lab2 <- stats::setNames(sub("\u2013", "\u2013\n", win_lab), names(win_lab))
# Atlas columns are labelled by the stage window they pool, not by the
# gastruloid time they are matched to.
d_comp$time <- factor(
  ifelse(d_comp$reference == "Suppinger", pretty_time(d_comp$time), win_lab2[d_comp$time]),
  levels = c(pretty_time(times), win_lab2)
)
d_comp$facet <- factor(
  ifelse(d_comp$reference == "Suppinger", "Suppinger", d_comp$reference),
  levels = c("Suppinger", "ps2019", "ps2024")
)
panel_d <- restyle(pj$plot_composition_alluvial(d_comp, pal, label_share = 2, scales = "free_x")) +
  labs(x = "gastruloid time | atlas stage window", y = "share of the cells of the slot") +
  theme(axis.text.x = element_text(size = 5, lineheight = 0.85))

# e: matched slots, column width = cells (scripts/02_07_vis_composition_all_times.R, lines 130-175).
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
  ifelse(m$dataset == "Suppinger", "Suppinger gastruloids", paste(m$dataset, "embryos")),
  c("Suppinger gastruloids", "ps2019 embryos", "ps2024 embryos")
)
m$slot <- ifelse(m$dataset == "Suppinger", sub("h$", " h", m$slot_time), win_lab[m$slot_time])
m$slot <- factor(m$slot, unique(c(c("48 h", "72 h", "96 h"), win_lab)))
panel_e <- restyle(pj$plot_composition_mosaic(m[, c("reference", "slot", "class", "cells")], pal, label_share = 0.3), text_pt = 4.5) +
  scale_y_continuous(labels = function(x) paste0(round(100 * x), " %"), breaks = seq(0, 1, 0.5),
                     expand = expansion(mult = c(0, 0.42))) +
  labs(x = "column width: cells of the slot", y = "share of the cells") +
  theme(panel.grid = element_blank())

# Tile labels only on columns wider than a sixth of their facet.
facet_total <- stats::ave(panel_e$data$xmax, panel_e$data$reference, FUN = max)
panel_e$data$label[(panel_e$data$xmax - panel_e$data$xmin) < facet_total / 6] <- ""
panel_e$data$label <- sub("\n", " ", panel_e$data$label)

# One class legend for c-e, grouped by lineage (legendry), from the union
# of the classes they draw.
legend_classes <- names(pal$colours)[names(pal$colours) %in% c(c_data$class, d_comp$class, m$class, "Other")]
legend_plot <- ggplot(data.frame(class = factor(legend_classes, legend_classes)), aes(1, class, fill = class)) +
  geom_tile() +
  pj$celltype_scale(pal$colours, pal$lineages, legend_classes, aesthetics = "fill", numbered = FALSE) +
  pj$class_legend(pal, "fill", ncol = 1L) +
  labs(fill = NULL) +
  theme_slide() +
  theme(
    legend.position = "right",
    legend.text = element_text(size = 5),
    legend.title = element_text(size = 5.5, face = "bold"),
    legend.key.size = unit(1.9, "mm"),
    legend.key.spacing.y = unit(0, "mm")
  )
panel_legend <- cowplot::get_plot_component(legend_plot, "guide-box-right")

# --- f: genes kept per time (dumbbell) ---------------------------------------

filters <- read_repro("output", "feature_selection", "tier_01", "gene_filter_summary.csv")
n_deposited <- unique(filters$genes[filters$rule == "deposited genes"])
stopifnot(length(n_deposited) == 1L)
n_presence <- vapply(times, function(tm) {
  filters$genes[filters$time_point == tm & filters$rule == "enters tier (ii)"]
}, numeric(1))
n_welch <- vapply(times, function(tm) {
  nrow(read_repro("output", "feature_selection", "tier_02", paste0("selected_", tm, ".csv")))
}, numeric(1))
f_data <- data.frame(
  time = factor(pretty_time(times), levels = rev(pretty_time(times))),
  presence = n_presence, welch = n_welch
)
stage_colours <- c(presence = colour_context, welch = colour_series)
f_stage <- data.frame(
  time = f_data$time[nrow(f_data)], x = c(n_presence[nrow(f_data)], 0),
  label = c("present in every type", "Welch G, BH 0.05"), colour = stage_colours
)

panel_f <- ggplot(f_data, aes(y = time)) +
  geom_vline(xintercept = n_deposited, linetype = "dashed", colour = colour_context, linewidth = 0.3) +
  annotate(
    "text", x = n_deposited, y = 3.75, label = paste(scales::comma(n_deposited), "deposited"),
    hjust = 1.05, vjust = 1, size = mm_text(small), family = font_family, colour = colour_ink
  ) +
  geom_segment(aes(x = welch, xend = presence, yend = time), colour = "#d9d3c7", linewidth = 1.4) +
  geom_point(aes(x = presence), colour = stage_colours[["presence"]], size = 2) +
  geom_point(aes(x = welch), colour = stage_colours[["welch"]], size = 2) +
  geom_text(aes(x = presence, label = scales::comma(presence)), nudge_y = 0.3,
            size = mm_text(small), family = font_family, colour = colour_ink) +
  geom_text(aes(x = welch, label = scales::comma(welch)), nudge_y = 0.3,
            size = mm_text(small), family = font_family, colour = colour_ink) +
  geom_text(
    data = f_stage, aes(x = x, y = time, label = label, colour = colour), nudge_y = -0.45,
    hjust = 0, size = mm_text(small), family = font_family, fontface = "bold"
  ) +
  scale_colour_identity() +
  scale_x_continuous(limits = c(0, n_deposited), labels = scales::label_comma(),
                     expand = expansion(mult = c(0, 0.02))) +
  scale_y_discrete(expand = expansion(add = c(0.8, 0.7))) +
  labs(x = "genes", y = NULL) +
  theme_slide() +
  theme(panel.grid.major.y = element_blank())

# --- g: gate and rank -----------------------------------------------------------

n_perm <- 2000L # B of the permuted Welch G (docs/02-feature-selection.qmd)
# Two classes: genes at the floor 1/(B+1) pass BH too. The fail grey is
# light so that it differs from the green in luminance (deuteranopia).
gate_colours <- c("Fails BH" = "#cdc8bd", "Passes BH 0.05" = "#2e9e5b")
ranked <- rds_repro("output", "feature_selection", "tier_02", "figures", "fs_tier2_gate_rank.rds")
stopifnot(identical(names(ranked), times))
floor_p <- 1 / (n_perm + 1)
g_data <- do.call(rbind, lapply(times, function(tm) {
  r <- ranked[[tm]]
  data.frame(
    time = pretty_time(tm),
    gene = r$gene,
    mlog_p = -log10(r$pval),
    at_floor = r$pass_fdr %in% TRUE & r$pval <= floor_p + 1e-12,
    # 4 genes have R2_D of -1e-4 to -1e-5 (fit tolerance); drawn at 0, not dropped.
    r2 = pmax(r$deviance_r2, 0),
    status = factor(ifelse(r$pass_fdr %in% TRUE, "Passes BH 0.05", "Fails BH"), levels = names(gate_colours))
  )
}))
g_cuts <- data.frame(
  time = pretty_time(times),
  cut = vapply(times, function(tm) -log10(max(ranked[[tm]]$pval[ranked[[tm]]$pass_fdr %in% TRUE])), numeric(1))
)
floor_x <- -log10(floor_p)
g_data <- g_data[order(-table(g_data$status)[g_data$status]), , drop = FALSE]
g_data$x <- withr::with_seed(20261123L, jitter(g_data$mlog_p, amount = 0.04))
g_top <- max(g_data$r2)
g_counts <- stats::aggregate(r2 ~ time + status, g_data, length)
g_counts$y <- g_top * c(1, 0.86)[as.integer(g_counts$status)]^2
g_counts$label <- paste0(sub(" 0.05", "", g_counts$status), ": ", scales::comma(g_counts$r2))
g_lines <- data.frame(
  time = pretty_time(times[1L]), x = g_cuts$cut[1L], y = g_top * 0.22^2,
  label = "BH"
)
# The three genes at the floor with the largest deviance share, per time;
# names stacked to the left of the floor stripe, arrows to their points.
g_top3 <- do.call(rbind, lapply(split(g_data[g_data$at_floor, ], g_data$time[g_data$at_floor]), function(d) {
  d <- d[order(-d$r2), ][1:3, ]
  d$y_lab <- (sqrt(g_top) * c(0.66, 0.53, 0.40))^2
  d
}))
g_top3$x_lab <- floor_x - 0.55

panel_g <- ggplot(g_data, aes(x, r2, colour = status)) +
  geom_point(size = 0.15, alpha = 0.4, stroke = 0) +
  geom_vline(data = g_cuts, aes(xintercept = cut), linetype = "dashed", colour = colour_ink, linewidth = 0.3) +
  geom_text(
    data = g_lines, aes(x, y, label = label), inherit.aes = FALSE,
    hjust = 1.1, size = mm_text(small), family = font_family, colour = colour_ink
  ) +
  geom_text(
    data = g_counts, aes(0, y, label = label), inherit.aes = FALSE, hjust = 0, vjust = 1,
    # darker than the light fail grey of the points, for contrast on white (#20)
    colour = c("Fails BH" = "#7d776c", "Passes BH 0.05" = gate_colours[["Passes BH 0.05"]])[as.character(g_counts$status)],
    size = mm_text(small), family = font_family
  ) +
  ggarrow::geom_arrow_segment(
    data = g_top3, aes(x = x_lab + 0.03, y = y_lab, xend = x, yend = r2), inherit.aes = FALSE,
    colour = colour_ink, linewidth = 0.3, arrow_head = ggarrow::arrow_head_wings(), length_head = 1.2
  ) +
  geom_text(
    data = g_top3, aes(x = x_lab, y = y_lab, label = gene), inherit.aes = FALSE,
    hjust = 1, size = mm_text(small), family = font_family, fontface = "italic", colour = colour_ink
  ) +
  scale_colour_manual(values = gate_colours) +
  scale_y_sqrt(breaks = c(0, 0.05, 0.2, 0.4, 0.6)) +
  facet_wrap(~time, nrow = 1) +
  labs(
    x = expression("−" * log[10] ~ italic(p) ~ "(permuted Welch" ~ italic(G) * ")"),
    y = expression("deviance share" ~ italic(R)[D]^2)
  ) +
  theme_slide()

# --- h: UpSet of the confirmed genes (hypothesis A) -------------------------

upset <- rds_repro("output", "feature_selection", "deg", "figures", "fs_deg_superiority_upset.rds")
sets <- setdiff(names(upset), "gene")
stopifnot(length(sets) == 11L, all(vapply(upset[sets], is.logical, TRUE)))
set_type <- sub("^\\d+h: ", "", sets)
set_time <- sub(":.*$", "", sets)
stopifnot(all(set_type %in% scored))
# Sets ordered by time, then by the dictionary; grouped intersections then
# cluster per type within each time.
sets <- sets[order(match(set_time, times), match(set_type, scored))]
set_colour <- stats::setNames(all_colours[sub("^\\d+h: ", "", sets)], sets)
set_marquee <- stats::setNames(
  sprintf("%s  {%s %s}", pretty_time(sub(":.*$", "", sets)), set_colour, sub("^\\d+h: ", "", sets)),
  sets
)
# ComplexUpset writes "-" as "_" in its group column; key the colours both ways.
set_colour <- c(set_colour, stats::setNames(set_colour, gsub("-", "_", names(set_colour))))
set_marquee <- c(set_marquee, stats::setNames(set_marquee, gsub("-", "_", names(set_marquee))))
queries <- unlist(lapply(sets, function(s) list(
  ComplexUpset::upset_query(group = s, color = set_colour[[s]]),
  ComplexUpset::upset_query(set = s, fill = set_colour[[s]])
)), recursive = FALSE)
# As scripts/02_04_vis_deg.R:86 (min_size 5, 25 largest intersections).
panel_h <- ComplexUpset::upset(
  upset,
  intersect = rev(sets),
  min_size = 5,
  n_intersections = 25,
  width_ratio = 0.18,
  height_ratio = 1,
  name = NULL,
  group_by = "sets",
  sort_sets = FALSE,
  keep_empty_groups = TRUE,
  labeller = function(x) set_marquee[x],
  queries = queries,
  base_annotations = list(
    "Intersection size" = ComplexUpset::intersection_size(
      mapping = aes(fill = group_by_group),
      text = list(size = 0), text_colors = c(on_background = NA, on_bar = NA)
    ) +
      # the bars carry the group as an index into `intersect` (rev(sets)).
      scale_fill_manual(values = stats::setNames(unname(set_colour[rev(sets)]), seq_along(sets)), guide = "none")
  ),
  set_sizes = ComplexUpset::upset_set_size(geom = geom_bar()) +
    scale_y_continuous(breaks = c(0, 2000), labels = c("0", "2k")),
  stripes = ComplexUpset::upset_stripes(colors = NA),
  matrix = ComplexUpset::intersection_matrix(geom = geom_point(size = 1.1)),
  themes = ComplexUpset::upset_modify_themes(list(
    default = theme_slide(),
    "Intersection size" = theme_slide() + theme(
      axis.text.x = element_blank(), axis.title.x = element_blank(),
      panel.grid.major.x = element_blank()
    ),
    intersections_matrix = theme_slide() + theme(
      axis.text.x = element_blank(), axis.title = element_blank(),
      axis.text.y = marquee_text(size = 5.5), panel.grid = element_blank()
    ),
    overall_sizes = theme_slide() + theme(
      axis.text.y = element_blank(), axis.title.y = element_blank(),
      panel.grid.major.y = element_blank()
    )
  ))
)
# ComplexUpset returns a patchwork: its outer layout and spacer carry a white
# background of their own, removed here so the panel stays transparent.
transparent <- theme(plot.background = element_rect(fill = NA, colour = NA))
panel_h <- (panel_h & transparent) + patchwork::plot_annotation(theme = transparent)

# --- i: Kendall tau between the mean profiles, Welch panel ------------------
# tau between the mean raw-count profiles of two types (not Pearson
# residuals); branches: average linkage on 1 - tau, so they match the tiles.

cors <- read_repro("output", "deconvolution", "profile_correlation.csv")
cors <- cors[cors$gene_set == "welch", , drop = FALSE]
stopifnot(all(cors$type_a %in% scored), all(times %in% cors$time))
tau_limits <- c(floor(min(cors$kendall) * 10) / 10, 1)
kendall_one <- function(tm) {
  x <- cors[cors$time == tm, ]
  types <- scored[scored %in% x$type_a]
  tau <- matrix(NA_real_, length(types), length(types), dimnames = list(types, types))
  tau[cbind(x$type_a, x$type_b)] <- x$kendall
  stopifnot(!anyNA(tau))
  hc <- stats::hclust(stats::as.dist(1 - tau), method = "average")
  d <- data.frame(a = x$type_a, b = x$type_b, tau = x$kendall)
  ggplot(d, aes(a, b, fill = tau)) +
    geom_tile(colour = "white", linewidth = 0.4) +
    geom_text(
      aes(label = ifelse(tau == 1, "1", sub("^0", "", formatC(tau, format = "f", digits = 2))),
          colour = tau > mean(tau_limits)),
      size = mm_text(4.5), family = font_family
    ) +
    scale_fill_gradient(low = "#f3f1ec", high = colour_series, limits = tau_limits,
                        breaks = tau_limits, name = expression("Kendall" ~ tau),
                        guide = guide_colourbar(display = "rectangles", nbin = 40)) +
    scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = colour_ink), guide = "none") +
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
      plot.title = element_text(face = "bold", colour = "#0e4d3a", size = pt, hjust = 0.5),
      legend.position = "bottom",
      legend.title = element_text(size = small),
      legend.title.position = "left",
      legend.key.width = unit(6, "mm"),
      legend.key.height = unit(1.6, "mm"),
      legend.margin = margin(0, 6, 0, 0)
    )
}
panel_i <- patchwork::wrap_plots(lapply(times, kendall_one), ncol = 1, heights = c(3, 3, 5), guides = "collect") &
  theme(legend.position = "bottom")
panel_i <- (panel_i & transparent) + patchwork::plot_annotation(theme = transparent)

# --- j: benchmark, by error model ------------------------------------------------

bench <- read_repro("output", "deconvolution", "benchmark_metrics.csv")
bench <- bench[bench$gene_set == "welch" & bench$family != "DeCovarT sweep", , drop = FALSE]
# Error model of each method's point estimate (vignettes/05-1, fig-ladder),
# from the least to the most structured; DeCovarT is its own class.
model_names <- c(
  ls = "least squares", wls = "weighted least squares", ul = "univariate likelihood",
  hvr = "heteroscedastic variance regression", gee = "sandwich / GEE", bayes = "Bayesian model"
)
model_short <- c(
  ls = "LS", wls = "WLS", ul = "univariate\nlikelihood", hvr = "heterosc.\nvariance\nregression",
  gee = "sandwich\n/ GEE", bayes = "Bayesian"
)
comparator_model <- c(
  NNLS = "ls", RLM = "wls", DWLS = "wls", SCDC = "wls", DeMixSC = "wls",
  `RNA-Sieve` = "ul", ReDeconv = "ul", MEAD = "gee", DECALS = "gee", BayesPrism = "bayes"
)
model_colours <- stats::setNames(colorspace::qualitative_hcl(6, "Dark 3"), names(model_names))
model_shapes <- c(ls = 16, wls = 17, ul = 15, hvr = 18, gee = 3, bayes = 8)
decovart_rows <- c(
  "DeCovarT shrinkage, bulk likelihood | welch" = "DeCovarT, raw, free scales (final)",
  # The size-normalised variant is no longer in the full run of 1 Dec 2026.
  "DeCovarT cell CV: factor, per type | welch" = "DeCovarT, factor, held-out cells"
)
comp <- bench[bench$family == "comparator", , drop = FALSE]
comp$base <- sub(" .*$", "", comp$algorithm)
stopifnot(setequal(unique(comp$base), names(comparator_model)))
# Several versions of one method (DeMixSC): keep the one with the lowest
# mean RMSE over the nine standard-Wnt replicates.
pooled <- tapply(comp$rmse, comp$method, mean)
best <- vapply(split(comp$method, comp$base), function(m) {
  m <- unique(m)
  m[which.min(pooled[m])]
}, "")
comp <- comp[comp$method %in% best, , drop = FALSE]
comp$label <- ifelse(comp$base == "DeMixSC", "DeMixSC (weights)",
  ifelse(comp$base == "MEAD", "MEAD", comp$algorithm))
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
j_order <- names(sort(tapply(j_data$rmse, j_data$label, mean), decreasing = TRUE))
j_data$label <- factor(j_data$label, levels = j_order)
j_mean <- stats::aggregate(rmse ~ label + model + time, j_data, mean)
j_bands <- data.frame(model = factor(names(model_names), levels = levels(j_data$model)))

panel_j <- ggplot(j_data, aes(rmse, label, colour = model, shape = model)) +
  geom_rect(
    data = j_bands, aes(xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf, fill = model),
    inherit.aes = FALSE, alpha = 0.15
  ) +
  geom_point(size = 0.7, alpha = 0.6, stroke = 0.3) +
  geom_point(data = j_mean, size = 1.7, stroke = 0.5) +
  scale_colour_manual(values = model_colours, aesthetics = c("colour", "fill")) +
  scale_shape_manual(values = model_shapes) +
  scale_x_continuous(limits = c(0, NA), breaks = c(0, 0.2, 0.4), labels = c("0", "0.2", "0.4"),
                     expand = expansion(mult = c(0.02, 0.06))) +
  facet_grid(model ~ time, scales = "free_y", space = "free_y",
             labeller = labeller(model = model_short)) +
  labs(x = "RMSE of the proportions, standard-Wnt replicates", y = NULL) +
  theme_slide() +
  theme(
    panel.grid.major.y = element_blank(),
    strip.text.y = element_text(angle = 0, hjust = 0, size = 5.5),
    panel.spacing.y = unit(0.6, "mm")
  )

# --- k: 96 h compositions, standard against early Wnt (real estimates) -------

method_k <- "DeCovarT shrinkage, bulk likelihood | welch"
k_props <- read_repro("output", "deconvolution", "proportions_long.csv")
k_props <- k_props[k_props$method == method_k & k_props$time == "96h", ]
if (nrow(k_props) == 0L) stop("No 96 h rows for ", method_k)
observed <- read_repro("output", "deconvolution", "observed_proportions.csv")
observed <- observed[observed$time == "96h", ]
types_96 <- dict$celltypeannotation[dict$celltypeannotation %in% k_props$cell_type]
arm_labels <- c(standard = "standard Wnt", early = "early Wnt")
k_props$arm <- factor(arm_labels[k_props$arm], levels = arm_labels)
k_props$cell_type <- factor(k_props$cell_type, levels = rev(types_96))
k_means <- stats::aggregate(proportion ~ arm + cell_type, data = k_props, FUN = mean)
observed$arm <- factor(arm_labels[["standard"]], levels = arm_labels)
observed$cell_type <- factor(observed$cell_type, levels = rev(types_96))

panel_k <- ggplot(k_props, aes(proportion, cell_type, colour = cell_type)) +
  geom_errorbar(
    data = k_means, aes(xmin = proportion, xmax = proportion),
    width = 0.7, linewidth = 0.9, orientation = "y"
  ) +
  geom_point(size = 1.3, alpha = 0.85) +
  geom_point(
    data = observed, aes(x = observed), shape = 5, size = 1.7,
    colour = colour_ink, stroke = 0.4
  ) +
  facet_wrap(~arm, ncol = 1L) +
  scale_colour_manual(values = all_colours) +
  scale_y_discrete(labels = ct_label) +
  scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.25, 0.5, 0.75, 1),
                     labels = c("0", "0.25", "0.5", "0.75", "1")) +
  labs(x = "estimated proportion at 96 h\n(dots: 3 bulk replicates; bar: mean;\n◇: single-cell reference)", y = NULL) +
  theme_slide() +
  theme(axis.text.y = marquee_text(), panel.grid.major.y = element_blank(),
        strip.text = element_text(hjust = 0))

# --- l: early against standard Wnt, DeCovarT final model --------------------

final_model <- "DeCovarT shrinkage, bulk likelihood | welch"
props <- read_repro("output", "deconvolution", "proportions_long.csv")
props <- props[props$method == final_model, , drop = FALSE]
stopifnot(
  all(props$cell_type %in% scored),
  all(table(props$time, props$arm, props$cell_type)[table(props$time, props$arm, props$cell_type) > 0] == 3L),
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
  boot <- replicate(n_boot, mean(resample(clr_early)) - mean(resample(clr_standard)))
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
l_data <- do.call(rbind, lapply(split(props, list(props$time, props$cell_type), drop = TRUE), function(g) {
  data.frame(
    time = g$time[1L], cell_type = g$cell_type[1L],
    t(contrast_one(g$clr[g$arm == "early"], g$clr[g$arm == "standard"]))
  )
}))
rownames(l_data) <- NULL
utils::write.csv(
  l_data[order(l_data$time, l_data$cell_type), ],
  file.path(out_dir, "da_contrasts.csv"),
  row.names = FALSE, fileEncoding = "UTF-8"
)
log2_cols <- c("estimate", "boot_lower", "boot_upper", "pair_min", "pair_max")
l_data[log2_cols] <- l_data[log2_cols] / log(2) # natural-log CLR to log2 units
l_data$time <- pretty_time(l_data$time)
l_data$cell_type <- factor(l_data$cell_type, levels = rev(scored))
l_lim <- max(abs(unlist(l_data[log2_cols]))) * 1.05
l_arrows <- data.frame(
  time = pretty_time(times[1L]),
  x = c(-0.12, 0.12) * l_lim, xend = c(-0.55, 0.55) * l_lim,
  label = c("higher in\nstandard", "higher in\nearly"),
  hjust = c(1, 0)
)

l_bands <- data.frame(time = pretty_time(times), fill = unname(time_colours))
panel_l <- ggplot(l_data, aes(y = cell_type, colour = cell_type)) +
  # light band in the time colour (as in panel b) sets the three slots apart
  geom_rect(data = l_bands, aes(xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf),
            fill = l_bands$fill, alpha = 0.15, inherit.aes = FALSE) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = colour_ink, linewidth = 0.3) +
  geom_linerange(aes(xmin = pair_min, xmax = pair_max), colour = "#d9d3c7", linewidth = 2.2) +
  geom_errorbar(aes(xmin = boot_lower, xmax = boot_upper), width = 0.35,
                orientation = "y", linewidth = 0.45) +
  geom_point(aes(x = estimate), size = 1.6) +
  geom_segment(
    data = l_arrows, aes(x = x, xend = xend, y = Inf, yend = Inf), inherit.aes = FALSE,
    arrow = grid::arrow(length = unit(1.2, "mm"), type = "closed"),
    colour = colour_ink, linewidth = 0.3
  ) +
  geom_text(
    data = l_arrows, aes(x = xend, y = Inf, label = label, hjust = hjust),
    inherit.aes = FALSE, vjust = -0.4, lineheight = 0.9, size = mm_text(small),
    family = font_family, colour = colour_ink
  ) +
  scale_colour_manual(values = type_colours) +
  scale_y_discrete(labels = ct_label) +
  scale_x_continuous(limits = c(-l_lim, l_lim)) +
  facet_grid(time ~ ., scales = "free_y", space = "free_y",
             labeller = as_labeller(function(x) sprintf("{%s %s}", time_colours[sub(" h$", "h", x)], x))) +
  coord_cartesian(clip = "off") +
  labs(x = expression(log[2] ~ "CLR ratio, early / standard"), y = NULL) +
  theme_slide() +
  theme(
    axis.text.y = marquee_text(),
    panel.grid.major.y = element_blank(),
    strip.text.y = marquee::element_marquee(size = pt, family = font_family, angle = 0, hjust = 0, style = marquee::modify_style(marquee::classic_style(), "body", weight = "bold")),
    plot.margin = margin(14, 2, 1, 2)
  )

# --- Archive: curated enrichment themes and pooled UMAP (not in the figure) ---

lolli <- rds_repro("output", "feature_selection", "enrichment", "figures", "fs_enrichment_lollipop.rds")
keys <- c("time_point", "cell_type", "method", "database", "id")
en_data <- merge(lolli$themes[, c("theme", keys)], lolli$terms[, c(keys, "description", "padj")], by = keys)
stopifnot(nrow(en_data) == nrow(lolli$themes), all(en_data$cell_type %in% scored))
short_terms <- c(
  "Regulation of Insulin-like Growth Factor (IGF) transport and uptake by Insulin-like Growth Factor Binding Proteins (IGFBPs)" =
    "IGF transport and uptake by IGFBPs",
  "cellular response to leukemia inhibitory factor" = "cellular response to LIF"
)
en_data$term <- ifelse(
  en_data$description %in% names(short_terms),
  short_terms[en_data$description],
  sub("^HALLMARK_", "", en_data$description)
)
en_data$term <- ifelse(grepl("^[A-Z0-9_]+$", en_data$term), gsub("_", " ", en_data$term), en_data$term)
en_data$mlog <- -log10(en_data$padj)
en_data$label <- paste0(en_data$term, " (", en_data$cell_type, ", ", pretty_time(en_data$time_point), ")")
en_data <- en_data[order(en_data$theme, en_data$mlog), , drop = FALSE]
en_data$label <- factor(en_data$label, levels = unique(en_data$label))
wrap16 <- function(s) vapply(s, function(x) paste(strwrap(x, 16), collapse = "\n"), "")
en_data$theme <- factor(wrap16(en_data$theme), levels = wrap16(unique(lolli$themes$theme)))
db_colours <- c("GO BP" = colour_series, "Reactome" = colour_mark, "Hallmark" = "#5b8c5a")

archive_enrichment <- ggplot(en_data, aes(mlog, label, colour = database)) +
  geom_segment(aes(x = 0, xend = mlog, yend = label), linewidth = 0.4) +
  geom_point(aes(shape = method), size = 1.3) +
  geom_vline(xintercept = -log10(0.05), linetype = "dashed", colour = colour_ink, linewidth = 0.3) +
  scale_colour_manual(values = db_colours, name = NULL) +
  scale_shape_manual(values = c(ORA = 16, GSEA = 17), name = NULL) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.05))) +
  facet_grid(theme ~ ., scales = "free_y", space = "free_y", switch = "y") +
  labs(x = expression("−" * log[10] ~ "BH-adjusted" ~ italic(p)), y = NULL) +
  theme_slide() +
  theme(
    strip.placement = "outside",
    strip.text.y.left = element_text(angle = 0, hjust = 1, size = small, face = "bold", colour = "#0e4d3a"),
    panel.grid.major.y = element_blank(),
    panel.spacing = unit(0.8, "mm"),
    legend.position = "bottom"
  )
save_panel(archive_enrichment, "enrichment_themes", 140, 110, dir = archive_dir)

umap <- rds_repro("output", "feature_selection", "tier_01", "figures", "fs_tier1_umap_pooled.rds")
scores <- umap$scores
stopifnot(all(scores$cell_type %in% scored))
# Grey context (all times) drawn from a seeded sample of 5,000 cells, the
# same in every facet; the coloured cells of each time are all drawn.
bg_cells <- withr::with_seed(20261123L, sample.int(nrow(scores), 5000L))
u_bg <- do.call(rbind, lapply(times, function(tm) {
  data.frame(umap1 = scores$umap1[bg_cells], umap2 = scores$umap2[bg_cells], time = pretty_time(tm))
}))
u_fg <- data.frame(
  umap1 = scores$umap1, umap2 = scores$umap2,
  time = pretty_time(scores$time_point),
  cell_type = factor(scores$cell_type, levels = scored)
)
u_fg <- u_fg[order(-table(u_fg$cell_type)[u_fg$cell_type]), , drop = FALSE]
u_med <- stats::aggregate(cbind(umap1, umap2) ~ cell_type + time, u_fg, stats::median)
u_med$number <- type_number[as.character(u_med$cell_type)]

archive_umap <- ggplot(u_fg, aes(umap1, umap2)) +
  geom_point(data = u_bg, colour = "#d9d5cc", size = 0.3, stroke = 0) +
  geom_point(aes(colour = cell_type), size = 0.18, alpha = 0.6, stroke = 0) +
  geom_label(
    data = u_med, aes(label = number), size = mm_text(small), family = font_family,
    label.padding = unit(0.6, "pt"), linewidth = 0.15, colour = colour_ink,
    fill = "white", alpha = 0.85
  ) +
  scale_colour_manual(values = type_colours, labels = paste(type_number, scored), drop = FALSE, name = NULL) +
  facet_wrap(~time, nrow = 1) +
  coord_equal() +
  labs(x = "UMAP 1", y = "UMAP 2") +
  guides(colour = guide_legend(ncol = 3, override.aes = list(size = 1.6, alpha = 1))) +
  theme_slide() +
  theme(
    axis.text = element_blank(),
    panel.grid.major = element_blank(),
    panel.border = element_rect(colour = colour_grid, fill = NA, linewidth = 0.3),
    legend.position = "bottom"
  )
save_panel(archive_umap, "umap_pooled", 120, 60, dir = archive_dir)

# --- Values and colours for TikZ (panels a and b) ----------------------------

tikz_names <- c(
  "Ectopic pluripotency" = "ctEctopic",
  "Caudal mesoderm" = "ctCaudal",
  "Pre-somitic mesoderm" = "ctPSM",
  "Somite differentiation front" = "ctSomite",
  "Gut" = "ctGut"
)
stopifnot(all(names(tikz_names) %in% names(all_colours)))
writeLines(
  c(
    "% Written by article/scripts/fig04_suppinger.R; do not edit by hand.",
    "% Cell types: data/dictionaries/suppinger_celltype_colours.csv (reproducibility repository).",
    sprintf("\\definecolor{%s}{HTML}{%s}", tikz_names, sub("^#", "", all_colours[names(tikz_names)])),
    sprintf("\\definecolor{t%s}{HTML}{%s}", sub("h$", "", times), sub("^#", "", time_colours))
  ),
  file.path(out_dir, "values.tex"),
  useBytes = TRUE
)
unlink(file.path(out_dir, c("panel_a_composition.svg", "panel_a_composition.pdf")))

# --- Arrange the block (cowplot) and write it --------------------------------

block_width <- 194
labelled <- function(..., labels, rel_widths) {
  cowplot::plot_grid(
    ..., nrow = 1, labels = labels, rel_widths = rel_widths,
    label_fontfamily = font_family, label_size = 8, label_fontface = "bold",
    label_x = 0, label_y = 1, hjust = 0, vjust = 1, align = "h", axis = "tb"
  )
}
# Rows: c-e with their shared class legend on the right; then f-g, h-i, j-l.
top_left <- cowplot::plot_grid(
  labelled(panel_c, panel_d, labels = c("c", "d"), rel_widths = c(0.45, 0.55)),
  labelled(panel_e, labels = "e", rel_widths = 1),
  ncol = 1, rel_heights = c(52, 58)
)
row_top <- cowplot::plot_grid(top_left, panel_legend, nrow = 1, rel_widths = c(0.77, 0.23))
row_3 <- labelled(panel_f, panel_g, labels = c("f", "g"), rel_widths = c(0.36, 0.64))
row_4 <- labelled(panel_h, panel_i, labels = c("h", "i"), rel_widths = c(0.60, 0.40))
row_5 <- labelled(panel_j, panel_k, panel_l, labels = c("j", "k", "l"), rel_widths = c(0.40, 0.29, 0.31))
block_heights <- c(110, 30, 62, 56)
block_height <- sum(block_heights)
block <- cowplot::plot_grid(row_top, row_3, row_4, row_5, ncol = 1, rel_heights = block_heights)
save_panel(block, "block", block_width, block_height)
cat("block height (mm):", block_height, "\n")

print(l_data[, c("time", "cell_type", log2_cols)], digits = 2)
print(tapply(j_data$rmse, j_data$label, mean), digits = 3)
print(g_top3[, c("time", "gene", "r2")])
sessioninfo::session_info(pkgs = "attached")
