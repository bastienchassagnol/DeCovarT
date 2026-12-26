#!/usr/bin/env Rscript
# Figure 4 of article/decovart.tex: DeCovarT on the gastruloids of Suppinger et
# al. This script draws the ggplot2 panels and arranges them with
# cowplot::plot_grid() into one block; article/scripts/fig04_suppinger.tex draws
# the gastruloid protocol (a), the design timeline (b, with the organoids of
# organoids.tex written here) and the lineage routes (g) in TikZ, and includes
# the block, on one portrait A4 page.
#
#   c  composition of the single-cell reference at each time (alluvial);
#      outlined: the times matched by a bulk time
#   d  genes kept per time (dumbbell)
#   e  correlation of the NB Pearson residuals between the cell types
#   f  proportions of each bulk sample, gastruloid reference
#   h  composition of the 2024 embryo atlas at each stage (alluvial)
#   i  RMSE of the proportions with three references, by error model
#   j  log fold change, early pulse against control, with three references
#
# Two steps, both run by default (step=data,draw; panel_data.R):
#   data  reads the results of the reproducibility repository (sibling folder, or
#         DECOVART_REPRO), or their copy in output/fig04_suppinger/
#         fig04_inputs.rds (DVC), and writes the tables of
#         article/figs/fig04_suppinger/data (Git):
#         c_h_compositions    compositions_all_times.csv
#         d_genes             gene_filter_summary.csv, selected_<time>.csv
#         e_correlation_<t>   scored_slots.rds (665 MB, read only when the table
#                             does not exist; delete it to compute it again)
#         f_estimates         early_wnt_inference/estimates_newton.csv
#         i_rmse              pijuan_sala/misspecification_summary.csv
#         j_contrasts, j_parts, j_scored_types
#                             early_wnt_inference/references/<reference>/ and
#                             feature_selection/tier_01/cell_counts.csv
#   draw  reads these tables only
#
# Chart review (roast-my-chart, 2026-12-09), deliberate exceptions:
#   c, h  stacked alluvials (#57) because the question is the composition and
#         its flows; about 20 classes (#23) in lineage hue families with a
#         grouped legend (#41), since thin strata leave no room for direct
#         labels. The slots of c are evenly spaced although the gaps are not
#         (#09); the axis title says so.
#   e     columns in the reverse order of the rows (the 1s on the
#         anti-diagonal).
# Chart review of i and j (2026-12-10): i is a dumbbell of the three references per
# method, bands and label colours by error model in the order of Figure 3, the
# atlas bound as a dashed grey line (RMSE not corrected); j separates the type rows
# with white rules, labels the red crosses directly (#41), uses round breaks (#43),
# and shares one reference key with i (#46).
# Deliberate exceptions:
#   j     one 95 % interval, not nested 50/90/95 %: the profile is computed at
#         95 % only (scripts/04_07_stats_reference_ilr.R).
#   e,f,j cell-type labels keep the colours of c, so the light ones (primitive
#         streak, gut) have low contrast on white (#20) for consistency (#46).
#
# Build, from the DeCovarT repository root, with the reproducibility renv
# library (marquee, legendry, ggalluvial):
#   R_LIBS=$(cd ../DeCovarT_reproducibility && Rscript -e 'cat(.libPaths()[1])' | tail -n 1) \
#     Rscript --no-save --no-restore article/scripts/fig04_suppinger.R
#   cd article/scripts && latexmk -lualatex -outdir=../figs fig04_suppinger.tex
#   latexmk -c -outdir=../figs fig04_suppinger.tex
#   cd ../figs && pdftocairo -svg fig04_suppinger.pdf fig04_suppinger.svg
#
# Other outputs, in article/figs/fig04_suppinger: panel_block.{svg,pdf} (written at
# the size of its slot in the .tex, in mm, so the 7 pt type stays 7 pt on the page),
# values.tex (colours of the cell types and times, slot of panel g) and
# organoids.tex (panel b). Panels dropped from the figure are in the Git history of
# this script (commit 8185aab7).

source(file.path("article", "scripts", "panel_data.R"))
steps <- arg_value("step", c("data", "draw"))
out_dir <- file.path("article", "figs", "fig04_suppinger")
data_dir <- file.path(out_dir, "data")
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
source(file.path("article", "scripts", "fig04_suppinger_style.R"))

# References of panels i and j: that of the gastruloids, and the 2024 embryo atlas
# drawn to its cell numbers, with its gene gates run again (wg).
ref_labels <- c(
  suppinger = "gastruloid reference",
  ps2024_knowledge_wg = "2024 embryo atlas, matching classes",
  ps2024_spillover_wg = "2024 embryo atlas, every class"
)

# --- data: the tables of the panels ----------------------------------------------

if ("data" %in% steps) {
  comp <- read_repro(
    "output",
    "references",
    "pijuan_sala",
    "compositions_all_times.csv"
  )
  write_table(
    comp[
      comp$dataset %in% c("Suppinger", "ps2024"),
      c("dataset", "time", "time_value", "class", "cells")
    ],
    "c_h_compositions"
  )

  filters <- read_repro(
    "output",
    "feature_selection",
    "tier_01",
    "gene_filter_summary.csv"
  )
  selected <- lapply(times, function(tm) {
    read_repro(
      "output",
      "feature_selection",
      "tier_02",
      paste0("selected_", tm, ".csv")
    )$gene
  })
  names(selected) <- times
  write_table(
    data.frame(
      time = times,
      presence = vapply(
        times,
        function(tm) {
          filters$genes[
            filters$time_point == tm & filters$rule == "enters tier (ii)"
          ]
        },
        numeric(1)
      ),
      omnibus = lengths(selected)
    ),
    "d_genes"
  )

  # e: null NB model M0 (log m_gc = beta_0g + log s_c, no cell type;
  # pearson_residuals_m0() of the reproducibility repository, glmGamPoi) on the
  # genes of the omnibus test; per cell type, the mean Pearson residual of each
  # gene; Pearson r between these profiles. With thousands of cells the leverage
  # is ~0, so Pearson and studentised residuals coincide.
  e_file <- file.path(data_dir, paste0("e_correlation_", times, ".csv"))
  missing <- times[!file.exists(e_file)]
  slots <- if (length(missing)) {
    requireNamespace("Matrix", quietly = TRUE) # dgCMatrix dimnames
    readRDS(file.path(
      repro,
      "output",
      "feature_selection",
      "tier_01",
      "scored_slots.rds"
    ))$slots[missing]
  }
  for (tm in missing) {
    sl <- slots[[tm]]
    # a few fractional-count genes are not in the slot
    genes <- intersect(selected[[tm]], rownames(sl$counts))
    keep <- sl$cell_type %in% sl$scored_types
    res <- pj$pearson_residuals_m0(
      sl$counts[genes, keep, drop = FALSE],
      sl$library_size[keep] / stats::median(sl$library_size[keep])
    )
    types <- scored[scored %in% sl$scored_types]
    profile <- vapply(
      types,
      function(t) rowMeans(res[, sl$cell_type[keep] == t, drop = FALSE]),
      numeric(length(genes))
    )
    write_table(
      data.frame(cell_type = types, stats::cor(profile), check.names = FALSE),
      paste0("e_correlation_", tm)
    )
  }

  write_table(
    read_repro("output", "early_wnt_inference", "estimates_newton.csv")[c(
      "time",
      "arm",
      "sample_id",
      "cell_type",
      "p_newton"
    )],
    "f_estimates"
  )

  mis <- read_repro(
    "output",
    "references",
    "pijuan_sala",
    "misspecification_summary.csv"
  )
  write_table(
    mis[
      mis$reference %in% names(ref_labels),
      c("reference", "time", "method", "rmse", "lower_bound")
    ],
    "i_rmse"
  )

  of_references <- function(read) {
    do.call(rbind, lapply(names(ref_labels), read))
  }
  write_table(
    of_references(function(r) {
      read_repro(
        "output",
        "early_wnt_inference",
        "references",
        r,
        "contrasts_ilr.csv"
      )
    }),
    "j_contrasts"
  )
  write_table(
    of_references(function(r) {
      read_repro("output", "early_wnt_inference", "references", r, "parts.csv")
    }),
    "j_parts"
  )
  # The scored column equals scored_slots.rds$slots[[t]]$scored_types (checked on
  # the gastruloid reference) and needs no large RDS.
  write_table(
    of_references(function(r) {
      cc <- read_repro(pj$reference_dirs(r, ".")$tier_01, "cell_counts.csv")
      cc <- cc[cc$scored, ]
      data.frame(reference = r, time = cc$time_point, cell_type = cc$cell_type)
    }),
    "j_scored_types"
  )
  save_inputs()
}
if (!"draw" %in% steps) {
  quit("no")
}

# --- c, h: compositions of the two references ------------------------------------
# After scripts/02_07_vis_composition_all_times.R of the reproducibility repository.

comp_all <- read_table("c_h_compositions")
stopifnot(all(comp_all$class %in% names(pal$colours)))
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
  "Mouse embryo atlas (2024)"
))
# Every stage labelled: the panel spans its row.
panel_h <- restyle(pj$plot_composition_alluvial(
  h_data,
  pal,
  min_share = 0,
  label_share = 2
)) +
  scale_x_discrete(labels = function(x) sub("^E", "", x)) +
  labs(x = "embryonic day (E)", y = "share of the cells") +
  theme(strip.text = element_text(margin = margin(t = 1, b = 4)))

# c: Suppinger, every single-cell slot of GSE229513. The two 48 h slots
# (one per series) are pooled, as in the deconvolution reference. Outlined:
# the three slots matched by a bulk time, in the colours of panel b.
sc_comp <- comp_all[comp_all$dataset == "Suppinger", , drop = FALSE]
c_data <- order_time(shares(
  sc_comp,
  "Gastruloids"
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
    x = "gastruloid time (h), evenly spaced",
    y = "share of the cells"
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

# One class legend for both alluvial panels (c, h), grouped by lineage (legendry).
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
# Three columns of lineage groups beside h.
shown_classes <- union(as.character(c_data$class), as.character(h_data$class))
legend_groups <- list(
  c("Mesoderm", "Endoderm"),
  c("Pluripotency", "Epiblast and streak", "Neuromesodermal"),
  setdiff(
    levels(pal$lineages),
    c(
      "Mesoderm",
      "Endoderm",
      "Pluripotency",
      "Epiblast and streak",
      "Neuromesodermal"
    )
  )
)
legend_ch <- cowplot::plot_grid(
  plotlist = lapply(legend_groups, function(g) {
    top_left(class_legend(shown_classes[
      as.character(pal$lineages[shown_classes]) %in% g
    ]))
  }),
  nrow = 1,
  rel_widths = c(0.405, 0.305, 0.29)
)

# --- d: genes kept per time (dumbbell) ---------------------------------------

genes <- read_table("d_genes")
db_data <- data.frame(
  time = factor(pretty_time(genes$time), levels = rev(pretty_time(times))),
  genes[c("presence", "omnibus")]
)
stage_colours <- c(presence = colour_context, omnibus = colour_series)
panel_d <- ggplot(db_data, aes(y = time)) +
  geom_segment(
    aes(x = omnibus, xend = presence, yend = time),
    colour = "#d9d3c7",
    linewidth = 1.4
  ) +
  geom_point(
    aes(x = presence),
    colour = stage_colours[["presence"]],
    size = 2
  ) +
  geom_point(aes(x = omnibus), colour = stage_colours[["omnibus"]], size = 2) +
  geom_text(
    aes(x = presence, label = scales::comma(presence)),
    vjust = -0.75,
    size = mm_text(small),
    family = font_family,
    colour = colour_ink
  ) +
  geom_text(
    aes(x = omnibus, label = scales::comma(omnibus)),
    vjust = -0.75,
    size = mm_text(small),
    family = font_family,
    colour = colour_ink
  ) +
  scale_x_continuous(
    limits = c(0, max(db_data$presence) * 1.12),
    breaks = seq(0, 9000, 3000), # no tick at the clipped right edge
    labels = scales::label_comma(),
    expand = expansion(mult = c(0, 0.02))
  ) +
  scale_y_discrete(expand = expansion(add = c(0.5, 0.95))) +
  # The title is the key of the two points.
  labs(
    x = "genes",
    y = NULL,
    title = sprintf(
      "{%s **kept by the omnibus test (Welch statistic)**}   {%s **in every cell type**}",
      colorspace::darken(stage_colours[["omnibus"]], 0.1),
      colorspace::darken(stage_colours[["presence"]], 0.3)
    )
  ) +
  theme_slide() +
  theme(
    panel.grid.major.y = element_blank(),
    plot.title = marquee_text(margin = margin(0, 0, 1, 0)),
    plot.title.position = "plot",
    plot.margin = margin(2, 2, 1, 10)
  )

# --- e: correlation of the NB Pearson residuals between cell types -----------
# Branches: average linkage on 1 - r, the merge height printed at each node.

res_cor <- lapply(stats::setNames(times, times), function(tm) {
  x <- read_table(paste0("e_correlation_", tm))
  r <- as.matrix(x[-1L])
  rownames(r) <- x$cell_type
  stopifnot(all(abs(diag(r) - 1) < 1e-12))
  r
})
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

# --- f: composition of each bulk sample, per arm (descriptive) -------------------
# DeCovarT (Newton) proportions with the gastruloid reference, one point per bulk
# sample: three replicates per arm, dodged and coloured by arm. No interval: the
# change between arms and its intervals are in j.

ew_est <- read_table("f_estimates")
f_rows <- estimate_rows(ew_est)
row_of <- stats::setNames(f_rows$row, paste(f_rows$time, f_rows$cell_type))
f_rows$time <- pretty_time(f_rows$time)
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

# --- i, j: the three references --------------------------------------------------

ref_colours <- stats::setNames(
  c(colour_series, "#E69F00", "#CC79A7"),
  ref_labels
)
ref_shapes <- stats::setNames(c(16, 17, 15), ref_labels)

# i: RMSE of the proportions of the control replicates, against the lower bound of
# the atlas (scripts/04_07_stats_reference_misspecification.R). Classes: the scored
# gastruloid types, the pluripotent states merged (no atlas class carries them), and
# every other class at truth 0.
mis <- read_table("i_rmse")
stopifnot(all(names(ref_labels) %in% mis$reference))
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
# Names, order and colours of Figure 3 (its own theme stays in this environment).
f3 <- new.env()
sys.source(
  file.path("article", "scripts", "fig03_simbu_style.R"),
  envir = f3
)
i_model_short <- f3$model_short[names(f3$model_short) != "gee"]
i_model_colours <- f3$model_colours[names(i_model_short)]
mis$label <- ifelse(
  mis$method %in% names(method_short),
  method_short[mis$method],
  mis$method
)
stopifnot(mis$label %in% names(f3$method_model))
mis$model <- factor(
  f3$method_model[mis$label],
  levels = rev(names(i_model_short))
)
mis$label <- factor(mis$label, levels = rev(f3$in_order(mis$label)))
mis$ref <- factor(ref_labels[mis$reference], levels = ref_labels)
mis$time <- pretty_time(mis$time)
label_model <- unique(mis[, c("label", "model")])
stopifnot(!anyDuplicated(label_model$label))
i_label <- stats::setNames(
  sprintf(
    "{%s %s}",
    i_model_colours[as.character(label_model$model)],
    label_model$label
  ),
  label_model$label
)
# Bound of the atlas references (the merged pluripotency share), per time.
atlas_rows <- mis$reference != "suppinger" & mis$method != "DICEPro (K + 1)"
i_lb <- stats::aggregate(lower_bound ~ time, mis[atlas_rows, ], max)
# Dumbbell: the three references of one method and time, joined from the lowest to the highest.
i_span <- stats::aggregate(rmse ~ label + model + time, mis, range)
i_span <- data.frame(
  i_span[1:3],
  lo = i_span$rmse[, 1],
  hi = i_span$rmse[, 2]
)
i_bands <- data.frame(
  model = factor(names(i_model_short), levels = levels(mis$model))
)
panel_i <- ggplot(mis, aes(rmse, label)) +
  geom_rect(
    data = i_bands,
    aes(xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf, fill = model),
    inherit.aes = FALSE,
    alpha = 0.15
  ) +
  scale_fill_manual(values = i_model_colours, guide = "none") +
  # The bound itself, on the RMSE scale (the RMSE is not corrected by it).
  geom_vline(
    data = i_lb,
    aes(xintercept = lower_bound, linetype = "lower bound of the atlas"),
    colour = colour_context,
    linewidth = 0.3,
    key_glyph = "path"
  ) +
  scale_linetype_manual(
    values = c("lower bound of the atlas" = "dashed"),
    name = NULL
  ) +
  geom_segment(
    data = i_span,
    aes(x = lo, xend = hi, y = label, yend = label),
    colour = "#bdb6a8",
    linewidth = 0.7
  ) +
  geom_point(aes(colour = ref, shape = ref), size = 1.2, stroke = 0.3) +
  scale_colour_manual(values = ref_colours, name = NULL) +
  scale_shape_manual(values = ref_shapes, name = NULL) +
  scale_y_discrete(labels = i_label) +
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
    labeller = labeller(model = i_model_short)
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
# j: early pulse against control, per gastruloid type, from the group model of each
# reference with one between-bulk variance per arm (spherical_group;
# scripts/04_07_stats_reference_ilr.R): hybrid route,
# profile 95 % interval of the ILR pivot, rescaled to the change of
# log(p_j / geometric mean of the reference's parts). A type that every
# reference holding it estimates in one arm only is a red cross at the edge
# of that arm; parts outside the gastruloid types count in the geometric mean
# but are not drawn.
kc <- read_table("j_contrasts")
kp <- read_table("j_parts")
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
# Underlined: a type scored in all three references at that time, whatever the
# deconvolution estimates. The atlas with every class has no caudal mesoderm at
# 96 h (fewer cells than the 20-cell minimum in that draw).
k_ref_types <- read_table("j_scored_types")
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
panel_j <- ggplot(kc, aes(y = y)) +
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
    caption = "underlined: a cell type of the three references at that time"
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
    strip.text.y = time_strip(margin = margin(0, 0, 0, 1, "mm")),
    strip.clip = "off",
    legend.position = "none"
  )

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
# Rows, top to bottom (the .tex draws a and b above the block):
#   1  c over d | e
#   2  f | slot for g (TikZ lineage routes)
#   3  h, the class legend of c and h (three columns)
#   4  i | j
row_1_left <- cowplot::plot_grid(
  labelled(panel_c, labels = "c", rel_widths = 1),
  labelled(panel_d, labels = "d", rel_widths = 1),
  ncol = 1,
  rel_heights = c(38, 22)
)
row_1 <- cowplot::plot_grid(
  row_1_left,
  labelled(panel_e, labels = "e", rel_widths = 1),
  nrow = 1,
  rel_widths = c(0.58, 0.42)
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
  legend_ch,
  nrow = 1,
  rel_widths = c(0.44, 0.56)
)
block_heights <- c(60, 52, 44, 62) # mm
j_slot <- c(w = 97, h = block_heights[[4L]] - 4)
# One key of the three references under i and j (same colours and shapes).
legend_ij <- cowplot::get_plot_component(panel_i, "guide-box-bottom")
row_4 <- cowplot::plot_grid(
  labelled(
    panel_i + theme(legend.position = "none"),
    cowplot::ggdraw(panel_j) +
      place_organoid("trunk", 24, 0.6, 4.4, j_slot) +
      place_organoid("ovoid", 92, 0.6, 4.4, j_slot),
    labels = c("i", "j"),
    rel_widths = c(0.5, 0.5)
  ),
  legend_ij,
  ncol = 1,
  rel_heights = c(j_slot[["h"]], 4)
)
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
cat("block height (mm):", block_height, "\n")

# --- Values, colours and the slot of panel g for TikZ -----------------
# The block sits at (8 mm, 2 mm) on the page; rows are stacked top to bottom.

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
row_bottom <- 2 + rev(cumsum(rev(block_heights)))[-1L]
row_bottom <- c(row_bottom, 2) # y of the bottom edge of rows 1-4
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
    "% (c_h_compositions.csv); positions schematic. \\fourorg<hours> per slot.",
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
