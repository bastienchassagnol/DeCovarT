#!/usr/bin/env Rscript
# Supplementary panels of the gastruloids (SI Appendix E1), beside Figure 4
# (article/scripts/fig04_suppinger.R).
#
#   article/figs/figS_gastruloid_reference/ (included one by one in the SI):
#     enrichment  curated terms of the genes of each cell type
#     umap        scored cells pooled over 48, 72 and 96 h
#     gate_rank   deviance share against the P-value of the omnibus test
#     upset       genes confirmed in one or several cell types
#   article/figs/figS_gastruloid_appendix/, laid out with the atlas mapping by
#   article/scripts/figS_gastruloid_appendix.tex:
#     b_lfc_three_intervals  log fold changes with three 95 % intervals
#
# Two steps, both run by default (step=data,draw; panel_data.R):
#   data  reads the results of the reproducibility repository, or their copy in
#         output/fig04_suppinger/fig04_inputs.rds (DVC), and writes the tables of
#         article/figs/figS_gastruloid_reference/data (Git)
#   draw  reads these tables, and f_estimates and j_contrasts of
#         article/figs/fig04_suppinger/data (article/scripts/fig04_suppinger.R)
#
# Build, from the DeCovarT repository root, with the library of the header of
# article/scripts/fig04_suppinger.R (marquee, ComplexUpset):
#   Rscript --no-save --no-restore article/scripts/figS_gastruloid.R
#   cd article/scripts && latexmk -lualatex -outdir=../figs figS_gastruloid_appendix.tex
#   latexmk -c -outdir=../figs figS_gastruloid_appendix.tex

source(file.path("article", "scripts", "panel_data.R"))
steps <- arg_value("step", c("data", "draw"))
out_dir <- file.path("article", "figs", "figS_gastruloid_reference")
data_dir <- file.path(out_dir, "data")
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
source(file.path("article", "scripts", "fig04_suppinger_style.R"))

# --- data: the tables of the panels ----------------------------------------------

if ("data" %in% steps) {
  figure_rds <- function(folder, name) {
    rds_repro("output", "feature_selection", folder, "figures", name)
  }
  lolli <- figure_rds("enrichment", "fs_enrichment_lollipop.rds")
  keys <- c("time_point", "cell_type", "method", "database", "id")
  terms <- merge(
    lolli$themes[, c("theme", keys)],
    lolli$terms[, c(keys, "description", "padj")],
    by = keys
  )
  stopifnot(nrow(terms) == nrow(lolli$themes))
  # Themes in the order of the source.
  terms <- terms[order(match(terms$theme, unique(lolli$themes$theme))), ]
  write_table(terms, "enrichment")

  umap <- figure_rds("tier_01", "fs_tier1_umap_pooled.rds")$scores
  write_table(
    umap[c("time_point", "cell_type", "umap1", "umap2")],
    "umap",
    digits = 5
  )

  ranked <- figure_rds("tier_02", "fs_tier2_gate_rank.rds")
  stopifnot(identical(names(ranked), times))
  write_table(
    do.call(
      rbind,
      lapply(times, function(tm) {
        r <- ranked[[tm]]
        data.frame(
          time = tm,
          gene = r$gene,
          pval = r$pval,
          pass_fdr = r$pass_fdr %in% TRUE,
          deviance_r2 = r$deviance_r2
        )
      })
    ),
    "gate_rank",
    digits = 8
  )

  write_table(figure_rds("deg", "fs_deg_superiority_upset.rds"), "upset")
  save_inputs()
}
if (!"draw" %in% steps) {
  quit("no")
}

# --- Gate and rank -----------------------------------------------------------

n_perm <- 2000L # B of the permuted Welch G (docs/02-feature-selection.qmd)
# Two classes: genes at the floor 1/(B+1) pass BH too. The fail grey is
# light so that it differs from the green in luminance (deuteranopia).
gate_colours <- c("Fails BH" = "#cdc8bd", "Passes BH 0.05" = "#2e9e5b")
ranked <- read_table("gate_rank")
floor_p <- 1 / (n_perm + 1)
g_data <- data.frame(
  time = pretty_time(ranked$time),
  gene = ranked$gene,
  mlog_p = -log10(ranked$pval),
  at_floor = ranked$pass_fdr & ranked$pval <= floor_p + 1e-9,
  # 4 genes have R2_D of -1e-4 to -1e-5 (fit tolerance); drawn at 0, not dropped.
  r2 = pmax(ranked$deviance_r2, 0),
  status = factor(
    ifelse(ranked$pass_fdr, "Passes BH 0.05", "Fails BH"),
    levels = names(gate_colours)
  )
)
g_cuts <- data.frame(
  time = pretty_time(times),
  cut = vapply(
    times,
    function(tm) {
      -log10(max(ranked$pval[ranked$time == tm & ranked$pass_fdr]))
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

panel_gate <- ggplot(g_data, aes(x, r2, colour = status)) +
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
      "−" * log[10] ~ italic(p) ~ "(omnibus test, Welch statistic)"
    ),
    y = expression("deviance share" ~ italic(R)[D]^2)
  ) +
  theme_slide()
save_panel(panel_gate, "gate_rank", 125, 32)

# --- UpSet of the confirmed genes (hypothesis A), coloured by time ------

upset <- read_table("upset")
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
panel_upset <- ComplexUpset::upset(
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
panel_upset <- (panel_upset & transparent) +
  patchwork::plot_annotation(theme = transparent)
save_panel(panel_upset, "upset", 120, 66)

# --- b: early pulse against control, gastruloid reference, three intervals --------
# Same effect as Figure 4j (scripts/04_07_stats_reference_ilr.R, reference=suppinger):
# per Suppinger type, the ILR pivot contrast of the group model, rescaled to
# the change of log(p_j / geometric mean of the parts), with three 95 %
# intervals: Wald (Gaussian route), profile likelihood (hybrid route, the
# interval of Figure 4j), and a Welch t-test (unequal variances) on the per-bulk CLR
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
own_data <- data_dir
data_dir <- file.path("article", "figs", "fig04_suppinger", "data")
fc <- read_table("j_contrasts")
fc <- fc[fc$reference == "suppinger", ]
ew_est <- read_table("f_estimates")
data_dir <- own_data
f_rows <- estimate_rows(ew_est)
row_of <- stats::setNames(f_rows$row, paste(f_rows$time, f_rows$cell_type))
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
f_rows$time <- pretty_time(f_rows$time)
f_arrows <- lfc_arrows(f_lim, pretty_time(times[1L]))
interval_colours <- stats::setNames(
  c(colour_context, colour_series, colour_mark),
  interval_levels
)
interval_shapes <- stats::setNames(c(17, 16, 15), interval_levels)
f_bands <- data.frame(time = pretty_time(times), fill = unname(time_colours))

panel_f <- ggplot(fc, aes(y = y)) +
  geom_rect(
    data = f_bands,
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

# Slot of the panel in figS_gastruloid_appendix.tex, in mm.
f_slot <- c(w = 97, h = 68)
panel_slot <- c(w = 97, h = 68 / 1.05) # without the key of the markers
# Beside the outer end of each arrow label; mm from the slot's top left corner, tuned by eye.
panel_f_full <- cowplot::plot_grid(
  cowplot::ggdraw(panel_f) +
    place_organoid("trunk", 28, 2.2, 4.4, panel_slot) +
    place_organoid("ovoid", 92, 2.2, 4.4, panel_slot),
  f_key_plot,
  ncol = 1,
  rel_heights = c(1, 0.05)
)
save_panel(
  panel_f_full,
  "b_lfc_three_intervals",
  f_slot[["w"]],
  f_slot[["h"]],
  dir = file.path("article", "figs", "figS_gastruloid_appendix")
)

# --- Curated enrichment themes and pooled UMAP -----------------------------------

en_data <- read_table("enrichment")
stopifnot(all(en_data$cell_type %in% scored))
themes <- unique(en_data$theme)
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
  levels = wrap16(themes)
)
db_colours <- c(
  "GO BP" = colour_series,
  "Reactome" = colour_mark,
  "Hallmark" = "#5b8c5a"
)

panel_enrichment <- ggplot(en_data, aes(mlog, label, colour = database)) +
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
  guides(shape = guide_legend(order = 1), colour = guide_legend(order = 2)) +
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
    legend.position = "bottom",
    legend.box = "vertical",
    legend.spacing.y = unit(0, "mm")
  )
save_panel(panel_enrichment, "enrichment", 140, 110)

scores <- read_table("umap")
type_number <- stats::setNames(seq_along(scored), scored)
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

panel_umap <- ggplot(u_fg, aes(umap1, umap2)) +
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
save_panel(panel_umap, "umap", 120, 60)
