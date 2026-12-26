# Shared by the compositors of Figure 4 (article/scripts/fig04_suppinger.R) and
# of its supplementary panels (article/scripts/figS_gastruloid.R): data access,
# theme, colours and names of the gastruloid cell types, drawing helpers. The
# caller defines `out_dir` and `data_dir`.

library(ggplot2)
source(file.path("article", "scripts", "panel_data.R"))

# cowplot measures the grobs on a null device; the default pdf() one has no
# Noto Sans, so use ragg, which finds fonts through systemfonts like svglite.
cowplot::set_null_device("agg")

# --- Reproducibility repository -------------------------------------------------
# A clone beside this one, or DECOVART_REPRO. Both steps source its plotting
# functions and read its colour dictionaries, which are in Git there.

repro <- Sys.getenv(
  "DECOVART_REPRO",
  file.path("..", "DeCovarT_reproducibility")
)
if (!dir.exists(repro)) {
  stop(
    "Reproducibility repository not found at ",
    repro,
    "; clone it there, or set DECOVART_REPRO to its path."
  )
}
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
  save_svg_pdf(plot, name, width_mm, height_mm, dir = dir)
}
transparent <- theme(plot.background = element_rect(fill = NA, colour = NA))

# --- Data step: the global results ----------------------------------------------
# Every table read below, by its path in the reproducibility repository: one
# named list, output/fig04_suppinger/fig04_inputs.rds (DVC), which also replaces
# a file that is missing there because `dvc pull` was not run.

inputs_file <- file.path("output", "fig04_suppinger", "fig04_inputs.rds")
inputs <- if ("data" %in% steps && file.exists(inputs_file)) {
  readRDS(inputs_file)
} else {
  list()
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

save_inputs <- function() {
  dir.create(dirname(inputs_file), recursive = TRUE, showWarnings = FALSE)
  old <- if (file.exists(inputs_file)) readRDS(inputs_file)
  if (!identical(old, inputs)) {
    saveRDS(inputs, inputs_file)
    message(inputs_file, " has changed: dvc add, then dvc push.")
  }
}

# --- Cell types and times --------------------------------------------------------

times <- c("48h", "72h", "96h")
pretty_time <- function(x) sub("h$", " h", x)

# Cell types in the dictionary (developmental) order, with their colours
# (data/dictionaries/suppinger_celltype_colours.csv).
dict_dir <- file.path(repro, "data", "dictionaries")
dict <- utils::read.csv(
  file.path(dict_dir, "suppinger_celltype_colours.csv"),
  fileEncoding = "UTF-8"
)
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

# Colours and lineages of the atlas classes.
pal <- pj$pijuan_colours(dict_dir)

# --- Correlation of the cell-type profiles ---------------------------------------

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
    theme(plot.margin = margin(4, 4, 1, 2))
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
# --- Early pulse against control -------------------------------------------------

# Arrows: which arm a positive or negative value favours.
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
time_strip <- function(...) {
  marquee::element_marquee(
    ...,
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

# Rows of the bulk estimates, one block per time: cell types by their mean
# proportion in the early-pulse arm, the largest at the top.
estimate_rows <- function(estimates) {
  early_mean <- stats::aggregate(
    p_newton ~ time + cell_type,
    estimates[estimates$arm == "early", ],
    mean
  )
  early_mean <- early_mean[
    order(match(early_mean$time, rev(times)), early_mean$p_newton),
  ]
  early_mean$row <- seq_len(nrow(early_mean))
  early_mean
}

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
# Placed in mm on the slot of the panel, c(w, h) in mm.
place_organoid <- function(kind, x_mm, top_mm, height_mm, slot) {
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
