# Shared by the compositors of Figures 3 and 4, of the advanced simulation
# (SI Appendix C) and of the sensitivity analysis (Appendix D): colours, names and
# order of the methods and of the cell types, theme and export. The caller defines
# `out_dir` and `data_dir`.

suppressPackageStartupMessages(library(ggplot2))
source(file.path("article", "scripts", "panel_data.R"))

# --- Vocabulary ----------------------------------------------------------------

# Lineage (the eight broad types) and its colour; the fine types of a lineage
# take shades of the same hue, in the order given here.
lineage_colours <- c(
  `Tumour epithelial` = "#8C2D04",
  `Fibroblast / mural` = "#8A6D00",
  Endothelial = "#B5367A",
  Myeloid = "#6A3D9A",
  B = "#1B7837",
  Plasma = "#5B8C1F",
  `CD4 T` = "#1D4E89",
  `CD8 T / NK` = "#2A87B5"
)
lineage_of <- c(
  Tumour = "Tumour epithelial",
  Fibroblast = "Fibroblast / mural",
  Myofibroblast = "Fibroblast / mural",
  Pericyte = "Fibroblast / mural",
  `Tip-like EC` = "Endothelial",
  `Stalk-like EC` = "Endothelial",
  `SPP1+ macrophage` = "Myeloid",
  `Pro-inflammatory` = "Myeloid",
  cDC = "Myeloid",
  B = "B",
  Plasma = "Plasma",
  `CD4+ T` = "CD4 T",
  `Regulatory T` = "CD4 T",
  `T helper 17` = "CD4 T",
  `CD8+ T` = "CD8 T / NK",
  NK = "CD8 T / NK"
)
lineage_label <- function(type) {
  ifelse(type %in% names(lineage_of), lineage_of[type], type)
}

# Error model of each method, its group label and its hue. The rows of a figure
# follow this order from top to bottom: groups from the most to the least
# structured, then methods by increasing error in Figure 3c. DECALS and lsei have
# the same estimates in Figures 3 and 4, where they share a row.
method_model <- c(
  BayesPrism = "bayes",
  MEAD = "gee",
  DeCovarT = "hvr",
  ReDeconv = "ul",
  `Diagonal likelihood` = "ul",
  `RNA-Sieve` = "ul",
  DICEPro = "semi",
  CIBERSORT = "svr",
  GLS = "wls",
  WLS = "wls",
  DeMixSC = "wls",
  DWLS = "wls",
  RLM = "wls",
  MuSiC = "wls",
  SCDC = "wls",
  NNLS = "ls",
  `lsei, DECALS` = "ls",
  lsei = "ls",
  DECALS = "ls"
)
in_order <- function(methods) {
  stopifnot(methods %in% names(method_model))
  intersect(names(method_model), methods)
}
model_short <- c(
  ls = "least squares",
  wls = "weighted or\ngeneralised\nleast squares",
  svr = "support vectors",
  semi = "semi-supervised",
  ul = "likelihood,\nindependent genes",
  hvr = "likelihood,\nwith covariance",
  gee = "sandwich, GEE",
  bayes = "Bayesian"
)
interval_methods <- in_order(c("DeCovarT", "RNA-Sieve", "MEAD", "BayesPrism"))

# --- Helpers of the data step --------------------------------------------------

# DECALS and lsei solve the same constrained least squares: one row.
one_least_squares_row <- function(est) {
  key <- c("scenario", "sample_id", "cell_type")
  pair <- merge(
    est[est$method == "lsei", c(key, "proportion")],
    est[est$method == "DECALS", c(key, "proportion")],
    by = key
  )
  gap <- max(abs(pair$proportion.x - pair$proportion.y), na.rm = TRUE)
  cat(sprintf("largest |lsei - DECALS| = %.1e\n", gap))
  stopifnot(gap < 1e-2)
  est <- est[est$method != "DECALS", ]
  est$method[est$method == "lsei"] <- "lsei, DECALS"
  stopifnot(all(est$method %in% names(method_model)))
  est
}
# Wilson score interval of a share x / n.
wilson <- function(x, n, level = 0.95) {
  z <- stats::qnorm((1 + level) / 2)
  p <- x / n
  half <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2))
  list(
    lower = (p + z^2 / (2 * n) - half) / (1 + z^2 / n),
    upper = (p + z^2 / (2 * n) + half) / (1 + z^2 / n)
  )
}
# --- House style (as article/scripts/fig02_bivariate_single_cell.R) -----------

colour_ink <- "#1c2b24"
colour_grid <- "#e6e1d8"
colour_context <- "#7a7468"
font_family <- "Noto Sans"
pt <- 6
small <- 5.5
mm_text <- function(size) size / .pt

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
marquee_text <- function(size = pt, ...) {
  marquee::element_marquee(
    family = font_family,
    size = size,
    colour = colour_ink,
    ...
  )
}
save_panel <- function(plot, name, width_mm, height_mm) {
  save_svg_pdf(plot, name, width_mm, height_mm, dir = out_dir)
}
model_colours <- stats::setNames(
  colorspace::qualitative_hcl(length(model_short), "Dark 3"),
  names(model_short)
)
method_colours <- stats::setNames(
  colorspace::darken(model_colours[method_model], 0.15),
  names(method_model)
)
method_label <- function(x) sprintf("{%s %s}", method_colours[x], x)
type_label <- function(x) {
  sprintf("{%s %s}", lineage_colours[lineage_label(x)], x)
}
