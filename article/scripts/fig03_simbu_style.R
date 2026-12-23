# Shared by the compositors of Figure 3 and of its supplementary figure
# (article/scripts/fig03_simbu_pseudobulk.R, article/scripts/D_simbu_sensitivity.R):
# options, colours and names of the methods and of the cell types, theme and
# export. The caller defines `out_dir` and `data_dir`.

suppressPackageStartupMessages(library(ggplot2))

arg_value <- function(name, default) {
  hit <- grep(paste0("^", name, "="), commandArgs(TRUE), value = TRUE)
  if (length(hit)) {
    strsplit(sub("^[^=]*=", "", hit[[1L]]), ",")[[1L]]
  } else {
    default
  }
}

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

# Error model of each method, its group label and its hue, as in Figure 4j.
method_model <- c(
  NNLS = "ls",
  `lsei, DECALS` = "ls",
  CIBERSORT = "svr",
  SCDC = "wls",
  MuSiC = "wls",
  RLM = "wls",
  DWLS = "wls",
  DeMixSC = "wls",
  WLS = "wls",
  GLS = "wls",
  DICEPro = "semi",
  `RNA-Sieve` = "ul",
  ReDeconv = "ul",
  `Diagonal likelihood` = "ul",
  DeCovarT = "hvr",
  MEAD = "gee",
  BayesPrism = "bayes"
)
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
interval_methods <- c("DeCovarT", "RNA-Sieve", "MEAD", "BayesPrism")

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
write_table <- function(x, name) {
  utils::write.csv(
    x,
    file.path(data_dir, paste0(name, ".csv")),
    row.names = FALSE,
    fileEncoding = "UTF-8"
  )
}
read_table <- function(name) {
  utils::read.csv(
    file.path(data_dir, paste0(name, ".csv")),
    check.names = FALSE,
    fileEncoding = "UTF-8"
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
  status <- system2(
    Sys.which("inkscape"),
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
