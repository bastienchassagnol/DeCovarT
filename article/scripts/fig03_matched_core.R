#!/usr/bin/env Rscript
# Figure 3 of article/main_layout.tex: the matched core in G = 20 genes,
# single-cell law (vignettes/R2-matched-core.qmd). This script draws the
# ggplot2 glyphs only; the workflow, the information cards, the two-axis
# schematic and the layout are drawn by article/scripts/fig03_matched_core.tex.
#
#   gram, sig      design glyphs: Gram cosines of the three mean profiles and
#                  the 20 x 3 mean signature
#   dens_<f>_<n>   per-cell bulk law z ~ N(mu p*, V), V = (1/n) sum_j p_j S_j,
#                  in the plane where the EEV covariances act (two latent
#                  dimensions), at the four corners EEV/VII x n = 100/10,000;
#                  95 % ellipse of V with its two eigen-axes, the contributions
#                  p_j S_j / n (dashed) and the projected type means
#   mag_<f>        the n = 10,000 law magnified 10 times (identical shape:
#                  V scales as 1/n)
#   pan_<f>_<n>    interval forest (DeCovarT) and 50 quantile dots of p_1 hat
#   c_share        share of the information on p from the means and from the
#                  covariances, f* = 0.1
#   d_gain         RMSE(best DeCovarT optimiser) - RMSE(GLS at p*) against the
#                  realised covariance share f_cov
#
# Corners: moderately unbalanced p* = (0.84, 0.08, 0.08), f* = 0.1,
# realisation 1. Data: output/fig07/fig07_benchmark.rds and fig07_rmse.rds
# written by scripts/fig07_matched_core.R (1,000 bulks per scenario).
#
# Build, from the DeCovarT repository root:
#   Rscript --no-save --no-restore article/scripts/fig03_matched_core.R
#   cd article/scripts && latexmk -lualatex -outdir=../figs fig03_matched_core.tex
#   latexmk -c -outdir=../figs fig03_matched_core.tex
#   cd ../figs && pdftocairo -svg fig03_matched_core.pdf fig03_matched_core.svg

library(ggplot2)
source(file.path("scripts", "visualisation", "load_visualisation.R"))

out_dir <- file.path("article", "figs", "fig03_matched_core")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# --- House style (as article/scripts/fig02_bivariate_single_cell.R) -----------

colour_ink <- "#1c2b24"
colour_grid <- "#e6e1d8"
colour_mean <- "#5AAE61" # information from the means (green), as the TikZ cards
colour_cov <- "#B2182B" # information from the covariances (red)
colour_axis1 <- "#1D4E89" # first eigen-direction
colour_axis2 <- "#E69F00" # second eigen-direction
type_greys <- c("Cell type 1" = colour_ink, "Cell type 2" = "grey45", "Cell type 3" = "grey65")
font_family <- "Noto Sans"
pt <- 7

theme_slide <- function(base_size = pt) {
  ggplot2::theme_minimal(base_size = base_size, base_family = font_family) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major = ggplot2::element_line(colour = colour_grid, linewidth = 0.25),
      axis.title = ggplot2::element_text(colour = colour_ink, size = base_size),
      axis.text = ggplot2::element_text(colour = colour_ink, size = base_size),
      strip.text = ggplot2::element_text(
        face = "bold", colour = colour_ink, size = base_size, margin = ggplot2::margin(0, 0, 1, 0)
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

# --- Data ---------------------------------------------------------------------

benchmark <- readRDS(file.path("output", "fig07", "fig07_benchmark.rds"))
rmse_all <- readRDS(file.path("output", "fig07", "fig07_rmse.rds"))
if (nrow(benchmark$config) != 480L || benchmark$meta$n_replicates != 1000L) {
  stop("output/fig07/fig07_benchmark.rds is not the full matched-core run (480 scenarios, 1,000 bulks).")
}
config <- benchmark$config
kappa <- benchmark$meta$kappa

corners <- config |>
  dplyr::filter(
    .data$arm == "single_cell", .data$f_target == 0.1, .data$realisation == 1L,
    .data$proportions == "moderately unbalanced", .data$n_cells %in% c(100, 10000)
  ) |>
  dplyr::mutate(
    family = tolower(.data$cov_family),
    n_tag = paste0("n", .data$n_cells),
    p1_star = vapply(benchmark$theta_true[.data$ID], function(th) th$p[[1L]], numeric(1))
  )
stopifnot(nrow(corners) == 4L)

# Best DeCovarT optimiser: lowest mean RMSE over the four corners.
decovart <- c("Newton-Raphson", "L-BFGS-B", "Firth")
best_table <- rmse_all |>
  dplyr::filter(.data$ID %in% corners$ID, .data$algorithm %in% decovart) |>
  dplyr::summarise(rmse = mean(.data$rmse), .by = "algorithm") |>
  dplyr::arrange(.data$rmse)
best <- best_table$algorithm[[1L]]
cat("Mean RMSE over the four corners:", paste(sprintf("%s %.4f", best_table$algorithm, best_table$rmse), collapse = "; "), "\n")
cat("Best DeCovarT optimiser:", best, "\n")

# --- Design glyphs: Gram cosines and mean signature ----------------------------

mu <- benchmark$theta_true[[corners$ID[[1L]]]]$mu
gram <- crossprod(mu) / sqrt(outer(colSums(mu^2), colSums(mu^2)))
gram_df <- expand.grid(row = 1:3, col = 1:3)
gram_df$cosine <- gram[cbind(gram_df$row, gram_df$col)]
panel_gram <- ggplot(gram_df, aes(col, row, fill = cosine)) +
  geom_tile(colour = "white", linewidth = 0.4) +
  geom_text(
    aes(label = sub("^0", "", sprintf("%.1f", cosine)), colour = cosine > 0.6),
    size = 6 / .pt, family = font_family
  ) +
  colorspace::scale_fill_continuous_sequential(palette = "Blues 3", limits = c(0, 1)) +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = colour_ink)) +
  scale_x_continuous(breaks = 1:3, position = "top", expand = c(0, 0)) +
  scale_y_reverse(breaks = 1:3, expand = c(0, 0)) +
  coord_equal() +
  labs(x = NULL, y = NULL) +
  theme_slide(6) +
  theme(panel.grid.major = element_blank(), axis.text = element_text(size = 6))
save_panel(panel_gram, "gram", 15, 15)

sig <- readRDS(file.path("output", "fig07", "fig07_plot_data.rds"))$mean_signature$data
sig$gene <- factor(sig$gene, unique(sig$gene))
panel_sig <- ggplot(sig, aes(cell_type, gene, fill = value)) +
  geom_raster() +
  colorspace::scale_fill_continuous_sequential(palette = "Blues 2") +
  scale_x_discrete(labels = 1:3, position = "top", expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  labs(x = NULL, y = NULL) +
  theme_slide(6) +
  theme(axis.text.y = element_blank(), panel.grid.major = element_blank(), axis.text.x = element_text(size = 6))
save_panel(panel_sig, "sig", 8, 18)

# --- Densities in the latent plane of the EEV covariances ----------------------

# EEV: S_j = kappa I + D_j with D_j in the span of two anticommuting symmetric
# matrices (scripts/fig07_matched_core.R, build_matched_core_covariances). The
# plane span{u, M2 u}, u an eigenvector of M1, is invariant under both, so each
# S_j keeps its two eigenvalues there and only its orientation changes.
eev <- benchmark$theta_true[[corners$ID[corners$family == "eev"][[1L]]]]
dev <- lapply(1:3, function(j) eev$sigma[, , j] - kappa * diag(nrow(mu)))
frob <- function(a, b) sum(a * b)
m1 <- dev[[1L]] / sqrt(frob(dev[[1L]], dev[[1L]]) / nrow(mu))
m2 <- dev[[2L]] - frob(dev[[2L]], m1) / frob(m1, m1) * m1
m2 <- m2 / sqrt(frob(m2, m2) / nrow(mu))
stopifnot(max(abs(m1 %*% m2 + m2 %*% m1)) < 1e-8) # anticommuting, as assumed
u <- eigen(m1, symmetric = TRUE)$vectors[, 1L]
w <- drop(m2 %*% u)
plane <- cbind(u, w / sqrt(sum(w^2)))

chi2 <- stats::qchisq(0.95, 2)
ellipse <- function(centre, sigma, n_points = 120L) {
  e <- eigen(sigma, symmetric = TRUE)
  a <- seq(0, 2 * pi, length.out = n_points)
  pts <- t(e$vectors %*% (sqrt(chi2 * e$values) * rbind(cos(a), sin(a))))
  data.frame(x = centre[[1L]] + pts[, 1L], y = centre[[2L]] + pts[, 2L])
}

law_2d <- function(id) {
  th <- benchmark$theta_true[[id]]
  n <- th$n_cells
  contrib <- lapply(1:3, function(j) th$p[[j]] * crossprod(plane, th$sigma[, , j] %*% plane) / n)
  v <- Reduce(`+`, contrib)
  centre <- drop(crossprod(plane, th$mu %*% th$p))
  list(n = n, v = v, contrib = contrib, centre = centre, means = t(crossprod(plane, th$mu)))
}

laws <- lapply(stats::setNames(corners$ID, paste(corners$family, corners$n_tag, sep = "_")), law_2d)
half_width <- 14 # common scale of the four glyphs, per-cell expression units

plot_law <- function(law, half, labels = TRUE) {
  e <- eigen(law$v, symmetric = TRUE)
  isotropic <- abs(diff(e$values)) < 1e-6 * e$values[[1L]]
  if (isotropic) e$vectors <- diag(2L) # VII: any pair of axes; draw them along x and y
  axes <- data.frame(
    k = c("1", "2"),
    xend = law$centre[[1L]] + sqrt(chi2 * e$values) * e$vectors[1L, ],
    yend = law$centre[[2L]] + sqrt(chi2 * e$values) * e$vectors[2L, ]
  )
  lab <- if (isotropic) {
    sprintf("sqrt(lambda*chi[2]^2*(0.05))==%.2g", sqrt(chi2 * e$values[[1L]]))
  } else {
    sprintf("sqrt(lambda[%d]*chi[2]^2*(0.05))==%.2g", 1:2, sqrt(chi2 * e$values))
  }
  vol <- sprintf("volume~group('|', V, '|')^{1/2}==%.2g", sqrt(det(law$v)))
  contrib <- do.call(rbind, lapply(1:3, function(j) {
    cbind(ellipse(law$centre, law$contrib[[j]]), cell_type = paste("Cell type", j))
  }))
  means <- data.frame(x = law$means[, 1L], y = law$means[, 2L], cell_type = paste("Cell type", 1:3))
  grid_x <- seq(law$centre[[1L]] - half, law$centre[[1L]] + half, length.out = 140L)
  grid_y <- seq(law$centre[[2L]] - half, law$centre[[2L]] + half, length.out = 140L)
  dens <- expand.grid(x = grid_x, y = grid_y)
  dens$density <- .dmvnorm_rows(as.matrix(dens), law$centre, law$v)
  p <- ggplot() +
    geom_raster(data = dens, aes(x, y, fill = density), interpolate = TRUE) +
    geom_path(data = contrib, aes(x, y, group = cell_type, colour = cell_type), linetype = "22", linewidth = 0.3) +
    geom_path(data = ellipse(law$centre, law$v), aes(x, y), colour = colour_ink, linewidth = 0.45) +
    geom_segment(
      data = axes, aes(x = law$centre[[1L]], y = law$centre[[2L]], xend = xend, yend = yend, colour = k),
      linewidth = 0.6, arrow = grid::arrow(length = unit(0.9, "mm"), type = "closed")
    ) +
    geom_point(data = means, aes(x, y, shape = cell_type, colour = cell_type), size = 1.1) +
    annotate("point", x = law$centre[[1L]], y = law$centre[[2L]], shape = 3, size = 1.2, colour = colour_ink) +
    colorspace::scale_fill_continuous_sequential(palette = "Grays", rev = TRUE, begin = 0, end = 0.35) +
    scale_colour_manual(values = c(type_greys, "1" = colour_axis1, "2" = colour_axis2)) +
    scale_shape_manual(values = c("Cell type 1" = 16, "Cell type 2" = 17, "Cell type 3" = 15)) +
    coord_equal(
      xlim = law$centre[[1L]] + c(-half, half), ylim = law$centre[[2L]] + c(-half, half), expand = FALSE
    ) +
    theme_void() +
    theme(legend.position = "none", plot.margin = margin(0, 0, 0, 0))
  if (labels) {
    p <- p +
      annotate(
        "text", x = law$centre[[1L]] - 0.97 * half, y = law$centre[[2L]] + c(0.86, 0.66)[seq_along(lab)] * half,
        label = lab, parse = TRUE, hjust = 0, size = 5.5 / .pt, family = font_family,
        colour = c(colour_axis1, colour_axis2)[seq_along(lab)]
      ) +
      annotate(
        "text", x = law$centre[[1L]] - 0.97 * half, y = law$centre[[2L]] - 0.86 * half,
        label = vol, parse = TRUE, hjust = 0, size = 5.5 / .pt, family = font_family, colour = colour_ink
      )
  }
  p
}

for (key in names(laws)) {
  law <- laws[[key]]
  # labels on the glyph only when the ellipse is large enough to carry them;
  # the n = 10,000 values are printed in the magnified inset instead
  save_panel(plot_law(law, half_width, labels = law$n == 100), paste0("dens_", key), 36, 36)
  if (law$n == 10000) {
    save_panel(plot_law(law, half_width / 10, labels = FALSE), paste0("mag_", sub("_n10000", "", key)), 24, 24)
  }
}

# --- Forest + quantile dots per corner -----------------------------------------

method_short <- c(
  "Newton-Raphson" = "NR", "L-BFGS-B" = "L-BFGS-B", "Firth" = "Firth",
  "lsei" = "lsei", "GLS (oracle)" = "GLS at p*", "CIBERSORT" = "CIBERSORT",
  "MuSiC" = "MuSiC", "RNA-Sieve" = "RNA-Sieve"
)
dot_methods <- c("lsei", "GLS (oracle)", "CIBERSORT", "MuSiC", "RNA-Sieve", best)
forest_rows <- tibble::tribble(
  ~algorithm, ~ci_method, ~ci_name,
  "Newton-Raphson", "profile", "LR inversion",
  "Newton-Raphson", "wald", "Wald",
  "Newton-Raphson", "ilr", "ILR",
  "L-BFGS-B", "wald", "Wald",
  "L-BFGS-B", "ilr", "ILR"
)
forest_rows$colour <- unname(.ci_palette[ifelse(
  forest_rows$ci_method == "profile", "LR inversion, known scales", .ci_labels[forest_rows$ci_method]
)])
forest_rows$label <- sprintf(
  "{%s %s} · {%s %s}", forest_rows$colour, forest_rows$ci_name,
  .base_method_palette[forest_rows$algorithm], method_short[forest_rows$algorithm]
)
stopifnot(!anyNA(forest_rows$colour), all(dot_methods %in% names(.base_method_palette)))
method_label <- function(short) {
  sprintf("{%s %s}", .base_method_palette[names(method_short)[match(short, method_short)]], short)
}
x_range <- c(-0.25, 1.25)
simplex_band <- function() {
  list(
    annotate("rect", xmin = -Inf, xmax = 0, ymin = -Inf, ymax = Inf, fill = "grey93"),
    annotate("rect", xmin = 1, xmax = Inf, ymin = -Inf, ymax = Inf, fill = "grey93")
  )
}
marquee_axis <- marquee::element_marquee(
  family = font_family, size = 6, colour = colour_ink, margin = margin(0, 0.8, 0, 0, "mm")
)

opt <- benchmark$optimisation
opt <- opt[opt$ID %in% corners$ID & opt$algorithm %in% dot_methods, c("ID", "algorithm", "celltype_1")]
intervals <- benchmark$intervals[
  benchmark$intervals$ID %in% corners$ID & benchmark$intervals$parameter == "celltype_1",
] |>
  dplyr::inner_join(forest_rows, by = c("algorithm", "ci_method"))
cut_arrow <- grid::arrow(length = unit(0.9, "mm"), type = "closed")

for (k in seq_len(nrow(corners))) {
  id <- corners$ID[[k]]
  p1_star <- corners$p1_star[[k]]
  ci <- intervals[intervals$ID == id, ]
  stopifnot(nrow(ci) == nrow(forest_rows))
  ci$label <- factor(ci$label, rev(forest_rows$label))
  ci$bias <- ci$mean_estimate - ci$mean_truth
  ci$lo <- pmax(ci$mean_lower, x_range[[1L]])
  ci$hi <- pmin(ci$mean_upper, x_range[[2L]])
  forest <- ggplot(ci, aes(y = label, colour = colour)) +
    simplex_band() +
    geom_vline(xintercept = p1_star, linetype = "22", linewidth = 0.3, colour = colour_ink) +
    geom_segment(aes(x = lo, xend = hi, yend = label), linewidth = 0.6) +
    geom_segment(
      data = ci[ci$mean_lower < x_range[[1L]], ],
      aes(x = mean_estimate, xend = lo, yend = label), linewidth = 0.6, arrow = cut_arrow
    ) +
    geom_segment(
      data = ci[ci$mean_upper > x_range[[2L]], ],
      aes(x = mean_estimate, xend = hi, yend = label), linewidth = 0.6, arrow = cut_arrow
    ) +
    geom_point(aes(x = mean_estimate), size = 0.9) +
    geom_text(
      aes(x = x_range[[2L]], label = sprintf("%+.3f", bias)),
      hjust = -0.15, size = 6 / .pt, family = font_family, colour = colour_ink
    ) +
    annotate(
      "text", x = x_range[[2L]], y = Inf, label = "bias", hjust = -0.6, vjust = -0.3,
      size = 6 / .pt, family = font_family, colour = colour_ink, fontface = "italic"
    ) +
    scale_colour_identity() +
    scale_x_continuous(expand = c(0, 0)) +
    scale_y_discrete(expand = expansion(add = c(0.6, 1.1))) +
    coord_cartesian(xlim = x_range, clip = "off") +
    labs(x = NULL, y = NULL) +
    theme_slide(6) +
    theme(axis.text.x = element_blank(), panel.grid.major = element_blank(), axis.text.y = marquee_axis)
  est <- opt[opt$ID == id, ]
  est$method <- factor(method_short[est$algorithm], rev(method_short[dot_methods]))
  dots <- ggplot(est, aes(celltype_1, method, fill = algorithm, colour = algorithm)) +
    simplex_band() +
    geom_vline(xintercept = p1_star, linetype = "22", linewidth = 0.3, colour = colour_ink) +
    ggdist::stat_dots(
      quantiles = 50L, side = "top", scale = 0.95, linewidth = 0,
      binwidth = unit(1.0, "mm"), overflow = "compress"
    ) +
    scale_fill_manual(values = .base_method_palette) +
    scale_colour_manual(values = .base_method_palette) +
    scale_x_continuous(breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1")) +
    scale_y_discrete(labels = method_label) +
    coord_cartesian(xlim = x_range, expand = FALSE) +
    labs(x = expression(hat(p)[1]), y = NULL) +
    theme_slide(6) +
    theme(
      panel.grid.major.y = element_blank(), axis.text.y = marquee_axis,
      axis.title.x = element_text(size = 6, margin = margin(0, 0, 0, 0))
    )
  no_fill <- theme(plot.background = element_rect(fill = NA, colour = NA))
  panel <- patchwork::wrap_plots(forest, dots, ncol = 1L, heights = c(1, 1.15)) +
    patchwork::plot_annotation(theme = no_fill) &
    theme(plot.margin = margin(1.6, 7, 0.3, 0.3, "mm"))
  save_panel(panel, paste0("pan_", corners$family[[k]], "_", corners$n_tag[[k]]), 62, 46)
}

# --- c: share of the information from the means and the covariances -----------

share <- config |>
  dplyr::filter(.data$arm == "single_cell", .data$f_target == 0.1) |>
  dplyr::summarise(f_cov = mean(.data$f_cov), .by = c("cov_family", "n_cells", "proportions")) |>
  dplyr::mutate(
    n = factor(scales::label_comma()(.data$n_cells), c("100", "1,000", "10,000")),
    composition = factor(.data$proportions, c("balanced", "moderately unbalanced", "highly unbalanced"))
  )
share_long <- rbind(
  transform(share, source = "covariances", value = f_cov),
  transform(share, source = "means", value = 1 - f_cov)
)
share_long$source <- factor(share_long$source, c("means", "covariances"))
# direct labels of the two sources in the first bar of the first facet
first <- share[share$cov_family == "EEV" & share$composition == "balanced" & share$n == "100", ]
share_keys <- data.frame(
  cov_family = "EEV", composition = factor("balanced", levels(share$composition)), n = first$n,
  y = (1 - first$f_cov) / 2, label = "means"
)
share$lab <- scales::label_percent(accuracy = 1)(share$f_cov)
is_first <- share$cov_family == "EEV" & share$composition == "balanced" & share$n == "100"
share$lab[is_first] <- paste0("cov.\n", share$lab[is_first])
panel_c <- ggplot(share_long, aes(n, value, fill = source)) +
  geom_col(width = 0.86, position = position_stack(reverse = TRUE)) +
  # covariance share printed inside the red segment, or just under it when thin
  geom_text(
    data = share, aes(
      n, ifelse(f_cov >= 0.12, 1 - f_cov / 2, 1 - f_cov),
      label = lab, lineheight = 0.9, vjust = ifelse(f_cov >= 0.12, 0.5, 1.4),
      colour = f_cov >= 0.12
    ),
    inherit.aes = FALSE, size = 6 / .pt, family = font_family
  ) +
  geom_text(
    data = share_keys, aes(n, y, label = label), inherit.aes = FALSE,
    size = 6 / .pt, family = font_family, colour = "white", vjust = 0.5
  ) +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = colour_ink)) +
  facet_grid(cov_family ~ composition, labeller = labeller(composition = function(x) sub(" unbalanced", "\nunbalanced", x))) +
  scale_fill_manual(values = c(means = colour_mean, covariances = colour_cov)) +
  scale_y_continuous(labels = scales::label_percent(), breaks = c(0, 0.5, 1), expand = c(0, 0)) +
  coord_cartesian(ylim = c(0, 1), clip = "off") +
  labs(x = "cells per bulk n", y = "share of the information on p") +
  theme_slide() +
  theme(panel.grid.major.x = element_blank(), panel.spacing.x = unit(2.5, "mm"), panel.spacing.y = unit(4, "mm"))
save_panel(panel_c, "c_share", 96, 62)

# --- d: gain of the best optimiser over GLS frozen at p* -----------------------

gain <- rmse_all |>
  dplyr::filter(.data$arm == "single_cell", .data$algorithm == best) |>
  dplyr::mutate(
    n = factor(scales::label_comma()(.data$n_cells), c("100", "1,000", "10,000")),
    composition = factor(.data$proportions, c("balanced", "moderately unbalanced", "highly unbalanced"))
  )
n_colours <- stats::setNames(colorspace::sequential_hcl(4, "Blues 3")[1:3], c("100", "1,000", "10,000"))
gain_ends <- gain |>
  dplyr::summarise(f_cov = max(.data$f_cov), delta = stats::median(.data$delta[.data$f_cov == max(.data$f_cov)]), .by = c("cov_family", "n"))
panel_d <- ggplot(gain, aes(f_cov, delta, colour = n)) +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = colour_ink) +
  geom_line(aes(group = interaction(realisation, proportions, n)), linewidth = 0.25, alpha = 0.5) +
  geom_linerange(aes(ymin = delta - 1.96 * delta_mcse, ymax = delta + 1.96 * delta_mcse), linewidth = 0.3) +
  geom_point(aes(shape = composition), size = 0.9) +
  facet_wrap(~cov_family, nrow = 1L) +
  scale_colour_manual(values = n_colours) +
  scale_shape_manual(values = c("balanced" = 16, "moderately unbalanced" = 17, "highly unbalanced" = 15)) +
  scale_x_continuous(labels = scales::label_percent(), breaks = c(0, 0.25, 0.5, 0.75)) +
  labs(
    x = expression("realised covariance share " * f[cov]),
    y = sprintf("RMSE(%s) − RMSE(GLS at p*)", method_short[[best]]),
    colour = "n", shape = NULL
  ) +
  guides(colour = guide_legend(order = 1L), shape = guide_legend(order = 2L)) +
  theme_slide() +
  theme(
    legend.position = "bottom", legend.box = "horizontal", legend.margin = margin(0, 0, 0, 0),
    legend.text = element_text(size = 6), legend.title = element_text(size = 6),
    legend.key.width = unit(2, "mm"), legend.spacing.x = unit(0.5, "mm"), panel.spacing = unit(3, "mm")
  )
save_panel(panel_d, "d_gain", 104, 62)

# --- Checks against vignettes/R2-matched-core.qmd ------------------------------

fcov_eev <- share |>
  dplyr::filter(.data$cov_family == "EEV", .data$proportions == "balanced") |>
  dplyr::arrange(.data$n_cells)
cat("f_cov, EEV balanced, f* = 0.1, n = 100 / 1,000 / 10,000:", sprintf("%.3f", fcov_eev$f_cov), "(R2: 0.526 / 0.100 / 0.011)\n")
nr_gain <- rmse_all |>
  dplyr::filter(
    .data$arm == "single_cell", .data$algorithm == "Newton-Raphson", .data$cov_family == "EEV",
    .data$f_target == 0.1, .data$n_cells == 100
  ) |>
  dplyr::summarise(delta = mean(.data$delta), .by = "proportions")
cat("NR - GLS(oracle), EEV, n = 100, f* = 0.1:", paste(sprintf("%s %.3f", nr_gain$proportions, nr_gain$delta), collapse = "; "), "(R2: -0.045 / -0.107 / -0.134)\n")
prof <- intervals[intervals$ci_method == "profile", c("ID", "coverage")]
cat("NR LR-inversion coverage at the corners:", paste(sprintf("%s %.2f", prof$ID, prof$coverage), collapse = "; "), "\n")
mod <- nr_gain$delta[nr_gain$proportions == "moderately unbalanced"]
if (abs(mod - (-0.107)) > 0.005) stop("NR gain at EEV / moderately unbalanced / n = 100 is ", round(mod, 3), ", not -0.107 as in R2.")
