#!/usr/bin/env Rscript
# Appendix figure of the advanced simulation (companion of
# C_advanced_simulation):
#
#   a  separability per contrast, not globally. Left: the MclustDR plane of
#      the anchor scenario (EEV, rho_12 = 0.90, G = 80) with the quadratic
#      discriminant boundary of the compared pair (or lineages) fitted in
#      that plane. Right: Bayes misclassification rate of the compared
#      pair from the true G-dimensional densities (Monte Carlo), and the
#      MixSim overlap of the two Gaussians (children) or of moment-matched
#      Gaussians (lineages), against G and rho_12.
#   b  matching the theory: observed RMSE gain GLS / DeCovarT on the two child
#      contrasts against the Cramer-Rao gain, EEV (and the matched EEE control,
#      grey crosses), rho_12 = 0.90. Also prints the DECALS / DWLS RMSE ratio
#      (DECALS is shown only here, in the text).
#
# Needs output/C_advanced_simulation/C_advanced_simulation_panel_data.rds (article/scripts/C_advanced_simulation.R)
# and output/C_advanced_simulation/C_advanced_simulation_benchmark.rds (theta of the six G x rho designs).
#
# Build, from the DeCovarT repository root:
#   Rscript --no-save --no-restore article/scripts/C_advanced_simulation_appendix.R
#   cd article/scripts && latexmk -lualatex -outdir=../figs C_advanced_simulation_appendix.tex
#   latexmk -c -outdir=../figs C_advanced_simulation_appendix.tex

suppressMessages({
  library(ggplot2)
  library(DeCovarT)
})
source(file.path("scripts", "C_advanced_simulation.R")) # C_* constants only

out_dir <- file.path("article", "figs", "C_advanced_simulation_appendix")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
colour_ink <- "#1c2b24"
colour_grid <- "#e6e1d8"
font_family <- "Noto Sans"
theme_slide <- function(base_size = 7) {
  theme_minimal(base_size = base_size, base_family = font_family) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(colour = colour_grid, linewidth = 0.25),
      axis.text = element_text(colour = colour_ink),
      axis.title = element_text(colour = colour_ink),
      strip.text = element_text(face = "bold", colour = colour_ink),
      plot.background = element_rect(fill = NA, colour = NA)
    )
}
save_panel <- function(plot, name, width_mm, height_mm) {
  svg <- file.path(out_dir, paste0("panel_", name, ".svg"))
  pdf <- sub("\\.svg$", ".pdf", svg)
  ggsave(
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
  if (status != 0L || !file.exists(pdf)) stop("Inkscape failed on ", svg)
}

d <- readRDS(file.path(
  "output",
  "C_advanced_simulation",
  "C_advanced_simulation_panel_data.rds"
))
contrast_lab <- c(
  b3 = "parents (lineage A vs B)",
  b2 = "CT3 vs CT4",
  b1 = "CT1 vs CT2"
)
sides <- list(
  b3 = list(A = c(1, 2), B = c(3, 4)),
  b2 = list(A = 3, B = 4),
  b1 = list(A = 1, B = 2)
)
type_colours <- c(A = "#D55E00", B = "#497DAD", other = "#C9C9C9")

# --- a, left: QDA boundary in the MclustDR plane --------------------------------

grid_pts <- expand.grid(
  dim_1 = seq(
    min(d$projection$dim_1),
    max(d$projection$dim_1),
    length.out = 200
  ),
  dim_2 = seq(
    min(d$projection$dim_2),
    max(d$projection$dim_2),
    length.out = 200
  )
)
proj <- list()
bound <- list()
for (k in names(sides)) {
  pr <- d$projection
  idx <- as.integer(sub("CT", "", pr$cell_type))
  pr$side <- ifelse(
    idx %in% sides[[k]]$A,
    "A",
    ifelse(idx %in% sides[[k]]$B, "B", "other")
  )
  fit <- MASS::qda(side ~ dim_1 + dim_2, data = pr[pr$side != "other", ])
  post <- stats::predict(fit, grid_pts)$posterior[, "A"]
  proj[[k]] <- dplyr::mutate(pr, contrast = contrast_lab[[k]])
  bound[[k]] <- dplyr::mutate(
    grid_pts,
    post = post,
    contrast = contrast_lab[[k]]
  )
}
proj <- dplyr::bind_rows(proj)
bound <- dplyr::bind_rows(bound)
proj$contrast <- factor(proj$contrast, contrast_lab)
bound$contrast <- factor(bound$contrast, contrast_lab)
panel_a1 <- ggplot(proj[order(proj$side != "other"), ], aes(dim_1, dim_2)) +
  geom_point(aes(colour = side), size = 0.25, alpha = 0.5, stroke = 0) +
  geom_contour(
    data = bound,
    aes(z = post),
    breaks = 0.5,
    colour = colour_ink,
    linewidth = 0.5
  ) +
  scale_colour_manual(values = type_colours) +
  facet_wrap(~contrast, nrow = 1) +
  labs(x = "MclustDR direction 1", y = "direction 2") +
  theme_slide() +
  theme(legend.position = "none", axis.text = element_blank())
save_panel(panel_a1, "a_qda", 120, 46)

# --- a, right: Bayes error and overlap by G and rho --------------------------------

b <- readRDS(file.path(
  "output",
  "C_advanced_simulation",
  "C_advanced_simulation_benchmark.rds"
))
cfg <- b$config
designs <- cfg[
  cfg$cov_family == "EEV" & cfg$composition == "C1" & cfg$n_cells == 1000L,
  c("ID", "n_genes", "rho")
]
log_mix <- function(x, w, mu, sigma) {
  # log of sum_j w_j N(x; mu_j, sigma_j), rows of x
  comps <- vapply(
    seq_along(w),
    function(j) {
      log(w[[j]]) + mvtnorm::dmvnorm(x, mu[, j], sigma[,, j], log = TRUE)
    },
    numeric(nrow(x))
  )
  if (is.null(dim(comps))) {
    comps <- matrix(comps, nrow = 1L)
  }
  m <- apply(comps, 1L, max)
  m + log(rowSums(exp(comps - m)))
}
draw_mix <- function(n, w, mu, sigma) {
  j <- sample.int(length(w), n, replace = TRUE, prob = w)
  x <- matrix(0, n, nrow(mu))
  for (k in unique(j)) {
    x[j == k, ] <- MASS::mvrnorm(sum(j == k), mu[, k], sigma[,, k])
  }
  x
}
sep <- list()
for (i in seq_len(nrow(designs))) {
  th <- b$theta_true[[designs$ID[[i]]]]
  for (k in names(sides)) {
    a_idx <- sides[[k]]$A
    b_idx <- sides[[k]]$B
    wa <- rep(1 / length(a_idx), length(a_idx))
    wb <- rep(1 / length(b_idx), length(b_idx))
    ma <- th$mu[, a_idx, drop = FALSE]
    sa <- th$sigma[,, a_idx, drop = FALSE]
    mb <- th$mu[, b_idx, drop = FALSE]
    sb <- th$sigma[,, b_idx, drop = FALSE]
    err <- withr::with_seed(20261211L + i, {
      xa <- draw_mix(20000L, wa, ma, sa)
      xb <- draw_mix(20000L, wb, mb, sb)
      0.5 *
        (mean(log_mix(xa, wb, mb, sb) > log_mix(xa, wa, ma, sa)) +
          mean(log_mix(xb, wa, ma, sa) > log_mix(xb, wb, mb, sb)))
    })
    # moment-matched Gaussian of each side (exact for one type)
    mm <- function(w, mu, sigma) {
      m <- drop(mu %*% w)
      s <- Reduce(
        `+`,
        lapply(seq_along(w), function(j) {
          w[[j]] * (sigma[,, j] + tcrossprod(mu[, j] - m))
        })
      )
      list(m = m, s = s)
    }
    ga <- mm(wa, ma, sa)
    gb <- mm(wb, mb, sb)
    ov <- overlap_gaussian_mc(
      list(
        p = c(0.5, 0.5),
        mu = cbind(ga$m, gb$m),
        sigma = array(c(ga$s, gb$s), c(nrow(ga$s), ncol(ga$s), 2L))
      ),
      n_mc = 10000L,
      seed = 20261211L
    )$BarOmega
    sep[[length(sep) + 1L]] <- tibble::tibble(
      G = designs$n_genes[[i]],
      rho = designs$rho[[i]],
      contrast = contrast_lab[[k]],
      bayes = err,
      overlap = ov
    )
  }
}
rm(b)
sep <- dplyr::bind_rows(sep)
sep$contrast <- factor(sep$contrast, contrast_lab)
print(sep, n = Inf)
# self-check: for two equal-weight Gaussians the Bayes error is half the overlap
child <- sep[sep$contrast != contrast_lab[["b3"]], ]
stopifnot(max(abs(child$bayes - child$overlap / 2)) < 0.01)
# Most entries are zero (every pair is separable in G dimensions), so a table
# reads better than a plot. A Monte Carlo zero means below the resolution of
# 2 x 20,000 draws (Bayes) or 10,000 draws (overlap): printed as "< 1e-4".
fmt_sep <- function(x) ifelse(x < 1e-4, "$<10^{-4}$", sprintf("%.4f", x))
sep <- sep[order(sep$rho, sep$G), ]
rows <- lapply(
  split(sep, list(sep$rho, sep$G), drop = TRUE, lex.order = TRUE),
  function(s) {
    s <- s[match(contrast_lab, s$contrast), ]
    paste0(
      sprintf("%.2f & %d & ", s$rho[[1L]], s$G[[1L]]),
      paste(
        sprintf("%s & %s", fmt_sep(s$bayes), fmt_sep(s$overlap)),
        collapse = " & "
      ),
      " \\\\"
    )
  }
)
writeLines(
  c(
    "% Written by article/scripts/C_advanced_simulation_appendix.R; do not edit.",
    "\\begin{tabular}{rr cc cc cc}",
    "\\toprule",
    sprintf(
      "& & \\multicolumn{2}{c}{%s} & \\multicolumn{2}{c}{%s} & \\multicolumn{2}{c}{%s} \\\\",
      contrast_lab[[1L]],
      contrast_lab[[2L]],
      contrast_lab[[3L]]
    ),
    "\\cmidrule(lr){3-4}\\cmidrule(lr){5-6}\\cmidrule(lr){7-8}",
    "$\\varrho_{12}$ & $G$ & Bayes & overlap$^{*}$ & Bayes & overlap & Bayes & overlap \\\\",
    "\\midrule",
    unlist(rows),
    "\\bottomrule",
    "\\end{tabular}"
  ),
  file.path(out_dir, "table_a_separability.tex")
)

# --- b: observed against Cramer-Rao gain (moved from C_advanced_simulation) -----------------

gain <- d$rmse[
  d$rmse$algorithm == "DeCovarT (L-BFGS-B)" &
    d$rmse$target %in% c("CT1 - CT2", "CT3 - CT4"),
]
gain$observed <- gain$rmse_ref / gain$rmse
gain$predicted <- ifelse(gain$target == "CT1 - CT2", gain$gain_b1, gain$gain_b2)
gain$predicted[gain$cov_family == "EEE"] <- 1
gain$contrast <- factor(
  gain$target,
  c("CT1 - CT2", "CT3 - CT4"),
  c("CT1−CT2", "CT3−CT4")
)
eev_gain <- gain[gain$cov_family == "EEV", ]
spearman <- stats::cor(
  eev_gain$observed,
  eev_gain$predicted,
  method = "spearman"
)
cat(sprintf(
  "b: Spearman %.3f over %d EEV points (rho = 0.90); EEE observed gain in [%.4f, %.4f]\n",
  spearman,
  nrow(eev_gain),
  min(gain$observed[gain$cov_family == "EEE"]),
  max(gain$observed[gain$cov_family == "EEE"])
))
lim_g <- c(0.95, max(c(eev_gain$observed, eev_gain$predicted)) * 1.05)
panel_b <- ggplot(eev_gain, aes(predicted, observed)) +
  geom_abline(
    slope = 1,
    intercept = 0,
    colour = colour_ink,
    linewidth = 0.35,
    linetype = "22"
  ) +
  annotate(
    "text",
    x = 3.1,
    y = 3.35,
    label = "perfect agreement",
    angle = 38,
    size = 6 / .pt,
    family = font_family,
    colour = colour_ink
  ) +
  geom_line(
    aes(group = interaction(contrast, composition, n_cells)),
    colour = "grey70",
    linewidth = 0.3,
    arrow = grid::arrow(length = unit(0.9, "mm"), type = "closed")
  ) +
  geom_point(
    data = gain[gain$cov_family == "EEE", ],
    colour = "grey60",
    shape = 4,
    size = 1,
    stroke = 0.4
  ) +
  geom_point(
    aes(shape = contrast, fill = factor(n_genes)),
    size = 1.6,
    stroke = 0.3,
    colour = "white"
  ) +
  scale_fill_manual(
    "G",
    values = colorspace::sequential_hcl(4, "Purples 3")[3:1]
  ) +
  scale_shape_manual(NULL, values = c(21, 24)) +
  scale_x_log10(limits = lim_g, breaks = c(1, 1.5, 2, 3)) +
  scale_y_log10(limits = lim_g, breaks = c(1, 1.5, 2, 3)) +
  coord_equal() +
  labs(
    x = "Cramér–Rao gain (predicted)",
    y = "RMSE of GLS / RMSE of DeCovarT",
    caption = sprintf("Spearman correlation %.3f", spearman)
  ) + # other keys in the LaTeX caption
  theme_slide() +
  theme(
    legend.position = "right",
    legend.key.size = unit(3, "mm"),
    plot.caption = element_text(size = 6, colour = colour_ink)
  ) +
  guides(
    fill = guide_legend(override.aes = list(shape = 21, size = 2)),
    shape = guide_legend(override.aes = list(fill = "grey40", size = 2))
  )
save_panel(panel_b, "b_gain", 110, 60)

# DECALS against DWLS (DECALS is left out of C_advanced_simulation)
dd <- d$rmse[
  d$rmse$cov_family == "EEV" & d$rmse$algorithm %in% c("DECALS", "DWLS"),
  c("ID", "target", "algorithm", "rmse")
] |>
  tidyr::pivot_wider(names_from = "algorithm", values_from = "rmse")
cat(sprintf(
  "DECALS / DWLS RMSE over %d (scenario, contrast) pairs: [%.6f, %.6f]; max |diff| %.2e\n",
  nrow(dd),
  min(dd$DECALS / dd$DWLS),
  max(dd$DECALS / dd$DWLS),
  max(abs(dd$DECALS - dd$DWLS))
))
cat("Appendix glyphs written to", out_dir, "\n")
