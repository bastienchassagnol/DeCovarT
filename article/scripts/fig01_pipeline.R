#!/usr/bin/env Rscript
# Figure 1 of article/main_layout.tex: the DeCovarT pipeline, drawn for any
# deconvolution study that compares conditions. This script draws the ggplot2
# glyphs only; the layout, the banners, the gating schematic, the cards and
# the graphical model are drawn by article/scripts/fig01_pipeline.tex.
#
# Every glyph is symbolic: seeded toy data, no axis values, nothing read from
# a study. Cell types are the illustrative CT1-CT3 (CT4 only where a type is
# removed or absent).
#
#   a2  omnibus test per gene  two genes (g3 dropped, g4 kept), with the split
#                              of the sum of squares (SS_B, SS_W)
#   c1  bulk log-likelihood    summed profile log-likelihood against lambda
#   c2  RMSE                   pooled over types, against lambda
#   c3  effective rank         mean over types, exact for three toy R_j
#   c4-c6 shrunk R             correlation tiles at lambda 0, 1 and 0.5
#   c7  profile likelihood     pseudo-bulk ellipse before and after the
#                              closed-form scales c_hat and phi_hat
#   e1  omnibus test           compositions of control and treatment
#   e2  contrasts              log-ratio per type with an interval
#   e4  presence of a type     two strata of the tetrahedron (J = 4) and the
#                              null mixture of each, after
#                              scripts/theory_illustrations/fig_01_2_simplex_boundary.R
#
# Build, from the DeCovarT repository root:
#   Rscript --no-save --no-restore article/scripts/fig01_pipeline.R
#   cd article/scripts && latexmk -lualatex -outdir=../figs fig01_pipeline.tex
#   latexmk -c -outdir=../figs fig01_pipeline.tex
#   cd ../figs && pdftocairo -svg fig01_pipeline.pdf fig01_pipeline.svg
#
# Outputs: article/figs/fig01_pipeline/panel_*.{svg,pdf} (svglite, then
# Inkscape for the PDF that LuaLaTeX includes). Each glyph is written at the
# size of its slot in the .tex, in mm, so the type stays 7 pt on the A4 page.

library(ggplot2)

out_dir <- file.path("article", "figs", "fig01_pipeline")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# --- House style -----------------------------------------------------------

colour_series <- "#1d4e89"
colour_mark <- "#c45c26"
colour_ink <- "#1c2b24"
colour_grid <- "#e6e1d8"
colour_bar <- "#d9d3c7"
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
        colour = "#0e4d3a",
        size = base_size,
        margin = ggplot2::margin(0, 0, 1, 0)
      ),
      legend.position = "none",
      plot.margin = ggplot2::margin(1, 1, 1, 1),
      plot.background = ggplot2::element_rect(fill = NA, colour = NA),
      panel.background = ggplot2::element_rect(fill = NA, colour = NA)
    )
}
mm_text <- pt / ggplot2::.pt # geom_text size giving 7 pt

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

# Illustrative cell types; CT4 appears only where a type is removed or absent.
ct_colours <- c(
  CT1 = "#9183E6",
  CT2 = "#00AD9A",
  CT3 = "#909800",
  CT4 = colour_mark
)
# The three shrinkage intensities highlighted in panel b.
lambda_colours <- c(`0` = "#0072B2", `0.5` = "#D55E00", `1` = "#CC79A7")

# --- a2: omnibus test per gene (one-way ANOVA drawn), genes g3 and g4 ---------
# g3: close type means and a wide spread within types (small F, dropped).
# g4: distant type means and tight types (large F, kept). Thin grey lines
# are the deviations from the type mean (SS_W); thick orange bars are the type
# mean minus the overall mean (SS_B, each counted once per cell). The bar on
# the right splits the total sum of squares into SS_B and SS_W.

a2_n <- 8L
a2_spec <- list(
  `1` = list(mean = c(5.0, 5.4, 4.7), sd = 1.0),
  `2` = list(mean = c(3.0, 6.4, 4.6), sd = 0.35)
)
a2_cells <- withr::with_seed(
  20261202L,
  do.call(
    rbind,
    lapply(names(a2_spec), function(g) {
      data.frame(
        gene = g,
        type = rep(1:3, each = a2_n),
        x = rep(1:3, each = a2_n) +
          rep(seq(-0.27, 0.27, length.out = a2_n), 3L),
        value = stats::rnorm(
          3L * a2_n,
          rep(a2_spec[[g]]$mean, each = a2_n),
          a2_spec[[g]]$sd
        )
      )
    })
  )
)
a2_cells$type_mean <- stats::ave(a2_cells$value, a2_cells$gene, a2_cells$type)
a2_cells$grand <- stats::ave(a2_cells$value, a2_cells$gene)
a2_ss <- data.frame(
  gene = names(a2_spec),
  ss_b = as.vector(tapply(
    (a2_cells$type_mean - a2_cells$grand)^2,
    a2_cells$gene,
    sum
  )),
  ss_w = as.vector(tapply(
    (a2_cells$value - a2_cells$type_mean)^2,
    a2_cells$gene,
    sum
  ))
)
a2_df <- c(3L - 1L, 3L * a2_n - 3L)
a2_ss$f <- (a2_ss$ss_b / a2_df[1]) / (a2_ss$ss_w / a2_df[2])
a2_ss$p <- stats::pf(a2_ss$f, a2_df[1], a2_df[2], lower.tail = FALSE)
# self-check: the hand-made split matches R's one-way ANOVA, and the toy genes
# fall on the intended sides of the test
for (g in a2_ss$gene) {
  one <- a2_cells[a2_cells$gene == g, ]
  ref <- stats::oneway.test(value ~ factor(type), data = one, var.equal = TRUE)
  stopifnot(isTRUE(all.equal(unname(ref$statistic), a2_ss$f[a2_ss$gene == g])))
}
stopifnot(a2_ss$p[1] > 0.1, a2_ss$p[2] < 0.001)

a2_ss$label <- sprintf(
  "g%d: %s",
  as.integer(a2_ss$gene) + 2L,
  c("dropped", "kept")
)
a2_label <- function(gene) {
  factor(a2_ss$label[match(gene, a2_ss$gene)], levels = a2_ss$label)
}
a2_cells$label <- a2_label(a2_cells$gene)
a2_means <- unique(a2_cells[c("gene", "label", "type", "type_mean", "grand")])

# the decomposition bar spans the shared y range: SS_B at the bottom, SS_W on top
a2_lo <- min(a2_cells$value)
a2_hi <- max(a2_cells$value)
a2_ss$share_b <- a2_ss$ss_b / (a2_ss$ss_b + a2_ss$ss_w)
a2_ss$split <- a2_lo + a2_ss$share_b * (a2_hi - a2_lo)
a2_bar <- data.frame(
  label = a2_label(rep(a2_ss$gene, 2L)),
  part = rep(c("between", "within"), each = nrow(a2_ss)),
  ymin = c(rep(a2_lo, nrow(a2_ss)), a2_ss$split),
  ymax = c(a2_ss$split, rep(a2_hi, nrow(a2_ss)))
)
a2_bar_text <- data.frame(
  label = a2_bar$label,
  part = a2_bar$part,
  y = c(
    pmax((a2_lo + a2_ss$split) / 2, a2_lo + 0.06 * (a2_hi - a2_lo)),
    (a2_ss$split + a2_hi) / 2
  ),
  text = sprintf(
    "SS[%s]*': '*%s*'%%'",
    rep(c("B", "W"), each = nrow(a2_ss)),
    round(100 * c(a2_ss$share_b, 1 - a2_ss$share_b))
  )
)
colour_within <- "#a39e93"

panel_a2 <- ggplot() +
  geom_segment(
    data = a2_cells,
    aes(x = x, xend = x, y = value, yend = type_mean),
    colour = colour_within,
    linewidth = 0.3
  ) +
  geom_segment(
    data = a2_means,
    aes(x = 0.6, xend = 3.6, y = grand, yend = grand),
    colour = colour_ink,
    linetype = "22",
    linewidth = 0.35
  ) +
  geom_segment(
    data = a2_means,
    aes(x = type + 0.4, xend = type + 0.4, y = grand, yend = type_mean),
    colour = colour_mark,
    linewidth = 1.1
  ) +
  geom_segment(
    data = a2_means,
    aes(x = type - 0.32, xend = type + 0.32, y = type_mean, yend = type_mean),
    colour = colour_ink,
    linewidth = 0.5
  ) +
  geom_point(
    data = a2_cells,
    aes(x, value, colour = factor(type)),
    size = 0.7
  ) +
  geom_rect(
    data = a2_bar,
    aes(xmin = 4.05, xmax = 4.4, ymin = ymin, ymax = ymax, fill = part),
    colour = "white",
    linewidth = 0.2
  ) +
  geom_text(
    data = a2_bar_text,
    aes(x = 4.5, y = y, label = text, colour = part),
    parse = TRUE,
    hjust = 0,
    size = mm_text * 6 / 7,
    family = font_family
  ) +
  facet_wrap(~label, ncol = 1L) +
  scale_colour_manual(
    values = c(
      stats::setNames(unname(ct_colours[1:3]), 1:3),
      between = colour_mark,
      within = "#6f6a61"
    )
  ) +
  scale_fill_manual(values = c(between = colour_mark, within = colour_bar)) +
  scale_x_continuous(
    limits = c(0.55, 6.1),
    expand = c(0, 0),
    breaks = 1:3,
    labels = sprintf("{%s **CT%d**}", ct_colours[1:3], 1:3)
  ) +
  labs(x = NULL, y = "expression") +
  theme_slide() +
  theme(
    axis.text.y = element_blank(),
    panel.grid.major = element_blank(),
    axis.text.x = marquee::element_marquee(
      size = pt,
      family = font_family,
      hjust = 0.5
    ),
    strip.text = element_text(
      hjust = 0,
      face = "bold",
      colour = colour_ink,
      size = pt
    ),
    panel.spacing = unit(1.5, "mm")
  )

# --- c: the shrinkage path, three toy cell types ---------------------------
# R_j: correlation of G = 40 genes from k_j latent factors plus noise. The
# effective rank (sum nu)^2 / (G sum nu^2) of (1 - lambda) R_j + lambda I is
# exact and averaged over the types; the log-likelihood and the pooled RMSE
# are symbolic shapes. One black curve per plot; points at lambda 0, 0.5, 1.

c_genes <- 40L
c_types <- stats::setNames(sprintf("CT%d", 1:3), sprintf("CT%d", 1:3))
c_r <- withr::with_seed(
  20261126L,
  lapply(c(CT1 = 2L, CT2 = 3L, CT3 = 5L), function(k) {
    loadings <- matrix(stats::rnorm(c_genes * k), c_genes, k)
    stats::cov2cor(
      tcrossprod(loadings) + diag(stats::runif(c_genes, 0.05, 0.3))
    )
  })
)
c_lambda <- seq(0, 1, by = 0.01)
shrink <- function(r, lam) (1 - lam) * r + lam * diag(nrow(r))
eff_rank <- function(m) {
  nu <- eigen(m, symmetric = TRUE, only.values = TRUE)$values
  sum(nu)^2 / sum(nu^2) / nrow(m)
}

c_loglik <- data.frame(
  lambda = c_lambda,
  ll = -(1.6 * (c_lambda - 0.5)^2 + 2.2 * exp(-18 * c_lambda))
)
lambda_hat <- c_lambda[which.max(c_loglik$ll)]
c_rmse <- do.call(
  rbind,
  Map(
    function(type, centre, depth) {
      data.frame(
        type = type,
        lambda = c_lambda,
        rmse = depth + 1.2 * (c_lambda - centre)^2 + 0.6 * exp(-14 * c_lambda)
      )
    },
    c_types,
    c(0.45, 0.52, 0.62),
    c(0.05, 0.1, 0.16)
  )
)
c_eff <- do.call(
  rbind,
  lapply(c_types, function(type) {
    data.frame(
      type = type,
      lambda = c_lambda,
      rank = vapply(
        c_lambda,
        function(l) eff_rank(shrink(c_r[[type]], l)),
        numeric(1)
      )
    )
  })
)
stopifnot(
  all(c_eff$rank >= 1 / c_genes - 1e-9, c_eff$rank <= 1 + 1e-9),
  isTRUE(all.equal(c_eff$rank[c_eff$lambda == 1], rep(1, 3L))),
  lambda_hat == c_loglik$lambda[which.max(c_loglik$ll)]
)
message("lambda_hat = ", lambda_hat)

c_rmse <- stats::aggregate(rmse ~ lambda, c_rmse, function(r) sqrt(mean(r^2)))
c_eff <- stats::aggregate(rank ~ lambda, c_eff, mean)
c_marks <- function(d, y) {
  out <- d[d$lambda %in% c(0, 0.5, 1), c("lambda", y)]
  names(out)[2] <- "y"
  out$level <- format(out$lambda, drop0trailing = TRUE)
  out
}
c_plot <- function(d, y, ylim = NULL) {
  ggplot(d, aes(lambda, .data[[y]])) +
    geom_line(colour = colour_ink, linewidth = 1.1) +
    geom_point(
      data = c_marks(d, y),
      aes(lambda, y, colour = level),
      size = 2.2
    ) +
    scale_colour_manual(values = lambda_colours) +
    scale_x_continuous(
      breaks = c(0, 0.5, 1),
      labels = c("0", "0.5", "1"),
      expand = expansion(add = 0.04)
    ) +
    scale_y_continuous(limits = ylim, expand = expansion(mult = 0.08)) +
    theme_slide() +
    theme(
      axis.title = element_blank(),
      panel.grid.major.x = element_blank(),
      axis.line.y = element_line(colour = colour_ink, linewidth = 0.3),
      axis.ticks.y = element_line(colour = colour_ink, linewidth = 0.3),
      axis.ticks.length.y = unit(0.8, "mm")
    )
}
panel_c1 <- c_plot(c_loglik, "ll")
panel_c2 <- c_plot(c_rmse, "rmse", c(0, NA))
panel_c3 <- c_plot(c_eff, "rank", c(0, 1))
stopifnot(lambda_hat == 0.5)

# Correlation tiles of CT1 (first 10 genes) at one shrinkage intensity
c_tiles <- function(lam, genes = 10L) {
  r <- shrink(c_r$CT1, lam)[seq_len(genes), seq_len(genes)]
  d <- expand.grid(row = seq_len(genes), col = seq_len(genes))
  d$value <- r[cbind(d$row, d$col)]
  ggplot(d, aes(col, -row, fill = value)) +
    geom_tile(colour = "white", linewidth = 0.2) +
    scale_fill_gradient2(
      low = colour_series,
      mid = "#f7f5f0",
      high = colour_mark,
      midpoint = 0,
      limits = c(-1, 1)
    ) +
    coord_equal(expand = FALSE) +
    theme_void() +
    theme(legend.position = "none", plot.margin = margin(0, 0, 0, 0))
}

# --- c7: profile likelihood in two genes -------------------------------------
# After review-decovart-bastien-elias-marielle-anais/retour_figure_2.qmd
# (fig-profil-moments). Before: the pseudo-bulk law N(mu_p, S) at c = phi = 1.
# After: c_hat moves the centre along the ray t mu_p, phi_hat dilates the
# ellipse until the bulk y sits on the Mahalanobis contour of radius sqrt(G);
# the orientation of S is unchanged. The bulk has its own (tilted) contour.

c7_s <- 0.22 * matrix(c(1, 0.45, 0.45, 1), 2)
c7_omega <- solve(c7_s)
c7_mu <- c(1.32, 0.47)
c7_y <- c(3.15, 2.05)
c7_g <- length(c7_y)
c_hat <- drop(
  t(c7_mu) %*% c7_omega %*% c7_y / (t(c7_mu) %*% c7_omega %*% c7_mu)
)
c7_e <- c7_y - c_hat * c7_mu
phi_hat <- drop(t(c7_e) %*% c7_omega %*% c7_e) / c7_g
stopifnot(abs(drop(t(c7_e) %*% solve(phi_hat * c7_s) %*% c7_e) - c7_g) < 1e-8)
# Profile identity printed in the card: at (c_hat, phi_hat) the Gaussian
# log-density is -(G/2) log d2 - (1/2) log|S| + const, d2 the minimised
# squared Mahalanobis distance; const = (G/2) (log G - 1 - log 2 pi).
c7_d2 <- c7_g * phi_hat
c7_ll <- -0.5 *
  (c7_g *
    log(2 * pi) +
    log(det(phi_hat * c7_s)) +
    drop(t(c7_e) %*% solve(phi_hat * c7_s) %*% c7_e))
stopifnot(
  abs(
    c7_ll -
      (-c7_g /
        2 *
        log(c7_d2) -
        0.5 * log(det(c7_s)) +
        c7_g / 2 * (log(c7_g) - 1 - log(2 * pi)))
  ) <
    1e-10
)
stopifnot(all(vapply(
  c(0.9, 1.1),
  function(k) {
    e <- c7_y - k * c_hat * c7_mu
    drop(t(e) %*% c7_omega %*% e) > c7_d2
  },
  logical(1)
)))

ellipse_df <- function(centre, sigma, radius, n = 160L) {
  ev <- eigen(sigma, symmetric = TRUE)
  ang <- seq(0, 2 * pi, length.out = n)
  pts <- t(
    ev$vectors %*% (sqrt(ev$values) * t(radius * cbind(cos(ang), sin(ang))))
  )
  data.frame(x = pts[, 1] + centre[1], y = pts[, 2] + centre[2])
}
c7_stage <- c("before", "after")
c7_tag <- function(d, stage, role) {
  d$stage <- factor(stage, levels = c7_stage)
  d$role <- role
  d
}
# Before: mean shift by c_hat (two vectors from the origin). After: at
# c_hat mu_p, the ellipse of S (outline) and of phi_hat S (filled).
c7_ell <- rbind(
  c7_tag(ellipse_df(c7_mu, c7_s, sqrt(c7_g)), "before", "model"),
  c7_tag(
    ellipse_df(c_hat * c7_mu, phi_hat * c7_s, sqrt(c7_g)),
    "after",
    "model"
  ),
  c7_tag(ellipse_df(c_hat * c7_mu, c7_s, sqrt(c7_g)), "after", "undispersed"),
  do.call(
    rbind,
    lapply(c7_stage, function(st) {
      c7_tag(
        ellipse_df(c7_y, 1.6 * matrix(c(0.10, -0.055, -0.055, 0.07), 2), 1),
        st,
        "bulk"
      )
    })
  )
)
c7_vec <- data.frame(
  stage = factor("before", levels = c7_stage),
  x = 0,
  y = 0,
  xend = c(c7_mu[1], c_hat * c7_mu[1]),
  yend = c(c7_mu[2], c_hat * c7_mu[2]),
  shift = c("mu", "c")
)
c7_centre <- data.frame(
  stage = factor(c("before", "before", "after"), levels = c7_stage),
  x = c(c7_mu[1], c_hat * c7_mu[1], c_hat * c7_mu[1]),
  y = c(c7_mu[2], c_hat * c7_mu[2], c_hat * c7_mu[2]),
  label = c("mu[p]", "\"\u0109\"[i]*mu[p]", "")
)
c7_ell$cov <- ifelse(
  c7_ell$stage == "after" & c7_ell$role == "model",
  "scaled",
  "unscaled"
)

panel_c7 <- ggplot() +
  geom_polygon(
    data = c7_ell[c7_ell$role == "bulk", ],
    aes(x, y, group = stage),
    fill = colour_mark,
    alpha = 0.2,
    colour = colour_mark,
    linewidth = 0.4
  ) +
  geom_polygon(
    data = c7_ell[c7_ell$role == "model", ],
    aes(x, y, group = stage, linetype = cov),
    key_glyph = "path",
    fill = colour_series,
    alpha = 0.2,
    colour = colour_series,
    linewidth = 0.5
  ) +
  geom_polygon(
    data = c7_ell[c7_ell$role == "undispersed", ],
    aes(x, y, linetype = cov),
    key_glyph = "path",
    fill = NA,
    colour = colour_series,
    linewidth = 0.5
  ) +
  scale_linetype_manual(
    values = c(unscaled = "22", scaled = "solid"),
    breaks = c("unscaled", "scaled"),
    name = NULL,
    labels = c(
      unscaled = expression(bold(S)[W](bold(p))),
      scaled = expression(hat(phi)[i] * bold(S)[W](bold(p)))
    )
  ) +
  geom_segment(
    data = c7_vec,
    aes(x, y, xend = xend, yend = yend, linewidth = shift),
    colour = colour_ink,
    arrow = grid::arrow(length = unit(1.1, "mm"), type = "closed")
  ) +
  scale_linewidth_manual(values = c(mu = 0.3, c = 0.55), guide = "none") +
  geom_point(data = c7_centre, aes(x, y), colour = colour_series, size = 1.2) +
  geom_text(
    data = c7_centre,
    aes(x, y, label = label),
    parse = TRUE,
    hjust = 0,
    vjust = 1.6,
    nudge_x = 0.12,
    size = mm_text * 6 / 7,
    colour = colour_series,
    family = font_family
  ) +
  annotate(
    "point",
    x = c7_y[1],
    y = c7_y[2],
    colour = colour_mark,
    size = 1.3
  ) +
  annotate(
    "text",
    x = c7_y[1] + 0.1,
    y = c7_y[2] + 0.1,
    label = "bold(y)[i]",
    parse = TRUE,
    hjust = 0,
    vjust = 0,
    size = mm_text * 6 / 7,
    colour = colour_mark,
    family = font_family
  ) +
  facet_wrap(~stage, nrow = 1L) +
  coord_fixed(xlim = c(-0.1, 4.4), ylim = c(-0.1, 3.0), expand = FALSE) +
  labs(x = "gene 1", y = "gene 2") +
  theme_slide(6) +
  theme(
    axis.text = element_blank(),
    panel.grid.major = element_blank(),
    axis.line = element_line(colour = colour_ink, linewidth = 0.3),
    strip.text = element_text(face = "bold", colour = colour_ink, size = 6.5),
    panel.spacing = unit(2.5, "mm"),
    legend.position = "bottom",
    legend.text = element_text(size = 6, colour = colour_series),
    legend.key.width = unit(5, "mm"),
    legend.key.height = unit(2.5, "mm"),
    legend.margin = margin(0, 0, 0, 0),
    legend.box.spacing = unit(0.5, "mm")
  ) +
  guides(
    linetype = guide_legend(
      override.aes = list(fill = NA, colour = colour_series, alpha = 1)
    )
  )

# --- e1: omnibus test, compositions of control and treatment ----------------

e1_types <- names(ct_colours)[1:3]
e1_data <- data.frame(
  group = factor(
    rep(c("control", "treatment"), each = 3L),
    levels = c("treatment", "control")
  ),
  type = factor(rep(e1_types, 2L), levels = rev(e1_types)),
  share = c(0.45, 0.35, 0.20, 0.22, 0.30, 0.48)
)
panel_e1 <- ggplot(e1_data, aes(share, group, fill = type)) +
  geom_col(width = 0.7, colour = "white", linewidth = 0.3) +
  geom_text(
    aes(label = type),
    position = position_stack(vjust = 0.5),
    size = mm_text * 6 / 7,
    colour = "white",
    family = font_family,
    fontface = "bold"
  ) +
  scale_fill_manual(values = ct_colours) +
  scale_x_continuous(expand = c(0, 0)) +
  labs(x = "composition", y = NULL) +
  theme_slide() +
  theme(axis.text.x = element_blank(), panel.grid.major = element_blank())

# --- e2: contrasts, log-ratio treatment / control per type ------------------

e2_data <- data.frame(
  type = factor(e1_types, levels = rev(e1_types)),
  estimate = c(-0.75, -0.15, 0.85),
  half = c(0.35, 0.35, 0.4)
)
panel_e2 <- ggplot(e2_data, aes(estimate, type, colour = type)) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    colour = colour_ink,
    linewidth = 0.35
  ) +
  geom_errorbar(
    aes(xmin = estimate - half, xmax = estimate + half),
    width = 0,
    linewidth = 0.6,
    orientation = "y"
  ) +
  geom_point(size = 1.6) +
  scale_colour_manual(values = ct_colours, guide = "none") +
  scale_y_discrete(labels = function(k) {
    sprintf("{%s **%s**}", ct_colours[k], k)
  }) +
  labs(x = "log-ratio, treatment / control", y = NULL) +
  theme_slide() +
  theme(
    axis.text.x = element_blank(),
    panel.grid.major.y = element_blank(),
    axis.text.y = marquee::element_marquee(
      size = pt,
      family = font_family,
      hjust = 1
    )
  )

# --- e4: presence of a type, two strata of the tetrahedron ------------------
# Face: CT4 absent (q = 1); edge: CT3 and CT4 absent (q = 2). The null law of
# the likelihood-ratio statistic is the binomial mixture of chi-squares.

tetrahedron <- rbind(
  CT1 = c(-1.00, -0.58),
  CT2 = c(1.00, -0.58),
  CT3 = c(0.10, 0.02),
  CT4 = c(0.00, 1.12)
)
embed <- function(p) {
  xy <- drop(matrix(p, nrow = 1L) %*% tetrahedron)
  data.frame(x = xy[[1L]], y = xy[[2L]])
}
mixture_label <- function(q) {
  w <- stats::dbinom(0:q, size = q, prob = 0.5)
  paste(sprintf("%s*chi[%d]^2", MASS::fractions(w), 0:q), collapse = " + ")
}
stopifnot(mixture_label(1L) == "1/2*chi[0]^2 + 1/2*chi[1]^2")
message("caption, null laws: ", mixture_label(1L), " | ", mixture_label(2L))
e4_vertices <- data.frame(
  x = tetrahedron[, 1],
  y = tetrahedron[, 2],
  type = rownames(tetrahedron),
  lx = tetrahedron[, 1] * 1.16 + c(0, 0, 0.3, 0),
  ly = tetrahedron[, 2] * 1.16 + c(-0.1, -0.1, 0.1, 0.1)
)
e4_pairs <- utils::combn(4L, 2L)
e4_edges <- data.frame(
  x = tetrahedron[e4_pairs[1, ], 1],
  y = tetrahedron[e4_pairs[1, ], 2],
  xend = tetrahedron[e4_pairs[2, ], 1],
  yend = tetrahedron[e4_pairs[2, ], 2],
  hidden = apply(e4_pairs, 2, function(k) 3L %in% k)
)
e4_strata <- list(
  list(
    label = "1 type tested absent\n(CT4)",
    p = c(0.5, 0.3, 0.2, 0),
    q = 1L,
    hl = 1:3
  ),
  list(
    label = "2 types tested absent\n(CT3, CT4)",
    p = c(0.6, 0.4, 0, 0),
    q = 2L,
    hl = 1:2
  )
)
e4_levels <- vapply(e4_strata, `[[`, "", "label")
e4_frame <- function(f) {
  do.call(
    rbind,
    lapply(e4_strata, function(s) {
      d <- f(s)
      if (is.null(d)) {
        return(NULL)
      }
      d$panel <- factor(s$label, levels = e4_levels)
      d
    })
  )
}
e4_hl <- "#B2182B"
e4_ctx <- "#4D4D4D"
panel_e4 <- ggplot() +
  geom_polygon(
    data = e4_frame(function(s) {
      if (length(s$hl) == 3L) e4_vertices[s$hl, c("x", "y")]
    }),
    aes(x, y),
    fill = e4_hl,
    alpha = 0.16
  ) +
  geom_segment(
    data = e4_frame(function(s) e4_edges),
    aes(x, y, xend = xend, yend = yend, linetype = hidden),
    colour = e4_ctx,
    linewidth = 0.3,
    alpha = 0.7
  ) +
  scale_linetype_manual(
    values = c(`FALSE` = "solid", `TRUE` = "22"),
    guide = "none"
  ) +
  geom_segment(
    data = e4_frame(function(s) {
      if (length(s$hl) == 2L) {
        data.frame(
          x = tetrahedron[s$hl[1], 1],
          y = tetrahedron[s$hl[1], 2],
          xend = tetrahedron[s$hl[2], 1],
          yend = tetrahedron[s$hl[2], 2]
        )
      }
    }),
    aes(x, y, xend = xend, yend = yend),
    colour = e4_hl,
    linewidth = 1.1
  ) +
  geom_point(
    data = e4_frame(function(s) e4_vertices),
    aes(x, y, colour = type),
    size = 1.1
  ) +
  geom_text(
    data = e4_frame(function(s) e4_vertices),
    aes(lx, ly, label = type, colour = type),
    size = mm_text * 6 / 7,
    family = font_family,
    fontface = "bold"
  ) +
  scale_colour_manual(values = ct_colours, guide = "none") +
  geom_point(
    data = e4_frame(function(s) embed(s$p)),
    aes(x, y),
    colour = e4_hl,
    size = 1.8
  ) +
  facet_wrap(~panel, nrow = 1L) +
  coord_equal(clip = "off") +
  theme_void(base_size = 6, base_family = font_family) +
  theme(
    strip.clip = "off",
    strip.text = element_text(
      face = "bold",
      size = 6.5,
      lineheight = 0.95,
      colour = colour_ink,
      margin = margin(b = 1)
    ),
    plot.margin = margin(1, 3, 1, 3),
    panel.spacing = unit(7, "mm")
  )

# --- Write the glyphs at their slot sizes (mm) ------------------------------

save_panel(panel_a2, "a2_anova", 35, 50)
save_panel(panel_c1, "c1_loglik", 50, 24)
save_panel(panel_c2, "c2_rmse", 50, 24)
save_panel(panel_c3, "c3_effrank", 50, 24)
save_panel(c_tiles(0), "c4_cov0", 18, 18)
save_panel(c_tiles(1), "c5_cov1", 18, 18)
save_panel(c_tiles(0.5), "c6_cov_hat", 25, 25)
save_panel(panel_c7, "c7_profile", 56, 32)
save_panel(panel_e1, "e1_composition", 40, 42)
save_panel(panel_e2, "e2_contrast", 40, 42)
save_panel(panel_e4, "e4_simplex", 62, 36)

sessioninfo::session_info(pkgs = "attached")
