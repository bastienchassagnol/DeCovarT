# Design figures of the hierarchical matched core (vignette R2-matched-core).
# They need the design only, not the benchmark: the first bulk of a scenario
# is redrawn from its common-random-number seed, so it equals the first bulk
# of output/fig07/fig07_benchmark.rds.
#
# Usage: Rscript scripts/fig07_information_mosaic.R [out_dir]
#
#  fig07a_mean_hierarchy.svg      dendrogram of the mean profiles (average
#                                 linkage on 1 - Pearson correlation), and
#                                 Pearson correlations (lower triangle) and
#                                 uncentred cosines (upper triangle)
#  fig07b_information_blocks.svg  tangent information I_T^mean, I_T^cov, I_T
#                                 on the balances (b1, b2, b3)
#  fig07c_share_and_width.svg     f_cov(b_q) and the 95% Cramer-Rao width of
#                                 the two child contrasts as n grows
#  fig07d_contrast_profiles.svg   profile log-likelihoods along each balance:
#                                 full, its log-determinant and quadratic
#                                 terms, GLS at the true p, diagonal
suppressMessages({
  library(DeCovarT)
  library(ggplot2)
  library(patchwork)
})
source(file.path("scripts", "fig07_matched_core.R"))
args <- commandArgs(trailingOnly = TRUE)
OUT_DIR <- if (length(args)) args[[1]] else file.path("output", "fig07")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
font <- if ("Noto Sans" %in% systemfonts::system_fonts()$family) "Noto Sans" else "sans"
theme_fig <- function(base_size = 11) {
  theme_decovart_facets(base_size = base_size) +
    theme(text = element_text(family = font), legend.position = "bottom")
}
save_svg <- function(plot, name, width, height) {
  ggsave(file.path(OUT_DIR, paste0(name, ".svg")), plot,
    device = svglite::svglite, width = width, height = height)
}
.mixture <- function(sigma, w) apply(sweep(sigma, 3L, w, "*"), c(1L, 2L), sum)
balance_labels <- c(b1 = "b1: CT1 - CT2", b2 = "b2: CT3 - CT4", b3 = "b3: parents")

design_at <- function(g, rho, family = "EEV", p = FIG07_COMPOSITIONS$C1) {
  d <- hierarchical_eev_design(g, delta = FIG07_DELTA, n0 = FIG07_N0,
    f_target = FIG07_F_TARGET, rho_children = rho, family = family, p_true = p)
  colnames(d$mu) <- FIG07_TYPES
  dimnames(d$sigma)[[3L]] <- FIG07_TYPES
  d
}

# a. Mean hierarchy -------------------------------------------------------------
hierarchy_panel <- function(rho) {
  d <- design_at(80L, rho)
  r <- stats::cor(d$mu)
  cosine <- crossprod(d$mu) / tcrossprod(sqrt(colSums(d$mu^2)))
  tree <- ggdendro::dendro_data(stats::hclust(stats::as.dist(1 - r), "average"))
  dendro <- ggplot(ggdendro::segment(tree)) +
    geom_segment(aes(x = .data$x, y = .data$y, xend = .data$xend, yend = .data$yend)) +
    geom_text(data = ggdendro::label(tree), aes(.data$x, .data$y, label = .data$label),
      vjust = 1.6, family = font, size = 3.4) +
    scale_y_continuous("1 - Pearson correlation", expand = expansion(add = c(0.25, 0.05))) +
    labs(title = sprintf("rho = %.2f", rho), x = NULL) +
    theme_fig() +
    theme(axis.text.x = element_blank(), panel.grid = element_blank())
  cells <- expand.grid(row = FIG07_TYPES, col = FIG07_TYPES, stringsAsFactors = FALSE)
  i <- match(cells$row, FIG07_TYPES)
  j <- match(cells$col, FIG07_TYPES)
  cells$value <- ifelse(i > j, r[cbind(i, j)], ifelse(i < j, cosine[cbind(i, j)], NA))
  cells$label <- ifelse(i == j, "", sprintf(ifelse(i > j, "%.2f", "%.5f"), cells$value))
  cells$what <- ifelse(i > j, "Pearson", ifelse(i < j, "cosine", ""))
  heat <- ggplot(cells, aes(.data$col, .data$row)) +
    geom_tile(aes(fill = .data$value), colour = "white") +
    geom_text(aes(label = .data$label), family = font, size = 3) +
    scale_fill_gradient2("similarity", low = "#2166AC", mid = "#F7F7F7",
      high = "#B2182B", midpoint = 0, limits = c(-1, 1), na.value = "grey92") +
    scale_y_discrete(limits = rev(FIG07_TYPES)) +
    labs(x = "lower: Pearson correlation; upper: uncentred cosine", y = NULL) +
    theme_fig() +
    theme(panel.grid = element_blank())
  dendro + heat + plot_layout(widths = c(1, 1.3))
}
fig_a <- (hierarchy_panel(0.99) / hierarchy_panel(0.90)) +
  plot_annotation(title = "The common shift makes every uncentred cosine about 1; the Pearson correlation keeps the hierarchy",
    caption = "G = 80, EEV. Child correlation rho set by the parent amplitude at fixed child information.")
save_svg(fig_a, "fig07a_mean_hierarchy", 11, 8)

# b. Information blocks -----------------------------------------------------------
blocks <- dplyr::bind_rows(lapply(c("C1", "C4"), function(comp) {
  p <- FIG07_COMPOSITIONS[[comp]]
  d <- design_at(80L, 0.99, p = p)
  info <- fisher_split(p, d$mu, d$sigma, "single_cell", FIG07_N0, basis = d$basis)$tangent
  dplyr::bind_rows(lapply(c(mean = "mean", cov = "cov", total = "total"), function(k) {
    m <- info[[k]]
    tibble::tibble(
      composition = sprintf("p* = (%s)", paste(p, collapse = ", ")),
      part = c(mean = "I_T mean", cov = "I_T cov", total = "I_T")[[k]],
      row = rep(names(balance_labels), 3L), col = rep(names(balance_labels), each = 3L),
      value = as.numeric(m)
    )
  }))
}))
blocks$part <- factor(blocks$part, c("I_T mean", "I_T cov", "I_T"))
fig_b <- ggplot(blocks, aes(.data$col, .data$row)) +
  geom_tile(aes(fill = sign(.data$value) * log10(1 + abs(.data$value))), colour = "white") +
  # Entries below 1e-6 are rounding noise of exact zeros (V55c, V55e).
  geom_text(aes(label = formatC(ifelse(abs(.data$value) < 1e-6, 0, .data$value), format = "fg",
    digits = 3)), family = font, size = 3) +
  scale_fill_gradient2("sign x log10(1 + |I|)", low = "#2166AC", mid = "#F7F7F7", high = "#B2182B") +
  scale_y_discrete(limits = rev(names(balance_labels))) +
  facet_grid(composition ~ part) +
  labs(x = NULL, y = NULL,
    title = "The covariance informs b1 and b2 only; the parent balance b3 decouples at every composition",
    caption = "Tangent information on the balances, G = 80, n = 1000, EEV, rho = 0.99 (fisher_split(basis = )).") +
  theme_fig() + theme(panel.grid = element_blank())
save_svg(fig_b, "fig07b_information_blocks", 11, 6.5)

# c. Share and width as n grows ------------------------------------------------------
grid_n <- round(10^seq(1.5, 5, length.out = 40))
curves <- dplyr::bind_rows(lapply(c(40L, 80L, 160L), function(g) {
  dplyr::bind_rows(lapply(c("C1", "C4"), function(comp) {
    p <- FIG07_COMPOSITIONS[[comp]]
    d <- design_at(g, 0.99, p = p)
    dplyr::bind_rows(lapply(grid_n, function(n) {
      x <- fig07_descriptors(d, p, n)
      tibble::tibble(G = g, composition = comp, n = n,
        balance = c("b1", "b2"), f_cov = c(x$f_cov_b1, x$f_cov_b2),
        width = c(x$`cr_width_CT1 - CT2`, x$`cr_width_CT3 - CT4`),
        width_gls = c(x$`cr_width_gls_CT1 - CT2`, x$`cr_width_gls_CT3 - CT4`))
    }))
  }))
}))
curves$composition <- factor(curves$composition, c("C1", "C4"),
  c("p* = (.25, .25, .25, .25)", "p* = (.55, .05, .30, .10)"))
curves$balance <- factor(curves$balance, names(balance_labels)[1:2], balance_labels[1:2])
design_n <- data.frame(n = FIG07_N)
share <- ggplot(curves[curves$G == 80L, ], aes(.data$n, .data$f_cov, colour = .data$balance)) +
  geom_vline(data = design_n, aes(xintercept = .data$n), colour = "grey80", linetype = "dashed") +
  geom_line(linewidth = 0.8) +
  scale_x_log10() + scale_y_continuous("f_cov(b_q)", limits = c(0, 1)) +
  scale_colour_manual(NULL, values = c("#B2182B", "#2166AC")) +
  facet_wrap(~composition) + labs(x = "cells per bulk n", subtitle = "G = 80") + theme_fig()
width <- ggplot(curves, aes(.data$n, .data$width, colour = .data$balance, linetype = factor(.data$G))) +
  geom_vline(data = design_n, aes(xintercept = .data$n), colour = "grey80", linetype = "dashed") +
  geom_line(linewidth = 0.7) +
  scale_x_log10() + scale_y_log10("95% Cramer-Rao width of the contrast") +
  scale_colour_manual(NULL, values = c("#B2182B", "#2166AC")) +
  scale_linetype_manual("G", values = c("dotted", "dashed", "solid")) +
  facet_wrap(~composition) + labs(x = "cells per bulk n") + theme_fig()
fig_c <- (share / width) + plot_annotation(
  title = "The covariance share falls with n; the widths shrink with G",
  caption = "Dashed verticals: the simulated n. Widths of p1 - p2 and p3 - p4 from the full tangent information, EEV, rho = 0.99.")
save_svg(fig_c, "fig07c_share_and_width", 10, 8)

# d. Contrast profile likelihoods -------------------------------------------------------
profile_scenario <- function(g = 80L, rho = 0.99, comp = "C1", n = FIG07_N0, n_grid = 61L) {
  cfg <- fig07_config()
  row <- cfg[cfg$n_genes == g & cfg$rho == rho & cfg$cov_family == "EEV" &
    cfg$composition == comp & cfg$n_cells == n, ]
  theta <- row$true_theta[[1L]]
  y <- crn_single_cell_likelihood(n)$simulate(theta$mu, theta$sigma, theta, 1L)$Y[, 1L]
  b <- theta$basis
  p_star <- as.numeric(theta$p)
  z_star <- drop(crossprod(b, p_star - 0.25))
  diag_sigma <- diagonal_sigma(theta$sigma)
  s_star <- .mixture(theta$sigma, p_star)
  parts <- function(p, sigma, frozen = NULL) {
    s <- if (is.null(frozen)) .mixture(sigma, p) else frozen
    r <- y - n * drop(theta$mu %*% p)
    ch <- chol(n * s)
    w <- backsolve(ch, r, transpose = TRUE)
    c(logdet = -sum(log(diag(ch))), quad = -0.5 * sum(w^2))
  }
  # Expected log-likelihood under the truth, E over y ~ N(n mu p*, n S*).
  parts_expected <- function(p, sigma, frozen = NULL) {
    s <- if (is.null(frozen)) .mixture(sigma, p) else frozen
    ch <- chol(n * s)
    m <- n * drop(theta$mu %*% (p_star - p))
    w <- backsolve(ch, m, transpose = TRUE)
    inv <- chol2inv(ch)
    c(logdet = -sum(log(diag(ch))), quad = -0.5 * (sum(inv * (n * s_star)) + sum(w^2)))
  }
  curves <- list()
  for (q in 1:3) {
    sd_q <- 1 / sqrt(fisher_split(p_star, theta$mu, theta$sigma, "single_cell", n,
      basis = b)$tangent$total[q, q])
    # Grid of +-4 SD, cut at 97% of the distance to the simplex boundary along b_q.
    step <- b[, q]
    room <- function(dir) min((p_star / -(dir * step))[dir * step < 0])
    zq <- z_star[[q]] + seq(max(-4 * sd_q, -0.97 * room(-1)), min(4 * sd_q, 0.97 * room(1)),
      length.out = n_grid)
    for (what in c("observed", "expected")) {
      f_parts <- if (what == "observed") parts else parts_expected
      for (model in c("full", "GLS (frozen at p*)", "diagonal")) {
        sigma <- if (model == "diagonal") diag_sigma else theta$sigma
        frozen <- if (model == "GLS (frozen at p*)") s_star
        other <- z_star[-q]
        for (k in seq_along(zq)) {
          obj <- function(u) {
            z <- numeric(3); z[q] <- zq[[k]]; z[-q] <- u
            p <- 0.25 + drop(b %*% z)
            if (min(p) <= 1e-9) return(1e12)
            -sum(f_parts(p, sigma, frozen))
          }
          if (obj(other) >= 1e12) other <- z_star[-q]
          fit <- stats::optim(other, obj, method = "Nelder-Mead",
            control = list(reltol = 1e-12, maxit = 2000))
          other <- fit$par
          if (fit$value >= 1e12) next
          z <- numeric(3); z[q] <- zq[[k]]; z[-q] <- other
          pr <- f_parts(0.25 + drop(b %*% z), sigma, frozen)
          curves[[length(curves) + 1L]] <- tibble::tibble(
            balance = names(balance_labels)[[q]], surface = what, model = model,
            z = zq[[k]], z_star = z_star[[q]], total = sum(pr),
            logdet = pr[["logdet"]], quad = pr[["quad"]])
        }
      }
    }
  }
  dplyr::bind_rows(curves)
}
prof <- profile_scenario()
long <- dplyr::bind_rows(
  dplyr::transmute(prof, .data$balance, .data$surface, .data$z, .data$z_star,
    row = ifelse(.data$model == "full", "full likelihood", .data$model), value = .data$total),
  dplyr::transmute(prof[prof$model == "full", ], .data$balance, .data$surface, .data$z,
    .data$z_star, row = "log-determinant term", value = .data$logdet),
  dplyr::transmute(prof[prof$model == "full", ], .data$balance, .data$surface, .data$z,
    .data$z_star, row = "quadratic term", value = .data$quad)
) |>
  dplyr::mutate(value = .data$value - max(.data$value),
    .by = c("balance", "surface", "row"))
long$row <- factor(long$row, c("full likelihood", "log-determinant term", "quadratic term",
  "GLS (frozen at p*)", "diagonal"))
long$balance <- factor(long$balance, names(balance_labels), balance_labels)
fig_d <- ggplot(long, aes(.data$z, .data$value, linetype = .data$surface)) +
  geom_vline(aes(xintercept = .data$z_star), colour = "#B2182B") +
  geom_line(colour = "#1D4E89", linewidth = 0.7) +
  facet_grid(row ~ balance, scales = "free") +
  scale_linetype_manual(NULL, values = c(expected = "dashed", observed = "solid"),
    labels = c(expected = "expected under p*", observed = "first bulk")) +
  labs(x = "balance coordinate b_q' p (others profiled out)",
    y = "log-likelihood minus its maximum (nats)",
    title = "Along CT1 - CT2 only the full likelihood is sharply curved; GLS and the diagonal model see the means alone",
    caption = "G = 80, n = 1000, EEV, rho = 0.99, p* = 1/4. Red: true value. Log-determinant and quadratic rows: the two terms of the full likelihood along its profile path.") +
  theme_fig()
save_svg(fig_d, "fig07d_contrast_profiles", 11, 11)
cli::cli_alert_success("Design figures written to {.file {OUT_DIR}}.")
