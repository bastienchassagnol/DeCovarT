# Bias of the estimated angle between two cell types' latent subspaces
# (vignette R4-reference-estimation, #sec-re-angle).
# Usage: Rscript scripts/fig08_angle_bias.R [output/fig08]
#
# Truth (the low-rank truths of fig08): Sigma_j = U_j diag(3, 1.5) U_j' +
# 0.5 I, U_2 at principal angles theta from U_1, so the spikes are
# l = 1 + lambda / sigma^2 = 7 and 4 in units of the residual. From C_j cells
# the leading eigenvectors of the sample covariance (those of isotropic
# shrinkage and of PPCA) have squared cosine with the truth
# c^2 = (1 - g/(l-1)^2) / (1 + g/(l-1)), g = G / C_j, and zero below
# l - 1 = sqrt(g) (ledger V54f; Paul 2007). The noise parts of two types are
# nearly orthogonal in high dimension, so the predicted largest principal
# angle is arccos(c_7 c_4 cos theta) at most, and 90 degrees when the weaker
# spike is below the threshold: small panels bias the angle towards 90
# degrees, the angle of two random subspaces. Shortcut: the prediction is
# asymptotic (G, C_j large at fixed ratio); the simulation is the evidence.
suppressMessages({
  library(DeCovarT)
  library(ggplot2)
})
args <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args)) args[[1]] else file.path("output", "fig08")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
GENES <- c(20L, 50L, 100L, 200L)
REFERENCES <- c(10L, 20L, 50L, 200L)
ANGLES <- c(30, 60, 90)
N_DRAWS <- 200L
SPIKES <- c(3, 1.5)
RESIDUAL <- 0.5

c2 <- function(l, g) {
  v <- (1 - g / (l - 1)^2) / (1 + g / (l - 1))
  pmax(v, 0)
}
leading <- function(x, d = 2L) {
  eigen(stats::cov(x), symmetric = TRUE)$vectors[, seq_len(d), drop = FALSE]
}
draw_cells <- function(n, sigma_root) {
  matrix(stats::rnorm(n * nrow(sigma_root)), n) %*% sigma_root
}

grid <- expand.grid(n_genes = GENES, n_reference = REFERENCES, angle = ANGLES)
res <- do.call(rbind, lapply(seq_len(nrow(grid)), function(k) {
  g <- grid$n_genes[[k]]
  cj <- grid$n_reference[[k]]
  theta <- grid$angle[[k]]
  withr::with_seed(20261204L + k, {
    u1 <- qr.Q(qr(matrix(stats::rnorm(g * 2L), g)))
    u2 <- rotate_subspace(u1, theta)
    roots <- lapply(list(u1, u2), function(u) {
      chol(u %*% (SPIKES * t(u)) + RESIDUAL * diag(g))
    })
    observed <- replicate(N_DRAWS, {
      e <- lapply(roots, function(r) leading(draw_cells(cj, r)))
      max(principal_angles(e[[1L]], e[[2L]], degrees = TRUE))
    })
    null <- replicate(N_DRAWS, {
      a <- qr.Q(qr(matrix(stats::rnorm(g * 2L), g)))
      b <- qr.Q(qr(matrix(stats::rnorm(g * 2L), g)))
      max(principal_angles(a, b, degrees = TRUE))
    })
  })
  gam <- g / cj
  cos_pred <- sqrt(c2(1 + SPIKES[[1L]] / RESIDUAL, gam) *
    c2(1 + SPIKES[[2L]] / RESIDUAL, gam)) * cos(theta * pi / 180)
  data.frame(
    n_genes = g,
    n_reference = cj,
    true_angle = theta,
    observed = stats::median(observed),
    observed_lo = stats::quantile(observed, 0.25, names = FALSE),
    observed_hi = stats::quantile(observed, 0.75, names = FALSE),
    predicted = acos(pmin(cos_pred, 1)) * 180 / pi,
    null = stats::median(null),
    bias = stats::median(observed) - theta
  )
}))
saveRDS(res, file.path(out_dir, "fig08_angle_bias.rds"))
print(res, digits = 3)

theme_set(theme_decovart_facets())
p <- ggplot(res, aes(n_reference, observed)) +
  geom_hline(aes(yintercept = true_angle), linetype = 2, colour = "grey40") +
  geom_line(aes(y = null), colour = "grey70", linetype = 3) +
  geom_line(aes(y = predicted), colour = "#D55E00") +
  geom_pointrange(aes(ymin = observed_lo, ymax = observed_hi), colour = "#1D4E89",
                  size = 0.25) +
  facet_grid(rows = vars(true_angle), cols = vars(n_genes),
             labeller = labeller(true_angle = function(a) paste0("true angle ", a, "°"),
                                 n_genes = function(g) paste0("G = ", g))) +
  scale_x_log10(breaks = REFERENCES) +
  scale_y_continuous(limits = c(0, 90), breaks = c(0, 30, 60, 90)) +
  labs(x = "Reference cells per type C_j (log scale)",
       y = "Largest principal angle between the estimated subspaces (degrees)",
       title = "Few reference cells push the estimated angle towards 90 degrees, the angle of random subspaces",
       subtitle = "Blue: median and IQR over 200 panels; orange: spiked-covariance prediction; dotted: random subspaces; dashed: truth")
ggsave(file.path(out_dir, "fig08d_angle_bias.svg"), p, device = svglite::svglite,
       width = 11, height = 7.5)
if (!grepl("smoke", out_dir)) {
  dir.create(file.path("vignettes", "figures", "fig08"), showWarnings = FALSE, recursive = TRUE)
  file.copy(file.path(out_dir, "fig08d_angle_bias.svg"),
            file.path("vignettes", "figures", "fig08"), overwrite = TRUE)
}
