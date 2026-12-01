# Is the population-law gain at the barycentre (f* = 0, equal covariances)
# a barycentre effect? Vignette R2-matched-core, #sec-mc-barycentre.
# Usage: Rscript scripts/fig07_barycentre_check.R [output/fig07]
#
# With equal covariances the population variance is ||p||^2 Sigma_B, smallest
# at p0 = 1/J (ledger V54d): the Fisher information of the covariance is zero
# there, yet every p != p0 predicts a larger variance. Prediction: DeCovarT
# beats GLS at the true p only when the truth sits at (or within about one
# standard deviation of) the barycentre. The truth is moved from p0 along the
# tangent direction (2, -1, -1)/sqrt(6) by delta (0.621 and 0.792 are the
# moderately and highly unbalanced compositions); the single-cell law at
# n = n0, whose variance does not depend on p, is the control.
suppressMessages(library(DeCovarT))
args <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args)) args[[1]] else file.path("output", "fig07")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
N <- 1000L
N0 <- 1000L
DELTAS <- c(0, 0.02, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.621, 0.7, 0.792)
SEED <- 20261203L

types <- paste0("celltype_", 1:3)
mu <- generate_mean_signature_matrix(
  n_genes = 20L, n_celltypes = 3L, mean_scale = 10,
  target_gram = matrix(c(1, 0.8, 0.1, 0.8, 1, 0.1, 0.1, 0.1, 1), 3L,
    dimnames = list(types, types)),
  seed = 20260807L, nonnegative = TRUE, celltype_names = types
)
p0 <- rep(1 / 3, 3)
loadings <- qr.Q(qr(cbind(p0, diag(3))))[, -1L, drop = FALSE]
m1 <- sum((mu %*% loadings)^2)
kappa <- N0 * m1 * 0.10 / ((1 - 0.10) * (0.7 * sqrt(3 * 20 / 2))^2)
sigma_w <- array(kappa * diag(20), c(20, 20, 3),
  dimnames = list(rownames(mu), rownames(mu), types))
sigma_b <- sigma_w / (N0 / 3)
direction <- c(2, -1, -1) / sqrt(6)

one <- function(delta, law) {
  p <- stats::setNames(p0 + delta * direction, types)
  stopifnot(min(p) > 0)
  if (law == "population") {
    v <- apply(sweep(sigma_b, 3L, p^2, "*"), c(1L, 2L), sum)
    m <- drop(mu %*% p)
    scale <- 1
  } else {
    v <- N0 * apply(sweep(sigma_w, 3L, p, "*"), c(1L, 2L), sum)
    m <- N0 * drop(mu %*% p)
    scale <- N0
  }
  bulk <- withr::with_seed(SEED, m + t(chol(v)) %*% matrix(stats::rnorm(20 * N), 20, N))
  sigma <- if (law == "population") sigma_b else sigma_w
  fits <- t(apply(bulk, 2L, function(y) {
    gls <- DeCovarT::deconvolute_ratios_gls(y / scale, mu, sigma, p_frozen = p, law = law)
    nr <- if (law == "population") {
      DeCovarT::deconvolute_ratios_Newton_Raphson(y, mu, sigma, epsilon = 1e-6, itmax = 100L)
    } else {
      DeCovarT::deconvolute_single_cell(y, mu, sigma, epsilon = 1e-6, itmax = 100L,
        mean_scale = N0, variance_scale = N0)$composition
    }
    c(gls = as.numeric(gls[types]), nr = as.numeric(nr[types]))
  }))
  gls <- fits[, 1:3]
  nr <- fits[, 4:6]
  sq <- function(x) rowMeans(sweep(x, 2L, p)^2)
  d0 <- function(x) sqrt(rowSums(sweep(x, 2L, p0)^2))
  info <- fisher_split(as.numeric(p), mu, sigma, law = law,
    n_cells = if (law == "population") 1 else N0)
  data.frame(
    law = law,
    delta = delta,
    cr_sd = sqrt(sum(diag(solve(info$tangent$mean)))),
    rmse_gls = sqrt(mean(sq(gls))),
    rmse_decovart = sqrt(mean(sq(nr))),
    gain = sqrt(mean(sq(nr))) - sqrt(mean(sq(gls))),
    gain_mcse = stats::sd(sq(nr) / (2 * sqrt(mean(sq(nr)))) -
      sq(gls) / (2 * sqrt(mean(sq(gls))))) / sqrt(N),
    closer_to_p0 = mean(d0(nr) < d0(gls)),
    f_cov = info$f_cov
  )
}

res <- do.call(rbind, lapply(c("population", "single_cell"), function(law) {
  do.call(rbind, lapply(DELTAS, one, law = law))
}))
saveRDS(res, file.path(out_dir, "fig07_barycentre_check.rds"))
print(res, digits = 3)
