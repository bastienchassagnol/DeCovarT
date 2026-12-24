###############################################################################
###   CHECKS OF THE PSEUDO-BULK SIMULATION (FIGURE 3 AND SI APPENDIX D)     ###
###############################################################################
#
# Run from the repository root, once scripts/fig03_simbu_pseudobulk.R and
# scripts/D_simbu_sensitivity.R have written their tables (about 3 min):
#   OPENBLAS_CORETYPE=Haswell OPENBLAS_NUM_THREADS=1 \
#     Rscript scripts/check_fig03_simulation.R cores=6
#
# 1. Invariants of the design: an assertion fails if one is broken.
# 2. least_squares.csv: weighted and generalised least squares with the weights
#    of the true composition, against the fits of the benchmark, which take
#    them at an estimate.
# 3. plateaus.csv: why SCDC and MuSiC keep an error at 4,000 cells. SCDC with
#    and without its weighted basis; weighted least squares with the signature
#    that MuSiC uses, the mean of the patients' profiles.
# 4. cramer_rao.csv: the Cramer-Rao bound of the model of DeCovarT at the true
#    composition, with both scale factors estimated, against its RMSE.
# 5. multinomial.csv: the width of the credible intervals of BayesPrism against
#    the width that a multinomial law of the reads gives, and the variance of a
#    gene between bulk samples over its multinomial variance.
# 6. sandwich.csv: the excess of the RMSE over the bound of part 4 that the
#    fourth moments of the counts predict.
# Tables in output/fig03_simbu_pseudobulk/checks/, quoted in SI D2.

suppressPackageStartupMessages({
  library(Matrix)
  library(DeCovarT)
})
source("scripts/fig03_simbu_functions.R")
option <- function(name, default) {
  hit <- grep(paste0("^", name, "="), commandArgs(TRUE), value = TRUE)
  if (length(hit)) sub("^[^=]*=", "", hit[[1L]]) else default
}
cores <- as.integer(option("cores", "6"))
main_dir <- "output/fig03_simbu_pseudobulk"
benchmark <- readRDS(option(
  "benchmark",
  file.path(main_dir, "fig03_benchmark.rds")
))
nested_file <- "output/D_simbu_sensitivity/D_benchmark.rds"
out_dir <- file.path(main_dir, "checks")
dir.create(out_dir, showWarnings = FALSE)
smc <- readRDS(file.path(main_dir, "cells_smc.rds"))
design <- benchmark$design
data_of <- function(scenario) {
  readRDS(file.path(main_dir, "fits", paste0(scenario, "__data.rds")))
}
panel_of <- function(res) {
  select_panel(
    readRDS(file.path(main_dir, paste0("panel_", res, ".rds"))),
    PANEL_SIZE
  )
}

# 1. Invariants ---------------------------------------------------------------

for (i in seq_len(nrow(design))) {
  d <- data_of(design$scenario[[i]])
  truth <- benchmark$truth[benchmark$truth$scenario == design$scenario[[i]], ]
  stopifnot(
    sum(d$m) == design$n_cells[[i]],
    all.equal(unname(d$p), unname(d$m / design$n_cells[[i]])),
    all.equal(unname(d$p[truth$cell_type]), truth$truth),
    all(d$bulk >= 0 & d$bulk == round(d$bulk))
  )
}
for (res in names(benchmark$moments)) {
  counts <- smc$counts[panel_of(res), ]
  type <- factor(smc$cells[[res]])
  # The reference holds the moments of the cells that make the bulk samples.
  mean_of <- vapply(
    levels(type),
    function(j) Matrix::rowMeans(counts[, type == j]),
    numeric(nrow(counts))
  )
  stopifnot(all.equal(mean_of, benchmark$moments[[res]]$mu))
  # The same seed draws the same bulk samples.
  s <- design[design$resolution == res, ][1L, ]
  d <- data_of(s$scenario)
  again <- draw_pseudobulks(
    counts,
    type,
    d$p,
    s$n_cells,
    ncol(d$bulk),
    s$seed
  )
  stopifnot(identical(unname(again$bulk), unname(d$bulk)))
}
cat("failed fits:", sum(benchmark$status$status != "ok"), "\n")
if (file.exists(nested_file)) {
  splits <- readRDS(nested_file)$nested_splits
  for (s in splits) {
    stopifnot(
      !anyDuplicated(unlist(s)),
      setequal(unlist(s), unique(smc$cells$patient))
    )
  }
  cat("nested splits without a shared patient:", length(splits), "\n")
}

# 2. Weights of the true composition ------------------------------------------

# WLS and GLS on the shares of the panel transcripts, converted to proportions
# of cells, as in the benchmark.
least_squares <- function(bulk, truth, mu, sigma, weights_at, fit) {
  size <- colSums(mu)
  for (j in seq_along(size)) {
    sigma[,, j] <- sigma[,, j] / size[[j]]
  }
  shares <- weights_at[colnames(mu)]
  y <- sweep(bulk, 2L, colSums(bulk), "/")
  squared <- vapply(
    seq_len(ncol(y)),
    function(b) {
      q <- fit(y[, b], sweep(mu, 2L, size, "/"), sigma, shares, "single_cell")
      p <- q / size
      mean((p / sum(p) - truth[colnames(mu)])^2)
    },
    numeric(1)
  )
  sqrt(mean(squared))
}
transcript_shares <- function(p, mu) {
  q <- p[colnames(mu)] * colSums(mu)
  q / sum(q)
}
rmse_of <- function(scenario, method) {
  e <- benchmark$estimates
  e <- e[e$scenario == scenario & e$method == method, ]
  sqrt(mean((e$proportion - e$truth)^2))
}
rows <- parallel::mclapply(
  seq_len(nrow(design)),
  function(i) {
    s <- design[i, ]
    d <- data_of(s$scenario)
    m <- benchmark$moments[[s$resolution]]
    l <- benchmark$lambda
    sigma <- shrink_moments(m, l$lambda[l$scenario == s$scenario & l$selected])
    at <- transcript_shares(d$p, m$mu)
    data.frame(
      s[c("scenario", "resolution", "composition", "n_cells")],
      wls_true = least_squares(
        d$bulk,
        d$p,
        m$mu,
        sigma,
        at,
        deconvolute_ratios_wls
      ),
      gls_true = least_squares(
        d$bulk,
        d$p,
        m$mu,
        sigma,
        at,
        deconvolute_ratios_gls
      ),
      wls = rmse_of(s$scenario, "WLS"),
      gls = rmse_of(s$scenario, "GLS"),
      diagonal = rmse_of(s$scenario, "Diagonal likelihood"),
      decovart = rmse_of(s$scenario, "DeCovarT")
    )
  },
  mc.cores = cores,
  mc.preschedule = FALSE
)
rows <- do.call(rbind, rows)
utils::write.csv(
  rows,
  file.path(out_dir, "least_squares.csv"),
  row.names = FALSE
)
ratio <- function(a, b) {
  round(tapply(log(rows[[a]] / rows[[b]]), rows$n_cells, \(x) exp(mean(x))), 3)
}
cat("geometric mean of the RMSE ratios, by number of cells\n")
print(rbind(
  "WLS / GLS, true weights" = ratio("wls_true", "gls_true"),
  "WLS / GLS" = ratio("wls", "gls"),
  "diagonal / DeCovarT" = ratio("diagonal", "decovart"),
  "GLS / DeCovarT" = ratio("gls", "decovart"),
  "DeCovarT / GLS, true weights" = ratio("decovart", "gls_true")
))

# 3. Errors that remain at 4,000 cells ----------------------------------------

scdc_rmse <- function(bulk, truth, counts, type, weighted) {
  pheno <- function(...) Biobase::AnnotatedDataFrame(data.frame(...))
  fit <- suppressMessages(SCDC::SCDC_prop_ONE(
    Biobase::ExpressionSet(
      bulk,
      pheno(id = colnames(bulk), row.names = colnames(bulk))
    ),
    Biobase::ExpressionSet(
      as.matrix(counts),
      pheno(
        type = as.character(type),
        subject = "reference",
        row.names = colnames(counts)
      )
    ),
    "type",
    "subject",
    ct.sub = names(truth),
    weight.basis = weighted
  ))
  sqrt(mean((t(fit$prop.est.mvw[, names(truth)]) - truth)^2))
}
plateaus <- lapply(names(benchmark$moments), function(res) {
  counts <- smc$counts[panel_of(res), ]
  type <- factor(smc$cells[[res]])
  patient <- smc$cells$patient
  complete <- complete_patients(type, patient, 5L)
  by_patient <- lapply(complete, function(who) {
    vapply(
      levels(type),
      function(j) rowMeans(counts[, patient == who & type == j, drop = FALSE]),
      numeric(nrow(counts))
    )
  })
  m <- benchmark$moments[[res]]
  sigma <- shrink_moments(m, 0.01)
  s <- design[design$resolution == res & design$n_cells == 4000, ]
  do.call(
    rbind,
    lapply(seq_len(nrow(s)), function(i) {
      d <- data_of(s$scenario[[i]])
      wls <- function(mu) {
        least_squares(
          d$bulk,
          d$p,
          mu,
          sigma,
          transcript_shares(d$p, m$mu),
          deconvolute_ratios_wls
        )
      }
      few <- d$bulk[, 1:20]
      data.frame(
        scenario = s$scenario[[i]],
        wls_exact = wls(m$mu),
        wls_patient_means = wls(Reduce(`+`, by_patient) / length(by_patient)),
        music = rmse_of(s$scenario[[i]], "MuSiC"),
        mead = rmse_of(s$scenario[[i]], "MEAD"),
        scdc = scdc_rmse(few, d$p, counts, type, TRUE),
        scdc_unweighted_basis = scdc_rmse(few, d$p, counts, type, FALSE)
      )
    })
  )
})
plateaus <- do.call(rbind, plateaus)
utils::write.csv(
  plateaus,
  file.path(out_dir, "plateaus.csv"),
  row.names = FALSE
)
print(plateaus, digits = 3, row.names = FALSE)

# 4. Cramer-Rao bound ---------------------------------------------------------

# Root mean, over the cell types, of the diagonal of the inverse efficient
# information (both scale factors profiled out); f_cov, the share of the
# covariance-derivative term in the information; width_ratio, the width of the
# profile likelihood-ratio intervals over that of a Gaussian interval at the
# bound.
likelihood <- benchmark$estimates[benchmark$estimates$method == "DeCovarT", ]
cramer_rao <- parallel::mclapply(
  seq_len(nrow(design)),
  function(i) {
    s <- design[i, ]
    m <- benchmark$moments[[s$resolution]]
    l <- benchmark$lambda
    information <- fisher_split(
      data_of(s$scenario)$p[colnames(m$mu)],
      m$mu,
      shrink_moments(m, l$lambda[l$scenario == s$scenario & l$selected]),
      "single_cell",
      n_cells = s$n_cells
    )
    v <- helmert_basis(ncol(m$mu))
    bound <- v %*% solve(information$efficient, t(v))
    ci <- likelihood[likelihood$scenario == s$scenario, ]
    width <- tapply(ci$upper - ci$lower, ci$cell_type, mean)[colnames(m$mu)]
    data.frame(
      s[c("scenario", "resolution", "composition", "n_cells")],
      f_cov = information$f_cov,
      bound = sqrt(mean(diag(bound))),
      width_ratio = exp(mean(log(
        width / (2 * stats::qnorm(0.975) * sqrt(diag(bound)))
      ))),
      decovart = rmse_of(s$scenario, "DeCovarT")
    )
  },
  mc.cores = cores,
  mc.preschedule = FALSE
)
cramer_rao <- do.call(rbind, cramer_rao)
cramer_rao$ratio <- cramer_rao$decovart / cramer_rao$bound
utils::write.csv(
  cramer_rao,
  file.path(out_dir, "cramer_rao.csv"),
  row.names = FALSE
)
print(cramer_rao, digits = 3, row.names = FALSE)

# 5. Credible intervals and the sampling of the reads -------------------------

# With known profiles, a bulk sample of N reads has the information
# N phi' diag(1 / phi q) phi on the shares q of the RNA. The delta method
# carries its inverse, on the tangent space of the simplex, to the proportions.
credible <- benchmark$estimates[benchmark$estimates$method == "BayesPrism", ]
multinomial <- lapply(seq_len(nrow(design)), function(i) {
  s <- design[i, ]
  m <- benchmark$moments[[s$resolution]]
  size <- colSums(m$mu)
  profile <- sweep(m$mu, 2L, size, "/")
  p <- data_of(s$scenario)$p[colnames(m$mu)]
  share <- p * size / sum(p * size)
  read <- drop(profile %*% share)
  n_reads <- s$n_cells * sum(p * size)
  v <- helmert_basis(length(p))
  information <- n_reads * crossprod(profile, profile / read)
  shares <- v %*% solve(t(v) %*% information %*% v, t(v))
  to_cells <- (diag(1 / size) - outer(p, 1 / size)) / sum(share / size)
  width <- 2 *
    stats::qnorm(0.975) *
    sqrt(diag(to_cells %*% shares %*% t(to_cells)))
  ci <- credible[credible$scenario == s$scenario, ]
  observed <- tapply(ci$upper - ci$lower, ci$cell_type, mean)[colnames(m$mu)]
  gene_variance <- apply(m$sigma, 3L, diag)
  variance <- s$n_cells * drop(gene_variance %*% p)
  data.frame(
    s[c("scenario", "resolution", "composition", "n_cells")],
    posterior = mean(observed),
    multinomial = mean(width),
    ratio = exp(mean(log(observed / width))),
    median_dispersion = stats::median(variance / (n_reads * read)),
    max_dispersion = max(variance / (n_reads * read))
  )
})
multinomial <- do.call(rbind, multinomial)
utils::write.csv(
  multinomial,
  file.path(out_dir, "multinomial.csv"),
  row.names = FALSE
)
print(multinomial, digits = 3, row.names = FALSE)

# 6. Fourth moments of the counts ---------------------------------------------

# The bound holds for Gaussian samples. In the sandwich variance, the variance
# of the efficient score over new bulk samples replaces its Gaussian value.
# predicted, observed: standard deviation of the estimates over the bound;
# tail: variance of the squared Mahalanobis norm of the residuals, over its
# Gaussian value 2 G.
sandwich <- parallel::mclapply(
  seq_len(nrow(design)),
  function(i) {
    s <- design[i, ]
    n <- s$n_cells
    m <- benchmark$moments[[s$resolution]]
    l <- benchmark$lambda
    sigma <- shrink_moments(m, l$lambda[l$scenario == s$scenario & l$selected])
    p <- data_of(s$scenario)$p[colnames(m$mu)]
    centre <- drop(n * m$mu %*% p)
    inverse <- solve(n * apply(sigma, 1:2, function(x) sum(x * p)))
    r <- draw_pseudobulks(
      smc$counts[panel_of(s$resolution), ],
      smc$cells[[s$resolution]],
      p,
      n,
      1000L,
      9000L + i
    )$bulk -
      centre
    u <- inverse %*% r
    norm <- colSums(r * u)
    traces <- n * apply(sigma, 3L, function(x) sum(inverse * x))
    score <- vapply(
      seq_along(p),
      function(j) {
        n *
          drop(m$mu[, j] %*% u) +
          (n * colSums(u * (sigma[,, j] %*% u)) - traces[[j]]) / 2
      },
      norm
    )
    # Efficient score: the scores of the two scale factors projected out.
    to_mean <- n * drop(crossprod(m$mu, inverse %*% centre))
    score <- score -
      outer(drop(centre %*% u) / sum(centre * (inverse %*% centre)), to_mean) -
      outer((norm - length(centre)) / (2 * length(centre)), traces)
    v <- helmert_basis(length(p))
    bound <- solve(
      fisher_split(p, m$mu, sigma, "single_cell", n_cells = n)$efficient
    )
    variance <- bound %*% stats::cov(score %*% v) %*% bound
    data.frame(
      s[c("scenario", "resolution", "composition", "n_cells")],
      predicted = sqrt(sum(diag(variance)) / sum(diag(bound))),
      observed = cramer_rao$ratio[cramer_rao$scenario == s$scenario],
      tail = mean((norm - length(centre))^2) / (2 * length(centre))
    )
  },
  mc.cores = cores,
  mc.preschedule = FALSE
)
sandwich <- do.call(rbind, sandwich)
utils::write.csv(
  sandwich,
  file.path(out_dir, "sandwich.csv"),
  row.names = FALSE
)
print(sandwich, digits = 3, row.names = FALSE)
cat("all checks passed\n")
