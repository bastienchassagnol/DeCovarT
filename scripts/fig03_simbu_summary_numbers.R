# Numbers of the pseudo-bulk simulation quoted in article/decovart.tex
# (Section 3, Figure 3), in SI Appendix D2 and in
# vignettes/R4-simbu-pseudobulk.qmd.
# Usage: Rscript scripts/fig03_simbu_summary_numbers.R [output/fig03_simbu_pseudobulk/fig03_benchmark.rds]
#
# DECALS and lsei solve the same constrained least squares: "lsei" stands for
# both. The error of a bulk sample is its mean squared error over the cell
# types; methods are compared through the paired differences of that error over
# the 100 bulk samples of a scenario. The numbers that need new fits come from
# scripts/check_fig03_simulation.R.

options(width = 200)
args <- commandArgs(trailingOnly = TRUE)
b <- readRDS(
  if (length(args)) {
    args[[1L]]
  } else {
    "output/fig03_simbu_pseudobulk/fig03_benchmark.rds"
  }
)
show <- function(title, x, digits = 3) {
  cat("\n==", title, "==\n")
  print(x, digits = digits)
}
geometric <- function(x) exp(mean(log(x)))

design <- b$design[c("scenario", "resolution", "composition", "n_cells")]
e <- merge(b$estimates[b$estimates$method != "DECALS", ], design)
e$error <- e$proportion - e$truth

# Point estimates --------------------------------------------------------------

per_bulk <- stats::aggregate(
  error ~ scenario + n_cells + method + sample_id,
  e,
  function(x) mean(x^2)
)
mse <- tapply(per_bulk$error, per_bulk[c("scenario", "method")], mean)
rmse <- sqrt(mse)
n_cells <- design$n_cells[match(rownames(rmse), design$scenario)]
others <- setdiff(colnames(rmse), "DeCovarT")

show(
  "scenarios in which each method has the lowest RMSE",
  table(colnames(rmse)[apply(rmse, 1L, which.min)])
)
gap <- rmse[, "DeCovarT"] / apply(rmse, 1L, min, na.rm = TRUE)
show("RMSE of DeCovarT over the lowest, where it is not", gap[gap > 1])
show(
  "range of the RMSE of DeCovarT by number of cells",
  do.call(rbind, tapply(rmse[, "DeCovarT"], n_cells, range))
)
wide <- tapply(
  per_bulk$error,
  list(paste(per_bulk$scenario, per_bulk$sample_id), per_bulk$method),
  sum
)
scenario_of <- sub(" .*", "", rownames(wide))
z <- vapply(
  others,
  function(m) {
    tapply(wide[, m] - wide[, "DeCovarT"], scenario_of, function(d) {
      mean(d) / (stats::sd(d) / sqrt(length(d)))
    })
  },
  numeric(nrow(rmse))
)
z_cells <- design$n_cells[match(rownames(z), design$scenario)]
by_cells <- function(x, f) {
  t(vapply(split(as.data.frame(x), z_cells), f, numeric(ncol(x))))
}
show(
  "scenarios (of 6) with a higher error than DeCovarT, z > 2",
  by_cells(z > 2, colSums)
)
show(
  "scenarios (of 6) with a lower error than DeCovarT, z < -2",
  by_cells(z < -2, colSums)
)
ratio <- rmse[, others] / rmse[, "DeCovarT"]
show(
  "RMSE over that of DeCovarT, geometric mean",
  sort(apply(ratio, 2L, geometric))
)
step <- function(a, b) {
  x <- rmse[, a] / rmse[, b]
  c(tapply(x, n_cells, geometric), all = geometric(x))
}
show(
  "ladder of least squares and likelihood, geometric mean of the ratios",
  rbind(
    "lsei / WLS" = step("lsei", "WLS"),
    "WLS / GLS" = step("WLS", "GLS"),
    "GLS / DeCovarT" = step("GLS", "DeCovarT"),
    "diagonal / DeCovarT" = step("Diagonal likelihood", "DeCovarT")
  )
)

# Errors that more cells do not reduce
stem <- sub("_[0-9]+$", "", rownames(rmse))
fall <- vapply(
  colnames(rmse),
  function(m) {
    geometric(
      rmse[n_cells == 4000, m][order(stem[n_cells == 4000])] /
        rmse[n_cells == 1000, m][order(stem[n_cells == 1000])]
    )
  },
  0
)
show("RMSE at 4000 cells over that at 1000, geometric mean", sort(fall))
bias <- stats::aggregate(
  error ~ scenario + method + cell_type,
  e,
  function(x) c(mean(x)^2, mean(x^2))
)
bias <- stats::aggregate(
  cbind(squared_bias = bias$error[, 1L], mse = bias$error[, 2L]) ~ scenario +
    method,
  bias,
  mean
)
bias <- bias[grepl("_4000$", bias$scenario), ]
show(
  "share of the squared bias in the squared error at 4000 cells, mean",
  sort(tapply(bias$squared_bias / bias$mse, bias$method, mean))
)

# Within the broad types and on their sums, fine resolution
lineage <- list(
  `CD4 T` = c("CD4+ T", "Regulatory T", "T helper 17"),
  `CD8 T / NK` = c("CD8+ T", "NK"),
  Stroma = c("Fibroblast", "Myofibroblast", "Pericyte"),
  Endothelial = c("Tip-like EC", "Stalk-like EC"),
  Myeloid = c("SPP1+ macrophage", "Pro-inflammatory", "cDC")
)
f <- e[
  e$resolution == "fine" &
    e$n_cells == 4000 &
    e$method %in% c("DeCovarT", "Diagonal likelihood"),
]
f$lineage <- rep(names(lineage), lengths(lineage))[
  match(f$cell_type, unlist(lineage))
]
f$lineage[is.na(f$lineage)] <- f$cell_type[is.na(f$lineage)]
key <- error ~ method + scenario + sample_id + lineage
on_sums <- stats::aggregate(key, f, sum)
within <- stats::aggregate(
  key,
  f[f$lineage %in% names(lineage), ],
  function(x) sum((x - mean(x))^2)
)
rms <- function(x, method, squared = FALSE) {
  tapply(if (squared) x else x^2, method, function(v) sqrt(mean(v)))
}
show(
  "diagonal likelihood over DeCovarT, 16 fine types at 4000 cells",
  c(
    within_broad_types = unname(
      rms(within$error, within$method, TRUE)["Diagonal likelihood"] /
        rms(within$error, within$method, TRUE)["DeCovarT"]
    ),
    sums_of_broad_types = unname(
      rms(on_sums$error, on_sums$method)["Diagonal likelihood"] /
        rms(on_sums$error, on_sums$method)["DeCovarT"]
    )
  )
)

# The scenario of Figure 3d,e
shown <- e[e$scenario == "fine_sister_1000", ]
sisters <- c("CD4+ T", "T helper 17", "Regulatory T", "CD8+ T")
shown <- shown[shown$cell_type %in% sisters, ]
show(
  "fine_sister_1000: share of the estimates at zero",
  tapply(shown$proportion < 1e-6, shown[c("method", "cell_type")], mean),
  2
)
show(
  "fine_sister_1000: mean estimate",
  tapply(shown$proportion, shown[c("method", "cell_type")], mean)
)
dominated <- e[e$method == "CIBERSORT" & e$composition == "sister", ]
show(
  "CIBERSORT, CD4 T at 0.70: mean estimate by scenario",
  tapply(dominated$proportion, dominated[c("cell_type", "scenario")], mean),
  2
)
show(
  "DICEPro: mean proportion of its unknown component",
  tapply(
    e$proportion[e$cell_type == "Unknown"],
    e$scenario[e$cell_type == "Unknown"],
    mean
  ),
  2
)

# Shrinkage intensity and scale factors ------------------------------------------

show(
  "selected shrinkage intensity",
  table(b$lambda$lambda[b$lambda$selected])
)
s <- merge(b$scales, design)
show(
  "medians of c / n and phi / n",
  stats::aggregate(
    cbind(c = mean_scale / n_cells, phi = variance_scale / n_cells) ~
      scenario,
    s,
    stats::median
  )
)

# Intervals ----------------------------------------------------------------------

ci <- e[!is.na(e$lower) & !is.na(e$upper) & e$cell_type != "Unknown", ]
ci$covered <- ci$lower <= ci$truth & ci$truth <= ci$upper
ci$width <- ci$upper - ci$lower
coverage <- tapply(ci$covered, ci[c("scenario", "method")], mean)
width <- tapply(ci$width, ci[c("scenario", "method")], mean)
cells <- design$n_cells[match(rownames(coverage), design$scenario)]
range_by <- function(x) {
  out <- lapply(colnames(x), function(m) {
    r <- tapply(x[, m], cells, range, na.rm = TRUE)
    data.frame(
      method = m,
      n_cells = names(r),
      low = vapply(r, min, 0),
      high = vapply(r, max, 0),
      row.names = NULL
    )
  })
  do.call(rbind, out)
}
show(
  "coverage of the 95% intervals, range over the scenarios",
  range_by(coverage)
)
show("mean width, range over the scenarios", range_by(width))
show(
  "coverage over all the scenarios: mean, median, lowest, highest",
  apply(coverage, 2L, function(x) {
    x <- x[!is.na(x)]
    c(mean(x), stats::median(x), min(x), max(x))
  })
)
show(
  "width over that of DeCovarT, geometric mean by number of cells",
  if ("DeCovarT" %in% colnames(width)) {
    apply(width / width[, "DeCovarT"], 2L, function(x) {
      tapply(x, cells, geometric)
    })
  } else {
    "no interval of DeCovarT yet"
  }
)
show(
  "coverage by size of the true proportion",
  tapply(
    ci$covered,
    list(ci$method, cut(ci$truth, c(0, 0.05, 0.2, 1))),
    mean
  )
)
show(
  "coverage and width, mean over the six scenarios of a number of cells",
  list(
    coverage = apply(coverage, 2L, function(x) tapply(x, cells, mean)),
    width = apply(width, 2L, function(x) tapply(x, cells, mean))
  )
)
# Sampled cells of the type in the bulk sample, and the side of the misses.
ci$cells <- round(
  ci$truth * design$n_cells[match(ci$scenario, design$scenario)]
)
ci$missed_low <- ci$truth < ci$lower
ci$missed_high <- ci$truth > ci$upper
show(
  "DeCovarT: coverage by number of cells of the type",
  stats::aggregate(
    cbind(covered, missed_low, missed_high) ~ cells + scenario,
    ci[ci$method == "DeCovarT", ],
    mean
  )
)
show(
  "coverage by class of the number of cells of the type, all scenarios",
  tapply(
    ci$covered,
    list(ci$method, cut(ci$cells, c(0, 12, 50, 100, 200, 500, Inf))),
    mean
  )
)
