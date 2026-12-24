# Numbers of the sensitivity analyses of the pseudo-bulk simulation quoted in
# article/decovart.tex (Section 3), in SI Appendix D3 and in
# vignettes/R4-simbu-pseudobulk.qmd.
# Usage: Rscript scripts/D_simbu_sensitivity_summary_numbers.R \
#   [output/D_simbu_sensitivity/D_benchmark.rds] \
#   [article/figs/D_simbu_sensitivity/data]
#
# The second argument is the folder of tables that the `data` step of
# article/scripts/D_simbu_sensitivity.R writes: the stretched intervals, the
# boundary tests and the scale factors are read there.

options(width = 200)
args <- c(
  commandArgs(trailingOnly = TRUE),
  "output/D_simbu_sensitivity/D_benchmark.rds",
  "article/figs/D_simbu_sensitivity/data"
)
if (length(args) == 3L) {
  args[[2L]] <- args[[3L]]
}
b <- readRDS(args[[1L]])
table_of <- function(name) {
  utils::read.csv(file.path(args[[2L]], paste0(name, ".csv")))
}
show <- function(title, x, digits = 3) {
  cat("\n==", title, "==\n")
  print(x, digits = digits, row.names = FALSE)
}
rms <- function(x) sqrt(mean(x^2))
geometric <- function(x) exp(mean(log(x)))
short <- function(method) {
  sub(
    "DeCovarT, intensity from the calibration patients",
    "DeCovarT cal.",
    method,
    fixed = TRUE
  )
}

# a. Patients absent from the reference -----------------------------------------

a <- b$nested
a$method <- short(a$method)
a$error <- a$estimate - a$truth
a$composition <- sub("_[0-9]+$", "", a$bulk)
a$split <- paste(a$resolution, a$partition, a$fold)
show("missing nested estimates", table(a$method, is.na(a$estimate)))
a <- a[!is.na(a$estimate), ]
test <- a[a$set == "test", ]
exact <- merge(b$exact$estimates, b$exact$design[c("scenario", "resolution")])
exact <- exact[!is.na(exact$proportion), ]
pooled <- tapply(test$error, test[c("method", "resolution")], rms)
reference <- tapply(
  exact$proportion - exact$truth,
  exact[c("method", "resolution")],
  rms
)
source_row <- sub(" cal.", "", rownames(pooled), fixed = TRUE)
show(
  "splits by resolution",
  tapply(test$split, test$resolution, function(x) {
    length(unique(x))
  })
)
show("RMSE on the test patients, pooled over the splits", pooled)
show(
  "that RMSE over the RMSE with the exact reference",
  pooled / reference[source_row, colnames(pooled), drop = FALSE]
)
per_split <- tapply(test$error, test[c("split", "method")], rms)
of <- sub(" .*", "", rownames(per_split))
for (res in unique(of)) {
  x <- per_split[of == res, , drop = FALSE]
  show(paste(res, "- RMSE by split"), x)
  show(
    paste(res, "- RMSE by split: median, lowest, highest"),
    apply(x, 2L, function(v) c(stats::median(v), range(v)))
  )
  show(
    paste(res, "- splits where the column is below DeCovarT"),
    colSums(x < x[, "DeCovarT"])
  )
}
show(
  "RMSE by composition",
  tapply(test$error, test[c("method", "composition", "resolution")], rms)
)
show(
  "RMSE by cell type, broad",
  with(
    test[test$resolution == "broad", ],
    tapply(error, list(cell_type, method), rms)
  )
)
show(
  "RMSE by cell type, fine",
  with(
    test[test$resolution == "fine", ],
    tapply(error, list(cell_type, method), rms)
  )
)
l <- b$nested_lambda
show(
  "intensity by bulk likelihood, test patients",
  table(l$resolution[l$set == "test"], l$by_likelihood[l$set == "test"])
)
one <- unique(l[c("resolution", "partition", "fold", "by_error")])
show("intensity by error, one per split", table(one$resolution, one$by_error))
calibration <- table_of("a_calibration")
calibration$method <- short(calibration$method)
show(
  "intervals: mean over the splits, before and after stretching",
  stats::aggregate(
    cbind(coverage, width) ~ stage + method + resolution,
    calibration,
    mean
  )
)
show(
  "coverage of each split: lowest and highest",
  stats::aggregate(
    coverage ~ stage + method + resolution,
    calibration,
    range
  )
)
before <- calibration[calibration$stage == "before", ]
show(
  "stretching factor: median, lowest, highest",
  stats::aggregate(factor ~ method + resolution, before, function(x) {
    c(stats::median(x), range(x))
  })
)

# Same test samples, with the means and the covariances of the training or of
# the test patients.
swapped <- merge(
  stats::aggregate(
    squared_error ~ lambda + covariances + means + resolution,
    b$swap,
    mean
  ),
  stats::aggregate(
    effective_cells ~ lambda + covariances + means + resolution,
    b$swap,
    stats::median
  )
)
swapped$rmse <- sqrt(swapped$squared_error)
show(
  "origin of the means and of the covariances: RMSE, median effective cells",
  swapped[
    order(swapped$resolution, swapped$means, swapped$covariances),
    c(
      "resolution",
      "means",
      "covariances",
      "lambda",
      "rmse",
      "effective_cells"
    )
  ]
)

# b. Cell size -------------------------------------------------------------------

size <- b$cell_size
long <- rbind(
  data.frame(
    size[c("scenario", "signature")],
    method = "DeCovarT",
    to_truth = size$DeCovarT - size$truth,
    to_rna = size$DeCovarT - size$rna_share
  ),
  data.frame(
    size[c("scenario", "signature")],
    method = "NNLS",
    to_truth = size$NNLS - size$truth,
    to_rna = size$NNLS - size$rna_share
  )
)
show(
  "cell size: RMSE to the proportions and to the shares of the RNA",
  stats::aggregate(
    cbind(to_truth, to_rna) ~ signature + scenario + method,
    long,
    rms
  )
)
balanced <- size[
  grepl("balanced", size$scenario) & size$signature == "normalised",
]
show(
  "balanced, normalised signatures: mean estimate, truth and share of the RNA",
  stats::aggregate(
    cbind(DeCovarT, truth, rna_share) ~ cell_type + scenario,
    balanced,
    mean
  )
)

# c. Another cohort --------------------------------------------------------------

other <- merge(
  b$external$estimates,
  b$external$design[c("scenario", "resolution", "composition")]
)
other$error <- other$proportion - other$truth
show("missing external estimates", table(other$method, is.na(other$error)))
other <- other[!is.na(other$error), ]
cohort <- tapply(other$error, other[c("method", "resolution")], rms)
cohort <- cohort[order(cohort[, 1L]), , drop = FALSE]
show("RMSE on the other cohort", cohort)
show(
  "RMSE on the other cohort over that with the exact reference",
  cohort / reference[rownames(cohort), colnames(cohort), drop = FALSE]
)
show(
  "RMSE on the other cohort by composition",
  tapply(other$error, other[c("method", "composition", "resolution")], rms)
)
ci <- other[!is.na(other$lower), ]
ci$covered <- ci$lower <= ci$truth & ci$truth <= ci$upper
ci$width <- ci$upper - ci$lower
show(
  "intervals on the other cohort: coverage and mean width",
  stats::aggregate(cbind(covered, width) ~ method + resolution, ci, mean)
)
show(
  "the same by scenario",
  stats::aggregate(cbind(covered, width) ~ scenario + method, ci, mean)
)
show(
  "intensity selected on the other cohort",
  b$external$lambda[
    b$external$lambda$selected,
    c("scenario", "lambda")
  ]
)

# d. Absent types ------------------------------------------------------------------

show("share of the tests that reject absence at 5%", table_of("d_absent"))

# e. Scale factors -----------------------------------------------------------------

scales <- table_of("e_scales")
show("profiled and oracle scale factors", scales)
wide <- stats::reshape(
  scales[c("n_cells", "dispersion", "scales", "width")],
  idvar = c("n_cells", "dispersion"),
  timevar = "scales",
  direction = "wide"
)
wide$ratio <- wide$width.profiled / wide$width.oracle
show("width profiled over width oracle", wide)
