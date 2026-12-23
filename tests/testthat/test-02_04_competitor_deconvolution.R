# Tiny scenario: G = 6 genes, J = 2 types, 3 bulk samples.
competitor_fixture <- function(seed = 1L) {
  withr::local_seed(seed, .local_envir = parent.frame())
  genes <- paste0("g", 1:6)
  types <- c("A", "B")
  mu <- matrix(
    c(60, 5, 40, 8, 4, 30, 6, 50, 5, 45, 30, 4),
    nrow = 6,
    dimnames = list(genes, types)
  )
  p <- cbind(s1 = c(0.7, 0.3), s2 = c(0.5, 0.5), s3 = c(0.2, 0.8))
  bulk <- mu %*% p + matrix(stats::rnorm(18), 6)
  bulk[] <- round(pmax(0, bulk))
  cell_type <- rep(types, each = 30)
  counts <- t(vapply(
    cell_type,
    function(ty) round(pmax(0, stats::rnorm(6, mu[, ty], sqrt(mu[, ty])))),
    numeric(6)
  ))
  colnames(counts) <- genes
  rownames(counts) <- paste0("cell_", seq_along(cell_type))
  list(
    bulk = bulk,
    mu = mu,
    sd = sqrt(mu),
    counts = counts,
    cell_type = cell_type,
    individual = rep(rep(paste0("ind", 1:3), each = 10), 2),
    types = types
  )
}

expect_proportions <- function(est, types, samples) {
  expect_true(is.matrix(est))
  expect_identical(dimnames(est), list(types, samples))
  expect_true(all(is.finite(est)))
  expect_true(all(est >= 0 & est <= 1))
  expect_equal(unname(colSums(est)), rep(1, length(samples)), tolerance = 1e-6)
}

test_that("DWLS returns a types x samples proportion matrix", {
  skip_on_cran()
  skip_if_not_installed("DWLS")
  fx <- competitor_fixture()
  est <- deconvolute_dwls(fx$bulk, fx$mu)
  expect_proportions(est, fx$types, colnames(fx$bulk))
})

test_that("DeMixSC weights return proportions", {
  skip_if_not_installed("nnls")
  fx <- competitor_fixture()
  est <- deconvolute_demixsc(fx$bulk, fx$mu)
  expect_proportions(est, fx$types, colnames(fx$bulk))
  expect_identical(attr(est, "note"), "")
})

test_that("DECALS returns proportions with ordered intervals", {
  skip_if_not_installed("quadprog")
  fx <- competitor_fixture()
  est <- deconvolute_decals(fx$bulk, fx$mu)
  expect_proportions(est, fx$types, colnames(fx$bulk))
  expect_true(all(attr(est, "lower") <= est + 1e-12))
  expect_true(all(attr(est, "upper") >= est - 1e-12))
  expect_identical(dim(attr(est, "lower")), dim(est))
  expect_match(attr(est, "note"), "identity covariance")
})

test_that("SCDC returns proportions", {
  skip_on_cran()
  skip_if_not_installed("SCDC")
  skip_if_not_installed("Biobase")
  fx <- competitor_fixture()
  est <- deconvolute_scdc(fx$bulk, fx$counts, fx$cell_type)
  expect_proportions(est, fx$types, colnames(fx$bulk))
})

test_that("BayesPrism returns proportions", {
  skip_on_cran()
  skip_if_not_installed("BayesPrism")
  fx <- competitor_fixture()
  est <- deconvolute_bayesprism(fx$bulk, fx$counts, fx$cell_type, seed = 1L)
  expect_proportions(est, fx$types, colnames(fx$bulk))
})

test_that("MuSiC returns proportions and needs two subjects", {
  skip_on_cran()
  skip_if_not_installed("MuSiC")
  skip_if_not_installed("SingleCellExperiment")
  fx <- competitor_fixture()
  est <- deconvolute_music(fx$bulk, fx$counts, fx$cell_type, fx$individual)
  expect_proportions(est, fx$types, colnames(fx$bulk))
  expect_error(
    deconvolute_music(fx$bulk, fx$counts, fx$cell_type, rep("one", 60)),
    "two subjects"
  )
})

test_that("MEAD returns proportions", {
  skip_on_cran()
  skip_if_not_installed("MEAD")
  skip_if_not_installed("vashr")
  skip_if_not_installed("Rfast")
  skip_if_not_installed("SingleCellExperiment")
  fx <- competitor_fixture()
  est <- deconvolute_mead(
    fx$bulk,
    fx$counts,
    fx$cell_type,
    fx$individual,
    fx$mu
  )
  expect_proportions(est, fx$types, colnames(fx$bulk))
  expect_type(attr(est, "note"), "character")
})

test_that("MEAD intervals are on the scale of the cell proportions", {
  skip_on_cran()
  skip_if_not_installed("MEAD")
  skip_if_not_installed("vashr")
  skip_if_not_installed("Rfast")
  skip_if_not_installed("SingleCellExperiment")
  fx <- competitor_fixture()
  fit <- function(...) {
    deconvolute_mead(
      fx$bulk,
      fx$counts,
      fx$cell_type,
      fx$individual,
      fx$mu,
      ...
    )
  }
  est <- fit(intervals = TRUE)
  expect_true(all(attr(est, "lower") <= est & est <= attr(est, "upper")))
  expect_null(attr(fit(), "lower"))

  # Independent route: transcript shares q of the released MEAD(), converted
  # to p = (q / s) / sum(q / s). For two types dp_1/dq_1 = p_1 p_2 / (q_1 q_2),
  # and the standard errors of q_1 and p_1 are related by that factor.
  released <- .fit_mead(
    fx$bulk,
    t(fx$counts),
    fx$cell_type,
    fx$individual,
    fx$types
  )$fit
  q <- released$p_hat[fx$types, ]
  p <- .shares_to_cells(q, colSums(fx$mu))
  expect_equal(unclass(est), p, ignore_attr = TRUE, tolerance = 1e-8)
  se <- released$p_hat_se["A", ] * p["A", ] * p["B", ] / (q["A", ] * q["B", ])
  upper <- pmin(p["A", ] + stats::qnorm(0.975) * se, 1)
  expect_equal(attr(est, "upper")["A", ], upper, tolerance = 1e-8)

  expect_error(
    deconvolute_mead(fx$bulk, fx$counts, fx$cell_type, rep("one", 60), fx$mu),
    "two reference individuals"
  )
})

# deconvolute_bayesprism() itself stops when the draws do not average to the
# posterior mean of BayesPrism, so one fit covers that check.
test_that("BayesPrism returns credible intervals on cell proportions", {
  skip_on_cran()
  skip_if_not_installed("BayesPrism")
  fx <- competitor_fixture()
  utils::capture.output(
    est <- suppressWarnings(suppressMessages(deconvolute_bayesprism(
      fx$bulk,
      fx$counts,
      fx$cell_type,
      seed = 7L,
      intervals = TRUE,
      mean_signature_matrix = fx$mu
    )))
  )
  expect_proportions(est, fx$types, colnames(fx$bulk))
  expect_true(all(attr(est, "lower") < est & est < attr(est, "upper")))
})

test_that("RNA-Sieve returns proportions and intervals", {
  skip_on_cran()
  skip_if(Sys.which("uv") == "", "uv is not installed")
  fx <- competitor_fixture()
  est <- deconvolute_rnasieve(fx$bulk, fx$counts, fx$cell_type)
  expect_proportions(est, fx$types, colnames(fx$bulk))
  expect_identical(dim(attr(est, "lower")), dim(est))
  released <- deconvolute_rnasieve(
    fx$bulk,
    fx$counts,
    fx$cell_type,
    interval = "released"
  )
  # Well-conditioned Hessian: rnasieve does not subsample, so its released
  # interval is the Godambe interval on all genes.
  expect_equal(released, est, tolerance = 1e-6)
  expect_null(
    attr(
      deconvolute_rnasieve(fx$bulk, fx$counts, fx$cell_type, intervals = FALSE),
      "lower"
    )
  )
})

test_that("RNA-Sieve accepts the preprocessing of rnasieve", {
  skip_on_cran()
  skip_if(Sys.which("uv") == "", "uv is not installed")
  fx <- competitor_fixture()
  est <- deconvolute_rnasieve(
    fx$bulk,
    fx$counts,
    fx$cell_type,
    trim_percent = 0.02,
    gene_thresh = 0.2
  )
  expect_proportions(est, fx$types, colnames(fx$bulk))
  expect_error(
    deconvolute_rnasieve(fx$bulk, fx$counts, fx$cell_type, gene_thresh = 1),
    "gene_thresh"
  )
})

test_that("pseudo_individuals splits each type evenly and reproducibly", {
  cell_type <- rep(c("A", "B"), c(10, 7))
  a <- pseudo_individuals(cell_type, n_pseudo = 3L, seed = 1L)
  expect_identical(a, pseudo_individuals(cell_type, n_pseudo = 3L, seed = 1L))
  expect_true(all(table(a[cell_type == "A"]) %in% 3:4))
  expect_setequal(a[cell_type == "B"], 1:3)
  set.seed(5)
  before <- .Random.seed
  pseudo_individuals(cell_type, seed = 2L)
  expect_identical(.Random.seed, before)
  expect_error(pseudo_individuals(cell_type, n_pseudo = 0), "n_pseudo")
})

test_that("ReDeconv returns proportions", {
  skip_on_cran()
  skip_if(Sys.which("uv") == "", "uv is not installed")
  fx <- competitor_fixture()
  est <- deconvolute_redeconv(fx$bulk, fx$mu, fx$sd)
  expect_proportions(est, fx$types, colnames(fx$bulk))
})

test_that("wrappers fail early on inconsistent inputs", {
  fx <- competitor_fixture()
  expect_error(
    deconvolute_demixsc(fx$bulk[-1, ], fx$mu),
    "row name"
  )
  expect_error(
    deconvolute_decals(fx$bulk, fx$mu, level = 2),
    "level"
  )
})

test_that("the batch runner returns one row per sample and type", {
  skip_on_cran()
  skip_if(Sys.which("uv") == "", "uv is not installed")
  skip_if_not_installed("MEAD")
  skip_if_not_installed("vashr")
  skip_if_not_installed("Rfast")
  skip_if_not_installed("SingleCellExperiment")
  skip_if_not_installed("furrr")
  fx <- competitor_fixture()
  sigma <- array(
    rep(diag(fx$mu[, 1]), 2),
    dim = c(6, 6, 2),
    dimnames = list(rownames(fx$mu), rownames(fx$mu), fx$types)
  )
  panel <- simulate_reference_replicates(
    fx$mu,
    sigma,
    n_individuals = 3,
    n_cells = 10,
    seed = 1
  )
  scenario <- list(
    scenario_id = "s1",
    bulk = fx$bulk,
    reference = lapply(panel$reference, function(x) round(pmax(x, 0))),
    individual = panel$individual,
    mean_signature_matrix = fx$mu,
    Sigma = sigma
  )
  out <- run_competitor_batch(list(scenario), level = 0.9)
  expect_identical(nrow(out), 3L * 2L * 3L)
  expect_setequal(out$algorithm, c("MEAD", "RNA-Sieve", "ReDeconv"))
  expect_true(all(out$status[out$algorithm != "MEAD"] == "ok"))
})
