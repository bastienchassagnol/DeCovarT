draw_gaussian <- function(n, sigma) {
  matrix(stats::rnorm(n * nrow(sigma)), n, nrow(sigma)) %*% chol(sigma)
}

ar1 <- function(g, rho = 0.5) rho^abs(outer(seq_len(g), seq_len(g), "-"))

test_that("shrinkage picks the grid maximum and returns an SPD estimate", {
  sigma <- ar1(10)
  x <- withr::with_seed(1, draw_gaussian(200, sigma))
  fit <- estimate_covariance_shrinkage(x, seed = 2)
  expect_gte(fit$lambda, 0)
  expect_lte(fit$lambda, 1)
  expect_gt(min(eigen(fit$sigma, symmetric = TRUE)$values), 0)
  finite <- is.finite(fit$path$score)
  expect_equal(
    fit$path$score[fit$path$lambda == fit$lambda],
    max(fit$path$score[finite])
  )
  expect_identical(dim(fit$path), c(51L, 3L))
  # the fast path reproduces the direct Cholesky score
  fit1 <- estimate_covariance_shrinkage(
    x,
    "isotropic",
    lambda_grid = 0.3,
    seed = 2
  )
  folds <- withr::with_seed(2, sample(rep_len(seq_len(5L), 200L)))
  direct <- vapply(
    1:5,
    function(k) {
      tr <- x[folds != k, ]
      s <- stats::cov(tr)
      sh <- 0.7 * s + 0.3 * mean(diag(s)) * diag(10)
      heldout_gaussian_logscore(colMeans(tr), sh, x[folds == k, ])
    },
    numeric(1)
  )
  expect_equal(fit1$path$score, mean(direct))
})

test_that("shrinkage handles n < G and excludes lambda = 0", {
  x <- withr::with_seed(3, draw_gaussian(8, ar1(10)))
  fit <- estimate_covariance_shrinkage(x, n_folds = 2L, seed = 1)
  expect_gt(fit$lambda, 0)
  expect_identical(fit$path$score[1], -Inf)
  expect_gt(min(eigen(fit$sigma, symmetric = TRUE)$values), 0)
  expect_error(
    estimate_covariance_shrinkage(x, lambda_grid = 0, n_folds = 2L),
    "finite held-out score"
  )
})

test_that("isotropic shrinkage preserves the eigenvectors of S", {
  x <- withr::with_seed(4, draw_gaussian(100, ar1(6)))
  fit <- estimate_covariance_shrinkage(
    x,
    "isotropic",
    lambda_grid = 0.4,
    seed = 1
  )
  v_s <- eigen(stats::cov(x), symmetric = TRUE)$vectors
  v_fit <- eigen(fit$sigma, symmetric = TRUE)$vectors
  expect_equal(abs(crossprod(v_s, v_fit)), diag(6), tolerance = 1e-8)
  diag_fit <- estimate_covariance_shrinkage(
    x,
    "diagonal",
    lambda_grid = 1,
    seed = 1
  )
  expect_equal(
    diag_fit$sigma,
    diag(diag(stats::cov(x))),
    ignore_attr = TRUE
  )
})

test_that("shrinkage validates inputs", {
  expect_error(estimate_covariance_shrinkage(1:5), "numeric matrix")
  x <- matrix(stats::rnorm(40), 10)
  expect_error(estimate_covariance_shrinkage(x, lambda_grid = 2), "\\[0, 1\\]")
  expect_error(
    estimate_covariance_shrinkage(x[1:5, ], n_folds = 2L),
    "3 cells"
  )
})

test_that("factor analysis recovers the covariance and EM is monotone", {
  g <- 12
  withr::local_seed(5)
  b <- matrix(stats::rnorm(g * 2), g, 2)
  psi <- stats::runif(g, 0.5, 1.5)
  sigma <- tcrossprod(b) + diag(psi)
  x <- draw_gaussian(2000, sigma)
  fit <- estimate_covariance_factor(x, n_factors = 2)
  expect_lt(covariance_error(fit$sigma, sigma)[["frobenius"]], 0.15)
  expect_true(fit$converged)
  expect_gte(min(diff(fit$loglik_trace)), -1e-8 * abs(fit$loglik))
  expect_equal(
    fit$sigma,
    tcrossprod(fit$loadings) + diag(fit$uniquenesses),
    ignore_attr = TRUE
  )
  # rotation invariance: B R gives the same sigma
  rot <- qr.Q(qr(matrix(stats::rnorm(4), 2)))
  expect_equal(
    tcrossprod(fit$loadings %*% rot) + diag(fit$uniquenesses),
    fit$sigma,
    ignore_attr = TRUE
  )
})

test_that("isotropic and fixed-loadings structures behave", {
  g <- 8
  withr::local_seed(6)
  b <- matrix(stats::rnorm(g * 2), g, 2)
  x <- draw_gaussian(1500, tcrossprod(b) + 0.7 * diag(g))
  iso <- estimate_covariance_factor(x, 2, structure = "isotropic")
  expect_equal(length(unique(iso$uniquenesses)), 1L)
  expect_gte(min(diff(iso$loglik_trace)), -1e-8 * abs(iso$loglik))
  expect_equal(unname(iso$uniquenesses[1]), 0.7, tolerance = 0.1)
  fx <- estimate_covariance_factor(
    x,
    structure = "fixed_loadings",
    loadings = b
  )
  expect_equal(fx$loadings, b, ignore_attr = TRUE)
  expect_gte(min(diff(fx$loglik_trace)), -1e-8 * abs(fx$loglik))
  expect_equal(unname(fx$uniquenesses), rep(0.7, g), tolerance = 0.2)
  expect_error(estimate_covariance_factor(x, 2, "fixed_loadings"), "loadings")
  expect_error(estimate_covariance_factor(x, g), "n_factors")
})

test_that("covariance_error is zero at the truth", {
  sigma <- ar1(6)
  err <- covariance_error(sigma, sigma, n_factors = 2)
  expect_equal(err[["frobenius"]], 0)
  expect_equal(err[["logdet"]], 0, tolerance = 1e-10)
  expect_equal(err[["principal_angle"]], 0, tolerance = 1e-4)
  expect_gt(err[["condition"]], 1)
  expect_equal(covariance_error(2 * sigma, sigma)[["logdet"]], 6 * log(2))
  expect_false("stein" %in% names(err))
  expect_error(covariance_error(diag(3), diag(4)), "square matrices")
})

test_that("estimate_covariance_family returns SPD arrays or NULL", {
  x <- withr::with_seed(1, lapply(1:3, function(j) matrix(rnorm(60 * 6), 60)))
  fac <- estimate_covariance_family(x, "factor", n_factors = 1)
  expect_identical(dim(fac), c(6L, 6L, 3L))
  blocks <- matrix(rep(c(1, 1, 1, 2, 2, 2), 3), 6)
  blk <- estimate_covariance_family(x, "block", blocks = blocks)
  expect_identical(blk[1, 4, 1], 0)
  skip_if_not_installed("mclust")
  eee <- estimate_covariance_family(x, "EEE")
  expect_equal(eee[,, 1], eee[,, 2])
  for (j in 1:3) {
    expect_gt(min(eigen(eee[,, j], symmetric = TRUE)$values), 0)
  }
  # More genes than cells: free orientations cannot be fitted.
  small <- withr::with_seed(2, lapply(1:3, function(j) matrix(rnorm(3 * 6), 3)))
  expect_null(estimate_covariance_family(small, "VVE"))
  expect_error(estimate_covariance_family(x, "block"), "blocks")
  # EDDA: the M-step with known labels equals MclustDA(modelType = "EDDA").
  vee <- estimate_covariance_family(x, "VEE")
  expect_identical(attr(vee, "family"), "VEE")
  eda <- withr::with_package(
    "mclust",
    mclust::MclustDA(
      do.call(rbind, x),
      rep(1:3, each = 60),
      G = 1L,
      modelType = "EDDA",
      modelNames = "VEE",
      verbose = FALSE
    )
  )
  expect_equal(
    vee[,, 2],
    eda$models[[2]]$parameters$variance$sigma[,, 1],
    ignore_attr = TRUE
  )
  best <- estimate_covariance_family(x, "best")
  expect_true(attr(best, "family") %in% DeCovarT:::.mclust_families)
  # EEV needs C_j >= G + 1; EEE only the pooled rank.
  six <- withr::with_seed(3, lapply(1:3, function(j) matrix(rnorm(6 * 6), 6)))
  expect_null(estimate_covariance_family(six, "EEV"))
  expect_identical(dim(estimate_covariance_family(six, "EEE")), c(6L, 6L, 3L))
})

test_that("estimate_covariance_family is scale-equivariant at large variances", {
  skip_if_not_installed("mclust")
  # mclust's iterative VEE M-step returns non-finite covariances on these
  # data scaled by 1e6 (variances 1e12, G = 30); the estimator rescales.
  x <- withr::with_seed(
    4,
    lapply(1:3, function(j) {
      matrix(rnorm(50 * 30), 50) %*% diag(seq(1, 2, length.out = 30))
    })
  )
  a <- estimate_covariance_family(x, "VEE")
  b <- estimate_covariance_family(lapply(x, `*`, 1e6), "VEE")
  expect_false(is.null(b))
  expect_equal(b / 1e12, a, ignore_attr = TRUE, tolerance = 1e-6)
})

test_that("family_minimum_cells matches Table 1 and mclust", {
  skip_if_not_installed("mclust")
  for (m in DeCovarT:::.mclust_families) {
    expect_identical(
      family_minimum_cells(m, 20, 3)$parameters,
      as.integer(mclust::nVarParams(m, d = 20, G = 3))
    )
  }
  expect_identical(family_minimum_cells("EEV", 20, 3)$min_cells, 21L)
  expect_false(family_minimum_cells("EEV", 20, 3, n_cells = 20)$feasible)
  expect_true(family_minimum_cells("EEE", 20, 3, n_cells = 10)$feasible)
  expect_false(family_minimum_cells("EEE", 50, 3, n_cells = 10)$feasible)
  expect_true(family_minimum_cells("VII", 200, 3, n_cells = 2)$feasible)
})

test_that("max_latent_dimension gives the Ledermann and PPCA bounds", {
  expect_identical(max_latent_dimension(6), 3L)
  expect_identical(max_latent_dimension(20), 14L)
  expect_identical(max_latent_dimension(6, "isotropic"), 5L)
  expect_identical(max_latent_dimension(20, "isotropic", n_cells = 3), 2L)
  for (g in 2:40) {
    d <- max_latent_dimension(g)
    expect_gte((g - d)^2, g + d)
    expect_lt((g - d - 1)^2, g + d + 1)
  }
  x <- withr::with_seed(4, matrix(rnorm(50 * 6), 50))
  expect_error(estimate_covariance_factor(x, 4), "identifiable")
  expect_error(
    estimate_covariance_factor(x[1:3, ], 3, "isotropic"),
    "identifiable"
  )
})
