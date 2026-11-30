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
    x, "isotropic", lambda_grid = 0.3, seed = 2
  )
  folds <- withr::with_seed(2, sample(rep_len(seq_len(5L), 200L)))
  direct <- vapply(1:5, function(k) {
    tr <- x[folds != k, ]
    s <- stats::cov(tr)
    sh <- 0.7 * s + 0.3 * mean(diag(s)) * diag(10)
    heldout_gaussian_logscore(colMeans(tr), sh, x[folds == k, ])
  }, numeric(1))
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
    x, "isotropic", lambda_grid = 0.4, seed = 1
  )
  v_s <- eigen(stats::cov(x), symmetric = TRUE)$vectors
  v_fit <- eigen(fit$sigma, symmetric = TRUE)$vectors
  expect_equal(abs(crossprod(v_s, v_fit)), diag(6), tolerance = 1e-8)
  diag_fit <- estimate_covariance_shrinkage(
    x, "diagonal", lambda_grid = 1, seed = 1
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
  expect_equal(fit$sigma, tcrossprod(fit$loadings) + diag(fit$uniquenesses),
    ignore_attr = TRUE)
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
    x, structure = "fixed_loadings", loadings = b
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
  expect_equal(err[["stein"]], 0, tolerance = 1e-10)
  expect_equal(err[["logdet"]], 0, tolerance = 1e-10)
  expect_equal(err[["principal_angle"]], 0, tolerance = 1e-4)
  expect_gt(err[["condition"]], 1)
  expect_gt(covariance_error(2 * sigma, sigma)[["stein"]], 0)
  expect_error(covariance_error(diag(3), diag(4)), "square matrices")
})
