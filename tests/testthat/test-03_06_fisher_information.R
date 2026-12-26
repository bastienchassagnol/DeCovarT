# Expected Fisher information under the population and single-cell laws.

.fisher_toy <- function() {
  mu <- generate_mean_signature_matrix(
    6,
    3,
    seed = 1,
    nonnegative = TRUE,
    target_gram = matrix(c(1, 0.9, 0.1, 0.9, 1, 0.1, 0.1, 0.1, 1), 3)
  )
  sigma <- generate_gpcm_covariances("EEV", 6, 3, seed = 2)$sigma
  list(mu = mu, sigma = sigma, p = c(0.5, 0.3, 0.2))
}

test_that("single-cell information matches the Monte Carlo score variance", {
  toy <- .fisher_toy()
  n <- 50
  info <- expected_fisher_single_cell(toy$p, toy$mu, toy$sigma, n_cells = n)
  v <- .mixture_covariance(toy$p, toy$sigma)
  root <- chol(n * v)
  scores <- withr::with_seed(3, {
    t(vapply(
      seq_len(6000),
      function(i) {
        y <- n * drop(toy$mu %*% toy$p) + drop(crossprod(root, rnorm(6)))
        gradient_loglik_single_cell(toy$p, y, toy$mu, toy$sigma, n, n)
      },
      numeric(3)
    ))
  })
  expect_equal(colMeans(scores), rep(0, 3), tolerance = 0.1 * max(diag(info)))
  expect_equal(stats::cov(scores), info, tolerance = 0.06)
})

test_that("the single-cell mean part grows with n and the covariance part does not", {
  toy <- .fisher_toy()
  a <- fisher_split(toy$p, toy$mu, toy$sigma, "single_cell", n_cells = 10)
  b <- fisher_split(toy$p, toy$mu, toy$sigma, "single_cell", n_cells = 1000)
  expect_equal(b$mean, 100 * a$mean)
  expect_equal(b$cov, a$cov)
  expect_gt(a$f_cov, b$f_cov)
})

test_that("equal covariances carry no single-cell covariance information", {
  mu <- cbind(c(20, 22), c(22, 20))
  r <- array(diag(2), c(2, 2, 2))
  sc <- fisher_split(c(0.85, 0.15), mu, r, "single_cell")
  pop <- fisher_split(c(0.85, 0.15), mu, r, "population")
  expect_equal(sum(diag(sc$tangent$cov)), 0)
  # Population law: 4 (2 p1 - 1)^2 / (p1^2 + p2^2)^2 along e1 - e2 (ledger V51b).
  expected <- 4 * (2 * 0.85 - 1)^2 / (0.85^2 + 0.15^2)^2
  pop_d <- fisher_split(
    c(0.85, 0.15),
    mu,
    r,
    "population",
    direction = c(1, -1)
  )
  expect_equal(pop_d$direction_information[["cov"]], expected)
  expect_gt(pop$f_cov, 0)
})

test_that("the efficient information is no larger than the fixed-scale one", {
  toy <- .fisher_toy()
  fixed <- fisher_split(toy$p, toy$mu, toy$sigma, "single_cell", 100)
  gap <- fixed$tangent$total - fixed$efficient
  expect_gte(min(eigen(gap, symmetric = TRUE)$values), -1e-8)
  # The efficient information does not depend on the capture ratio.
  eff <- expected_fisher_single_cell(
    toy$p,
    toy$mu,
    toy$sigma,
    100,
    nuisance = "free"
  )
  v <- helmert_basis(3)
  expect_equal(crossprod(v, eff %*% v), fixed$efficient)
})

test_that("expected_fisher_population is the sum of the two population blocks", {
  toy <- .fisher_toy()
  s <- fisher_split(toy$p, toy$mu, toy$sigma, "population")
  expect_equal(expected_fisher_population(toy$p, toy$mu, toy$sigma), s$total)
})

test_that("describe_simulation_scenario follows the requested law", {
  mu <- cbind(c(20, 22), c(22, 20))
  r <- array(diag(2), c(2, 2, 2))
  theta <- list(p = c(0.85, 0.15), mu = mu, sigma = r)
  pop <- describe_simulation_scenario(theta, include_mixsim = FALSE)
  sc <- describe_simulation_scenario(
    theta,
    include_mixsim = FALSE,
    law = "single_cell"
  )
  expect_gt(pop$descriptors$f_cov, 0)
  expect_equal(sc$descriptors$f_cov, 0)
})

test_that("fisher_split rotates the tangent blocks with the basis", {
  mu <- cbind(c(20, 22, 21), c(22, 20, 23), c(25, 21, 20))
  r <- array(diag(3), c(3, 3, 3))
  r[1, 2, 2] <- r[2, 1, 2] <- 0.4
  p <- c(0.5, 0.3, 0.2)
  b <- cbind(c(1, -1, 0) / sqrt(2), c(1, 1, -2) / sqrt(6))
  default <- fisher_split(p, mu, r, "single_cell", 100)
  rotated <- fisher_split(p, mu, r, "single_cell", 100, basis = b)
  q <- crossprod(helmert_basis(3), b)
  expect_equal(
    rotated$tangent$total,
    crossprod(q, default$tangent$total %*% q),
    tolerance = 1e-10,
    ignore_attr = TRUE
  )
  expect_equal(rotated$f_cov, default$f_cov, tolerance = 1e-12)
  expect_error(
    fisher_split(p, mu, r, "single_cell", 100, basis = b * 2),
    "orthonormal"
  )
})
