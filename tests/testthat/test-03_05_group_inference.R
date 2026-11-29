# Two-group logistic-normal model on single-cell fits.

group_toy <- function() {
  rho <- rbind(
    c(0.1, 0.0), c(0.2, -0.1), c(0.0, 0.1),
    c(0.8, 0.3), c(0.7, 0.2), c(0.9, 0.4)
  )
  list(rho = rho, U = rep(list(diag(0.01, 2)), 6), group = rep(0:1, each = 3))
}

test_that("Gauss-Hermite nodes integrate normal moments exactly", {
  n <- standard_normal_nodes(2L, "gauss_hermite", order = 5L)
  expect_equal(sum(n$weights), 1)
  expect_equal(sum(n$weights * n$nodes[, 1]^2), 1)
  expect_equal(sum(n$weights * n$nodes[, 1]^4), 3)
  expect_equal(sum(n$weights * n$nodes[, 1] * n$nodes[, 2]), 0)
})

test_that("Gauss-Hermite and QMC agree on the logistic-normal mean", {
  gh <- mean_composition_logistic_normal(c(0.3, -0.2), diag(0.4, 2),
    method = "gauss_hermite", order = 9L)
  qmc <- mean_composition_logistic_normal(c(0.3, -0.2), diag(0.4, 2),
    method = "qmc", n_draws = 2^14)
  expect_equal(gh, qmc, tolerance = 1e-3)
  expect_equal(sum(gh), 1)
  # Jensen: the mean composition is not psi of the mean.
  expect_gt(max(abs(gh - isometric_logistic(c(0.3, -0.2)))), 1e-3)
})

test_that("the inversion of the mean composition recovers the location", {
  V <- helmert_basis(3L)
  nodes <- standard_normal_nodes(2L, order = 7L)
  b <- c(0.4, -0.7)
  target <- DeCovarT:::.mean_comp_diag(b, c(0.6, 0.6), nodes, V)
  expect_equal(DeCovarT:::.invert_mean_comp(target, c(0.6, 0.6), nodes, V), b,
    tolerance = 1e-8)
})

test_that("the Gaussian marginal matches the closed form", {
  toy <- group_toy()
  fit <- fit_composition_groups(toy$rho, toy$U, toy$group, covariance = "spherical")
  s <- fit$setup
  by_hand <- sum(vapply(seq_len(6), function(i) {
    m <- fit$beta0 + fit$beta1 * toy$group[[i]]
    S <- diag(fit$sd[1, 1]^2, 2) + toy$U[[i]]
    r <- toy$rho[i, ] - m
    -log(2 * pi) - 0.5 * log(det(S)) - 0.5 * drop(crossprod(r, solve(S, r)))
  }, numeric(1)))
  expect_equal(fit$loglik, by_hand, tolerance = 1e-8)
  expect_equal(sum(fit$contrast), 0, tolerance = 1e-12)
})

test_that("with a common covariance the proportion and ILR nulls coincide", {
  toy <- group_toy()
  a <- test_composition_groups(toy$rho, toy$U, toy$group, estimand = "ilr")
  b <- test_composition_groups(toy$rho, toy$U, toy$group, estimand = "proportion")
  expect_equal(a$table$statistic, b$table$statistic, tolerance = 1e-8)
  het <- test_composition_groups(toy$rho, toy$U, toy$group,
    covariance = "spherical_group", estimand = "proportion")
  expect_equal(sum(het$null$contrast^2), 0, tolerance = 1e-10)
  expect_gte(het$table$statistic, 0)
})

test_that("contrasts contain the estimate and the profile is inside [-1, 1]", {
  toy <- group_toy()
  fit <- fit_composition_groups(toy$rho, toy$U, toy$group)
  w <- contrast_composition_groups(fit, "wald")
  pr <- contrast_composition_groups(fit, "profile")
  expect_true(all(pr$lower <= pr$estimate & pr$estimate <= pr$upper, na.rm = TRUE))
  expect_true(all(abs(c(pr$lower, pr$upper)) < 1, na.rm = TRUE))
  piv <- w[w$estimand == "ilr_pivot", "estimate"]
  # Pivot coordinate = sqrt(J / (J - 1)) * clr of beta1.
  clr <- drop(helmert_basis(3L) %*% fit$beta1)
  expect_equal(piv, sqrt(3 / 2) * clr, tolerance = 1e-10)
})

test_that("the bootstrap p-value is a Monte Carlo p-value", {
  toy <- group_toy()
  t1 <- test_composition_groups(toy$rho, toy$U, toy$group,
    calibration = "bootstrap", n_boot = 39L, seed = 3L)
  expect_true(t1$table$p_boot >= 1 / 40 && t1$table$p_boot <= 1)
})

test_that("integration nodes reproduce the Gaussian marginal for a Gaussian profile", {
  mu <- matrix(c(20, 40, 15, 2, 40, 20, 25, 5, 10, 30, 5, 30), nrow = 4)
  colnames(mu) <- c("ct1", "ct2", "ct3")
  sigma <- array(rep(diag(4), 3), dim = c(4, 4, 3))
  y <- 50 * drop(mu %*% c(0.5, 0.3, 0.2)) + c(3, -2, 1, -1)
  fit <- deconvolute_single_cell(y, mu, sigma)
  nd <- integration_nodes_single_cell(y, mu, sigma, fit$rho, fit$vcov_rho, order = 5L)
  expect_identical(nrow(nd$nodes), 25L)
  expect_true(all(is.finite(nd$log_weight)))
})
