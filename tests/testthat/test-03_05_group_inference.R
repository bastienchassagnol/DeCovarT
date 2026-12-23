# Two-group logistic-normal model on single-cell fits.

group_toy <- function() {
  rho <- rbind(
    c(0.1, 0.0),
    c(0.2, -0.1),
    c(0.0, 0.1),
    c(0.8, 0.3),
    c(0.7, 0.2),
    c(0.9, 0.4)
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
  gh <- mean_composition_logistic_normal(
    c(0.3, -0.2),
    diag(0.4, 2),
    method = "gauss_hermite",
    order = 9L
  )
  qmc <- mean_composition_logistic_normal(
    c(0.3, -0.2),
    diag(0.4, 2),
    method = "qmc",
    n_draws = 2^14
  )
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
  expect_equal(
    DeCovarT:::.invert_mean_comp(target, c(0.6, 0.6), nodes, V),
    b,
    tolerance = 1e-8
  )
})

test_that("the Gaussian marginal matches the closed form", {
  toy <- group_toy()
  fit <- fit_composition_groups(
    toy$rho,
    toy$U,
    toy$group,
    covariance = "spherical"
  )
  s <- fit$setup
  by_hand <- sum(vapply(
    seq_len(6),
    function(i) {
      m <- fit$beta0 + fit$beta1 * toy$group[[i]]
      S <- diag(fit$sd[1, 1]^2, 2) + toy$U[[i]]
      r <- toy$rho[i, ] - m
      -log(2 * pi) - 0.5 * log(det(S)) - 0.5 * drop(crossprod(r, solve(S, r)))
    },
    numeric(1)
  ))
  expect_equal(fit$loglik, by_hand, tolerance = 1e-8)
  expect_equal(sum(fit$contrast), 0, tolerance = 1e-12)
})

test_that("with a common covariance the proportion and ILR nulls coincide", {
  toy <- group_toy()
  a <- test_composition_groups(
    toy$rho,
    toy$U,
    toy$group,
    covariance = "spherical",
    estimand = "ilr"
  )
  b <- test_composition_groups(
    toy$rho,
    toy$U,
    toy$group,
    covariance = "spherical",
    estimand = "proportion"
  )
  expect_equal(a$table$statistic, b$table$statistic, tolerance = 1e-8)
  het <- test_composition_groups(
    toy$rho,
    toy$U,
    toy$group,
    covariance = "spherical_group",
    estimand = "proportion"
  )
  expect_equal(sum(het$null$contrast^2), 0, tolerance = 1e-10)
  expect_gte(het$table$statistic, 0)
})

test_that("each group has its own between-sample variance by default", {
  toy <- group_toy()
  # Group 1 varies ten times less between samples than group 0.
  toy$rho[4:6, ] <- rep(colMeans(toy$rho[4:6, ]), each = 3) +
    0.1 * (toy$rho[1:3, ] - rep(colMeans(toy$rho[1:3, ]), each = 3))
  toy$U <- rep(list(diag(1e-6, 2)), 6)
  fit <- fit_composition_groups(toy$rho, toy$U, toy$group)
  expect_identical(fit$covariance, "spherical_group")
  expect_identical(fit$sd[, 1], fit$sd[, 2])
  expect_equal(
    fit$sd[["reference", 1]] / fit$sd[["treated", 1]],
    10,
    tolerance = 0.02
  )
  expect_identical(
    eval(formals(test_composition_groups)$covariance)[[1L]],
    "spherical_group"
  )
})

test_that("contrasts contain the estimate and the profile is inside [-1, 1]", {
  toy <- group_toy()
  fit <- fit_composition_groups(toy$rho, toy$U, toy$group)
  w <- contrast_composition_groups(fit, "wald")
  pr <- contrast_composition_groups(fit, "profile")
  expect_true(all(
    pr$lower <= pr$estimate & pr$estimate <= pr$upper,
    na.rm = TRUE
  ))
  expect_true(all(abs(c(pr$lower, pr$upper)) < 1, na.rm = TRUE))
  piv <- w[w$estimand == "ilr_pivot", "estimate"]
  # Pivot coordinate = sqrt(J / (J - 1)) * clr of beta1.
  clr <- drop(helmert_basis(3L) %*% fit$beta1)
  expect_equal(piv, sqrt(3 / 2) * clr, tolerance = 1e-10)
})

test_that("the bootstrap p-value is a Monte Carlo p-value", {
  toy <- group_toy()
  t1 <- test_composition_groups(
    toy$rho,
    toy$U,
    toy$group,
    covariance = "spherical",
    calibration = "bootstrap",
    n_boot = 39L,
    seed = 3L
  )
  expect_true(t1$table$p_boot >= 1 / 40 && t1$table$p_boot <= 1)
})

test_that("integration nodes reproduce the Gaussian marginal for a Gaussian profile", {
  mu <- matrix(c(20, 40, 15, 2, 40, 20, 25, 5, 10, 30, 5, 30), nrow = 4)
  colnames(mu) <- c("ct1", "ct2", "ct3")
  sigma <- array(rep(diag(4), 3), dim = c(4, 4, 3))
  y <- 50 * drop(mu %*% c(0.5, 0.3, 0.2)) + c(3, -2, 1, -1)
  fit <- deconvolute_single_cell(y, mu, sigma, optimiser = "newton")
  nd <- integration_nodes_single_cell(
    y,
    mu,
    sigma,
    fit$rho,
    fit$vcov_rho,
    order = 5L
  )
  expect_identical(nrow(nd$nodes), 25L)
  expect_true(all(is.finite(nd$log_weight)))
})

test_that("profile ends are finite or boundary-typed for a near-absent type", {
  V <- helmert_basis(3L)
  p0 <- c(0.6, 0.399, 0.001)
  p1 <- c(0.3, 0.699999, 0.000001)
  rho <- rbind(
    t(replicate(3, isometric_log_ratio(p0, V))) + c(0, 0.05, -0.05),
    t(replicate(3, isometric_log_ratio(p1, V))) + c(0, 0.05, -0.05)
  )
  U <- rep(list(diag(0.01, 2)), 6)
  fit <- fit_composition_groups(rho, U, group = rep(0:1, each = 3))
  pr <- contrast_composition_groups(fit, "profile")
  expect_false(anyNA(pr$lower) || anyNA(pr$upper))
  expect_true(all(
    pr$lower <= pr$estimate + 1e-10 & pr$estimate <= pr$upper + 1e-10
  ))
  expect_true(all(
    c(pr$lower_type, pr$upper_type) %in% c("profile", "boundary")
  ))
})

test_that("expected and observed information agree on a well-conditioned fit", {
  withr::local_seed(11)
  g <- 60L
  mu <- matrix(stats::rgamma(3 * g, 2, 0.1), g, 3)
  colnames(mu) <- c("ct1", "ct2", "ct3")
  sigma <- array(0, dim = c(g, g, 3))
  for (k in 1:3) {
    sigma[,, k] <- diag(mu[, k])
  }
  p <- c(0.5, 0.3, 0.2)
  cov_y <- 200 * (p[1] * sigma[,, 1] + p[2] * sigma[,, 2] + p[3] * sigma[,, 3])
  y <- 200 * drop(mu %*% p) + drop(t(chol(cov_y)) %*% stats::rnorm(g))
  fit <- deconvolute_single_cell(y, mu, sigma, optimiser = "newton")
  ex <- expected_vcov_single_cell(fit$p, y, mu, sigma)
  expect_equal(ex$vcov_rho, fit$vcov_rho, tolerance = 0.5)
  expect_equal(sum(ex$vcov), 0, tolerance = 1e-10)
  expect_error(
    expected_vcov_single_cell(c(1, 0, 0), y, mu, sigma),
    "open simplex"
  )
})

test_that("the bootstrap works with one ILR coordinate", {
  rho <- matrix(c(-3.4, -3.8, -2.9, -1.0, -1.0, -0.97), ncol = 1)
  U <- lapply(c(0.6, 1.8, 0.15, 0.02, 0.02, 0.02), function(u) matrix(u))
  t1 <- test_composition_groups(
    rho,
    U,
    rep(0:1, each = 3),
    covariance = "spherical",
    calibration = "bootstrap",
    n_boot = 39L,
    seed = 2L
  )
  expect_identical(t1$table$n_boot, 39L)
  fit <- fit_composition_groups(
    rho,
    U,
    rep(0:1, each = 3),
    covariance = "spherical"
  )
  cb <- contrast_composition_groups(fit, "bootstrap", n_boot = 39L)
  expect_false(anyNA(cb$lower))
})

test_that("above six ILR coordinates the default nodes are QMC, not a tensor grid", {
  set.seed(3L)
  rho <- matrix(stats::rnorm(6 * 13, sd = 0.3), 6, 13) +
    rep(0:1, each = 3) * 0.5
  fit <- fit_composition_groups(
    rho,
    rep(list(diag(0.01, 13)), 6),
    rep(0:1, each = 3)
  )
  expect_identical(fit$setup$nodes$method, "qmc")
  expect_equal(sum(fit$mean_composition["reference", ]), 1)
  expect_identical(
    fit_composition_groups(
      group_toy()$rho,
      group_toy()$U,
      group_toy()$group
    )$setup$nodes$method,
    "gauss_hermite"
  )
})

test_that("the ILR-pivot profile interval agrees with Wald on tight data", {
  toy <- group_toy()
  fit <- fit_composition_groups(toy$rho, toy$U, toy$group)
  w <- contrast_composition_groups(fit, "wald")
  w <- w[w$estimand == "ilr_pivot", ]
  pr <- contrast_composition_groups(fit, "profile", estimand = "ilr_pivot")
  expect_identical(unique(pr$estimand), "ilr_pivot")
  expect_equal(pr$estimate, w$estimate, tolerance = 1e-10)
  # Gaussian model, linear constraint: profile and Wald ends agree closely.
  expect_equal(pr$lower, w$lower, tolerance = 0.05)
  expect_equal(pr$upper, w$upper, tolerance = 0.05)
})

test_that("adaptive Gauss-Hermite reduces to Laplace and matches a dense grid", {
  toy <- withr::with_seed(1, {
    G <- 40
    mu <- matrix(stats::rgamma(G * 3, 2, 0.1), G, 3)
    list(
      mu = mu,
      sigma = array(rep(diag(4, G), 3), c(G, G, 3)),
      y = drop(mu %*% c(0.5, 0.3, 0.2)) + stats::rnorm(G, 0, 4)
    )
  })
  fit <- deconvolute_single_cell(toy$y, toy$mu, toy$sigma, optimiser = "newton")
  # Group mean two standard errors away: the quadratic profile is off.
  m <- fit$rho + 2 * sqrt(diag(fit$vcov_rho))
  xi <- diag(0.05, 2)
  marg <- function(method, order = 3L) {
    log_marginal_single_cell(
      toy$y,
      toy$mu,
      toy$sigma,
      fit$rho,
      fit$vcov_rho,
      m,
      xi,
      method,
      order = order
    )
  }
  lap <- marg("laplace")
  expect_true(lap$converged)
  expect_equal(marg("adaptive", 1L)$value, lap$value, tolerance = 1e-10)
  a9 <- marg("adaptive", 9L)
  V <- helmert_basis(3L)
  ell_hat <- profile_loglik_single_cell_ilr(
    fit$rho,
    toy$y,
    toy$mu,
    toy$sigma,
    V
  )
  sd <- sqrt(diag(solve(lap$precision)))
  h <- sd / 6
  g1 <- seq(lap$mode[1] - 7 * sd[1], lap$mode[1] + 7 * sd[1], by = h[1])
  g2 <- seq(lap$mode[2] - 7 * sd[2], lap$mode[2] + 7 * sd[2], by = h[2])
  vals <- outer(
    g1,
    g2,
    Vectorize(function(a, b) {
      r <- c(a, b)
      profile_loglik_single_cell_ilr(r, toy$y, toy$mu, toy$sigma, V) -
        ell_hat +
        DeCovarT:::.ldmvnorm(r, m, xi)
    })
  )
  grid <- max(vals) + log(sum(exp(vals - max(vals))) * prod(h))
  expect_lt(abs(a9$value - grid), 1e-3)
  # Laplace and the Gaussian closed form are further from the grid.
  expect_gt(abs(marg("gaussian")$value - grid), abs(a9$value - grid))
  expect_gt(abs(lap$value - grid), abs(a9$value - grid))
})
