# Covariance generators with prescribed geometry.

.gram3 <- matrix(c(1, 0.9, 0.1, 0.9, 1, 0.1, 0.1, 0.1, 1), 3)

test_that("rotate_subspace returns the requested principal angles", {
  u1 <- qr.Q(qr(matrix(withr::with_seed(1, rnorm(40)), 20)))
  for (a in c(30, 60, 90)) {
    u2 <- rotate_subspace(u1, a, seed = 2)
    expect_equal(crossprod(u2), diag(2), tolerance = 1e-10)
    expect_equal(principal_angles(u1, u2), c(a, a), tolerance = 1e-8)
  }
  u3 <- rotate_subspace(u1, c(20, 70), seed = 3)
  expect_equal(sort(principal_angles(u1, u3)), c(20, 70), tolerance = 1e-8)
})

test_that("GPCM families respect their volume-shape-orientation constraints", {
  spectrum <- function(s) sort(eigen(s, symmetric = TRUE)$values)
  eev <- generate_gpcm_covariances("EEV", 5, 3, seed = 1)
  expect_equal(spectrum(eev$sigma[,, 1]), spectrum(eev$sigma[,, 2]))
  expect_false(isTRUE(all.equal(eev$sigma[,, 1], eev$sigma[,, 2])))
  eee <- generate_gpcm_covariances("EEE", 5, 3, seed = 1)
  expect_equal(eee$sigma[,, 1], eee$sigma[,, 3])
  vii <- generate_gpcm_covariances("VII", 5, 3, volumes = c(1, 2, 3))
  expect_equal(vii$sigma[,, 2], 2 * diag(5), ignore_attr = TRUE)
  vvi <- generate_gpcm_covariances("VVI", 5, 2, seed = 4)
  expect_equal(vvi$sigma[,, 1], diag(diag(vvi$sigma[,, 1])), ignore_attr = TRUE)
  # VEI, VEE: one shape (and orientation), volumes vary.
  vei <- generate_gpcm_covariances("VEI", 5, 3, volumes = c(1, 2, 3), seed = 6)
  expect_equal(vei$sigma[,, 3], 3 * vei$sigma[,, 1])
  expect_equal(vei$sigma[,, 1], diag(diag(vei$sigma[,, 1])), ignore_attr = TRUE)
  vee <- generate_gpcm_covariances("VEE", 5, 3, volumes = c(1, 2, 3), seed = 6)
  expect_equal(vee$sigma[,, 2], 2 * vee$sigma[,, 1])
  expect_false(isTRUE(all.equal(
    vee$sigma[,, 1],
    diag(diag(vee$sigma[,, 1])),
    check.attributes = FALSE
  )))
  for (fam in c("VII", "VEI", "VVI", "EEE", "VEE", "EEV", "VVE")) {
    g <- generate_gpcm_covariances(fam, 6, 3, seed = 5)
    for (j in 1:3) {
      expect_gt(min(eigen(g$sigma[,, j], symmetric = TRUE)$values), 0)
      # Volume = geometric mean eigenvalue.
      expect_equal(
        exp(mean(log(eigen(g$sigma[,, j])$values))),
        g$volume[[j]],
        tolerance = 1e-8
      )
    }
  }
})

test_that("block covariances group genes into modules", {
  blk <- generate_block_covariance(
    6,
    2,
    block_sizes = c(3, 3),
    within = 0.6,
    seed = 1
  )
  m <- blk$membership[, 1]
  s <- blk$sigma[,, 1]
  expect_equal(s[m == 1, m == 1][1, 2], 0.6)
  expect_equal(s[which(m == 1)[1], which(m == 2)[1]], 0)
  expect_error(generate_block_covariance(6, 1, c(3, 3), within = -0.9))
})

test_that("factor covariances add up and share their spectrum", {
  mu <- generate_mean_signature_matrix(
    20,
    3,
    seed = 1,
    nonnegative = TRUE,
    target_gram = .gram3
  )
  fac <- generate_factor_covariances(mu, angle = 60, seed = 2)
  expect_equal(fac$total, fac$size + fac$biological + fac$residual)
  expect_equal(fac$angles, c(0, 60, 60), tolerance = 1e-8)
  expect_equal(
    eigen(fac$biological[,, 1])$values,
    eigen(fac$biological[,, 2])$values
  )
  # Subspaces are orthogonal to every size direction.
  dirs <- sweep(mu, 2, sqrt(colSums(mu^2)), "/")
  for (u in fac$subspaces) {
    expect_lt(max(abs(crossprod(dirs, u))), 1e-10)
  }
  # Ledermann bound: at most 14 factors for G = 20.
  expect_error(generate_factor_covariances(mu, n_factors = 15), "Ledermann")
})

test_that("the f_cov perturbation fixes S_W(p0) and reaches the target", {
  mu <- generate_mean_signature_matrix(
    20,
    3,
    seed = 1,
    nonnegative = TRUE,
    target_gram = .gram3
  )
  s <- 5000 * generate_factor_covariances(mu, angle = 60, seed = 2)$total[,, 1]
  p0 <- rep(1, 3) / 3
  modes <- fcov_modes(s, p0, seed = 3)
  for (f in c(0, 0.05, 0.25)) {
    out <- perturb_covariances_fcov(
      s,
      mu,
      p0,
      modes$modes,
      modes$loadings,
      target = f,
      n_cells = 100
    )
    expect_true(out$admissible)
    expect_equal(out$f_cov, f, tolerance = 1e-8)
    expect_equal(.mixture_covariance(p0, out$sigma), s, ignore_attr = TRUE)
    for (j in 1:3) {
      expect_gt(min(eigen(out$sigma[,, j], symmetric = TRUE)$values), 0)
    }
  }
  # Tangent mean information is fixed in t; covariance information is K t^2.
  a <- perturb_covariances_fcov(
    s,
    mu,
    p0,
    modes$modes,
    modes$loadings,
    0.05,
    100
  )
  b <- perturb_covariances_fcov(
    s,
    mu,
    p0,
    modes$modes,
    modes$loadings,
    0.25,
    100
  )
  fa <- fisher_split(p0, mu, a$sigma, "single_cell", 100)
  fb <- fisher_split(p0, mu, b$sigma, "single_cell", 100)
  expect_equal(fa$tangent$mean, fb$tangent$mean)
  expect_equal(
    sum(diag(fb$tangent$cov)) / sum(diag(fa$tangent$cov)),
    (b$t / a$t)^2
  )
  # Anchored population covariance at p0 is S / n for every t.
  sigma_b <- b$sigma / (100 * rep(p0, each = 400))
  expect_equal(
    .compute_global_variance(p0, sigma_b),
    s / 100,
    ignore_attr = TRUE
  )
  big <- perturb_covariances_fcov(
    s / 5000,
    mu,
    p0,
    modes$modes,
    modes$loadings,
    0.5,
    1e4
  )
  expect_false(big$admissible)
  expect_null(big$sigma)
})

test_that("flat modes give an EEV family with t_max = sqrt(3G / 2)", {
  g <- 20L
  p0 <- rep(1, 3) / 3
  m <- fcov_modes(diag(g), p0, seed = 4, spectrum = "flat")
  h1 <- m$modes[[1L]]
  h2 <- m$modes[[2L]]
  expect_equal(sum(diag(h1)), 0, tolerance = 1e-10)
  expect_equal(sum(h1^2), 1, tolerance = 1e-10)
  expect_equal(h1 %*% h2 + h2 %*% h1, matrix(0, g, g), tolerance = 1e-10)
  expect_equal(
    range(eigen(h2, symmetric = TRUE)$values),
    c(-1, 1) / sqrt(g),
    tolerance = 1e-10
  )
  mu <- generate_mean_signature_matrix(g, 3, seed = 1, target_gram = .gram3)
  kappa <- 1e4
  out <- perturb_covariances_fcov(
    kappa * diag(g),
    mu,
    p0,
    lapply(m$modes, `*`, kappa),
    m$loadings,
    target = 0.1,
    n_cells = 1000
  )
  expect_true(out$admissible)
  expect_equal(out$t_max, sqrt(3 * g / 2), tolerance = 1e-8)
  # The three types share one spectrum, kappa (1 +/- t sqrt(2 / (3 G))).
  spectra <- apply(out$sigma, 3L, function(s) {
    sort(eigen(s, symmetric = TRUE)$values)
  })
  expected <- kappa *
    sort(rep(1 + c(-1, 1) * out$t * sqrt(2 / (3 * g)), g / 2))
  for (j in 1:3) {
    expect_equal(spectra[, j], expected, tolerance = 1e-6)
  }
  info <- fisher_split(p0, mu, out$sigma, "single_cell", 1000)
  expect_equal(info$tangent$cov, diag(2) * out$t^2 / 2, tolerance = 1e-8)
  expect_error(
    fcov_modes(diag(5), p0, spectrum = "flat"),
    "even number of genes"
  )
})

test_that("hierarchical_eev_design reaches its information targets", {
  g <- 16L
  d <- hierarchical_eev_design(g, rho_children = 0.95)
  p0 <- rep(0.25, 4)
  # Equal spectra kappa d_k (1 +/- delta) and S_W(p0) = kappa D.
  spectra <- apply(d$sigma, 3L, function(s) {
    sort(eigen(s, symmetric = TRUE, only.values = TRUE)$values)
  })
  for (j in 2:4) {
    expect_equal(spectra[, j], spectra[, 1L], tolerance = 1e-10)
  }
  s_w <- apply(d$sigma, c(1L, 2L), mean)
  expect_equal(unname(s_w), diag(d$base_variance), tolerance = 1e-12)
  info <- fisher_split(p0, d$mu, d$sigma, "single_cell", 1000, basis = d$basis)
  expect_equal(
    unname(diag(info$tangent$cov)),
    c(g * 0.85^2, g * 0.85^2, 0),
    tolerance = 1e-10
  )
  share <- diag(info$tangent$cov) / diag(info$tangent$total)
  expect_equal(unname(share), c(0.65, 0.15, 0), tolerance = 1e-10)
  expect_equal(cor(d$mu[, 1], d$mu[, 2]), 0.95, tolerance = 1e-10)
  expect_equal(cor(d$mu[, 3], d$mu[, 4]), 0.95, tolerance = 1e-10)
  expect_gt(min(d$mu), 0)
  # The matched EEE control has the same bulk covariance at p_true and no
  # covariance information.
  p_true <- c(0.45, 0.10, 0.35, 0.10)
  e <- hierarchical_eev_design(g, family = "EEE", p_true = p_true)
  s_true <- function(x) apply(sweep(x$sigma, 3L, p_true, `*`), c(1L, 2L), sum)
  expect_equal(s_true(e), s_true(d), tolerance = 1e-12)
  info_e <- fisher_split(p_true, e$mu, e$sigma, "single_cell", 1000)
  expect_lt(max(abs(info_e$tangent$cov)), 1e-12)
  expect_error(hierarchical_eev_design(10), "multiple of 4")
  expect_error(hierarchical_eev_design(8, family = "EEE"), "p_true")
})
