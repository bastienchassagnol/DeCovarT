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
  for (fam in c("VII", "VVI", "EEE", "EEV", "VVE")) {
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
  a <- perturb_covariances_fcov(s, mu, p0, modes$modes, modes$loadings, 0.05, 100)
  b <- perturb_covariances_fcov(s, mu, p0, modes$modes, modes$loadings, 0.25, 100)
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
  big <- perturb_covariances_fcov(s / 5000, mu, p0, modes$modes, modes$loadings, 0.5, 1e4)
  expect_false(big$admissible)
  expect_null(big$sigma)
})
