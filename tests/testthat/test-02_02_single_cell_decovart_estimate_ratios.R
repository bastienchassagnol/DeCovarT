.single_cell_deriv_setup <- function() {
  withr::with_seed(7L, {
    mean_signature_matrix <- matrix(
      c(4, 1, 0.4, 0.2, 0.3, 3, 0.5, 2, 0.2, 0.4, 5, 1),
      nrow = 4,
      ncol = 3
    )
    sigma <- array(0, dim = c(4, 4, 3))
    for (j in seq_len(3L)) {
      draw <- matrix(stats::rnorm(16), 4, 4)
      sigma[,, j] <- crossprod(draw) / 4 + diag(0.4, 4)
    }
    p <- c(0.2, 0.5, 0.3)
    y <- 15 * drop(mean_signature_matrix %*% p) + stats::rnorm(4)
    list(
      mean_signature_matrix = mean_signature_matrix,
      Sigma = sigma,
      p = p,
      z = isometric_log_ratio(p),
      y = y,
      mean_scale = 15,
      variance_scale = 6
    )
  })
}

test_that("single-cell score and Hessian match numDeriv", {
  setup <- .single_cell_deriv_setup()
  args <- list(
    y = setup$y,
    mean_signature_matrix = setup$mean_signature_matrix,
    Sigma = setup$Sigma,
    mean_scale = setup$mean_scale,
    variance_scale = setup$variance_scale
  )
  gradient_numerical <- do.call(
    numDeriv::grad,
    c(
      list(
        func = loglik_single_cell,
        x = setup$p,
        method = "Richardson",
        method.args = list(eps = 1e-4, r = 6)
      ),
      args
    )
  )
  expect_equal(
    gradient_loglik_single_cell(
      setup$p,
      setup$y,
      setup$mean_signature_matrix,
      setup$Sigma,
      setup$mean_scale,
      setup$variance_scale
    ),
    gradient_numerical,
    tolerance = 1e-4
  )

  hessian_numerical <- do.call(
    numDeriv::hessian,
    c(
      list(
        func = loglik_single_cell,
        x = setup$p,
        method = "Richardson",
        method.args = list(eps = 1e-4, r = 6)
      ),
      args
    )
  )
  hessian_theoretical <- hessian_loglik_single_cell(
    setup$p,
    setup$y,
    setup$mean_signature_matrix,
    setup$Sigma,
    setup$mean_scale,
    setup$variance_scale
  )
  expect_true(isSymmetric(hessian_theoretical, tol = 1e-8))
  expect_equal(hessian_theoretical, hessian_numerical, tolerance = 1e-4)
})

test_that("the evaluator of the optimisers equals the exported functions", {
  setup <- .single_cell_deriv_setup()
  data <- unname(setup[c("y", "mean_signature_matrix", "Sigma")])
  # The second composition, off the simplex, replaces the stored factorisation.
  for (p in list(setup$p, c(0.3, 0.45, 0.27))) {
    profiled <- do.call(
      .single_cell_scales_at_p,
      c(data, list(p))
    )
    for (scales in list(setup[c("mean_scale", "variance_scale")], NULL)) {
      evaluator <- do.call(.single_cell_evaluator, c(data, scales))
      args <- c(
        list(p),
        data,
        unname(if (is.null(scales)) profiled else scales)
      )
      expect_equal(evaluator$loglik(p), do.call(loglik_single_cell, args))
      expect_equal(
        unname(evaluator$score(p)),
        do.call(gradient_loglik_single_cell, args)
      )
    }
  }
})

test_that("ILR score and Hessian of the single-cell model match numDeriv", {
  setup <- .single_cell_deriv_setup()
  args <- list(
    y = setup$y,
    mean_signature_matrix = setup$mean_signature_matrix,
    Sigma = setup$Sigma,
    mean_scale = setup$mean_scale,
    variance_scale = setup$variance_scale
  )
  gradient_numerical <- do.call(
    numDeriv::grad,
    c(
      list(
        func = loglik_single_cell_ilr,
        x = setup$z,
        method = "Richardson",
        method.args = list(eps = 1e-4, r = 6)
      ),
      args
    )
  )
  expect_equal(
    gradient_loglik_single_cell_ilr(
      setup$z,
      setup$y,
      setup$mean_signature_matrix,
      setup$Sigma,
      setup$mean_scale,
      setup$variance_scale
    ),
    as.numeric(gradient_numerical),
    tolerance = 1e-4
  )
  hessian_numerical <- do.call(
    numDeriv::hessian,
    c(
      list(
        func = loglik_single_cell_ilr,
        x = setup$z,
        method = "Richardson",
        method.args = list(eps = 1e-4, r = 6)
      ),
      args
    )
  )
  hessian_theoretical <- hessian_loglik_single_cell_ilr(
    setup$z,
    setup$y,
    setup$mean_signature_matrix,
    setup$Sigma,
    setup$mean_scale,
    setup$variance_scale
  )
  expect_equal(hessian_theoretical, hessian_numerical, tolerance = 1e-4)
})

test_that("observed Hessian stays symmetric for four cell types", {
  withr::local_seed(3)
  n_genes <- 6L
  n_types <- 4L
  mu <- matrix(stats::rexp(n_genes * n_types, 0.2), n_genes, n_types)
  sigma <- array(0, dim = c(n_genes, n_genes, n_types))
  for (j in seq_len(n_types)) {
    draw <- matrix(stats::rnorm(n_genes^2), n_genes)
    sigma[,, j] <- crossprod(draw) / n_genes + diag(0.3, n_genes)
  }
  p <- c(0.4, 0.3, 0.2, 0.1)
  y <- 10 * drop(mu %*% p) + stats::rnorm(n_genes)
  hessian <- hessian_loglik_single_cell(p, y, mu, sigma, 10, 4)
  numerical <- numDeriv::hessian(
    loglik_single_cell,
    p,
    y = y,
    mean_signature_matrix = mu,
    Sigma = sigma,
    mean_scale = 10,
    variance_scale = 4
  )
  expect_true(isSymmetric(hessian, tol = 1e-8))
  expect_equal(hessian, numerical, tolerance = 1e-5)
})

test_that("stage i recovers a noise-free composition and its GLS scale", {
  mu <- matrix(
    c(4, 0.2, 0.3, 1, 0.2, 3, 0.4, 2),
    nrow = 4
  )
  sigma <- array(rep(diag(0.2, 4), 2), dim = c(4, 4, 2))
  p <- c(0.7, 0.3)
  y <- 25 * drop(mu %*% p)
  y <- y + c(0.4, -0.2, 0.1, 0.3)
  stage <- single_cell_nuisance_scales(y, mu, sigma)
  expect_equal(stage$p, p, tolerance = 0.05)
  expect_gt(stage$mean_scale, 0)
  expect_gt(stage$variance_scale, 0)
  expect_equal(
    stage$n_cells,
    stage$mean_scale^2 / stage$variance_scale
  )
  expect_equal(stage$platform_scale, stage$variance_scale / stage$mean_scale)
})

test_that("a profiled fit does not need positive scales at its start", {
  # The means of the bulk sample differ from those of the reference.
  withr::local_seed(32L)
  mu <- matrix(stats::rexp(18, 1 / 3), nrow = 6)
  mu_bulk <- mu * matrix(exp(stats::rnorm(18, 0, 0.8)), nrow = 6)
  sigma <- vapply(
    1:3,
    function(j) tcrossprod(matrix(stats::rnorm(12), nrow = 6)) + diag(0.01, 6),
    matrix(0, 6, 6)
  )
  y <- 100 * drop(mu_bulk %*% c(0.6, 0.3, 0.1))
  expect_error(
    single_cell_nuisance_scales(y, mu, sigma),
    "mean scale is not positive"
  )
  fit <- deconvolute_single_cell(y, mu, sigma)
  centre <- deconvolute_single_cell(y, mu, sigma, initial_p = rep(1 / 3, 3))
  expect_identical(fit$convergence, 0L)
  expect_gt(fit$mean_scale, 0)
  expect_equal(fit$loglik, centre$loglik, tolerance = 1e-6)
})

test_that("L-BFGS-B runs to the maximum when the reference does not match", {
  withr::local_seed(7L)
  mu <- matrix(stats::rexp(400, 1 / 3), nrow = 40)
  mu_bulk <- mu * matrix(exp(stats::rnorm(400, 0, 0.8)), nrow = 40)
  sigma <- vapply(
    1:10,
    function(j) {
      tcrossprod(matrix(stats::rnorm(120), nrow = 40)) + diag(0.01, 40)
    },
    matrix(0, 40, 40)
  )
  y <- 100 * drop(mu_bulk %*% rep(0.1, 10))
  fit <- expect_no_warning(deconvolute_single_cell(y, mu, sigma))
  expect_identical(fit$convergence, 0L)
  expect_warning(
    short <- deconvolute_single_cell(y, mu, sigma, itmax = 100L),
    "stopped at its limit of 100 iterations"
  )
  expect_identical(short$convergence, 1L)
  # The former limit left the fit 8 log-likelihood units below the maximum.
  expect_gt(fit$loglik, short$loglik + 5)
})

.single_cell_grn <- function() {
  withr::with_seed(20261022L, {
    simulate_hierarchical_grn_moments(
      n_genes = 10L,
      n_celltypes = 2L,
      mean_scale = 10,
      target_cosine = 0,
      nonnegative = TRUE,
      precision_shift = 0.5,
      precision_scale = 0.3,
      graph_model = "erdos_renyi"
    )
  })
}

test_that("a line search that fails at the maximum is a convergence", {
  moments <- .single_cell_grn()
  ref <- rescale_single_cell_moments(moments, c(1, 1))
  y <- simulate_bulk_from_cells(
    ref$generative_mean,
    ref$generative_sigma,
    p = c(0.5, 0.5),
    n_cells = 500L,
    n_samples = 1L,
    seed = 1010L
  )$Y[, 1L]
  evaluator <- .single_cell_evaluator(
    y,
    ref$mean_signature_matrix,
    ref$Sigma
  )
  # Rounding errors of the score, exaggerated: without the second run, several
  # of these fits return the code 52 of optim(), at the maximum.
  fits <- withr::with_seed(1L, {
    lapply(1:200, function(k) {
      .lbfgsb_closure(
        c(0.5, 0.5) + c(1, -1) * stats::runif(1L, -0.4, 0.4),
        loglik = evaluator$loglik,
        score = function(p) {
          evaluator$score(p) * (1 + 1e-13 * stats::rnorm(2L))
        },
        epsilon = 1e-8,
        itmax = 1000L
      )
    })
  })
  expect_identical(
    unique(vapply(fits, function(f) f$convergence, integer(1))),
    0L
  )
  p_hat <- vapply(fits, function(f) f$par[[1L]], numeric(1))
  expect_lt(diff(range(p_hat)), 1e-5)
})

test_that("cellular fits recover p and c on the four scenarios", {
  moments <- .single_cell_grn()
  design <- single_cell_scenario_design()
  n_samples <- 4L
  for (scenario in design$scenarios) {
    ref <- rescale_single_cell_moments(
      moments,
      scenario$cell_size,
      reference = "cellular_raw"
    )
    for (scale in design$platform_scale) {
      sim <- simulate_bulk_from_cells(
        ref$generative_mean,
        ref$generative_sigma,
        p = scenario$proportions,
        n_cells = design$n_cells,
        platform_scale = scale,
        n_samples = n_samples,
        seed = 1000L + as.integer(10 * scale)
      )
      p_error <- numeric(n_samples)
      c_error <- numeric(n_samples)
      phi_hat <- numeric(n_samples)
      for (i in seq_len(n_samples)) {
        fit <- deconvolute_single_cell(
          sim$Y[, i],
          ref$mean_signature_matrix,
          ref$Sigma,
          estimand = "cellular"
        )
        expect_identical(fit$estimand, "cellular")
        expect_identical(fit$convergence, 0L)
        p_error[[i]] <- max(abs(fit$p - sim$p_realised[, i]))
        c_error[[i]] <- abs(fit$mean_scale - sim$mean_scale[[i]]) /
          sim$mean_scale[[i]]
        phi_hat[[i]] <- fit$variance_scale
      }
      expect_lt(max(p_error), 0.05)
      expect_lt(max(c_error), 0.10)
      # phi is a scale with G = 10 degrees of freedom, so one sample
      # has relative sd sqrt(2/G). The median absolute relative error
      # should stay inside that sampling range.
      phi_true <- sim$variance_scale[[1L]]
      phi_relative <- abs(phi_hat - phi_true) / phi_true
      expect_lt(median(phi_relative), 0.75)
    }
  }
})

test_that("Mahalanobis scale is unbiased when the composition is known", {
  moments <- .single_cell_grn()
  ref <- rescale_single_cell_moments(
    moments,
    c(1, 5),
    reference = "cellular_raw"
  )
  sim <- simulate_bulk_from_cells(
    ref$generative_mean,
    ref$generative_sigma,
    p = c(0.8, 0.2),
    n_cells = 10000,
    platform_scale = 2,
    n_samples = 30L,
    seed = 19
  )
  phi_hat <- numeric(30L)
  c_hat <- numeric(30L)
  for (i in seq_len(30L)) {
    stage <- single_cell_nuisance_scales(
      sim$Y[, i],
      ref$mean_signature_matrix,
      ref$Sigma,
      p = sim$p_realised[, i]
    )
    phi_hat[[i]] <- stage$variance_scale
    c_hat[[i]] <- stage$mean_scale
  }
  expect_lt(
    abs(mean(c_hat) - sim$mean_scale[[1L]]) / sim$mean_scale[[1L]],
    0.02
  )
  expect_lt(
    abs(mean(phi_hat) - sim$variance_scale[[1L]]) /
      sim$variance_scale[[1L]],
    0.2
  )
})

test_that("a library-normalised reference targets transcript fractions", {
  moments <- .single_cell_grn()
  cell_size <- c(1, 5)
  generative <- rescale_single_cell_moments(
    moments,
    cell_size,
    reference = "cellular_raw"
  )
  transcript <- rescale_single_cell_moments(
    moments,
    cell_size,
    reference = "transcript_raw"
  )
  sim <- simulate_bulk_from_cells(
    generative$generative_mean,
    generative$generative_sigma,
    p = c(0.5, 0.5),
    n_cells = 10000,
    platform_scale = 1,
    n_samples = 4L,
    seed = 17
  )
  q_error <- numeric(4L)
  for (i in seq_len(4L)) {
    fit <- deconvolute_single_cell(
      sim$Y[, i],
      transcript$mean_signature_matrix,
      transcript$Sigma,
      estimand = "transcript",
      cell_size = cell_size
    )
    expect_identical(fit$convergence, 0L)
    q_error[[i]] <- max(abs(fit$q - sim$q[, i]))
    size_total <- sum(sim$p_realised[, i] * cell_size)
    expect_equal(
      fit$mean_scale,
      sim$mean_scale[[i]] * size_total,
      tolerance = 0.05
    )
  }
  expect_lt(max(q_error), 0.03)
})

test_that("profile score and Hessian match numDeriv in p and ILR", {
  # G - J residual degrees of freedom must be several, or phi_hat is tiny
  # and finite differences lose accuracy on the profile.
  setup <- withr::with_seed(8L, {
    n_genes <- 8L
    mu <- matrix(stats::rexp(n_genes * 3L, 0.3), n_genes, 3L)
    sigma <- array(0, dim = c(n_genes, n_genes, 3L))
    for (j in seq_len(3L)) {
      draw <- matrix(stats::rnorm(n_genes^2), n_genes)
      sigma[,, j] <- crossprod(draw) / n_genes + diag(0.4, n_genes)
    }
    p <- c(0.2, 0.5, 0.3)
    list(
      mean_signature_matrix = mu,
      Sigma = sigma,
      p = p,
      z = isometric_log_ratio(p),
      y = 15 * drop(mu %*% p) + 4 * stats::rnorm(n_genes)
    )
  })
  profile_p <- function(p) {
    scales <- .single_cell_scales_at_p(
      setup$y,
      setup$mean_signature_matrix,
      setup$Sigma,
      p
    )
    loglik_single_cell(
      p,
      setup$y,
      setup$mean_signature_matrix,
      setup$Sigma,
      scales$mean_scale,
      scales$variance_scale
    )
  }
  scales <- .single_cell_scales_at_p(
    setup$y,
    setup$mean_signature_matrix,
    setup$Sigma,
    setup$p
  )
  analytic <- .profile_hessian_single_cell(
    setup$p,
    setup$y,
    setup$mean_signature_matrix,
    setup$Sigma,
    scales$mean_scale,
    scales$variance_scale
  )
  expect_equal(
    analytic,
    numDeriv::hessian(profile_p, setup$p),
    tolerance = 1e-5
  )
  args <- list(
    y = setup$y,
    mean_signature_matrix = setup$mean_signature_matrix,
    Sigma = setup$Sigma
  )
  expect_equal(
    do.call(gradient_profile_loglik_single_cell_ilr, c(list(setup$z), args)),
    numDeriv::grad(
      function(z) do.call(profile_loglik_single_cell_ilr, c(list(z), args)),
      setup$z
    ),
    tolerance = 1e-6
  )
  expect_equal(
    do.call(hessian_profile_loglik_single_cell_ilr, c(list(setup$z), args)),
    numDeriv::hessian(
      function(z) do.call(profile_loglik_single_cell_ilr, c(list(z), args)),
      setup$z
    ),
    tolerance = 1e-5
  )
})

test_that("profile Hessian matches numDeriv for four cell types", {
  withr::local_seed(5)
  n_genes <- 7L
  n_types <- 4L
  mu <- matrix(stats::rexp(n_genes * n_types, 0.2), n_genes, n_types)
  sigma <- array(0, dim = c(n_genes, n_genes, n_types))
  for (j in seq_len(n_types)) {
    draw <- matrix(stats::rnorm(n_genes^2), n_genes)
    sigma[,, j] <- crossprod(draw) / n_genes + diag(0.3, n_genes)
  }
  z <- isometric_log_ratio(c(0.4, 0.3, 0.2, 0.1))
  y <- 10 * drop(mu %*% c(0.4, 0.3, 0.2, 0.1)) + stats::rnorm(n_genes)
  analytic <- hessian_profile_loglik_single_cell_ilr(z, y, mu, sigma)
  expect_true(isSymmetric(analytic, tol = 1e-8))
  expect_equal(
    analytic,
    numDeriv::hessian(
      profile_loglik_single_cell_ilr,
      z,
      y = y,
      mean_signature_matrix = mu,
      Sigma = sigma
    ),
    tolerance = 1e-5
  )
})

test_that("profile Newton reaches the joint maximum on the four scenarios", {
  moments <- .single_cell_grn()
  design <- single_cell_scenario_design()
  for (scenario in design$scenarios) {
    ref <- rescale_single_cell_moments(moments, scenario$cell_size)
    for (scale in design$platform_scale) {
      sim <- simulate_bulk_from_cells(
        ref$generative_mean,
        ref$generative_sigma,
        p = scenario$proportions,
        n_cells = design$n_cells,
        platform_scale = scale,
        n_samples = 3L,
        seed = 2000L + as.integer(10 * scale)
      )
      for (i in seq_len(3L)) {
        y <- sim$Y[, i]
        fit <- deconvolute_single_cell(
          y,
          ref$mean_signature_matrix,
          ref$Sigma,
          optimiser = "newton"
        )
        expect_identical(fit$fit_type, "profile")
        expect_identical(fit$convergence, 0L)
        # Independent reference: BFGS on the closed-form
        # profile, started at the fit, must not find a better point.
        reference <- stats::optim(
          fit$rho,
          function(z) {
            -profile_loglik_single_cell_ilr(
              z,
              y,
              ref$mean_signature_matrix,
              ref$Sigma
            )
          },
          method = "BFGS",
          control = list(reltol = 1e-14, maxit = 500L)
        )
        expect_lt(
          max(abs(isometric_logistic(reference$par) - fit$p)),
          1e-6
        )
        expect_lt(-reference$value - fit$loglik, 1e-8)
      }
    }
  }
})

test_that("two-stage and fixed-scale fits are labelled and differ", {
  moments <- .single_cell_grn()
  ref <- rescale_single_cell_moments(moments, c(1, 5))
  sim <- simulate_bulk_from_cells(
    ref$generative_mean,
    ref$generative_sigma,
    p = c(0.5, 0.5),
    n_cells = 10000,
    platform_scale = 1,
    n_samples = 1L,
    seed = 11
  )
  y <- sim$Y[, 1]
  joint <- deconvolute_single_cell(y, ref$mean_signature_matrix, ref$Sigma)
  two_stage <- deconvolute_single_cell(
    y,
    ref$mean_signature_matrix,
    ref$Sigma,
    profile = FALSE
  )
  fixed <- deconvolute_single_cell(
    y,
    ref$mean_signature_matrix,
    ref$Sigma,
    mean_scale = sim$mean_scale[[1L]],
    variance_scale = sim$variance_scale[[1L]]
  )
  expect_identical(two_stage$fit_type, "two_stage")
  expect_identical(fixed$fit_type, "fixed_scales")
  expect_identical(fixed$mean_scale, sim$mean_scale[[1L]])
  expect_gte(joint$loglik, two_stage$loglik - 1e-10)
})

test_that("known scales fit G = J = 2 with the three optimisers", {
  mu <- matrix(
    c(20, 22, 22, 20),
    nrow = 2,
    dimnames = list(c("g1", "g2"), c("ct1", "ct2"))
  )
  sigma <- array(
    c(500, 400, 400, 500, 500, -400, -400, 500),
    dim = c(2, 2, 2),
    dimnames = list(c("g1", "g2"), c("g1", "g2"), c("ct1", "ct2"))
  )
  sim <- withr::with_seed(
    3,
    simulate_bulk_from_cells(mu, sigma, p = c(0.7, 0.3), n_cells = 1e4)
  )
  fits <- lapply(c("newton", "lbfgsb", "marquardt"), function(opt) {
    suppressWarnings(deconvolute_single_cell(
      sim$Y[, 1],
      mu,
      sigma,
      mean_scale = sim$mean_scale,
      variance_scale = sim$variance_scale,
      optimiser = opt
    ))
  })
  truth <- sim$p_realised[1, 1]
  for (fit in fits) {
    expect_identical(fit$fit_type, "fixed_scales")
    expect_lt(abs(fit$composition[["ct1"]] - truth), 0.1)
  }
  expect_equal(
    fits[[3L]]$composition,
    fits[[1L]]$composition,
    tolerance = 1e-3
  )
  expect_true(all(is.finite(fits[[1L]]$vcov)))
})

test_that("the default solver returns an exact zero, without ILR coordinates", {
  mu <- cbind(
    ct1 = c(20, 5, 5, 10, 3),
    ct2 = c(5, 20, 5, 3, 10),
    ct3 = c(5, 5, 20, 6, 6)
  )
  sigma <- array(rep(diag(4, 5), 3), c(5, 5, 3))
  # Without the constraint, the bulk is matched by a negative share of ct3.
  y <- 50 * drop(mu %*% c(0.7, 0.35, -0.05))
  for (names_kept in c(TRUE, FALSE)) {
    reference <- if (names_kept) mu else unname(mu)
    fit <- deconvolute_single_cell(y, reference, sigma)
    expect_identical(fit$p[[3L]], 0)
    expect_equal(sum(fit$p), 1)
    expect_identical(fit$convergence, 0L)
    expect_identical(fit$rho, rep(NA_real_, 2L))
    expect_identical(dim(fit$vcov_rho), c(2L, 2L))
    expect_identical(dim(fit$vcov), c(3L, 3L))
    expect_true(all(is.na(c(fit$vcov_rho, fit$vcov, fit$vcov_nuisance))))
  }
  # Newton stays inside the simplex, at a likelihood that is not higher.
  newton <- deconvolute_single_cell(y, mu, sigma, optimiser = "newton")
  expect_gt(newton$p[["ct3"]], 0)
  expect_true(all(is.finite(newton$rho)))
  expect_lte(newton$loglik, fit$loglik + 1e-6)
})

test_that("an unknown optimiser is rejected by match.arg", {
  mu <- cbind(
    ct1 = c(20, 5, 5, 10, 3),
    ct2 = c(5, 20, 5, 3, 10),
    ct3 = c(5, 5, 20, 6, 6)
  )
  sigma <- array(rep(diag(4, 5), 3), c(5, 5, 3))
  y <- 50 * drop(mu %*% c(0.7, 0.35, -0.05))
  expect_error(
    deconvolute_single_cell(y, mu, sigma, optimiser = "bfgs"),
    "'arg' should be one of \"lbfgsb\", \"newton\", \"marquardt\"",
    fixed = TRUE
  )
})

test_that("the fit needs more genes than cell types", {
  mu <- diag(3)
  sigma <- array(rep(diag(3), 3), dim = c(3, 3, 3))
  expect_error(
    deconvolute_single_cell(c(1, 2, 3), mu, sigma),
    "G > J"
  )
})

test_that("both single-cell optimisers are equivariant to the bulk scale", {
  moments <- withr::with_seed(
    20261022L,
    simulate_hierarchical_grn_moments(
      n_genes = 12L,
      n_celltypes = 3L,
      mean_scale = 10,
      target_cosine = 0.3,
      nonnegative = TRUE,
      precision_shift = 0.5,
      precision_scale = 0.3,
      graph_model = "erdos_renyi"
    )
  )
  ref <- rescale_single_cell_moments(moments, cell_size = c(1, 1, 5))
  sim <- simulate_bulk_from_cells(
    ref$generative_mean,
    ref$generative_sigma,
    p = c(0.5, 0.3, 0.2),
    n_cells = 1000,
    platform_scale = 5,
    seed = 3L
  )
  y <- sim$Y[, 1]
  for (optimiser in c("newton", "lbfgsb")) {
    fit <- deconvolute_single_cell(
      y,
      ref$mean_signature_matrix,
      ref$Sigma,
      optimiser = optimiser,
      epsilon = 1e-10
    )
    scaled <- deconvolute_single_cell(
      7 * y,
      ref$mean_signature_matrix,
      ref$Sigma,
      optimiser = optimiser,
      epsilon = 1e-10
    )
    expect_equal(scaled$p, fit$p, tolerance = 1e-5)
    expect_equal(scaled$mean_scale, 7 * fit$mean_scale, tolerance = 1e-5)
    expect_equal(
      scaled$variance_scale,
      49 * fit$variance_scale,
      tolerance = 1e-5
    )
  }
  newton <- deconvolute_single_cell(
    y,
    ref$mean_signature_matrix,
    ref$Sigma,
    optimiser = "newton"
  )
  lbfgsb <- deconvolute_single_cell(
    y,
    ref$mean_signature_matrix,
    ref$Sigma,
    optimiser = "lbfgsb",
    epsilon = 1e-12
  )
  expect_equal(lbfgsb$p, newton$p, tolerance = 1e-4)
})

test_that("Newton restarts and the L-BFGS-B warm start reach the L-BFGS-B optimum", {
  moments <- withr::with_seed(
    20261126L,
    simulate_hierarchical_grn_moments(
      n_genes = 12L,
      n_celltypes = 3L,
      mean_scale = 10,
      target_cosine = 0.3,
      nonnegative = TRUE,
      precision_shift = 0.5,
      precision_scale = 0.3,
      graph_model = "erdos_renyi"
    )
  )
  ref <- rescale_single_cell_moments(moments, cell_size = c(1, 1, 5))
  y <- simulate_bulk_from_cells(
    ref$generative_mean,
    ref$generative_sigma,
    p = c(0.5, 0.3, 0.2),
    n_cells = 1000,
    platform_scale = 5,
    seed = 4L
  )$Y[, 1]
  mu <- ref$mean_signature_matrix
  lbfgsb <- deconvolute_single_cell(y, mu, ref$Sigma, optimiser = "lbfgsb")
  newton <- deconvolute_single_cell(y, mu, ref$Sigma, optimiser = "newton")

  warm <- deconvolute_single_cell(
    y,
    mu,
    ref$Sigma,
    initial_p = "lbfgsb",
    optimiser = "newton"
  )
  expect_gte(warm$loglik, lbfgsb$loglik - 1e-6)
  expect_equal(
    unname(warm$p_start),
    unname(lbfgsb$composition),
    tolerance = 1e-8
  )
  expect_error(
    deconvolute_single_cell(y, mu, ref$Sigma, initial_p = "qp"),
    "initial_p"
  )

  # First start: the Newton fit, so the best start cannot be worse.
  restarts <- withr::with_seed(
    5L,
    multistart_population(
      y,
      mu,
      ref$Sigma,
      n_starts = 2L,
      solver = deconvolute_single_cell,
      optimiser = "newton",
      initial_p = newton$p
    )
  )
  expect_length(restarts$logliks, 3L)
  expect_gte(restarts$loglik, newton$loglik - 1e-6)
  expect_equal(restarts$fit$p, restarts$coefficients)
  expect_identical(restarts$fit$fit_type, "profile")
})

# Sourcing a temp copy of the fig05 script defines its builders without
# running the pipeline.
.fig05_env <- function() {
  script <- file.path(
    testthat::test_path(),
    "..",
    "..",
    "scripts",
    "fig02_bivariate_single_cell.R"
  )
  skip_if_not(file.exists(script))
  tmp <- withr::local_tempfile(fileext = ".R", .local_envir = parent.frame())
  file.copy(script, tmp)
  env <- new.env()
  sys.source(tmp, envir = env)
  env
}

test_that("the bivariate single-cell scenario script builds and runs", {
  skip_if_not_installed("MixSim")
  env <- .fig05_env()
  config <- env$build_bivariate_single_cell_config()
  expect_identical(nrow(config), 486L)
  expect_identical(anyDuplicated(config$ID), 0L)
  theta <- config$true_theta[[122L]]
  # Sigma_W,j / n is the unit-diagonal R_j of fig02.
  R <- theta$sigma / theta$n_cells
  expect_equal(
    unname(R[,, 1L]),
    env$corr2(config$correlation_celltype1[[122L]])
  )
  expect_equal(
    unname(R[,, 2L]),
    env$corr2(config$correlation_celltype2[[122L]])
  )
  methods <- env$bivariate_single_cell_deconvolution_functions(
    intervals = FALSE
  )
  out <- withr::with_seed(
    1,
    run_simulation_benchmark(
      config,
      methods,
      n = 3,
      likelihood = env$fixed_count_single_cell_likelihood(),
      scenarios = 122L,
      return_data = TRUE
    )
  )
  expect_setequal(unique(out$optimisation$algorithm), names(methods))
  expect_true(all(out$optimisation$numerical_converged))
  # Fixed counts: every target is the design composition.
  expect_equal(
    out$data[[1L]]$truth,
    matrix(theta$p, 2L, 3L, dimnames = dimnames(out$data[[1L]]$truth))
  )
})

test_that("fig05 overlaps match fig02's homoscedastic scenarios", {
  skip_if_not_installed("MixSim")
  env <- .fig05_env()
  fig02 <- new.env()
  sys.source(
    file.path(
      testthat::test_path(),
      "..",
      "..",
      "scripts",
      "B3_bivariate_population.R"
    ),
    envir = fig02
  )
  keys <- c(
    "centroids",
    "proportions",
    "correlation_celltype1",
    "correlation_celltype2"
  )
  population <- fig02$build_bivariate_scenario_config()
  population <- population[
    population$variance == "homoscedastic",
    c(keys, "overlap")
  ]
  single_cell <- env$build_bivariate_single_cell_config()[c(keys, "overlap")]
  joined <- merge(single_cell, population, by = keys)
  expect_identical(nrow(joined), 486L)
  expect_equal(joined$overlap.x, joined$overlap.y)
})

test_that("the fixed-count generator has the analytic moments", {
  env <- .fig05_env()
  config <- env$build_bivariate_single_cell_config()
  theta <- config$true_theta[[100L]]
  sim <- withr::with_seed(
    3,
    env$fixed_count_single_cell_likelihood()$simulate(
      theta$mu,
      theta$sigma,
      theta,
      20000L
    )
  )
  z <- sim$Y / theta$n_cells
  R <- theta$sigma / theta$n_cells
  v <- env$mixture_covariance(theta$p[[1L]], R, "linear")$V
  expect_equal(rowMeans(z), drop(theta$mu %*% theta$p), tolerance = 0.02)
  expect_equal(unname(stats::cov(t(z))), unname(v), tolerance = 0.05)
  expect_identical(unique(sim$nuisance["mean_scale", ]), theta$n_cells)
})

test_that("the scalar likelihood has the analytic score, Hessian and Fisher split", {
  env <- .fig05_env()
  mu <- matrix(c(20, 22, 22, 20), 2L, dimnames = list(NULL, c("ct1", "ct2")))
  R <- array(c(env$corr2(-0.6), env$corr2(0.4)), c(2L, 2L, 2L))
  z <- c(21.3, 20.6)
  h <- 1e-5
  for (law in c("linear", "quadratic")) {
    ll <- function(q) env$sc_terms(q, z, mu, R, law)$loglik
    at <- env$sc_terms(0.63, z, mu, R, law)
    expect_equal(
      at$score,
      (ll(0.63 + h) - ll(0.63 - h)) / (2 * h),
      tolerance = 1e-6
    )
    expect_equal(
      at$hessian,
      (ll(0.63 + h) - 2 * ll(0.63) + ll(0.63 - h)) / h^2,
      tolerance = 1e-4
    )
    fisher <- env$fisher_split(c(0.63, 0.37), mu, R, law)
    expect_equal(unname(fisher), c(at$fisher_mean, at$fisher_cov))
  }
  # Equal covariances: no covariance information under the linear law, some
  # under the quadratic law away from p = 1/2.
  R_equal <- array(c(env$corr2(0.5), env$corr2(0.5)), c(2L, 2L, 2L))
  expect_identical(
    env$fisher_split(c(0.85, 0.15), mu, R_equal, "linear")[["cov"]],
    0
  )
  expect_gt(
    env$fisher_split(c(0.85, 0.15), mu, R_equal, "quadratic")[["cov"]],
    0
  )
  expect_equal(
    env$fisher_split(c(0.5, 0.5), mu, R_equal, "quadratic")[["cov"]],
    0
  )
})

test_that("the scalar MLE keeps the endpoints and beats the package solver", {
  skip_if_not_installed("limSolve")
  env <- .fig05_env()
  mu <- matrix(
    c(20, 22, 22, 20),
    2L,
    dimnames = list(c("gene_1", "gene_2"), c("celltype_1", "celltype_2"))
  )
  R <- array(c(env$corr2(-0.8), env$corr2(0.8)), c(2L, 2L, 2L))
  # A bulk beyond the type-1 centroid: the maximum sits at p1 = 1.
  expect_identical(env$fit_sc_scalar(c(19, 23), mu, R)$p[[1L]], 1)
  n <- 1000L
  sigma <- n * R
  dimnames(sigma) <- list(rownames(mu), rownames(mu), colnames(mu))
  withr::with_seed(11, {
    for (k in 1:5) {
      z <- drop(mu %*% c(0.85, 0.15)) +
        drop(t(chol(env$mixture_covariance(0.85, R)$V)) %*% stats::rnorm(2L))
      ref <- env$fit_sc_scalar(z, mu, R)
      pkg <- deconvolute_single_cell(
        n * z,
        mu,
        sigma,
        mean_scale = n,
        variance_scale = n,
        profile = FALSE,
        optimiser = "lbfgsb"
      )
      # Same likelihood up to a constant that does not depend on p.
      offset <- pkg$loglik - loglik_single_cell(ref$p, n * z, mu, sigma, n, n)
      expect_lte(offset, 1e-7)
      expect_equal(
        env$fit_lsei_scalar(z, mu),
        deconvolute_ratios_deconrnaseq(z, mu),
        tolerance = 1e-7
      )
    }
  })
})
