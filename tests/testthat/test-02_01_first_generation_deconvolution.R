# Shared 2-gene / 2-celltype scenario for first-generation solvers.
.first_gen_setup <- function() {
  mean_signature_matrix <- matrix(
    c(20, 40, 40, 20),
    nrow = 2,
    dimnames = list(paste0("gene_", 1:2), paste0("celltype_", 1:2))
  )
  Sigma <- array(
    c(1, 0.8, 0.8, 1, 2, -0.2, -0.2, 2),
    dim = c(2, 2, 2),
    dimnames = list(
      paste0("gene_", 1:2),
      paste0("gene_", 1:2),
      paste0("celltype_", 1:2)
    )
  )
  simulated_data <- withr::with_seed(
    3L,
    simulate_bulk_mixture(
      signature_matrix = mean_signature_matrix,
      Sigma = Sigma,
      p = c(0.5, 0.5),
      n = 1
    )
  )
  list(
    mean_signature_matrix = mean_signature_matrix,
    y = simulated_data$Y[, 1, drop = TRUE],
    p = c(0.5, 0.5)
  )
}

.expect_valid_simplex <- function(estimated_ratios, true_p, label) {
  testthat::expect_length(estimated_ratios, length(true_p))
  testthat::expect_false(anyNA(estimated_ratios), info = label)
  testthat::expect_true(
    all(estimated_ratios >= 0 & estimated_ratios <= 1),
    info = label
  )
  testthat::expect_equal(
    sum(estimated_ratios),
    1,
    tolerance = 1e-6,
    info = label
  )
}


test_that("First-generation deconvolution solvers return a valid simplex", {
  skip_if_not_installed("nnls")
  skip_if_not_installed("limSolve")
  skip_if_not_installed("e1071")
  setup <- .first_gen_setup()

  # ------------------------------------------------------------------ #
  # Robust linear model (rlm / Monaco-style)                           #
  # ------------------------------------------------------------------ #
  estimated_rlm <- deconvolute_ratios_rlm(
    y = setup$y,
    mean_signature_matrix = setup$mean_signature_matrix
  )
  .expect_valid_simplex(estimated_rlm, setup$p, "rlm")

  # ------------------------------------------------------------------ #
  # Non-negative least squares (nnls)                                  #
  # ------------------------------------------------------------------ #
  estimated_nnls <- deconvolute_ratios_nnls(
    y = setup$y,
    mean_signature_matrix = setup$mean_signature_matrix
  )
  .expect_valid_simplex(estimated_nnls, setup$p, "nnls")

  # ------------------------------------------------------------------ #
  # Constrained least squares (lsei / deconRNASeq-style)               #
  # ------------------------------------------------------------------ #
  estimated_lsei <- deconvolute_ratios_deconrnaseq(
    y = setup$y,
    mean_signature_matrix = setup$mean_signature_matrix
  )
  .expect_valid_simplex(estimated_lsei, setup$p, "deconrnaseq")

  # ------------------------------------------------------------------ #
  # CIBERSORT-style nu-SVR (e1071); needs more genes than hold-out SVM #
  # ------------------------------------------------------------------ #
  withr::local_seed(42L)
  n_genes <- 20L
  n_ct <- 2L
  cibersort_mu <- matrix(
    runif(n_genes * n_ct, min = 10, max = 50),
    nrow = n_genes,
    dimnames = list(
      paste0("gene_", seq_len(n_genes)),
      paste0("celltype_", seq_len(n_ct))
    )
  )
  true_p <- c(0.4, 0.6)
  cibersort_y <- as.numeric(cibersort_mu %*% true_p + rnorm(n_genes, sd = 1))
  estimated_cibersort <- deconvolute_ratios_cibersort(
    y = cibersort_y,
    mean_signature_matrix = cibersort_mu
  )
  .expect_valid_simplex(estimated_cibersort, true_p, "cibersort")
})

test_that("constrained least squares recovers from a failure of its solver", {
  skip_if_not_installed("limSolve")
  mu <- cbind(a = c(1, 0, 2), b = c(0, 1, 1), c = c(1, 1, 0))
  p <- c(a = 0.5, b = 0.3, c = 0.2)
  lsei <- limSolve::lsei
  used <- NULL
  # The default solver returns an infeasible point and flags it.
  local_mocked_bindings(
    lsei = function(..., type = 1) {
      used <<- c(used, type)
      if (type == 1) {
        return(list(X = c(-0.1, 0.6, 0.5), IsError = TRUE))
      }
      lsei(..., type = type)
    },
    .package = "limSolve"
  )
  expect_equal(
    deconvolute_ratios_deconrnaseq(drop(mu %*% p), mu),
    p,
    tolerance = 1e-8
  )
  expect_identical(used, c(1, 2))
})

test_that("frozen GLS matches the closed-form constrained GLS when interior", {
  mu <- generate_mean_signature_matrix(8, 3, seed = 1, nonnegative = TRUE)
  v <- generate_gpcm_covariances("EEE", 8, 1, seed = 2)$sigma[,, 1]
  y <- drop(mu %*% c(0.5, 0.3, 0.2)) +
    drop(crossprod(chol(v), withr::with_seed(3, rnorm(8))))
  w <- solve(v)
  a <- crossprod(mu, w %*% mu)
  b <- crossprod(mu, w %*% y)
  ones <- rep(1, 3)
  lambda <- (sum(solve(a, b)) - 1) / sum(solve(a, ones))
  closed <- drop(solve(a, b - lambda * ones))
  skip_if(any(closed <= 0), "closed form not interior for this draw")
  expect_equal(
    unname(deconvolute_ratios_gls(y, mu, v)),
    unname(closed),
    tolerance = 1e-6
  )
  # WLS keeps the diagonal only.
  expect_equal(
    deconvolute_ratios_wls(y, mu, v),
    deconvolute_ratios_gls(y, mu, diag(diag(v)))
  )
})

test_that("an array covariance is frozen at the given composition and law", {
  mu <- generate_mean_signature_matrix(6, 2, seed = 1, nonnegative = TRUE)
  s <- generate_gpcm_covariances("VVE", 6, 2, seed = 2)$sigma
  y <- drop(mu %*% c(0.6, 0.4))
  p0 <- c(0.5, 0.5)
  expect_equal(
    deconvolute_ratios_gls(y, mu, s, p_frozen = p0, law = "single_cell"),
    deconvolute_ratios_gls(y, mu, 0.5 * (s[,, 1] + s[,, 2]))
  )
  expect_error(deconvolute_ratios_gls(y, mu, s), "p_frozen")
})

test_that("deconvolute_ratios_ols clips and renormalises", {
  mu <- cbind(a = c(10, 0, 0, 5), b = c(0, 10, 0, 5), c = c(0, 0, 10, 5))
  p <- c(0.5, 0.3, 0.2)
  expect_equal(
    deconvolute_ratios_ols(mu %*% p, mu),
    c(a = 0.5, b = 0.3, c = 0.2)
  )
  # A negative coefficient is set to zero before the division.
  y <- mu %*% c(0.6, 0.5, -0.1)
  expect_equal(deconvolute_ratios_ols(y, mu), c(a = 6, b = 5, c = 0) / 11)
  expect_true(all(is.na(deconvolute_ratios_ols(-mu %*% p, mu))))
})

test_that("deconvolute_ratios_cibersort is invariant to a baseline shared by every type", {
  skip_if_not_installed("e1071")
  mu <- withr::with_seed(
    1L,
    matrix(
      stats::runif(60, 0, 4),
      20,
      3,
      dimnames = list(NULL, c("a", "b", "c"))
    )
  )
  y <- drop(mu %*% c(0.5, 0.3, 0.2)) +
    withr::with_seed(2L, stats::rnorm(20, sd = 0.1))
  fit <- function(y, mu) {
    withr::with_seed(3L, deconvolute_ratios_cibersort(y, mu))
  }
  # CIBERSORT's standardisation removes the shift; the fit sees the same data.
  expect_equal(fit(y + 20, mu + 20), fit(y, mu), tolerance = 1e-8)
})
