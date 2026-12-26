# Within-cell-type covariance estimators for the DeCovarT plug-in: linear
# shrinkage tuned by held-out Gaussian log-score, and maximum-likelihood
# Gaussian factor analysis. Ported and simplified from the reproducibility
# repository (R/03_01_stats_covariance_estimation.R).

# ==========================================================================
# Internal helpers ----
# ==========================================================================

#' Check a cells by genes numeric matrix
#' @noRd
.check_cells_by_genes <- function(x, min_cells = 3L) {
  if (is.data.frame(x)) {
    x <- as.matrix(x)
  }
  if (!is.matrix(x) || !is.numeric(x)) {
    stop("`x` must be a numeric matrix (cells x genes).", call. = FALSE)
  }
  if (anyNA(x) || any(!is.finite(x))) {
    stop("`x` must not contain missing or non-finite values.", call. = FALSE)
  }
  if (nrow(x) < min_cells || ncol(x) < 2L) {
    stop(
      "`x` needs at least ",
      min_cells,
      " cells (rows) and 2 genes (columns).",
      call. = FALSE
    )
  }
  x
}

#' Balanced random assignment of rows to folds
#' @noRd
.cv_folds <- function(n, n_folds, seed = NULL) {
  assign_folds <- function() sample(rep_len(seq_len(n_folds), n))
  if (is.null(seed)) assign_folds() else withr::with_seed(seed, assign_folds())
}

#' Non-zero spectrum and right singular vectors of `Z`
#'
#' Works on the smaller of `Z Z'` and `Z' Z`.
#' @return `values` (eigenvalues of `Z' Z`, decreasing, zeros dropped) and
#'   `vectors` (`p` by `length(values)`).
#' @noRd
.right_spectrum <- function(Z, tol = 1e-10) {
  if (nrow(Z) < ncol(Z)) {
    eg <- eigen(tcrossprod(Z), symmetric = TRUE)
    keep <- eg$values > tol * max(eg$values, 1)
    values <- eg$values[keep]
    vectors <- crossprod(Z, eg$vectors[, keep, drop = FALSE])
    vectors <- sweep(vectors, 2L, sqrt(values), "/", check.margin = FALSE)
  } else {
    eg <- eigen(crossprod(Z), symmetric = TRUE)
    keep <- eg$values > tol * max(eg$values, 1)
    values <- eg$values[keep]
    vectors <- eg$vectors[, keep, drop = FALSE]
  }
  list(values = values, vectors = vectors)
}

#' Log-score core of `(1 - lambda) M + lambda I` along a grid
#'
#' With `M = V diag(values) V'` on its range and zero elsewhere, the
#' eigenvalues of the shrunk matrix are `(1 - lambda) values + lambda` on
#' the range and `lambda` on the null space, whatever `lambda`.
#'
#' @return Matrix, test cells by grid values, of
#'   `-0.5 * (log det + quadratic form)`; `-Inf` at `lambda = 0` when `M`
#'   is singular.
#' @noRd
.shrinkage_path_core <- function(Zt, values, vectors, grid) {
  p <- ncol(Zt)
  r <- length(values)
  w2 <- (Zt %*% vectors)^2
  rest <- pmax(rowSums(Zt^2) - rowSums(w2), 0)
  out <- matrix(NA_real_, nrow(Zt), length(grid))
  for (i in seq_along(grid)) {
    lam <- grid[[i]]
    if (lam <= 0 && r < p) {
      out[, i] <- -Inf
      next
    }
    e <- (1 - lam) * values + lam
    log_det <- sum(log(e)) + if (r < p) (p - r) * log(lam) else 0
    quad <- drop(w2 %*% (1 / e)) + if (r < p) rest / lam else 0
    out[, i] <- -0.5 * (log_det + quad)
  }
  out
}

#' Per-gene scale of the matrix that is shrunk towards the identity
#'
#' "diagonal": `s_g = sd_g`, so that `(1 - l) S + l diag(S) = D^{1/2}
#' {(1 - l) R + l I} D^{1/2}`. "isotropic": `s_g = sqrt(mean(diag(S)))`.
#' The variance is floored at a small fraction of the mean variance so
#' that a gene constant in a training fold stays finite (the held-out
#' score then penalises it, as it should).
#' @noRd
.shrinkage_scale <- function(centred, n, target) {
  v <- colSums(centred^2) / (n - 1)
  floor_v <- 1e-8 * max(mean(v), .Machine$double.xmin)
  if (target == "isotropic") {
    return(rep(sqrt(max(mean(v), floor_v)), length(v)))
  }
  sqrt(pmax(v, floor_v))
}

#' Held-out scores of one training/test split along the lambda grid
#' @return Per-cell log-score matrix (test cells by grid values).
#' @noRd
.shrinkage_fold_scores <- function(x_train, x_test, grid, target) {
  n <- nrow(x_train)
  mu <- colMeans(x_train)
  centred <- sweep(x_train, 2L, mu, check.margin = FALSE)
  s <- .shrinkage_scale(centred, n, target)
  Z <- sweep(centred, 2L, s * sqrt(n - 1), "/", check.margin = FALSE)
  spec <- .right_spectrum(Z)
  Zt <- sweep(
    sweep(x_test, 2L, mu, check.margin = FALSE),
    2L,
    s,
    "/",
    check.margin = FALSE
  )
  base <- -0.5 * (ncol(x_train) * log(2 * pi) + 2 * sum(log(s)))
  base + .shrinkage_path_core(Zt, spec$values, spec$vectors, grid)
}

# ==========================================================================
# Held-out Gaussian log-score ----
# ==========================================================================

#' Held-out Gaussian log-score
#'
#' @description
#' Mean log density of held-out cells under \eqn{N_G(\mu,\Sigma)},
#' \deqn{\ell = \frac{1}{|\mathcal T|}\sum_{c\in\mathcal T}
#' \log\phi_G(x_c;\mu,\Sigma).}
#' Its expectation is maximised at the true mean and covariance whatever
#' the law of the cells, so it is a legitimate loss for
#' choosing a covariance estimate even for non-Gaussian cells. It is the
#' selector used by [estimate_covariance_shrinkage()].
#'
#' @param mu Mean vector, length \eqn{G}.
#' @param sigma Covariance matrix, \eqn{G\times G}.
#' @param x_test Held-out cells (cells x genes).
#'
#' @return The mean log density per held-out cell (a scalar), or `-Inf`
#'   when `sigma` is not numerically positive definite.
#'
#' @examples
#' set.seed(1)
#' x <- matrix(stats::rnorm(200 * 3), 200, 3)
#' heldout_gaussian_logscore(rep(0, 3), diag(3), x)
#' @export
#' @seealso [estimate_covariance_shrinkage()], [covariance_error()]
heldout_gaussian_logscore <- function(mu, sigma, x_test) {
  x_test <- as.matrix(x_test)
  sigma <- as.matrix(sigma)
  g <- ncol(x_test)
  if (length(mu) != g || !identical(dim(sigma), c(g, g))) {
    stop(
      "`mu` must have length ncol(`x_test`) and `sigma` must be ",
      "ncol(`x_test`) x ncol(`x_test`).",
      call. = FALSE
    )
  }
  chol_sigma <- tryCatch(chol((sigma + t(sigma)) / 2), error = function(e) NULL)
  if (is.null(chol_sigma)) {
    return(-Inf)
  }
  z <- backsolve(chol_sigma, t(x_test) - as.numeric(mu), transpose = TRUE)
  mean(
    -0.5 * (g * log(2 * pi) + 2 * sum(log(diag(chol_sigma))) + colSums(z * z))
  )
}

# ==========================================================================
# Linear shrinkage ----
# ==========================================================================

#' Shrinkage covariance estimate tuned by held-out log-score
#'
#' @description
#' Estimates the covariance of one cell type as
#' \deqn{\hat\Sigma_\lambda=(1-\lambda)S+\lambda T,}
#' with \eqn{S} the sample covariance and \eqn{T=\mathrm{diag}(S)}
#' (`target = "diagonal"`) or \eqn{T=\bar s I}, \eqn{\bar s} the mean
#' sample variance (`target = "isotropic"`). The weight \eqn{\lambda} is
#' chosen on `lambda_grid` by the \eqn{K}-fold held-out Gaussian
#' log-score ([heldout_gaussian_logscore()]), the folds splitting cells.
#' No closed-form (Schafer-Strimmer) weight is used: only the grid.
#'
#' The whole grid is scored from one eigendecomposition per training
#' set. The eigenvectors of \eqn{(1-\lambda)M+\lambda I} do not depend on
#' \eqn{\lambda}; its eigenvalues are \eqn{(1-\lambda)\ell_i+\lambda} on
#' the range of \eqn{M} and \eqn{\lambda} on its null space. For the
#' diagonal target \eqn{M} is the training correlation and cells are
#' standardised with the training standard deviations (shrinking the
#' correlation towards \eqn{I} is the same as shrinking the covariance
#' towards its diagonal); for the isotropic target \eqn{M=S/\bar s}.
#'
#' With fewer training cells than genes the training scatter is singular
#' and \eqn{\lambda=0} has log-score `-Inf`; it is then excluded
#' automatically.
#'
#' @param x Numeric matrix of one cell type, cells x genes.
#' @param target Shrinkage target, `"diagonal"` or `"isotropic"`.
#' @param lambda_grid Candidate weights in \eqn{[0,1]}.
#' @param n_folds Number of cross-validation folds (over cells).
#' @param seed Optional integer seed for the fold assignment. When `NULL`
#'   the current RNG stream is used; nothing is set.
#'
#' @return A list with
#' \describe{
#'   \item{`sigma`}{\eqn{G\times G} estimate refitted on all cells at the
#'     chosen weight (symmetric positive definite whenever the chosen
#'     weight is positive or \eqn{S} is non-singular).}
#'   \item{`lambda`}{Chosen weight.}
#'   \item{`path`}{Data frame with `lambda`, `score` (mean held-out
#'     log-score over folds, `-Inf` where undefined) and `se` (standard
#'     error of the fold means).}
#'   \item{`target`}{The target used.}
#' }
#'
#' @examples
#' set.seed(1)
#' x <- matrix(stats::rnorm(40 * 6), 40, 6)
#' fit <- estimate_covariance_shrinkage(x, lambda_grid = seq(0.1, 1, 0.1))
#' fit$lambda
#' @export
#' @seealso [heldout_gaussian_logscore()], [estimate_covariance_factor()],
#'   [covariance_error()]
estimate_covariance_shrinkage <- function(
  x,
  target = c("diagonal", "isotropic"),
  lambda_grid = seq(0, 1, by = 0.02),
  n_folds = 5L,
  seed = NULL
) {
  target <- match.arg(target)
  x <- .check_cells_by_genes(x)
  n <- nrow(x)
  if (
    !is.numeric(lambda_grid) ||
      length(lambda_grid) < 1L ||
      anyNA(lambda_grid) ||
      any(lambda_grid < 0 | lambda_grid > 1)
  ) {
    stop("`lambda_grid` must be numeric values in [0, 1].", call. = FALSE)
  }
  lambda_grid <- sort(unique(lambda_grid))
  n_folds <- as.integer(n_folds)
  if (length(n_folds) != 1L || is.na(n_folds) || n_folds < 2L) {
    stop("`n_folds` must be a single integer >= 2.", call. = FALSE)
  }
  if (n - ceiling(n / n_folds) < 3L) {
    stop(
      "Training folds need at least 3 cells: lower `n_folds` (",
      n_folds,
      ") for n = ",
      n,
      " cells.",
      call. = FALSE
    )
  }
  folds <- .cv_folds(n, n_folds, seed)
  fold_means <- matrix(NA_real_, n_folds, length(lambda_grid))
  for (k in seq_len(n_folds)) {
    test <- folds == k
    scores <- .shrinkage_fold_scores(
      x[!test, , drop = FALSE],
      x[test, , drop = FALSE],
      lambda_grid,
      target
    )
    fold_means[k, ] <- colMeans(scores)
  }
  score <- colMeans(fold_means)
  finite <- is.finite(score)
  se <- rep(NA_real_, length(score))
  se[finite] <- apply(fold_means[, finite, drop = FALSE], 2L, stats::sd) /
    sqrt(n_folds)
  if (!any(finite)) {
    stop(
      "No `lambda_grid` value gives a finite held-out score; add positive ",
      "values to the grid.",
      call. = FALSE
    )
  }
  lambda <- lambda_grid[finite][which.max(score[finite])]
  s_full <- stats::cov(x)
  t_full <- if (target == "diagonal") {
    diag(diag(s_full), ncol(x))
  } else {
    diag(mean(diag(s_full)), ncol(x))
  }
  sigma <- (1 - lambda) * s_full + lambda * t_full
  sigma <- (sigma + t(sigma)) / 2
  dimnames(sigma) <- list(colnames(x), colnames(x))
  list(
    sigma = sigma,
    lambda = lambda,
    path = data.frame(lambda = lambda_grid, score = score, se = se),
    target = target
  )
}

# ==========================================================================
# Gaussian factor analysis ----
# ==========================================================================

#' Maximum-likelihood Gaussian factor analysis by EM
#'
#' @description
#' Fits \eqn{\Sigma=BB^\top+\Psi} with \eqn{B} a \eqn{G\times q} loading
#' matrix by the EM algorithm of Rubin and Thayer (1982). With
#' \eqn{\beta=(I+B^\top\Psi^{-1}B)^{-1}B^\top\Psi^{-1}} and \eqn{S} the
#' sample covariance (divisor \eqn{n}), one step is
#' \eqn{B\leftarrow S\beta^\top(I-\beta B+\beta S\beta^\top)^{-1}},
#' \eqn{\Psi\leftarrow\mathrm{diag}(S-B\beta S)}. The inverse and
#' determinant of \eqn{\Sigma} use the Woodbury identity, so only
#' \eqn{q\times q} systems are factorised. The start is the probabilistic
#' PCA solution. The log-likelihood is non-decreasing along the EM path
#' (returned as `loglik_trace`).
#'
#' `structure` sets the constraints on \eqn{\Psi}:
#' \describe{
#'   \item{`"unrestricted"`}{\eqn{\Psi} diagonal with one uniqueness per
#'     gene (general factor analysis).}
#'   \item{`"isotropic"`}{\eqn{\Psi=\sigma^2 I}. This is the covariance of
#'     probabilistic PCA (Tipping and Bishop 1999) as a constrained case.}
#'   \item{`"fixed_loadings"`}{\eqn{B} is supplied (`loadings`) and only
#'     \eqn{\Psi} is estimated, for confirmatory use.}
#' }
#'
#' **Non-identifiability.** For any orthogonal \eqn{R}, \eqn{BR} gives the
#' same \eqn{\Sigma}, so the loadings are identified only up to rotation
#' (and sign). Only `sigma`, which is invariant, is meant to be used
#' downstream; compare loadings through their column space (for example
#' [principal_angles()]), not entry by entry. Uniquenesses are floored at
#' `1e-6` times the mean sample variance because the likelihood is
#' unbounded as a uniqueness tends to zero when \eqn{n<G}.
#'
#' @param x Numeric matrix of one cell type, cells x genes.
#' @param n_factors Number of factors \eqn{q}, \eqn{1\le q<G}. Optional
#'   for `"fixed_loadings"`, where it must equal `ncol(loadings)`.
#' @param structure One of `"unrestricted"`, `"isotropic"`,
#'   `"fixed_loadings"`.
#' @param loadings \eqn{G\times q} matrix \eqn{B}, required for
#'   `"fixed_loadings"` and used only there.
#' @param max_iter Maximum number of EM iterations.
#' @param tol Stop when the relative change of the log-likelihood,
#'   \eqn{|\Delta\ell|/(|\ell|+1)}, falls below `tol`.
#'
#' @return A list with `sigma` (\eqn{G\times G}), `loadings`
#'   (\eqn{G\times q}; identified up to rotation), `uniquenesses` (length
#'   \eqn{G}), `loglik` (total Gaussian log-likelihood of the cells at the
#'   sample mean), `loglik_trace` (log-likelihood at each iteration),
#'   `iterations` and `converged`.
#'
#' @references
#' Rubin DB, Thayer DT (1982). EM algorithms for ML factor analysis.
#' *Psychometrika* 47, 69-76.
#'
#' Tipping ME, Bishop CM (1999). Probabilistic principal component
#' analysis. *Journal of the Royal Statistical Society B* 61, 611-622.
#'
#' @examples
#' set.seed(1)
#' b <- matrix(stats::rnorm(8 * 2), 8, 2)
#' x <- matrix(stats::rnorm(500 * 2), 500, 2) %*% t(b) +
#'   matrix(stats::rnorm(500 * 8, sd = 0.5), 500, 8)
#' fit <- estimate_covariance_factor(x, n_factors = 2)
#' fit$converged
#' @export
#' @seealso [estimate_covariance_shrinkage()], [covariance_error()]
estimate_covariance_factor <- function(
  x,
  n_factors,
  structure = c("unrestricted", "isotropic", "fixed_loadings"),
  loadings = NULL,
  max_iter = 500L,
  tol = 1e-8
) {
  structure <- match.arg(structure)
  x <- .check_cells_by_genes(x, min_cells = 2L)
  n <- nrow(x)
  g <- ncol(x)
  if (structure == "fixed_loadings") {
    if (is.null(loadings)) {
      stop(
        "`loadings` is required when structure = \"fixed_loadings\".",
        call. = FALSE
      )
    }
    loadings <- as.matrix(loadings)
    if (!is.numeric(loadings) || nrow(loadings) != g || anyNA(loadings)) {
      stop(
        "`loadings` must be a numeric matrix with ncol(`x`) rows.",
        call. = FALSE
      )
    }
    q <- ncol(loadings)
    if (!missing(n_factors) && as.integer(n_factors) != q) {
      stop("`n_factors` must equal ncol(`loadings`).", call. = FALSE)
    }
  } else {
    if (missing(n_factors)) {
      stop("`n_factors` is required for this structure.", call. = FALSE)
    }
    q <- as.integer(n_factors)
  }
  if (length(q) != 1L || is.na(q) || q < 1L || q >= g) {
    stop("`n_factors` must be an integer in [1, ncol(`x`) - 1].", call. = FALSE)
  }
  if (structure != "fixed_loadings") {
    q_max <- max_latent_dimension(
      g,
      residual = if (structure == "isotropic") "isotropic" else "diagonal",
      n_cells = n
    )
    if (q > q_max) {
      stop(
        sprintf(
          paste0(
            "`n_factors` = %d exceeds the largest identifiable dimension %d ",
            "(G = %d genes, %s residual, %d cells: see max_latent_dimension())."
          ),
          q,
          q_max,
          g,
          if (structure == "isotropic") "isotropic" else "diagonal",
          n
        ),
        call. = FALSE
      )
    }
  }
  max_iter <- as.integer(max_iter)
  if (is.na(max_iter) || max_iter < 1L || !is.numeric(tol) || tol <= 0) {
    stop("`max_iter` must be >= 1 and `tol` must be positive.", call. = FALSE)
  }

  centred <- sweep(x, 2L, colMeans(x), check.margin = FALSE)
  s <- crossprod(centred) / n
  s_diag <- diag(s)
  psi_floor <- 1e-6 * mean(s_diag)
  if (!is.finite(psi_floor) || psi_floor <= 0) {
    stop("`x` has no variation.", call. = FALSE)
  }

  # PPCA start (or supplied loadings with unique variances of the residual).
  eg <- eigen(s, symmetric = TRUE)
  noise <- max(mean(eg$values[-seq_len(q)]), psi_floor)
  if (structure == "fixed_loadings") {
    b <- loadings
    psi <- pmax(s_diag - rowSums(b^2), psi_floor)
  } else {
    b <- sweep(
      eg$vectors[, seq_len(q), drop = FALSE],
      2L,
      sqrt(pmax(eg$values[seq_len(q)] - noise, 1e-8 * noise)),
      "*",
      check.margin = FALSE
    )
    psi <- if (structure == "isotropic") {
      rep(noise, g)
    } else {
      pmax(s_diag - rowSums(b^2), psi_floor)
    }
  }

  woodbury <- function(b, psi) {
    bp <- b / psi
    m <- diag(q) + crossprod(b, bp)
    r <- chol((m + t(m)) / 2)
    list(
      bp = bp,
      minv = chol2inv(r),
      log_det = sum(log(psi)) + 2 * sum(log(diag(r)))
    )
  }
  loglik_at <- function(w, psi) {
    trace_inv_s <- sum(s_diag / psi) - sum(w$minv * crossprod(w$bp, s %*% w$bp))
    -0.5 * n * (g * log(2 * pi) + w$log_det + trace_inv_s)
  }

  trace <- numeric(0)
  converged <- FALSE
  for (it in seq_len(max_iter)) {
    w <- woodbury(b, psi)
    ll <- loglik_at(w, psi)
    trace <- c(trace, ll)
    if (it > 1L && abs(ll - trace[it - 1L]) <= tol * (abs(ll) + 1)) {
      converged <- TRUE
      break
    }
    beta <- t(w$bp %*% w$minv)
    s_beta_t <- s %*% t(beta)
    e_zz <- diag(q) - beta %*% b + beta %*% s_beta_t
    if (structure == "fixed_loadings") {
      resid <- diag(s) - 2 * rowSums(b * s_beta_t) + rowSums((b %*% e_zz) * b)
      psi <- pmax(resid, psi_floor)
    } else {
      b <- s_beta_t %*% solve((e_zz + t(e_zz)) / 2)
      resid <- s_diag - rowSums(b * s_beta_t)
      psi <- if (structure == "isotropic") {
        rep(max(mean(resid), psi_floor), g)
      } else {
        pmax(resid, psi_floor)
      }
    }
  }
  if (!converged) {
    trace <- c(trace, loglik_at(woodbury(b, psi), psi))
  }
  sigma <- tcrossprod(b) + diag(psi, g)
  sigma <- (sigma + t(sigma)) / 2
  dimnames(sigma) <- list(colnames(x), colnames(x))
  dimnames(b) <- list(colnames(x), NULL)
  names(psi) <- colnames(x)
  list(
    sigma = sigma,
    loadings = b,
    uniquenesses = psi,
    loglik = trace[[length(trace)]],
    loglik_trace = trace,
    iterations = it,
    converged = converged
  )
}

# ==========================================================================
# Covariance error ----
# ==========================================================================

#' Error of a covariance estimate against a known truth
#'
#' @description
#' Summaries used in simulations where \eqn{\Sigma} is known:
#' \describe{
#'   \item{`frobenius`}{relative error
#'     \eqn{\lVert\hat\Sigma-\Sigma\rVert_F/\lVert\Sigma\rVert_F};}
#'   \item{`logdet`}{\eqn{\log\det\hat\Sigma-\log\det\Sigma};}
#'   \item{`condition`}{condition number of \eqn{\hat\Sigma};}
#'   \item{`principal_angle`}{only when `n_factors` is given: largest
#'     principal angle, in degrees, between the leading `n_factors`
#'     eigenvectors of \eqn{\hat\Sigma} and of \eqn{\Sigma}
#'     ([principal_angles()]).}
#' }
#' `logdet` is `NA` when either matrix is not positive definite. No loss
#' that needs \eqn{\hat\Sigma^{-1}} or \eqn{\Sigma^{-1}\hat\Sigma} (such as
#' Stein's loss) is returned: estimates from fewer cells than genes are
#' singular, and the relative Frobenius error stays defined for them.
#'
#' @param sigma_hat Estimated covariance (\eqn{G\times G}).
#' @param sigma_true True covariance (\eqn{G\times G}, positive definite).
#' @param n_factors Optional subspace dimension for `principal_angle`.
#'
#' @return A named numeric vector.
#'
#' @examples
#' sigma <- diag(4) + 0.3
#' covariance_error(sigma, sigma, n_factors = 1)
#' @export
#' @seealso [estimate_covariance_shrinkage()], [estimate_covariance_factor()],
#'   [principal_angles()]
covariance_error <- function(sigma_hat, sigma_true, n_factors = NULL) {
  sigma_hat <- as.matrix(sigma_hat)
  sigma_true <- as.matrix(sigma_true)
  g <- nrow(sigma_true)
  if (
    !is.numeric(sigma_hat) ||
      !is.numeric(sigma_true) ||
      !identical(dim(sigma_hat), dim(sigma_true)) ||
      ncol(sigma_true) != g
  ) {
    stop(
      "`sigma_hat` and `sigma_true` must be square matrices of one size.",
      call. = FALSE
    )
  }
  if (
    !is.null(n_factors) &&
      (length(n_factors) != 1L || n_factors < 1 || n_factors > g)
  ) {
    stop("`n_factors` must be NULL or an integer in [1, G].", call. = FALSE)
  }
  sigma_hat <- (sigma_hat + t(sigma_hat)) / 2
  sigma_true <- (sigma_true + t(sigma_true)) / 2
  eg_hat <- eigen(sigma_hat, symmetric = TRUE)
  eg_true <- eigen(sigma_true, symmetric = TRUE)
  spd <- min(eg_hat$values) > 0 && min(eg_true$values) > 0
  logdet <- if (spd) {
    sum(log(eg_hat$values)) - sum(log(eg_true$values))
  } else {
    NA_real_
  }
  out <- c(
    frobenius = sqrt(sum((sigma_hat - sigma_true)^2) / sum(sigma_true^2)),
    logdet = logdet,
    condition = if (min(eg_hat$values) > 0) {
      max(eg_hat$values) / min(eg_hat$values)
    } else {
      Inf
    }
  )
  if (!is.null(n_factors)) {
    idx <- seq_len(n_factors)
    out[["principal_angle"]] <- max(principal_angles(
      eg_hat$vectors[, idx, drop = FALSE],
      eg_true$vectors[, idx, drop = FALSE],
      degrees = TRUE
    ))
  }
  out
}

# ==========================================================================
# Identifiability bounds ----
# ==========================================================================

#' Largest identifiable number of latent factors
#'
#' @description
#' A factor model \eqn{\Sigma=BB^\top+\Psi} with \eqn{d} factors has, after
#' removing the \eqn{d(d-1)/2} rotations of \eqn{B}, \eqn{Gd-d(d-1)/2}
#' loading parameters plus \eqn{G} uniquenesses (diagonal \eqn{\Psi}) or one
#' (isotropic \eqn{\Psi=\sigma^2I}). It cannot have more free parameters
#' than an unrestricted covariance, \eqn{G(G+1)/2}:
#' \describe{
#'   \item{`"diagonal"`}{\eqn{(G-d)^2\ge G+d}, the Ledermann bound,
#'     \eqn{d\le\lfloor(2G+1-\sqrt{8G+1})/2\rfloor} (3 for \eqn{G=6});}
#'   \item{`"isotropic"`}{\eqn{d\le G-1} (probabilistic PCA).}
#' }
#' With `n_cells` given, the rank of the sample scatter adds
#' \eqn{d\le n-1}: directions beyond it are not seen in the data.
#'
#' @param n_genes Number of genes \eqn{G}.
#' @param residual `"diagonal"` or `"isotropic"`.
#' @param n_cells Optional number of cells \eqn{n}.
#' @return The largest admissible \eqn{d} (an integer, possibly 0).
#' @examples
#' max_latent_dimension(6)
#' max_latent_dimension(20, "isotropic", n_cells = 10)
#' @export
#' @seealso [estimate_covariance_factor()], [generate_factor_covariances()]
max_latent_dimension <- function(
  n_genes,
  residual = c("diagonal", "isotropic"),
  n_cells = NULL
) {
  residual <- match.arg(residual)
  g <- as.integer(n_genes)
  if (length(g) != 1L || is.na(g) || g < 1L) {
    stop("`n_genes` must be a positive integer.", call. = FALSE)
  }
  d <- if (residual == "diagonal") {
    floor((2 * g + 1 - sqrt(8 * g + 1)) / 2 + 1e-12)
  } else {
    g - 1L
  }
  if (!is.null(n_cells)) {
    d <- min(d, as.integer(n_cells) - 1L)
  }
  as.integer(max(d, 0L))
}

.mclust_families <- c(
  "EII",
  "VII",
  "EEI",
  "VEI",
  "EVI",
  "VVI",
  "EEE",
  "VEE",
  "EVE",
  "VVE",
  "EEV",
  "VEV",
  "EVV",
  "VVV"
)

#' Free parameters and minimum cells of a Celeux-Govaert family
#'
#' @description
#' For the parsimonious families \eqn{\Sigma_j=\lambda_jD_jA_jD_j^\top}
#' of Celeux and Govaert (1995) fitted with **known** cell-type labels (the
#' classification approach, EDDA), returns the number of free covariance
#' parameters (Table 1 of the paper, \eqn{\beta=G(G+1)/2}, \eqn{K=J}) and
#' the condition under which the maximum-likelihood estimate exists:
#' \describe{
#'   \item{`"pooled"`}{EEE: one covariance, estimated from the pooled
#'     scatter, \eqn{\sum_j(C_j-1)\ge G};}
#'   \item{`"per_type"`}{VEE, EVE, VVE, EEV, VEV, EVV, VVV: the M-step of
#'     `mclust` works with each type's scatter matrix and fails
#'     ("cannot compute M-step") when one is singular, so
#'     \eqn{C_j\ge G+1}. For VEE the likelihood itself only needs the
#'     pooled rank; the condition is that of the `mclust` algorithm;}
#'   \item{`"diagonal"`}{spherical and diagonal families: \eqn{C_j\ge2}.}
#' }
#' Mixing proportions are not covariance parameters and are not counted.
#'
#' @param family A `mclust` model name (`"EII"`, ..., `"VVV"`).
#' @param n_genes,n_celltypes \eqn{G} and \eqn{J}.
#' @param n_cells Optional cells per type (length 1 or \eqn{J}); when
#'   given, `feasible` says whether the condition holds.
#' @return A list with `parameters`, `condition`, `min_cells` (per type,
#'   for a balanced panel) and `feasible` (`NA` without `n_cells`).
#' @references Celeux G, Govaert G (1995). Gaussian parsimonious
#'   clustering models. *Pattern Recognition* 28, 781-793.
#' @examples
#' family_minimum_cells("EEV", n_genes = 20, n_celltypes = 3)
#' family_minimum_cells("EEE", 50, 3, n_cells = 10)$feasible
#' @export
#' @seealso [estimate_covariance_family()], [max_latent_dimension()]
family_minimum_cells <- function(family, n_genes, n_celltypes, n_cells = NULL) {
  family <- match.arg(family, .mclust_families)
  d <- as.integer(n_genes)
  k <- as.integer(n_celltypes)
  beta <- d * (d + 1) / 2
  parameters <- switch(
    family,
    EII = 1,
    VII = k,
    EEI = d,
    VEI = d + k - 1,
    EVI = k * d - k + 1,
    VVI = k * d,
    EEE = beta,
    VEE = beta + k - 1,
    EVE = beta + (k - 1) * (d - 1),
    VVE = beta + (k - 1) * d,
    EEV = k * beta - (k - 1) * d,
    VEV = k * beta - (k - 1) * (d - 1),
    EVV = k * beta - (k - 1),
    VVV = k * beta
  )
  condition <- if (identical(family, "EEE")) {
    "pooled"
  } else if (substr(family, 3L, 3L) == "I") {
    "diagonal"
  } else {
    "per_type"
  }
  min_cells <- switch(
    condition,
    pooled = ceiling(d / k) + 1L,
    per_type = d + 1L,
    diagonal = 2L
  )
  feasible <- NA
  if (!is.null(n_cells)) {
    n_cells <- rep_len(as.integer(n_cells), k)
    feasible <- switch(
      condition,
      pooled = sum(n_cells - 1L) >= d,
      per_type = all(n_cells >= d + 1L),
      diagonal = all(n_cells >= 2L)
    )
  }
  list(
    parameters = as.integer(parameters),
    condition = condition,
    min_cells = as.integer(min_cells),
    feasible = feasible
  )
}

#' Covariance estimate under a known covariance family
#'
#' @description
#' Fits the cell-type covariances with the cell-type labels known (a
#' supervised fit, not clustering):
#'
#' * a `mclust` model name (`"EII"`, `"VII"`, ..., `"VVV"`): one Gaussian
#'   per type under that Celeux-Govaert family, the EDDA classifier of
#'   Bensmail and Celeux (1996): the `mclust` M-step with the known labels,
#'   which gives the covariances of
#'   `mclust::MclustDA(modelType = "EDDA", G = 1)` (that function itself
#'   refuses any type with \eqn{C_j\le G}, even for pooled families). When
#'   [family_minimum_cells()] says the estimate does not exist for these
#'   panel sizes, `mclust` is not called.
#' * `"best"`: the same, with the family chosen by BIC,
#'   \eqn{2\ell-(JG+\nu)\log n} with \eqn{\nu} free covariance
#'   parameters, among the families whose estimate exists (the model
#'   selection of `MclustDA`).
#' * `"block"`: within each type, the correlations are averaged inside each
#'   gene module (`blocks`, a genes x types matrix of module labels) and
#'   set to zero between modules; the variances are the sample variances.
#' * `"factor"`: Gaussian factor analysis with an isotropic residual at
#'   `n_factors` factors, per type ([estimate_covariance_factor()]).
#'
#' @param x List of cells x genes matrices, one per cell type.
#' @param family A `mclust` model name, `"best"`, `"block"` or `"factor"`.
#' @param n_factors Number of factors for `"factor"`.
#' @param blocks Genes x types matrix of module labels for `"block"`.
#' @return A genes x genes x types array, or `NULL` when the estimate does
#'   not exist ([family_minimum_cells()] tells which case), the fit fails
#'   or an estimate is not positive definite. With a `mclust` family or
#'   `"best"`, the attribute `"family"` names the fitted family.
#' @references Bensmail H, Celeux G (1996). Regularized Gaussian
#'   discriminant analysis through eigenvalue decomposition. *Journal of
#'   the American Statistical Association* 91, 1743-1748.
#' @examples
#' set.seed(1)
#' x <- lapply(1:3, function(j) matrix(rnorm(40 * 6), 40))
#' if (requireNamespace("mclust", quietly = TRUE)) {
#'   dim(estimate_covariance_family(x, "EEE"))
#' }
#' dim(estimate_covariance_family(x, "factor", n_factors = 1))
#' @export
#' @seealso [family_minimum_cells()], [estimate_covariance_shrinkage()],
#'   [estimate_covariance_factor()], [generate_gpcm_covariances()],
#'   [generate_block_covariance()]
estimate_covariance_family <- function(
  x,
  family = c(.mclust_families, "best", "block", "factor"),
  n_factors = NULL,
  blocks = NULL
) {
  family <- match.arg(family)
  if (!is.list(x) || length(x) < 1L) {
    stop("`x` must be a list of cells x genes matrices.", call. = FALSE)
  }
  x <- lapply(x, as.matrix)
  n_genes <- ncol(x[[1L]])
  n_cells <- vapply(x, nrow, 1L)
  chosen <- NULL
  sigma <- if (family %in% c(.mclust_families, "best")) {
    .check_suggested_package("mclust", "estimate_covariance_family")
    candidates <- if (family == "best") .mclust_families else family
    ok <- vapply(
      candidates,
      function(m) {
        family_minimum_cells(m, n_genes, length(x), n_cells)$feasible
      },
      TRUE
    )
    if (!any(ok)) {
      return(NULL)
    }
    data <- do.call(rbind, x)
    # mclust's iterative M-steps (VEE, VVE, ...) return non-finite
    # covariances when the variances are large (about 1000 per gene at
    # G = 100): fit on data scaled to unit mean within-type variance, then
    # scale the covariances back. Every family is scale-equivariant.
    rescale <- sqrt(mean(vapply(
      x,
      function(m) {
        mean(apply(m, 2L, stats::var))
      },
      1
    )))
    if (!is.finite(rescale) || rescale <= 0) {
      rescale <- 1
    }
    labels <- rep(seq_along(x), n_cells)
    z <- outer(labels, seq_along(x), "==") * 1
    # The EDDA M-step with the known labels (identical to
    # MclustDA(modelType = "EDDA", G = 1)); MclustDA() itself refuses any
    # type with C_j <= G, even when the pooled estimate exists.
    # mclust::mstep() looks the model function up in its caller: call the
    # family's M-step directly.
    fits <- lapply(candidates[ok], function(m) {
      fit <- tryCatch(
        suppressWarnings(
          getExportedValue("mclust", paste0("mstep", m))(
            data = data / rescale,
            z = z
          )
        ),
        error = function(e) NULL
      )
      s <- fit$parameters$variance$sigma
      if (is.null(s) || any(!is.finite(s))) {
        return(NULL)
      }
      s <- s * rescale^2
      ll <- sum(vapply(
        seq_along(x),
        function(j) {
          r <- tryCatch(chol(s[,, j]), error = function(e) NULL)
          if (is.null(r)) {
            return(-Inf)
          }
          centred <- sweep(x[[j]], 2L, fit$parameters$mean[, j] * rescale)
          w <- backsolve(r, t(centred), transpose = TRUE)
          -0.5 *
            (sum(w^2) +
              n_cells[[j]] * (2 * sum(log(diag(r))) + n_genes * log(2 * pi)))
        },
        1
      ))
      df <- length(x) *
        n_genes +
        family_minimum_cells(m, n_genes, length(x))$parameters
      list(sigma = s, model = m, bic = 2 * ll - df * log(nrow(data)))
    })
    fits <- Filter(function(f) !is.null(f) && is.finite(f$bic), fits)
    if (!length(fits)) {
      return(NULL)
    }
    best <- fits[[which.max(vapply(fits, `[[`, 1, "bic"))]]
    chosen <- best$model
    lapply(seq_along(x), function(j) best$sigma[,, j])
  } else if (family == "block") {
    if (is.null(blocks)) {
      stop("`blocks` is required for family = \"block\".", call. = FALSE)
    }
    lapply(seq_along(x), function(j) {
      s <- stats::cov(x[[j]])
      r <- stats::cov2cor(s)
      m <- as.matrix(blocks)[, j]
      r_hat <- matrix(0, n_genes, n_genes)
      off <- row(r) != col(r)
      for (b in unique(m)) {
        idx <- outer(m == b, m == b, "&") & off
        r_hat[idx] <- mean(r[idx])
      }
      diag(r_hat) <- 1
      r_hat * tcrossprod(sqrt(diag(s)))
    })
  } else {
    if (is.null(n_factors)) {
      stop("`n_factors` is required for family = \"factor\".", call. = FALSE)
    }
    lapply(x, function(xj) {
      tryCatch(
        estimate_covariance_factor(
          xj,
          n_factors = n_factors,
          structure = "isotropic"
        )$sigma,
        error = function(e) NULL
      )
    })
  }
  if (is.null(sigma) || any(vapply(sigma, is.null, TRUE))) {
    return(NULL)
  }
  out <- array(unlist(sigma), c(n_genes, n_genes, length(x)))
  pd <- vapply(
    seq_along(x),
    function(j) {
      s <- out[,, j]
      !anyNA(s) &&
        min(eigen(s, symmetric = TRUE, only.values = TRUE)$values) > 0
    },
    TRUE
  )
  if (!all(pd)) {
    return(NULL)
  }
  if (!is.null(chosen)) {
    attr(out, "family") <- chosen
  }
  out
}
