############################################################################
############################################################################
###                                                                      ###
###                    First generation deconvolution algorithms         ###
###                                                                      ###
############################################################################
############################################################################

#' @describeIn deconvolute_ratios_Marquardt_Levenberg Linear baseline
#'   \eqn{\hat{\boldsymbol{y}}=\boldsymbol{\mu}\hat{\boldsymbol{p}}} via nu-SVR
#'   (CIBERSORT-style); no covariance prior is used. As in CIBERSORT
#'   \insertCite{newmanRobustEnumerationCell2015}{DeCovarT}, the signature is
#'   standardised by its global mean and standard deviation and the bulk by
#'   its own before the fit.
#' @export
deconvolute_ratios_cibersort <- function(y, mean_signature_matrix) {
  .check_suggested_package("e1071", "deconvolute_ratios_cibersort")
  # CIBERSORT's standardisation; without it a baseline shared by every type
  # goes to the SVR intercept and the regularisation shrinks the weights.
  mean_signature_matrix <- as.matrix(mean_signature_matrix)
  mean_signature_matrix <- (mean_signature_matrix -
    mean(mean_signature_matrix)) /
    stats::sd(as.vector(mean_signature_matrix))
  y <- as.numeric(y)
  y <- (y - mean(y)) / stats::sd(y)
  # nu grid as in CIBERSORT; skip tuning when too few genes for hold-out
  range_nu <- seq(0.2, 0.8, 0.3)
  n_obs <- nrow(mean_signature_matrix)
  model <- NULL
  if (n_obs >= 4L) {
    model <- tryCatch(
      e1071::best.svm(
        mean_signature_matrix,
        y,
        type = "nu-regression",
        kernel = "linear",
        scale = FALSE,
        nu = range_nu,
        tunecontrol = e1071::tune.control(sampling = "fix", fix = 0.75)
      ),
      error = function(e) NULL
    )
  }
  if (is.null(model)) {
    model <- e1071::svm(
      mean_signature_matrix,
      y = y,
      type = "nu-regression",
      kernel = "linear",
      scale = FALSE,
      nu = 0.5
    )
  }

  estimated_p <- as.numeric(t(model$coefs) %*% model$SV)
  estimated_p[estimated_p < 0] <- 0
  estimated_p <- repair_simplex(estimated_p)
  names(estimated_p) <- colnames(mean_signature_matrix)
  estimated_p
}

#' @importFrom Rdpack reprompt
#' @describeIn deconvolute_ratios_Marquardt_Levenberg Robust linear model
#'   \eqn{\boldsymbol{y}\approx\boldsymbol{\mu}\boldsymbol{p}}
#'   ([MASS::rlm()]), as in
#'   \insertCite{monacoRNASeqSignaturesNormalized2019;textual}{DeCovarT}.
#' @export
deconvolute_ratios_rlm <- function(y, mean_signature_matrix) {
  estimated_p <- MASS::rlm(
    y ~ mean_signature_matrix + 0,
    method = "M"
  )$coefficients
  names(estimated_p) <- colnames(mean_signature_matrix)
  repair_simplex(estimated_p)
}

#' @describeIn deconvolute_ratios_Marquardt_Levenberg Non-negative least squares
#'   for \eqn{\boldsymbol{y}\approx\boldsymbol{\mu}\boldsymbol{p}}
#'   ([nnls::nnls()]), then simplex projection.
#' @export
deconvolute_ratios_nnls <- function(y, mean_signature_matrix) {
  .check_suggested_package("nnls", "deconvolute_ratios_nnls")
  estimated_p <- nnls::nnls(mean_signature_matrix, as.numeric(y))$x
  names(estimated_p) <- colnames(mean_signature_matrix)
  repair_simplex(estimated_p)
}

#' @describeIn deconvolute_ratios_Marquardt_Levenberg Ordinary least squares
#'   for \eqn{\boldsymbol{y}\approx\boldsymbol{\mu}\boldsymbol{p}} without
#'   any constraint, then renormalisation: negative coefficients are set to
#'   zero and the rest divided by their sum. All entries are `NA` when no
#'   coefficient is positive. This is the usual naive practice; unlike
#'   `deconvolute_ratios_deconrnaseq()`, the simplex is imposed after the fit.
#' @export
deconvolute_ratios_ols <- function(y, mean_signature_matrix) {
  mu <- as.matrix(mean_signature_matrix)
  estimated_p <- stats::lm.fit(mu, as.numeric(y))$coefficients
  estimated_p[!is.finite(estimated_p) | estimated_p < 0] <- 0
  total <- sum(estimated_p)
  estimated_p <- if (total > 0) {
    estimated_p / total
  } else {
    rep(NA_real_, ncol(mu))
  }
  names(estimated_p) <- colnames(mean_signature_matrix)
  estimated_p
}

#' @describeIn deconvolute_ratios_Marquardt_Levenberg Equality- and
#'   inequality-constrained least squares on the simplex
#'   ([limSolve::lsei()]), in the spirit of `deconRNASeq`. When the default
#'   solver of `lsei()` reports an error, which happens with many cell types of
#'   close profiles, its quadratic-programming solver is used (`type = 2`).
#' @references
#' \insertAllCited{}
#' @export
deconvolute_ratios_deconrnaseq <- function(y, mean_signature_matrix) {
  .check_suggested_package("limSolve", "deconvolute_ratios_deconrnaseq")
  n_celltypes <- ncol(mean_signature_matrix)
  solve_with <- function(type) {
    limSolve::lsei(
      A = mean_signature_matrix,
      B = as.numeric(y),
      E = rep(1, n_celltypes),
      F = 1,
      G = diag(nrow = n_celltypes),
      H = rep(0, n_celltypes),
      type = type,
      verbose = FALSE
    )
  }
  solution <- solve_with(1)
  if (isTRUE(solution$IsError)) {
    # The point returned with an error can lie outside the simplex.
    solution <- solve_with(2)
  }
  estimated_p <- solution$X
  names(estimated_p) <- colnames(mean_signature_matrix)
  repair_simplex(estimated_p)
}

#' Generalised and weighted least squares with a frozen covariance
#'
#' @description
#' Minimises \eqn{(\boldsymbol y-\boldsymbol\mu\boldsymbol p)^{\top}
#' \boldsymbol V^{-1}(\boldsymbol y-\boldsymbol\mu\boldsymbol p)} on the
#' simplex, with a covariance \eqn{\boldsymbol V} that does not depend on
#' \eqn{\boldsymbol p}. The problem is the constrained least squares of
#' [deconvolute_ratios_deconrnaseq()] on the whitened system
#' \eqn{\boldsymbol L^{-1}\boldsymbol y\approx\boldsymbol L^{-1}
#' \boldsymbol\mu\boldsymbol p}, with \eqn{\boldsymbol V=\boldsymbol L
#' \boldsymbol L^{\top}}. `deconvolute_ratios_gls()` uses the dense
#' \eqn{\boldsymbol V} (whitening of correlated genes);
#' `deconvolute_ratios_wls()` keeps its diagonal only (one weight per
#' gene). Neither uses the derivative of the covariance in
#' \eqn{\boldsymbol p}: the gap between these estimators and the
#' likelihood of DeCovarT, at the same \eqn{\boldsymbol V}, isolates the
#' information carried by \eqn{\partial\boldsymbol V/\partial p_j}.
#'
#' The frozen covariance is either supplied (`Sigma` a \eqn{G\times G}
#' matrix) or built from type covariances (`Sigma` a
#' \eqn{G\times G\times J} array) at a fixed composition `p_frozen`, under
#' the population law \eqn{\sum_jp_j^2\boldsymbol\Sigma_j} or the
#' single-cell law \eqn{\sum_jp_j\boldsymbol\Sigma_{W,j}}. The scale of
#' \eqn{\boldsymbol V} does not change the estimate.
#'
#' @param y Bulk profile (length \eqn{G}).
#' @param mean_signature_matrix Means \eqn{\boldsymbol\mu} (\eqn{G\times J}).
#' @param Sigma Frozen covariance (\eqn{G\times G}) or type covariances
#'   (\eqn{G\times G\times J}).
#' @param p_frozen Composition at which an array `Sigma` is frozen, for
#'   instance the barycentre or the true composition (oracle). Ignored
#'   when `Sigma` is a matrix.
#' @param law `"population"` or `"single_cell"`, for an array `Sigma`.
#' @return Named composition on the simplex.
#' @examples
#' mu <- cbind(c(20, 22, 5), c(22, 20, 6))
#' v <- diag(3) + 0.3
#' y <- drop(mu %*% c(0.7, 0.3)) + c(0.4, -0.2, 0.1)
#' deconvolute_ratios_gls(y, mu, v)
#' deconvolute_ratios_wls(y, mu, v)
#' @export
#' @seealso [deconvolute_ratios_deconrnaseq()], [fisher_split()]
deconvolute_ratios_gls <- function(
  y,
  mean_signature_matrix,
  Sigma,
  p_frozen = NULL,
  law = c("population", "single_cell")
) {
  v <- .frozen_covariance(Sigma, p_frozen, match.arg(law))
  .whitened_lsei(y, mean_signature_matrix, v)
}

#' @rdname deconvolute_ratios_gls
#' @export
deconvolute_ratios_wls <- function(
  y,
  mean_signature_matrix,
  Sigma,
  p_frozen = NULL,
  law = c("population", "single_cell")
) {
  v <- .frozen_covariance(Sigma, p_frozen, match.arg(law))
  .whitened_lsei(y, mean_signature_matrix, diag(diag(v), nrow(v)))
}

#' @noRd
.frozen_covariance <- function(Sigma, p_frozen, law) {
  if (length(dim(Sigma)) == 2L) {
    return(.symmetrise(Sigma))
  }
  if (length(dim(Sigma)) != 3L || is.null(p_frozen)) {
    stop(
      "`Sigma` must be a G x G matrix, or a G x G x J array with `p_frozen`.",
      call. = FALSE
    )
  }
  p_frozen <- as.numeric(p_frozen)
  if (length(p_frozen) != dim(Sigma)[[3L]]) {
    stop("`p_frozen` needs one entry per cell type.", call. = FALSE)
  }
  weights <- if (identical(law, "population")) p_frozen^2 else p_frozen
  .mixture_covariance(weights, Sigma)
}

#' @noRd
.whitened_lsei <- function(y, mean_signature_matrix, v) {
  root <- tryCatch(chol(v), error = function(e) NULL)
  if (is.null(root)) {
    stop("The frozen covariance is not positive definite.", call. = FALSE)
  }
  # V = R'R; whitening by R^{-T}.
  y_w <- backsolve(root, as.numeric(y), transpose = TRUE)
  mu_w <- backsolve(root, as.matrix(mean_signature_matrix), transpose = TRUE)
  colnames(mu_w) <- colnames(mean_signature_matrix)
  deconvolute_ratios_deconrnaseq(y_w, mu_w)
}
