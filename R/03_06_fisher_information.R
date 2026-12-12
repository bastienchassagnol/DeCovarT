# Expected Fisher information of the composition under the two covariance
# laws: the population law V(p) = sum_j p_j^2 Sigma_j and the single-cell
# law V(p) = S_W(p) / n = sum_j p_j Sigma_W,j / n (per-cell bulk y / c at
# plug-in scales). Both split into a mean (Mahalanobis) part and a
# covariance part; vignettes 02-3 (#sec-fisher-bridge) and 04-3.

#' Mean and covariance blocks of the single-cell expected information
#'
#' Per-cell bulk \eqn{\boldsymbol z=\boldsymbol y/c\sim
#' N(\tilde{\boldsymbol\mu}\boldsymbol p,\boldsymbol S_W(\boldsymbol p)/n)}:
#' `mean` is \eqn{n\tilde{\boldsymbol\mu}^{\top}\boldsymbol W
#' \tilde{\boldsymbol\mu}} and `cov` is
#' \eqn{\tfrac12\mathrm{Tr}(\boldsymbol W\boldsymbol\Sigma_{W,j}\boldsymbol W
#' \boldsymbol\Sigma_{W,k})}, with \eqn{\boldsymbol W=\boldsymbol
#' S_W(\boldsymbol p)^{-1}}; \eqn{n} cancels from `cov`.
#'
#' @noRd
.information_blocks_single_cell <- function(
  p,
  mean_signature_matrix,
  Sigma,
  n_cells = 1
) {
  w <- .mixture_factorisation(as.numeric(p), Sigma)$inverse
  n_celltypes <- length(p)
  w_sigma <- lapply(seq_len(n_celltypes), function(j) w %*% Sigma[,, j])
  trace_products <- matrix(0, n_celltypes, n_celltypes)
  for (j in seq_len(n_celltypes)) {
    for (k in j:n_celltypes) {
      trace_products[j, k] <- sum(w_sigma[[j]] * t(w_sigma[[k]]))
      trace_products[k, j] <- trace_products[j, k]
    }
  }
  list(
    precision = w,
    traces = vapply(w_sigma, function(a) sum(diag(a)), numeric(1)),
    mean = n_cells *
      unname(crossprod(mean_signature_matrix, w %*% mean_signature_matrix)),
    cov = trace_products / 2
  )
}

#' Expected information of the composition under the single-cell law
#'
#' @description
#' Expected Fisher information of the cell fractions
#' \eqn{\boldsymbol p} for one bulk of the single-cell mixture,
#' \eqn{\boldsymbol y\sim N(c\tilde{\boldsymbol\mu}\boldsymbol p,
#' \phi\boldsymbol S_W(\boldsymbol p))}, with
#' \eqn{c^2/\phi=n}:
#' \deqn{I_{jk}=n\,\tilde{\boldsymbol\mu}_{\cdot j}^{\top}\boldsymbol
#' S_W^{-1}\tilde{\boldsymbol\mu}_{\cdot k}+\tfrac12\mathrm{Tr}(\boldsymbol
#' S_W^{-1}\boldsymbol\Sigma_{W,j}\boldsymbol S_W^{-1}\boldsymbol
#' \Sigma_{W,k}).}
#' The mean part grows with the number of cells \eqn{n}; the covariance
#' part does not depend on it. With `nuisance = "free"`, the two scales
#' \eqn{c} and \eqn{\phi} are estimated with \eqn{\boldsymbol p} and the
#' result is the Schur complement
#' \eqn{I_{pp}-I_{p\eta}I_{\eta\eta}^{-1}I_{\eta p}} (efficient
#' information), which does not depend on the capture ratio.
#'
#' This is the single-cell counterpart of [expected_fisher_population()],
#' whose covariance is quadratic in \eqn{\boldsymbol p}. [fisher_split()]
#' returns the two parts, their projection on the simplex and the share
#' carried by the covariance.
#'
#' @param p Composition (length \eqn{J}, on the simplex).
#' @param mean_signature_matrix Per-cell means \eqn{\tilde{\boldsymbol\mu}}
#'   (\eqn{G\times J}).
#' @param Sigma Per-cell covariances \eqn{\boldsymbol\Sigma_{W,j}}
#'   (\eqn{G\times G\times J}).
#' @param n_cells Number of cells \eqn{n=c^2/\phi} of the bulk.
#' @param nuisance `"fixed"` (scales known, plug-in) or `"free"` (scales
#'   estimated; efficient information).
#' @return A \eqn{J\times J} information matrix.
#' @examples
#' mu <- cbind(c(20, 22), c(22, 20))
#' sigma <- array(c(1, 0.5, 0.5, 1, 1, -0.5, -0.5, 1), c(2, 2, 2))
#' expected_fisher_single_cell(c(0.5, 0.5), mu, sigma, n_cells = 1000)
#' @export
#' @seealso [fisher_split()], [expected_fisher_population()],
#'   [expected_vcov_single_cell()]
expected_fisher_single_cell <- function(
  p,
  mean_signature_matrix,
  Sigma,
  n_cells = 1,
  nuisance = c("fixed", "free")
) {
  nuisance <- match.arg(nuisance)
  .check_fisher_inputs(p, mean_signature_matrix, Sigma, n_cells)
  blocks <- .information_blocks_single_cell(
    p,
    mean_signature_matrix,
    Sigma,
    n_cells
  )
  info <- blocks$mean + blocks$cov
  if (identical(nuisance, "fixed")) {
    return(info)
  }
  .efficient_single_cell(info, blocks, p, mean_signature_matrix, n_cells)
}

# Schur complement removing (c, phi). Written at a = 1 (c = phi = n); the
# result does not depend on the capture ratio.
#' @noRd
.efficient_single_cell <- function(
  info,
  blocks,
  p,
  mean_signature_matrix,
  n_cells
) {
  w <- blocks$precision
  m <- drop(mean_signature_matrix %*% p)
  c_scale <- n_cells
  phi <- n_cells
  n_genes <- nrow(mean_signature_matrix)
  i_pc <- c_scale * drop(crossprod(mean_signature_matrix, w %*% m)) / phi
  i_pphi <- blocks$traces / (2 * phi)
  i_cc <- sum(m * drop(w %*% m)) / phi
  i_phiphi <- n_genes / (2 * phi^2)
  info - tcrossprod(i_pc) / i_cc - tcrossprod(i_pphi) / i_phiphi
}

#' @noRd
.check_fisher_inputs <- function(p, mean_signature_matrix, Sigma, n_cells) {
  p <- as.numeric(p)
  if (any(!is.finite(p)) || any(p < 0) || abs(sum(p) - 1) > 1e-6) {
    stop("`p` must be a composition summing to 1.", call. = FALSE)
  }
  if (ncol(mean_signature_matrix) != length(p)) {
    stop("`p` needs one entry per column of the mean.", call. = FALSE)
  }
  if (
    length(dim(Sigma)) != 3L ||
      dim(Sigma)[[3L]] != length(p) ||
      dim(Sigma)[[1L]] != nrow(mean_signature_matrix)
  ) {
    stop("`Sigma` must be a G x G x J array.", call. = FALSE)
  }
  if (length(n_cells) != 1L || !is.finite(n_cells) || n_cells <= 0) {
    stop("`n_cells` must be one positive number.", call. = FALSE)
  }
  invisible(TRUE)
}

#' Mean and covariance parts of the expected information
#'
#' @description
#' Splits the expected Fisher information of the composition into its
#' mean (Mahalanobis) part and its covariance part, under the population
#' law \eqn{\boldsymbol V(\boldsymbol p)=\sum_jp_j^2\boldsymbol\Sigma_j}
#' or the single-cell law
#' \eqn{\boldsymbol V(\boldsymbol p)=\boldsymbol S_W(\boldsymbol p)/n}.
#' Both parts are projected on the tangent space of the simplex,
#' \eqn{\mathbf I_T=\mathbf V^{\top}\mathbf I\mathbf V} with the Helmert
#' basis \eqn{\mathbf V} ([helmert_basis()]), where the information is
#' invariant to the choice of contrast basis. The covariance share is
#' \eqn{f_{\mathrm{cov}}=\mathrm{tr}\,\mathbf I_T^{\mathrm{cov}}/
#' \mathrm{tr}\,\mathbf I_T}, and along a contrast \eqn{\boldsymbol d}
#' (\eqn{\mathbf 1^{\top}\boldsymbol d=0}),
#' \eqn{f_{\mathrm{cov}}(\boldsymbol d)=\boldsymbol d^{\top}\mathbf
#' I^{\mathrm{cov}}\boldsymbol d/\boldsymbol d^{\top}\mathbf I\boldsymbol d}.
#'
#' @inheritParams expected_fisher_single_cell
#' @param Sigma Covariances (\eqn{G\times G\times J}): purified-profile
#'   \eqn{\boldsymbol\Sigma_j} for the population law, per-cell
#'   \eqn{\boldsymbol\Sigma_{W,j}} for the single-cell law.
#' @param law `"population"` or `"single_cell"`.
#' @param n_cells Number of cells \eqn{n} (single-cell law only).
#' @param direction Optional contrast \eqn{\boldsymbol d} (length
#'   \eqn{J}, summing to zero).
#' @param basis Optional orthonormal contrast basis (\eqn{J\times(J-1)},
#'   columns summing to zero), for instance the balances of a sequential
#'   binary partition. `NULL` uses [helmert_basis()]. Traces, hence
#'   `f_cov`, do not depend on this choice; the entries of `tangent` do.
#' @return A list with the \eqn{J\times J} blocks `mean`, `cov`, `total`;
#'   `tangent`, the same three blocks projected on the simplex; `f_cov`;
#'   `f_cov_direction` and `direction_information` (mean, cov, total)
#'   when `direction` is given; and `efficient` (tangent, scales
#'   estimated) for the single-cell law.
#' @examples
#' mu <- cbind(c(20, 22), c(22, 20))
#' r <- array(c(1, 0, 0, 1, 1, 0, 0, 1), c(2, 2, 2))
#' # Equal covariances: no covariance information under the single-cell
#' # law, some under the population law away from p = 1/2.
#' fisher_split(c(0.85, 0.15), mu, r, law = "single_cell")$f_cov
#' fisher_split(c(0.85, 0.15), mu, r, law = "population")$f_cov
#' @export
#' @seealso [expected_fisher_single_cell()], [expected_fisher_population()],
#'   [describe_simulation_scenario()]
fisher_split <- function(
  p,
  mean_signature_matrix,
  Sigma,
  law = c("population", "single_cell"),
  n_cells = 1,
  direction = NULL,
  basis = NULL
) {
  law <- match.arg(law)
  .check_fisher_inputs(p, mean_signature_matrix, Sigma, n_cells)
  blocks <- if (identical(law, "population")) {
    .information_blocks_population(p, mean_signature_matrix, Sigma)
  } else {
    .information_blocks_single_cell(p, mean_signature_matrix, Sigma, n_cells)
  }
  total <- blocks$mean + blocks$cov
  v <- if (is.null(basis)) helmert_basis(length(p)) else as.matrix(basis)
  if (
    !identical(dim(v), c(length(p), length(p) - 1L)) ||
      max(abs(crossprod(v) - diag(ncol(v)))) > 1e-8 ||
      max(abs(colSums(v))) > 1e-8
  ) {
    stop(
      "`basis` must be an orthonormal J x (J - 1) matrix, zero column sums.",
      call. = FALSE
    )
  }
  project <- function(x) crossprod(v, x %*% v)
  tangent <- list(
    mean = project(blocks$mean),
    cov = project(blocks$cov),
    total = project(total)
  )
  tr_total <- sum(diag(tangent$total))
  out <- list(
    law = law,
    mean = blocks$mean,
    cov = blocks$cov,
    total = total,
    tangent = tangent,
    f_cov = if (tr_total > 0) sum(diag(tangent$cov)) / tr_total else NA_real_
  )
  if (!is.null(direction)) {
    d <- as.numeric(direction)
    if (length(d) != length(p) || abs(sum(d)) > 1e-8) {
      stop(
        "`direction` must have one entry per type and sum to zero.",
        call. = FALSE
      )
    }
    parts <- c(
      mean = sum(d * drop(blocks$mean %*% d)),
      cov = sum(d * drop(blocks$cov %*% d))
    )
    parts[["total"]] <- parts[["mean"]] + parts[["cov"]]
    out$direction_information <- parts
    out$f_cov_direction <- parts[["cov"]] / parts[["total"]]
  }
  if (identical(law, "single_cell")) {
    out$efficient <- project(.efficient_single_cell(
      total,
      blocks,
      p,
      mean_signature_matrix,
      n_cells
    ))
  }
  out
}
