# Covariance generators that set the geometry directly (vignette 04-3):
# Celeux-Govaert volume-shape-orientation families, gene modules, a
# size-like direction plus a low-rank biological subspace with prescribed
# principal angles, and the fixed-mean-information perturbation that
# targets a covariance share f_cov of the Fisher information.

#' @noRd
.random_orthonormal <- function(n_rows, n_cols, avoid = NULL) {
  x <- matrix(stats::rnorm(n_rows * n_cols), n_rows, n_cols)
  if (!is.null(avoid)) {
    q_avoid <- qr.Q(qr(avoid))
    x <- x - q_avoid %*% crossprod(q_avoid, x)
  }
  qr.Q(qr(x))[, seq_len(n_cols), drop = FALSE]
}

#' @noRd
.covariance_names <- function(sigma, n_genes, n_celltypes, gene_names) {
  if (is.null(gene_names)) {
    gene_names <- paste0("gene_", seq_len(n_genes))
  }
  dimnames(sigma) <- list(
    gene_names,
    gene_names,
    paste0("celltype_", seq_len(n_celltypes))
  )
  sigma
}

#' @noRd
.with_optional_seed <- function(seed, expr) {
  if (is.null(seed)) {
    return(expr)
  }
  withr::with_seed(seed, expr)
}

#' Principal angles between two subspaces
#'
#' @description
#' Angles \eqn{0\le\theta_1\le\dots\le\theta_d\le\pi/2} between the column
#' spaces of `u1` and `u2`, from the singular values of
#' \eqn{\mathbf Q_1^{\top}\mathbf Q_2}, with \eqn{\mathbf Q_k} orthonormal
#' bases (Bjorck and Golub, 1973).
#'
#' @param u1,u2 Matrices with the same number of rows.
#' @param degrees Return degrees (`TRUE`) or radians.
#' @return Numeric vector of length \eqn{\min(\mathrm{rank})}.
#' @examples
#' u1 <- diag(4)[, 1:2]
#' u2 <- rotate_subspace(u1, angles = c(30, 60), seed = 1)
#' principal_angles(u1, u2)
#' @export
#' @seealso [rotate_subspace()], [generate_factor_covariances()]
principal_angles <- function(u1, u2, degrees = TRUE) {
  u1 <- as.matrix(u1)
  u2 <- as.matrix(u2)
  if (nrow(u1) != nrow(u2)) {
    stop("`u1` and `u2` need the same number of rows.", call. = FALSE)
  }
  q1 <- qr.Q(qr(u1))
  q2 <- qr.Q(qr(u2))
  cosines <- svd(crossprod(q1, q2), nu = 0L, nv = 0L)$d
  angles <- acos(pmin(pmax(cosines, 0), 1))
  if (degrees) angles * 180 / pi else angles
}

#' Rotate a subspace by prescribed principal angles
#'
#' @description
#' Returns an orthonormal basis \eqn{\mathbf U_2=\mathbf U_1\mathbf C+
#' \mathbf Q\mathbf S} with \eqn{\mathbf C=\mathrm{diag}(\cos\theta_k)},
#' \eqn{\mathbf S=\mathrm{diag}(\sin\theta_k)} and \eqn{\mathbf Q}
#' orthonormal and orthogonal to \eqn{\mathbf U_1} (and to `avoid`). The
#' principal angles between \eqn{\mathbf U_1} and \eqn{\mathbf U_2} are
#' then exactly `angles`, and any spectrum carried by the two bases is
#' unchanged.
#'
#' @param u Orthonormal basis \eqn{\mathbf U_1} (\eqn{G\times d}).
#' @param angles Principal angles, length \eqn{d} (or one value,
#'   recycled).
#' @param avoid Optional matrix whose columns \eqn{\mathbf Q} must also be
#'   orthogonal to (for instance the size directions).
#' @param degrees Whether `angles` are in degrees.
#' @param seed Optional seed for the draw of \eqn{\mathbf Q}.
#' @return Orthonormal \eqn{G\times d} matrix.
#' @examples
#' u1 <- diag(6)[, 1:2]
#' u2 <- rotate_subspace(u1, 45, seed = 2)
#' principal_angles(u1, u2)
#' @export
#' @seealso [principal_angles()]
rotate_subspace <- function(
  u,
  angles,
  avoid = NULL,
  degrees = TRUE,
  seed = NULL
) {
  u <- qr.Q(qr(as.matrix(u)))
  d <- ncol(u)
  angles <- rep_len(as.numeric(angles), d)
  if (degrees) {
    angles <- angles * pi / 180
  }
  if (any(angles < 0) || any(angles > pi / 2 + 1e-12)) {
    stop("Principal angles must lie in [0, 90] degrees.", call. = FALSE)
  }
  n_free <- nrow(u) - d - if (is.null(avoid)) 0L else qr(avoid)$rank
  if (n_free < d) {
    stop("Not enough dimensions left for the rotated subspace.", call. = FALSE)
  }
  q <- .with_optional_seed(
    seed,
    .random_orthonormal(nrow(u), d, cbind(u, avoid))
  )
  u %*% diag(cos(angles), d) + q %*% diag(sin(angles), d)
}

#' Covariance families of the volume-shape-orientation decomposition
#'
#' @description
#' Builds one \eqn{G\times G} covariance per cell type,
#' \eqn{\boldsymbol\Sigma_j=\lambda_j\mathbf D_j\mathbf A_j\mathbf D_j^{\top}},
#' with volume \eqn{\lambda_j=|\boldsymbol\Sigma_j|^{1/G}}, shape
#' \eqn{\mathbf A_j} diagonal with determinant one, and orientation
#' \eqn{\mathbf D_j} orthogonal (Celeux and Govaert, 1995).
#' The family name gives, in order, whether volume, shape and orientation
#' are Equal across types, Variable, or the Identity:
#'
#' - `"VII"`: \eqn{\lambda_j\mathbf I}, spherical, volumes vary;
#' - `"VEI"`: \eqn{\lambda_j\mathbf B}, diagonal, one shape, volumes vary;
#' - `"VVI"`: diagonal, volumes and shapes vary;
#' - `"EEE"`: one ellipsoid shared by every type;
#' - `"VEE"`: \eqn{\lambda_j\mathbf C}, one shape and orientation,
#'   volumes vary;
#' - `"EEV"`: same volume and shape, orientation varies;
#' - `"VVE"`: same orientation, volume and shape vary.
#'
#' VII, VEI and VEE are the varying-volume models that Celeux and Govaert
#' (1995) recommend in their conclusion.
#'
#' @param family One of `"VII"`, `"VEI"`, `"VVI"`, `"EEE"`, `"VEE"`,
#'   `"EEV"`, `"VVE"`.
#' @param n_genes,n_celltypes Dimensions \eqn{G} and \eqn{J}.
#' @param volumes Volumes \eqn{\lambda_j} (recycled to \eqn{J}); the
#'   first is used for every type when the volume is Equal.
#' @param shape_spread Standard deviation of the log eigenvalues of
#'   \eqn{\mathbf A_j} before they are normalised to a unit determinant.
#' @param gene_names Optional gene names.
#' @param seed Optional seed.
#' @return A list with `sigma` (\eqn{G\times G\times J}), `volume`
#'   (length \eqn{J}), `shape` (\eqn{G\times J}, the diagonal of each
#'   \eqn{\mathbf A_j}), `orientation` (list of \eqn{\mathbf D_j}) and
#'   `family`.
#' @examples
#' eev <- generate_gpcm_covariances("EEV", n_genes = 5, n_celltypes = 3, seed = 1)
#' apply(eev$sigma, 3, function(s) round(eigen(s)$values, 3))
#' @export
#' @seealso [generate_factor_covariances()], [generate_block_covariance()]
generate_gpcm_covariances <- function(
  family = c("VII", "VEI", "VVI", "EEE", "VEE", "EEV", "VVE"),
  n_genes,
  n_celltypes,
  volumes = seq(1, 2, length.out = n_celltypes),
  shape_spread = 0.5,
  gene_names = NULL,
  seed = NULL
) {
  family <- match.arg(family)
  n_genes <- as.integer(n_genes)
  n_celltypes <- as.integer(n_celltypes)
  volumes <- rep_len(as.numeric(volumes), n_celltypes)
  if (any(!is.finite(volumes)) || any(volumes <= 0)) {
    stop("`volumes` must be positive.", call. = FALSE)
  }
  draw_shape <- function() {
    a <- exp(stats::rnorm(n_genes, sd = shape_spread))
    sort(a / exp(mean(log(a))), decreasing = TRUE)
  }
  .with_optional_seed(seed, {
    letters3 <- strsplit(family, "")[[1L]]
    vol <- if (letters3[[1L]] == "E") {
      rep(volumes[[1L]], n_celltypes)
    } else {
      volumes
    }
    shapes <- switch(
      EXPR = letters3[[2L]],
      I = matrix(1, n_genes, n_celltypes),
      E = matrix(draw_shape(), n_genes, n_celltypes),
      V = vapply(
        seq_len(n_celltypes),
        function(j) draw_shape(),
        numeric(n_genes)
      )
    )
    shared_d <- .random_orthonormal(n_genes, n_genes)
    orientation <- lapply(seq_len(n_celltypes), function(j) {
      switch(
        EXPR = letters3[[3L]],
        I = diag(n_genes),
        E = shared_d,
        V = .random_orthonormal(n_genes, n_genes)
      )
    })
  })
  sigma <- array(0, c(n_genes, n_genes, n_celltypes))
  for (j in seq_len(n_celltypes)) {
    d <- orientation[[j]]
    sigma[,, j] <- .symmetrise(vol[[j]] * d %*% (shapes[, j] * t(d)))
  }
  list(
    sigma = .covariance_names(sigma, n_genes, n_celltypes, gene_names),
    volume = vol,
    shape = shapes,
    orientation = orientation,
    family = family
  )
}

#' Gene-module (block) covariances
#'
#' @description
#' Each cell type groups the genes into modules: genes of one module
#' share a correlation `within`, genes of different modules are
#' uncorrelated, and every gene has variance `variance`. The module
#' membership is drawn per cell type (a random permutation of the module
#' labels), so two types share the same block sizes and correlation but
#' couple different genes.
#'
#' @param n_genes,n_celltypes Dimensions \eqn{G} and \eqn{J}.
#' @param block_sizes Module sizes summing to \eqn{G}.
#' @param within Within-module correlation, in \eqn{(-1/(b-1),1)} for a
#'   block of size \eqn{b}; recycled to \eqn{J}.
#' @param variance Gene variance.
#' @param shared_membership If `TRUE`, every type uses the same modules
#'   (only `within` then differs between types).
#' @param gene_names Optional gene names.
#' @param seed Optional seed.
#' @return A list with `sigma` (\eqn{G\times G\times J}) and `membership`
#'   (\eqn{G\times J} module labels).
#' @examples
#' blk <- generate_block_covariance(6, 2, block_sizes = c(3, 3), within = 0.6, seed = 1)
#' blk$membership
#' @export
#' @seealso [generate_gpcm_covariances()]
generate_block_covariance <- function(
  n_genes,
  n_celltypes,
  block_sizes,
  within = 0.5,
  variance = 1,
  shared_membership = FALSE,
  gene_names = NULL,
  seed = NULL
) {
  n_genes <- as.integer(n_genes)
  if (sum(block_sizes) != n_genes) {
    stop("`block_sizes` must sum to `n_genes`.", call. = FALSE)
  }
  within <- rep_len(as.numeric(within), n_celltypes)
  labels <- rep(seq_along(block_sizes), block_sizes)
  membership <- .with_optional_seed(seed, {
    vapply(
      seq_len(n_celltypes),
      function(j) if (shared_membership) labels else sample(labels),
      integer(n_genes)
    )
  })
  sigma <- array(0, c(n_genes, n_genes, n_celltypes))
  for (j in seq_len(n_celltypes)) {
    same <- outer(membership[, j], membership[, j], "==")
    r <- ifelse(same, within[[j]], 0)
    diag(r) <- 1
    if (min(eigen(r, symmetric = TRUE, only.values = TRUE)$values) <= 0) {
      stop(
        "`within` gives a covariance that is not positive definite.",
        call. = FALSE
      )
    }
    sigma[,, j] <- variance * r
  }
  list(
    sigma = .covariance_names(sigma, n_genes, n_celltypes, gene_names),
    membership = membership
  )
}

#' Low-rank factor covariances with a size direction
#'
#' @description
#' One covariance per cell type, the sum of three labelled parts,
#' \deqn{\boldsymbol\Sigma_j=\tau^2\boldsymbol u_j\boldsymbol u_j^{\top}
#' +\mathbf U_j\boldsymbol\Lambda\mathbf U_j^{\top}+\sigma^2\mathbf I,}
#' a size-like direction \eqn{\boldsymbol u_j=\boldsymbol\mu_{\cdot j}/
#' \lVert\boldsymbol\mu_{\cdot j}\rVert} (a cell-wide factor moves every
#' gene along the mean profile), a biological subspace
#' \eqn{\mathbf U_j} of dimension \eqn{d} with spectrum
#' \eqn{\boldsymbol\Lambda}, and an isotropic residual. \eqn{\mathbf U_1}
#' is drawn orthogonal to every size direction, and \eqn{\mathbf U_j}
#' (\eqn{j\ge2}) is \eqn{\mathbf U_1} rotated by the principal angles
#' `angle` ([rotate_subspace()]): all types share the spectrum and differ
#' in orientation only (an EEV-type construction on the biological part).
#' The orthogonality to the size directions is a simulation convention
#' that makes the three parts identifiable, not a biological statement.
#'
#' @param mean_signature_matrix Means (\eqn{G\times J}), used for the size
#'   directions and the names.
#' @param n_factors Dimension \eqn{d} of the biological subspace, at most
#'   the Ledermann bound [max_latent_dimension()] so that the factor part
#'   stays identifiable even under a diagonal residual.
#' @param factor_variances Spectrum \eqn{\boldsymbol\Lambda} (length
#'   \eqn{d}).
#' @param size_variance \eqn{\tau^2}; `0` drops the size part.
#' @param residual_variance \eqn{\sigma^2}.
#' @param angle Principal angle(s), in degrees, between \eqn{\mathbf U_1}
#'   and every other \eqn{\mathbf U_j}; one value, or one per type
#'   \eqn{j\ge2}. Both principal angles take that value.
#' @param seed Optional seed.
#' @return A list with arrays `total`, `size`, `biological`, `residual`
#'   (\eqn{G\times G\times J}, `total` their sum), `subspaces` (list of
#'   \eqn{\mathbf U_j}) and `angles` (principal angles to \eqn{\mathbf
#'   U_1}, degrees).
#' @examples
#' mu <- generate_mean_signature_matrix(20, 3, seed = 1, nonnegative = TRUE,
#'   target_gram = matrix(c(1, .9, .1, .9, 1, .1, .1, .1, 1), 3))
#' fac <- generate_factor_covariances(mu, angle = 60, seed = 2)
#' fac$angles
#' @export
#' @seealso [rotate_subspace()], [generate_gpcm_covariances()],
#'   [perturb_covariances_fcov()]
generate_factor_covariances <- function(
  mean_signature_matrix,
  n_factors = 2L,
  factor_variances = c(3, 1.5),
  size_variance = 1,
  residual_variance = 0.5,
  angle = 60,
  seed = NULL
) {
  mu <- as.matrix(mean_signature_matrix)
  n_genes <- nrow(mu)
  n_celltypes <- ncol(mu)
  n_factors <- as.integer(n_factors)
  factor_variances <- rep_len(as.numeric(factor_variances), n_factors)
  angle <- rep_len(as.numeric(angle), n_celltypes - 1L)
  if (
    residual_variance <= 0 || any(factor_variances < 0) || size_variance < 0
  ) {
    stop(
      "Variances must be nonnegative and the residual positive.",
      call. = FALSE
    )
  }
  d_max <- max_latent_dimension(n_genes, residual = "diagonal")
  if (is.na(n_factors) || n_factors < 1L || n_factors > d_max) {
    stop(
      sprintf(
        paste0(
          "`n_factors` must be in [1, %d]: the Ledermann bound for G = %d genes ",
          "(see max_latent_dimension())."
        ),
        d_max,
        n_genes
      ),
      call. = FALSE
    )
  }
  size_dirs <- sweep(mu, 2L, sqrt(colSums(mu^2)), "/")
  if (n_genes - qr(size_dirs)$rank < 2L * n_factors) {
    stop("Too few genes for the requested subspaces.", call. = FALSE)
  }
  subspaces <- .with_optional_seed(seed, {
    u1 <- .random_orthonormal(n_genes, n_factors, size_dirs)
    c(
      list(u1),
      lapply(angle, function(a) {
        rotate_subspace(u1, a, avoid = size_dirs)
      })
    )
  })
  empty <- array(0, c(n_genes, n_genes, n_celltypes))
  size <- biological <- residual <- empty
  for (j in seq_len(n_celltypes)) {
    size[,, j] <- size_variance * tcrossprod(size_dirs[, j])
    u <- subspaces[[j]]
    biological[,, j] <- u %*% (factor_variances * t(u))
    residual[,, j] <- residual_variance * diag(n_genes)
  }
  name <- function(x) {
    dimnames(x) <- list(rownames(mu), rownames(mu), colnames(mu))
    x
  }
  list(
    total = name(size + biological + residual),
    size = name(size),
    biological = name(biological),
    residual = name(residual),
    subspaces = subspaces,
    angles = vapply(
      subspaces,
      function(u) min(principal_angles(subspaces[[1L]], u)),
      numeric(1)
    )
  )
}

#' Covariances with a target covariance share of the Fisher information
#'
#' @description
#' Fixed-mean-information construction for the single-cell law. With a
#' base covariance \eqn{\boldsymbol S}, symmetric modes
#' \eqn{\mathbf E_q} and loadings \eqn{\boldsymbol a_q} orthogonal to the
#' anchor composition (\eqn{\boldsymbol p_0^{\top}\boldsymbol a_q=0}),
#' \deqn{\boldsymbol\Sigma_{W,j}(t)=\boldsymbol S+t\sum_qa_{jq}\mathbf E_q}
#' keeps \eqn{\boldsymbol S_W(\boldsymbol p_0)=\boldsymbol S} for every
#' \eqn{t}. The tangent mean information at \eqn{\boldsymbol p_0} is then
#' fixed, the tangent covariance information is
#' \eqn{t^2}\eqn{K}, and the covariance share
#' \eqn{f_{\mathrm{cov}}=t^2K/(M+t^2K)} reaches a target \eqn{f^\star} at
#' \deqn{t^\star=\sqrt{f^\star M/\{(1-f^\star)K\}},}
#' with \eqn{M} and \eqn{K} the traces of the tangent mean information and
#' of the tangent covariance information at \eqn{t=1}. Every
#' \eqn{\boldsymbol\Sigma_{W,j}(t)} is positive definite for
#' \eqn{0\le t<t_{\max}}, \eqn{t_{\max}=\min_j\{-1/\lambda_{\min}(\mathbf
#' B_j)\}} over the \eqn{\mathbf B_j=\sum_qa_{jq}\boldsymbol S^{-1/2}
#' \mathbf E_q\boldsymbol S^{-1/2}} with a negative eigenvalue.
#'
#' With the anchor \eqn{\boldsymbol\Sigma_{B,j}=\boldsymbol\Sigma_{W,j}/
#' (np_{0j})}, the population covariance at \eqn{\boldsymbol p_0} is also
#' \eqn{\boldsymbol S/n} for every \eqn{t}.
#'
#' @param base Base covariance \eqn{\boldsymbol S} (\eqn{G\times G}).
#' @param mean_signature_matrix Means (\eqn{G\times J}).
#' @param p0 Anchor composition.
#' @param modes List of \eqn{Q} symmetric \eqn{G\times G} modes
#'   \eqn{\mathbf E_q}, or `NULL` to draw them ([fcov_modes()]).
#' @param loadings \eqn{J\times Q} matrix \eqn{\mathbf A}, with
#'   \eqn{\boldsymbol p_0^{\top}\mathbf A=\boldsymbol 0}; `NULL` draws them.
#' @param target Target share \eqn{f^\star\in[0,1)}.
#' @param n_cells Number of cells \eqn{n} (enters \eqn{M}).
#' @param safety Fraction of \eqn{t_{\max}} beyond which the target is
#'   flagged as not admissible.
#' @param n_modes Number of modes drawn when `modes` is `NULL`.
#' @param seed Optional seed for the draws.
#' @return A list with `sigma` (\eqn{G\times G\times J} at \eqn{t^\star}),
#'   `t`, `t_max`, `admissible`, `f_cov` (achieved), `M`, `K`, `modes` and
#'   `loadings`.
#' @examples
#' mu <- generate_mean_signature_matrix(6, 3, seed = 1)
#' s <- diag(6)
#' out <- perturb_covariances_fcov(s, mu, rep(1, 3) / 3, target = 0.25,
#'   n_cells = 100, seed = 2)
#' c(out$f_cov, out$t, out$t_max)
#' @export
#' @seealso [fisher_split()], [fcov_modes()]
perturb_covariances_fcov <- function(
  base,
  mean_signature_matrix,
  p0,
  modes = NULL,
  loadings = NULL,
  target,
  n_cells = 1,
  safety = 0.85,
  n_modes = length(p0) - 1L,
  seed = NULL
) {
  base <- .symmetrise(as.matrix(base))
  mu <- as.matrix(mean_signature_matrix)
  p0 <- as.numeric(p0)
  n_celltypes <- length(p0)
  if (length(target) != 1L || target < 0 || target >= 1) {
    stop("`target` must lie in [0, 1).", call. = FALSE)
  }
  if (is.null(modes) || is.null(loadings)) {
    drawn <- fcov_modes(base, p0, n_modes = n_modes, seed = seed)
    if (is.null(modes)) {
      modes <- drawn$modes
    }
    if (is.null(loadings)) loadings <- drawn$loadings
  }
  loadings <- as.matrix(loadings)
  if (max(abs(crossprod(p0, loadings))) > 1e-8) {
    stop("`loadings` must be orthogonal to `p0`.", call. = FALSE)
  }
  build <- function(t) {
    sigma <- array(0, c(nrow(base), nrow(base), n_celltypes))
    for (j in seq_len(n_celltypes)) {
      d <- Reduce(`+`, Map(function(e, a) a * e, modes, loadings[j, ]))
      sigma[,, j] <- .symmetrise(base + t * d)
    }
    dimnames(sigma) <- list(rownames(mu), rownames(mu), colnames(mu))
    sigma
  }
  root <- .inverse_sqrt_spd(base)
  t_max <- Inf
  for (j in seq_len(n_celltypes)) {
    d <- Reduce(`+`, Map(function(e, a) a * e, modes, loadings[j, ]))
    lam <- min(
      eigen(root %*% d %*% root, symmetric = TRUE, only.values = TRUE)$values
    )
    if (lam < 0) t_max <- min(t_max, -1 / lam)
  }
  at_one <- fisher_split(
    p0,
    mu,
    build(min(1, 0.5 * t_max)),
    "single_cell",
    n_cells
  )
  scale_back <- min(1, 0.5 * t_max)
  m_trace <- sum(diag(at_one$tangent$mean))
  k_trace <- sum(diag(at_one$tangent$cov)) / scale_back^2
  t_star <- if (target == 0) {
    0
  } else {
    sqrt(target * m_trace / ((1 - target) * k_trace))
  }
  admissible <- t_star <= safety * t_max
  sigma <- if (admissible) build(t_star) else NULL
  f_cov <- if (admissible) {
    fisher_split(p0, mu, sigma, "single_cell", n_cells)$f_cov
  } else {
    NA_real_
  }
  list(
    sigma = sigma,
    t = t_star,
    t_max = t_max,
    admissible = admissible,
    f_cov = f_cov,
    M = m_trace,
    K = k_trace,
    modes = modes,
    loadings = loadings
  )
}

#' Random modes for the fixed-mean-information construction
#'
#' @description
#' Draws \eqn{Q} modes \eqn{\mathbf E_q=\boldsymbol S^{1/2}\mathbf H_q
#' \boldsymbol S^{1/2}} with \eqn{\mathbf H_q} symmetric, traceless and of
#' unit Frobenius norm (so \eqn{\mathrm{tr}(\boldsymbol S^{-1}\mathbf
#' E_q)=0}: the covariance information also survives when the scales are
#' estimated), and loadings \eqn{\boldsymbol a_q} in the orthogonal
#' complement of \eqn{\boldsymbol p_0}. With \eqn{Q\ge J-1} and
#' independent \eqn{\mathbf H_q}, every contrast receives covariance
#' information.
#'
#' With `spectrum = "flat"` (two modes, even \eqn{G}), the whitened modes
#' are \eqn{\mathbf H_q=\mathbf U\mathbf H_q^0\mathbf U^{\top}} with
#' \eqn{\mathbf H_1^0=\mathrm{diag}(\mathbf I,-\mathbf I)/\sqrt G},
#' \eqn{\mathbf H_2^0} the block swap \eqn{[\mathbf 0,\mathbf I;\mathbf
#' I,\mathbf 0]/\sqrt G} and one random rotation \eqn{\mathbf U}. Both
#' have every eigenvalue equal to \eqn{\pm1/\sqrt G}, the smallest
#' spectral norm at unit Frobenius norm, and they anticommute. With
#' \eqn{\boldsymbol S=\mathbf I} and \eqn{\boldsymbol p_0} the
#' barycentre, the perturbed covariances of [perturb_covariances_fcov()]
#' then share one spectrum and differ in orientation (EEV family), and
#' \eqn{t_{\max}=\sqrt{3G/2}} for three types.
#'
#' @param base Base covariance \eqn{\boldsymbol S}.
#' @param p0 Anchor composition.
#' @param n_modes Number of modes \eqn{Q}.
#' @param seed Optional seed.
#' @param spectrum `"random"` (Gaussian symmetric modes) or `"flat"`
#'   (eigenvalues \eqn{\pm1/\sqrt G}; needs `n_modes = 2` and an even
#'   number of genes).
#' @return A list with `modes` (list of \eqn{G\times G}) and `loadings`
#'   (\eqn{J\times Q}).
#' @examples
#' m <- fcov_modes(diag(4), rep(1, 3) / 3, n_modes = 2, seed = 1)
#' round(m$loadings, 3)
#' flat <- fcov_modes(diag(4), rep(1, 3) / 3, seed = 1, spectrum = "flat")
#' round(eigen(flat$modes[[1]])$values, 3)
#' @export
#' @seealso [perturb_covariances_fcov()]
fcov_modes <- function(
  base,
  p0,
  n_modes = length(p0) - 1L,
  seed = NULL,
  spectrum = c("random", "flat")
) {
  spectrum <- match.arg(spectrum)
  base <- .symmetrise(as.matrix(base))
  n_genes <- nrow(base)
  p0 <- as.numeric(p0)
  if (spectrum == "flat" && (n_modes != 2L || n_genes %% 2L != 0L)) {
    stop(
      "`spectrum = \"flat\"` needs `n_modes = 2` and an even number of genes.",
      call. = FALSE
    )
  }
  e <- eigen(base, symmetric = TRUE)
  half <- e$vectors %*% (sqrt(e$values) * t(e$vectors))
  complement <- qr.Q(qr(cbind(p0, diag(length(p0)))))[, -1L, drop = FALSE]
  .with_optional_seed(seed, {
    modes <- if (spectrum == "flat") {
      h <- n_genes / 2L
      one <- diag(h)
      zero <- matrix(0, h, h)
      u <- .random_orthonormal(n_genes, n_genes)
      lapply(
        list(
          rbind(cbind(one, zero), cbind(zero, -one)),
          rbind(cbind(zero, one), cbind(one, zero))
        ),
        function(h0) {
          .symmetrise(half %*% (u %*% (h0 / sqrt(n_genes)) %*% t(u)) %*% half)
        }
      )
    } else {
      lapply(seq_len(n_modes), function(q) {
        h <- matrix(stats::rnorm(n_genes^2), n_genes)
        h <- (h + t(h)) / 2
        h <- h - diag(sum(diag(h)) / n_genes, n_genes)
        h <- h / sqrt(sum(h^2))
        .symmetrise(half %*% h %*% half)
      })
    }
    loadings <- if (n_modes <= ncol(complement)) {
      complement[, seq_len(n_modes), drop = FALSE]
    } else {
      complement %*%
        matrix(stats::rnorm(ncol(complement) * n_modes), ncol(complement))
    }
  })
  list(modes = modes, loadings = loadings)
}

#' @noRd
.inverse_sqrt_spd <- function(x) {
  e <- eigen(.symmetrise(x), symmetric = TRUE)
  if (min(e$values) <= 0) {
    stop("The base covariance must be positive definite.", call. = FALSE)
  }
  e$vectors %*% (1 / sqrt(e$values) * t(e$vectors))
}

#' Hierarchical four-type design with covariance-identified contrasts
#'
#' @description
#' Builds the means and per-cell covariances of four cell types organised
#' in two pairs (CT1, CT2) and (CT3, CT4). The tangent basis is made of the
#' balances of the partition \{12|34\}, \{1|2\}, \{3|4\}:
#' \eqn{\boldsymbol b_1=(1,-1,0,0)/\sqrt2},
#' \eqn{\boldsymbol b_2=(0,0,1,-1)/\sqrt2} and
#' \eqn{\boldsymbol b_3=(1,1,-1,-1)/2}.
#'
#' Two gene involutions carry the covariance signal: \eqn{\mathbf H_1}
#' swaps gene \eqn{g} with gene \eqn{g+G/2}, \eqn{\mathbf H_2} swaps the
#' genes \eqn{2m-1} and \eqn{2m} within each half. They are symmetric,
#' square to the identity, commute and have \eqn{\mathrm{tr}(\mathbf
#' H_1\mathbf H_2)=0}. The base variance \eqn{\mathbf D} is constant on
#' each orbit \eqn{\{2m-1,2m,2m-1+G/2,2m+G/2\}} of the two involutions, so
#' it commutes with both. The EEV family is
#' \deqn{\boldsymbol\Sigma_{W,1|2}=\kappa\mathbf D^{1/2}(\mathbf I\pm
#' \delta\mathbf H_1)\mathbf D^{1/2},\qquad
#' \boldsymbol\Sigma_{W,3|4}=\kappa\mathbf D^{1/2}(\mathbf I\pm
#' \delta\mathbf H_2)\mathbf D^{1/2}:}
#' the four matrices have the same spectrum
#' \eqn{\kappa d_k(1\pm\delta)}, \eqn{\boldsymbol S_W(\boldsymbol p_0)=
#' \kappa\mathbf D} at the barycentre, and the covariance information
#' of the single-cell law is \eqn{G\delta^2} along \eqn{\boldsymbol b_1}
#' and \eqn{\boldsymbol b_2}, zero along \eqn{\boldsymbol b_3}. The
#' matched EEE family gives every type the covariance
#' \eqn{\boldsymbol S_W^{\mathrm{EEV}}(\boldsymbol p^\star)}: the same
#' bulk law at the truth, with no covariance information.
#'
#' The child means are \eqn{\boldsymbol m_A\pm\boldsymbol d_1/\sqrt2}
#' and \eqn{\boldsymbol m_B\pm\boldsymbol d_2/\sqrt2}. The contrasts
#' \eqn{\boldsymbol d_q} are scaled so that the mean information at
#' \eqn{n_0} cells and \eqn{\boldsymbol p_0} gives the covariance share
#' `f_target[q]` along \eqn{\boldsymbol b_q}. The parents
#' \eqn{\boldsymbol m_A}, \eqn{\boldsymbol m_B} are constant on the first
#' and second half of the genes, with a spread chosen so that the Pearson
#' correlation of the two child profiles of each pair is `rho_children`.
#' Finally one constant is added to every mean, large enough that a
#' Gaussian cell is negative with probability below `tail_probability`
#' over a panel of `n_reference` cells per type. The constant changes
#' neither the covariances, nor the information (the proportions sum to
#' one), nor the Pearson correlations.
#'
#' @param n_genes Number of genes \eqn{G}, a multiple of 4.
#' @param delta Mode strength \eqn{\delta\in(0,1)}.
#' @param kappa Per-cell variance scale \eqn{\kappa}.
#' @param variance_range Range of the base variances, log-spaced over the
#'   \eqn{G/4} orbits.
#' @param n0 Number of cells at which the shares are calibrated.
#' @param f_target Covariance shares along \eqn{\boldsymbol b_1} and
#'   \eqn{\boldsymbol b_2} at \eqn{n_0} and \eqn{\boldsymbol p_0}.
#' @param rho_children Pearson correlation of the two child mean profiles.
#' @param family `"EEV"` or `"EEE"` (matched; needs `p_true`).
#' @param p_true True composition, for the matched EEE family.
#' @param tail_probability,n_reference Positivity target of the shift.
#' @return A list with `mu` (\eqn{G\times4}), `sigma`
#'   (\eqn{G\times G\times4}), `basis` (\eqn{4\times3}), `involutions`,
#'   `base_variance`, `shift`, `parent_spread` (one per pair),
#'   `information_mean`
#'   (target mean information along \eqn{\boldsymbol b_1},
#'   \eqn{\boldsymbol b_2} at \eqn{n_0}), `information_cov`
#'   (\eqn{G\delta^2}) and the input settings.
#' @examples
#' d <- hierarchical_eev_design(16)
#' p0 <- rep(0.25, 4)
#' f <- fisher_split(p0, d$mu, d$sigma, "single_cell", n_cells = 1000,
#'   basis = d$basis)
#' round(diag(f$tangent$cov) / diag(f$tangent$total), 3)
#' @export
#' @seealso [fisher_split()], [generate_gpcm_covariances()]
hierarchical_eev_design <- function(
  n_genes,
  delta = 0.85,
  kappa = 1,
  variance_range = c(1, 10),
  n0 = 1000,
  f_target = c(0.65, 0.15),
  rho_children = 0.99,
  family = c("EEV", "EEE"),
  p_true = NULL,
  tail_probability = 1e-6,
  n_reference = 500L
) {
  family <- match.arg(family)
  g <- as.integer(n_genes)
  if (length(g) != 1L || is.na(g) || g < 4L || g %% 4L != 0L) {
    stop("`n_genes` must be a multiple of 4.", call. = FALSE)
  }
  if (delta <= 0 || delta >= 1) {
    stop("`delta` must lie in (0, 1).", call. = FALSE)
  }
  if (length(f_target) != 2L || any(f_target <= 0 | f_target >= 1)) {
    stop("`f_target` needs two shares in (0, 1).", call. = FALSE)
  }
  if (rho_children <= -1 || rho_children >= 1) {
    stop("`rho_children` must lie in (-1, 1).", call. = FALSE)
  }
  h <- g %/% 2L
  first <- seq_len(h)
  second <- h + first
  h1 <- matrix(0, g, g)
  h1[cbind(first, second)] <- 1
  h1[cbind(second, first)] <- 1
  odd <- seq(1L, g, by = 2L)
  h2 <- matrix(0, g, g)
  h2[cbind(odd, odd + 1L)] <- 1
  h2[cbind(odd + 1L, odd)] <- 1
  # Orbit m = {2m - 1, 2m, 2m - 1 + h, 2m + h}.
  n_orbits <- g %/% 4L
  orbit <- rep(rep(seq_len(n_orbits), each = 2L), 2L)
  levels <- exp(seq(
    log(variance_range[[1L]]),
    log(variance_range[[2L]]),
    length.out = n_orbits
  ))
  base <- levels[orbit]
  root <- sqrt(base)
  eev <- array(0, c(g, g, 4L))
  signs <- c(1, -1, 1, -1)
  modes <- list(h1, h1, h2, h2)
  for (j in 1:4) {
    eev[,, j] <- kappa *
      (root * t(root * (diag(g) + signs[[j]] * delta * modes[[j]])))
  }
  basis <- cbind(
    b1 = c(1, -1, 0, 0) / sqrt(2),
    b2 = c(0, 0, 1, -1) / sqrt(2),
    b3 = c(1, 1, -1, -1) / 2
  )
  information_cov <- g * delta^2
  information_mean <- information_cov * (1 - f_target) / f_target
  # Whitened contrasts alternate within the pairs (2m - 1, 2m), which share
  # one base variance: they sum to zero against any profile constant on
  # pairs.
  alternate <- rep(c(1, -1), length.out = h)
  v1 <- c(alternate, rep(0, h)) / sqrt(h)
  v2 <- c(rep(0, h), alternate) / sqrt(h)
  d1 <- sqrt(information_mean[[1L]] * kappa / n0) * root * v1
  d2 <- sqrt(information_mean[[2L]] * kappa / n0) * root * v2
  # Pearson correlation of m +/- d/sqrt(2) with m = s on one half:
  # rho = (s^2/4 - var(d)/2) / (s^2/4 + var(d)/2), var() over genes;
  # one spread per pair, so both pairs reach rho_children.
  spread <- vapply(
    list(d1, d2),
    function(d) {
      2 * sqrt(.pop_var(d) / 2 * (1 + rho_children) / (1 - rho_children))
    },
    numeric(1)
  )
  m_a <- c(rep(spread[[1L]], h), rep(0, h))
  m_b <- c(rep(0, h), rep(spread[[2L]], h))
  mu <- cbind(
    CT1 = m_a + d1 / sqrt(2),
    CT2 = m_a - d1 / sqrt(2),
    CT3 = m_b + d2 / sqrt(2),
    CT4 = m_b - d2 / sqrt(2)
  )
  k <- stats::qnorm(
    tail_probability / (g * 4 * n_reference),
    lower.tail = FALSE
  )
  sd_max <- sqrt(kappa * max(base))
  shift <- max(0, max(k * sd_max - mu))
  mu <- mu + shift
  sigma <- eev
  if (identical(family, "EEE")) {
    if (is.null(p_true) || length(p_true) != 4L) {
      stop(
        "The matched EEE family needs `p_true` (four entries).",
        call. = FALSE
      )
    }
    common <- .mixture_covariance(as.numeric(p_true), eev)
    for (j in 1:4) {
      sigma[,, j] <- common
    }
  }
  genes <- sprintf("g%03d", seq_len(g))
  dimnames(mu) <- list(genes, colnames(mu))
  dimnames(sigma) <- list(genes, genes, colnames(mu))
  list(
    mu = mu,
    sigma = sigma,
    basis = basis,
    involutions = list(h1, h2),
    base_variance = base,
    shift = shift,
    parent_spread = spread,
    information_mean = stats::setNames(information_mean, c("b1", "b2")),
    information_cov = information_cov,
    settings = list(
      n_genes = g,
      delta = delta,
      kappa = kappa,
      n0 = n0,
      f_target = f_target,
      rho_children = rho_children,
      family = family,
      p_true = p_true,
      tail_probability = tail_probability,
      n_reference = n_reference,
      positivity_k = k
    )
  )
}

#' @noRd
.pop_var <- function(x) mean((x - mean(x))^2)
