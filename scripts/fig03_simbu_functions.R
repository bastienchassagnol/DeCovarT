# Shared functions of the pseudo-bulk simulation on real cells (article
# Figure 3 and its supplementary figure). Sourced by
# scripts/fig03_simbu_pseudobulk.R and scripts/D_simbu_sensitivity.R.
#
# A pseudo-bulk sums n real cells, m_j = n p_j of type j rounded to integers
# (fixed_cell_counts()), drawn with replacement among the annotated cells of
# that type, as SimBu does. The composition of a scenario is fixed: the only
# randomness is which cells are drawn. Given the cells, the bulk has mean
# n mu p and covariance n sum_j p_j S_j, with mu_j and S_j the mean and the
# covariance (divisor C_j) of the cells of type j, so the oracle scale factors
# are c = phi = n.

LAMBDA_GRID <- c(0.01, 0.05, 0.1, 0.25, 0.375, 0.5, 0.625, 0.75, 0.9, 1)

#' Panel: the genes that pass the omnibus test, ranked by the share of the
#' deviance that the cell type explains, the first `size` kept.
select_panel <- function(panel, size) {
  ok <- panel[panel$welch_perm_pass & is.finite(panel$deviance_r2), ]
  ok$gene[order(-ok$deviance_r2, ok$gene)][seq_len(min(size, nrow(ok)))]
}

#' Mean, covariance (divisor C) and number of cells per type, on raw counts.
cell_moments <- function(counts, type) {
  type <- droplevels(factor(type))
  types <- levels(type)
  genes <- rownames(counts)
  mu <- matrix(0, length(genes), length(types), dimnames = list(genes, types))
  sigma <- array(
    0,
    c(length(genes), length(genes), length(types)),
    dimnames = list(genes, genes, types)
  )
  for (j in types) {
    x <- counts[, type == j, drop = FALSE]
    mu[, j] <- Matrix::rowMeans(x)
    sigma[,, j] <- as.matrix(Matrix::tcrossprod(x)) /
      ncol(x) -
      tcrossprod(mu[, j])
  }
  list(mu = mu, sigma = sigma, n_cells = c(table(type)))
}

#' Correlations multiplied by 1 - lambda, variances kept (floored at 1e-4
#' times the median variance of the type), as for the gastruloid data.
shrink_moments <- function(moments, lambda, floor_rel = 1e-4) {
  out <- moments$sigma
  for (j in dimnames(out)[[3L]]) {
    v <- diag(out[,, j])
    s <- (1 - lambda) * out[,, j]
    diag(s) <- pmax(v, floor_rel * stats::median(v[v > 0]))
    out[,, j] <- (s + t(s)) / 2
  }
  out
}

#' Pseudo-bulks of one scenario: genes x n_bulk raw counts, with the realised
#' cell counts and composition.
draw_pseudobulks <- function(counts, type, p, n, n_bulk, seed) {
  type <- factor(type, names(p))
  m <- DeCovarT::fixed_cell_counts(n, p)
  bulk <- withr::with_seed(seed, {
    Reduce(
      `+`,
      lapply(names(p)[m > 0], function(j) {
        idx <- which(type == j)
        pick <- matrix(
          idx[sample.int(length(idx), m[[j]] * n_bulk, replace = TRUE)],
          ncol = n_bulk
        )
        times <- Matrix::sparseMatrix(
          i = as.vector(pick),
          j = rep(seq_len(n_bulk), each = m[[j]]),
          x = 1,
          dims = c(ncol(counts), n_bulk)
        )
        as.matrix(counts %*% times)
      })
    )
  })
  dimnames(bulk) <- list(
    rownames(counts),
    sprintf("bulk_%03d", seq_len(n_bulk))
  )
  stopifnot(sum(m) == n, all(bulk == round(bulk)))
  list(bulk = bulk, m = m, p = m / n)
}

#' The three compositions: balanced, or one dominant type at 0.70 with the
#' rest shared equally.
compositions <- function(types, independent, sister, share = 0.7) {
  dominant <- function(d) {
    p <- stats::setNames(
      rep((1 - share) / (length(types) - 1), length(types)),
      types
    )
    p[[d]] <- share
    p
  }
  list(
    balanced = stats::setNames(rep(1 / length(types), length(types)), types),
    independent = dominant(independent),
    sister = dominant(sister)
  )
}

#' Panel size, the same at both resolutions. In the pilot (9 fine scenarios,
#' 5 pseudo-bulks each), 1,000 genes gave a root mean squared error up to 17%
#' lower than 500, for a fit 6 times longer; the profile intervals of the full
#' design are out of reach at that size.
PANEL_SIZE <- 500L

#' One DeCovarT fit as a plain list; an error gives `NA` proportions.
fit_row <- function(fit, scenario, b, lambda, elapsed, types) {
  ok <- !inherits(fit, "error")
  list(
    scenario = scenario,
    b = b,
    lambda = lambda,
    elapsed = elapsed,
    p = if (ok) {
      fit$p[types]
    } else {
      stats::setNames(rep(NA_real_, length(types)), types)
    },
    loglik = if (ok) fit$loglik else NA_real_,
    mean_scale = if (ok) fit$mean_scale else NA_real_,
    variance_scale = if (ok) fit$variance_scale else NA_real_,
    convergence = if (ok) fit$convergence else NA_integer_,
    message = if (ok) "" else conditionMessage(fit)
  )
}

#' Shrinkage intensity of the largest profile log-likelihood, summed over the
#' pseudo-bulks of one scenario, and the fits at that intensity.
select_lambda <- function(fits) {
  field <- function(name, what) vapply(fits, `[[`, what, name)
  long <- data.frame(
    lambda = field("lambda", 1),
    b = field("b", 1L),
    loglik = field("loglik", 1),
    elapsed = field("elapsed", 1)
  )
  sweep <- stats::aggregate(
    cbind(loglik, elapsed) ~ lambda,
    long,
    sum,
    na.action = stats::na.pass
  )
  # An intensity at which one fit failed cannot be compared with the others.
  best <- sweep$lambda[[which.max(sweep$loglik)]]
  kept <- fits[long$lambda == best]
  kept <- kept[order(vapply(kept, `[[`, 1L, "b"))]
  p <- do.call(rbind, lapply(kept, `[[`, "p"))
  rownames(p) <- sprintf("bulk_%03d", seq_len(nrow(p)))
  pull <- function(name) {
    vapply(kept, function(f) as.numeric(f[[name]]), numeric(1))
  }
  list(
    lambda = best,
    sweep = sweep,
    p = p,
    mean_scale = pull("mean_scale"),
    variance_scale = pull("variance_scale"),
    convergence = pull("convergence"),
    elapsed = pull("elapsed"),
    failed = tapply(is.na(long$loglik), long$lambda, sum)
  )
}

#' Patients with at least `min_cells` cells of every type.
complete_patients <- function(type, patient, min_cells) {
  n <- table(patient, type)
  rownames(n)[apply(n >= min_cells, 1L, all)]
}
