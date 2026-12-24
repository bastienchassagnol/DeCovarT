# Wrappers around third-party deconvolution methods ----------------------
#
# Uniform interface. `bulk` is a genes x samples matrix of raw counts.
# Single-cell references are `reference_counts` (cells x genes) with the
# label vector `cell_type` (and `individual` where the method needs
# subjects); mean-based methods take `mean_signature_matrix` (genes x
# types). Every wrapper returns a types x samples matrix of cell
# proportions, with the optional attributes `lower`, `upper` (same shape)
# and `note`.

# --------------------------------------------------------------------------
# Shared internal helpers ----
# --------------------------------------------------------------------------

# Install hints for the optional packages used by the wrappers.
.competitor_install_hints <- c(
  DWLS = "install.packages(\"DWLS\")",
  SCDC = "remotes::install_github(\"meichendong/SCDC\")",
  BayesPrism = "remotes::install_github(\"Danko-Lab/BayesPrism/BayesPrism\")",
  MuSiC = "remotes::install_github(\"xuranw/MuSiC\")",
  MEAD = "remotes::install_github(\"DongyueXie/MEAD\")",
  vashr = "remotes::install_github(\"mengyin/vashr\")",
  Rfast = "install.packages(\"Rfast\")",
  Biobase = "BiocManager::install(\"Biobase\")",
  SingleCellExperiment = "BiocManager::install(\"SingleCellExperiment\")",
  S4Vectors = "BiocManager::install(\"S4Vectors\")",
  nnls = "install.packages(\"nnls\")",
  quadprog = "install.packages(\"quadprog\")",
  furrr = "install.packages(\"furrr\")",
  future = "install.packages(\"future\")"
)

# Like .check_suggested_package(), with the install route of each source
# (CRAN, Bioconductor or GitHub) in the message.
#' @noRd
.check_competitor_package <- function(pkg, fn) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    hint <- unname(.competitor_install_hints[pkg])
    cli::cli_abort(c(
      "{.fn {fn}} requires the optional package {.pkg {pkg}}.",
      "i" = if (!is.na(hint)) "Install it with {.code {hint}}."
    ))
  }
  invisible(TRUE)
}

#' @noRd
.check_competitor_packages <- function(pkgs, fn) {
  for (pkg in pkgs) {
    .check_competitor_package(pkg, fn)
  }
  invisible(TRUE)
}

#' @noRd
.competitor_bulk <- function(bulk) {
  bulk <- as.matrix(bulk)
  if (!is.numeric(bulk) || length(dim(bulk)) != 2L) {
    cli::cli_abort("{.arg bulk} must be a numeric genes x samples matrix.")
  }
  if (is.null(rownames(bulk))) {
    cli::cli_abort("{.arg bulk} needs gene names as row names.")
  }
  .assert_no_missing(bulk, "bulk")
  if (is.null(colnames(bulk))) {
    colnames(bulk) <- paste0("sample_", seq_len(ncol(bulk)))
  }
  bulk
}

# Checks a genes x types matrix against the bulk; returns both on the
# common gene order of the signature.
#' @noRd
.competitor_signature <- function(
  bulk,
  mean_signature_matrix,
  arg = "mean_signature_matrix"
) {
  mu <- as.matrix(mean_signature_matrix)
  if (!is.numeric(mu) || is.null(rownames(mu)) || is.null(colnames(mu))) {
    cli::cli_abort(
      "{.arg {arg}} must be a numeric matrix with gene and cell-type names."
    )
  }
  .assert_no_missing(mu, arg)
  genes <- rownames(mu)
  if (!all(genes %in% rownames(bulk))) {
    cli::cli_abort(
      "Every gene of {.arg {arg}} must be a row name of {.arg bulk}."
    )
  }
  list(bulk = bulk[genes, , drop = FALSE], mu = mu)
}

# Checks the single-cell reference; returns the counts (cells x genes), the
# labels and the bulk restricted to the reference genes.
#' @noRd
.competitor_reference <- function(
  bulk,
  reference_counts,
  cell_type,
  individual = NULL
) {
  counts <- as.matrix(reference_counts)
  if (!is.numeric(counts) || is.null(colnames(counts))) {
    cli::cli_abort(
      "{.arg reference_counts} must be a numeric cells x genes matrix with gene names as column names."
    )
  }
  .assert_no_missing(counts, "reference_counts")
  if (length(cell_type) != nrow(counts) || anyNA(cell_type)) {
    cli::cli_abort(
      "{.arg cell_type} must give one non-missing label per row of {.arg reference_counts}."
    )
  }
  if (!is.null(individual)) {
    if (length(individual) != nrow(counts) || anyNA(individual)) {
      cli::cli_abort(
        "{.arg individual} must give one non-missing label per row of {.arg reference_counts}."
      )
    }
  }
  genes <- colnames(counts)
  if (!all(genes %in% rownames(bulk))) {
    cli::cli_abort(
      "Every gene of {.arg reference_counts} must be a row name of {.arg bulk}."
    )
  }
  if (is.null(rownames(counts))) {
    rownames(counts) <- paste0("cell_", seq_len(nrow(counts)))
  }
  list(
    bulk = bulk[genes, , drop = FALSE],
    counts = counts,
    cell_type = as.character(cell_type),
    individual = if (!is.null(individual)) as.character(individual),
    types = sort(unique(as.character(cell_type)))
  )
}

# Builds the types x samples result with its optional attributes.
#' @noRd
.competitor_output <- function(
  estimate,
  types,
  samples,
  lower = NULL,
  upper = NULL,
  note = NULL
) {
  shape <- function(x) {
    x <- as.matrix(x)
    x <- x[types, samples, drop = FALSE]
    dimnames(x) <- list(types, samples)
    x
  }
  out <- shape(estimate)
  if (!is.null(lower)) {
    attr(out, "lower") <- shape(lower)
  }
  if (!is.null(upper)) {
    attr(out, "upper") <- shape(upper)
  }
  if (!is.null(note)) {
    attr(out, "note") <- note
  }
  out
}

#' @noRd
.write_gene_table <- function(x, path) {
  x <- as.matrix(x)
  if (is.null(colnames(x))) {
    colnames(x) <- paste0("column_", seq_len(ncol(x)))
  }
  out <- data.frame(gene = rownames(x), x, check.names = FALSE)
  utils::write.csv(out, path, row.names = FALSE)
}

# --------------------------------------------------------------------------
# Python runners (RNA-Sieve, ReDeconv) ----
# --------------------------------------------------------------------------

# The runners live in `inst/python` and share one uv project (Python 3.11,
# versions pinned by `uv.lock`). The environment is created outside the
# package tree, in the user cache directory.
#' @noRd
.competitor_python_dir <- function() {
  dir <- system.file("python", package = "DeCovarT")
  if (!nzchar(dir)) {
    cli::cli_abort(
      "The Python runners were not found in the installed package."
    )
  }
  dir
}

#' @noRd
.competitor_uv <- function(method) {
  uv <- Sys.which("uv")
  if (!nzchar(uv)) {
    cli::cli_abort(c(
      "{.code uv} is not on the {.envvar PATH}; it is needed to run {method}.",
      "i" = "Install it from {.url https://docs.astral.sh/uv/}."
    ))
  }
  unname(uv)
}

# Runs one runner script on the scenarios of `in_dir`; returns the status
# table written by the runner. Scenarios are independent fits.
#' @noRd
.run_python_runner <- function(
  method,
  script,
  in_dir,
  out_dir,
  python_dir = .competitor_python_dir(),
  extra_args = character(),
  workers = 1L,
  stdout = ""
) {
  uv <- .competitor_uv(method)
  python_dir <- normalizePath(python_dir, mustWork = TRUE)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  log_file <- file.path(out_dir, "runner.log")
  args <- c(
    "run",
    "--frozen",
    "--quiet",
    "--project",
    shQuote(python_dir),
    "python",
    shQuote(file.path(python_dir, script)),
    shQuote(in_dir),
    shQuote(out_dir),
    extra_args,
    "--workers",
    as.integer(workers)
  )
  venv <- file.path(tools::R_user_dir("DeCovarT", "cache"), "uv-venv")
  exit <- suppressWarnings(system2(
    uv,
    args,
    stdout = stdout,
    stderr = log_file,
    env = c(
      paste0("UV_PROJECT_ENVIRONMENT=", shQuote(venv)),
      # uv writes lock files to TMPDIR; keep them in this run's folder.
      paste0("TMPDIR=", shQuote(dirname(in_dir))),
      "MPLBACKEND=Agg",
      "OPENBLAS_NUM_THREADS=1",
      "OMP_NUM_THREADS=1",
      "MKL_NUM_THREADS=1"
    )
  ))
  status_file <- file.path(out_dir, "status.csv")
  if (!identical(exit, 0L) || !file.exists(status_file)) {
    log_tail <- if (file.exists(log_file)) {
      utils::tail(readLines(log_file, warn = FALSE), 20L)
    } else {
      character()
    }
    cli::cli_abort(c(
      "The {method} runner failed (exit status {exit}).",
      "i" = paste(log_tail, collapse = "\n")
    ))
  }
  status <- utils::read.csv(status_file, stringsAsFactors = FALSE)
  status$scenario_id <- as.character(status$scenario_id)
  status$message[is.na(status$message)] <- ""
  status
}

# Reads a cell types x samples table written by a runner; NULL if absent.
#' @noRd
.read_runner_table <- function(path, types) {
  if (!file.exists(path)) {
    return(NULL)
  }
  x <- as.matrix(utils::read.csv(path, row.names = 1L, check.names = FALSE))
  x[types, , drop = FALSE]
}

# Runs a runner on one scenario written by `write_inputs(dir, codes)`;
# returns the folder holding its output tables.
#' @noRd
.run_single_python_scenario <- function(
  method,
  script,
  write_inputs,
  codes,
  extra_args = character()
) {
  work_dir <- withr::local_tempdir()
  in_dir <- file.path(work_dir, "input")
  out_dir <- file.path(work_dir, "output")
  scenario_dir <- file.path(in_dir, "scenario")
  dir.create(scenario_dir, recursive = TRUE)
  utils::write.csv(
    data.frame(scenario_id = "scenario"),
    file.path(in_dir, "manifest.csv"),
    row.names = FALSE
  )
  utils::write.csv(
    data.frame(celltype = codes),
    file.path(scenario_dir, "celltypes.csv"),
    row.names = FALSE
  )
  write_inputs(scenario_dir)
  status <- .run_python_runner(
    method,
    script,
    in_dir,
    out_dir,
    extra_args = extra_args,
    stdout = FALSE
  )
  if (!identical(status$status, "ok")) {
    cli::cli_abort(c(
      "{method} failed.",
      "i" = "{status$message}"
    ))
  }
  scenario_out <- file.path(out_dir, "scenario")
  tables <- list.files(scenario_out, pattern = "\\.csv$")
  stats::setNames(
    lapply(file.path(scenario_out, tables), .read_runner_table, types = codes),
    sub("\\.csv$", "", tables)
  )
}

# --------------------------------------------------------------------------
# Mean-signature methods ----
# --------------------------------------------------------------------------

#' DWLS: dampened weighted least squares
#'
#' Wrapper around `DWLS::solveDampenedWLS()` (Tsoucas et al., 2019), which
#' models each bulk profile as a non-negative mixture of the columns of a
#' signature matrix and minimises a weighted least-squares criterion whose
#' weights are damped by a grid search over the gene weights. It is called
#' once per sample on the supplied mean signature; the MAST signature
#' construction of DWLS is not used. This function is a wrapper: it adds no
#' model of its own.
#'
#' The solver draws gene subsets with its own fixed seeds; the random-number
#' state of the caller is restored.
#'
#' @param bulk Numeric genes x samples matrix of bulk counts, with gene
#'   names as row names.
#' @param mean_signature_matrix Numeric genes x types matrix of mean
#'   expression per cell, with gene and cell-type names; its genes must be
#'   row names of `bulk`.
#'
#' @return A numeric types x samples matrix of cell proportions (rows in
#'   the order of `colnames(mean_signature_matrix)`, columns in the order
#'   of `colnames(bulk)`). No interval is returned.
#'
#' @examples
#' if (requireNamespace("DWLS", quietly = TRUE)) {
#'   # DWLS fits on gene subsets: give it more genes than cell types.
#'   mu <- matrix(
#'     c(40, 5, 8, 12, 3, 20, 3, 30, 6, 15, 25, 4, 4, 2, 25, 6, 18, 30),
#'     nrow = 6,
#'     dimnames = list(paste0("g", 1:6), c("A", "B", "C"))
#'   )
#'   p <- cbind(s1 = c(0.5, 0.3, 0.2), s2 = c(0.2, 0.3, 0.5))
#'   deconvolute_dwls(mu %*% p, mu)
#' }
#' @export
#' @seealso [deconvolute_demixsc()], [deconvolute_decals()],
#'   [deconvolute_redeconv()]
#' @family competitors
deconvolute_dwls <- function(bulk, mean_signature_matrix) {
  .check_competitor_package("DWLS", "deconvolute_dwls")
  bulk <- .competitor_bulk(bulk)
  inputs <- .competitor_signature(bulk, mean_signature_matrix)
  bulk <- inputs$bulk
  mu <- inputs$mu
  est <- withr::with_preserve_seed(
    vapply(
      colnames(bulk),
      function(s) {
        # The solver prints its iterations.
        sol <- NULL
        utils::capture.output(
          sol <- DWLS::solveDampenedWLS(S = mu, B = bulk[, s])
        )
        if (!is.null(names(sol))) {
          sol <- sol[colnames(mu)]
        }
        as.numeric(sol)
      },
      numeric(ncol(mu))
    )
  )
  dimnames(est) <- list(colnames(mu), colnames(bulk))
  .competitor_output(est, colnames(mu), colnames(bulk))
}

#' DeMixSC weighted non-negative least squares
#'
#' Models each bulk profile as `a_i * sum_j p_ji * mu_j`, a non-negative
#' combination of the mean signature, and fits it by the iterated weighted
#' non-negative least squares of DeMixSC (Guo et al.): starting from the
#' unweighted fit, the gene weights
#' `w_g = 1 / (yhat_g^2 + (y_g - yhat_g)^2 + c_reg)` are recomputed and
#' the fit repeated until the largest change of the coefficients, relative
#' to their sum, is below `1e-6` (at most 100 steps). The coefficients are
#' divided by their sum to give proportions.
#'
#' This function is a wrapper in the sense that it reproduces the published
#' weighting, not the package `DeMixSC`. DeMixSC also calibrates a gene-wise
#' platform adjustment on bulk and pseudo-bulk libraries of the same
#' samples; no such benchmark pair exists here, so that step is absent and
#' every gene enters the fit. `c_reg` has the units of a squared expression
#' value, so bulk and signature must be on the same linear scale. MuSiC
#' weights, which need at least two subjects, are not used.
#'
#' @param bulk Numeric genes x samples matrix of bulk counts, with gene
#'   names as row names.
#' @param mean_signature_matrix Numeric, non-negative genes x types matrix
#'   of mean counts per cell, with gene and cell-type names.
#' @param c_reg Positive constant of the weights. Default `2`.
#'
#' @return A numeric types x samples matrix of cell proportions. The
#'   attribute `note` counts the samples whose reweighting did not
#'   converge (empty string when all did). No interval is returned.
#'
#' @examples
#' if (requireNamespace("nnls", quietly = TRUE)) {
#'   mu <- matrix(
#'     c(40, 5, 8, 3, 30, 6, 4, 2, 25),
#'     nrow = 3,
#'     dimnames = list(paste0("g", 1:3), c("A", "B", "C"))
#'   )
#'   p <- cbind(s1 = c(0.5, 0.3, 0.2), s2 = c(0.2, 0.3, 0.5))
#'   deconvolute_demixsc(mu %*% p, mu)
#' }
#' @export
#' @seealso [deconvolute_dwls()], [deconvolute_decals()]
#' @family competitors
deconvolute_demixsc <- function(bulk, mean_signature_matrix, c_reg = 2) {
  .check_competitor_package("nnls", "deconvolute_demixsc")
  bulk <- .competitor_bulk(bulk)
  inputs <- .competitor_signature(bulk, mean_signature_matrix)
  if (any(inputs$mu < 0)) {
    cli::cli_abort("{.arg mean_signature_matrix} must be non-negative.")
  }
  if (!is.numeric(c_reg) || length(c_reg) != 1L || !(c_reg > 0)) {
    cli::cli_abort("{.arg c_reg} must be one positive number.")
  }
  fit <- .demixsc_wnnls(inputs$bulk, inputs$mu, c_reg)
  not_converged <- sum(!fit$converged)
  .competitor_output(
    fit$proportions,
    colnames(inputs$mu),
    colnames(inputs$bulk),
    note = if (not_converged > 0L) {
      paste0(
        not_converged,
        " of ",
        ncol(inputs$bulk),
        " samples did not converge"
      )
    } else {
      ""
    }
  )
}

# Iterated weighted NNLS of DeMixSC (Guo et al., Eq. 4) on a signature, one
# sample at a time. Returns the proportions (types x samples), the
# coefficient sums and the convergence flags.
#' @noRd
.demixsc_wnnls <- function(
  bulk,
  signature,
  c_reg,
  max_iter = 100L,
  tol = 1e-6
) {
  solve_nnls <- function(a, b) nnls::nnls(a, b)$x
  types <- colnames(signature)
  proportions <- matrix(
    NA_real_,
    length(types),
    ncol(bulk),
    dimnames = list(types, colnames(bulk))
  )
  scale <- rep(NA_real_, ncol(bulk))
  converged <- rep(FALSE, ncol(bulk))
  for (i in seq_len(ncol(bulk))) {
    y <- bulk[, i]
    beta <- solve_nnls(signature, y)
    for (it in seq_len(max_iter)) {
      yhat <- drop(signature %*% beta)
      w <- 1 / (yhat^2 + (y - yhat)^2 + c_reg)
      beta_new <- solve_nnls(signature * sqrt(w), y * sqrt(w))
      change <- max(abs(beta_new - beta)) /
        max(sum(abs(beta)), .Machine$double.eps)
      beta <- beta_new
      if (change < tol) {
        converged[[i]] <- TRUE
        break
      }
    }
    if (!converged[[i]]) {
      cli::cli_warn(
        "DeMixSC reweighting did not converge for sample {.val {colnames(bulk)[i]}} in {max_iter} steps."
      )
    }
    scale[[i]] <- sum(beta)
    proportions[, i] <- if (scale[[i]] > 0) beta / scale[[i]] else NA_real_
  }
  list(proportions = proportions, scale = scale, converged = converged)
}

#' ReDeconv: deconvolution with reference moments
#'
#' Wrapper around the Python package `redeconv` 1.2.1 (Lu et al.), which
#' models a bulk profile as a mixture of cell-type profiles weighted by the
#' mean and standard deviation of their counts per cell, with iterative
#' reweighting (the default `ReDeconv()` entry point). The reference
#' moments are supplied, which bypasses the signature-gene selection and the
#' transcriptome-size normalisation of ReDeconv: every gene is used.
#' ReDeconv clips negative coefficients and rescales the positive ones; the
#' estimates are rescaled here to sum to one. This function is a wrapper
#' around a Python runner shipped in `inst/python`, executed with `uv`
#' ([https://docs.astral.sh/uv/](https://docs.astral.sh/uv/)); the first
#' call creates a cached Python environment, which needs internet access.
#'
#' @param bulk Numeric genes x samples matrix of bulk counts, with gene
#'   names as row names.
#' @param mean_signature_matrix Numeric genes x types matrix of mean counts
#'   per cell, with gene and cell-type names.
#' @param sd Numeric genes x types matrix of standard deviations of the
#'   counts per cell, same dimensions and names as `mean_signature_matrix`.
#'
#' @return A numeric types x samples matrix of cell proportions. No interval
#'   is returned.
#'
#' @examples
#' \dontrun{
#' mu <- matrix(
#'   c(40, 5, 8, 3, 30, 6, 4, 2, 25),
#'   nrow = 3,
#'   dimnames = list(paste0("g", 1:3), c("A", "B", "C"))
#' )
#' p <- cbind(s1 = c(0.5, 0.3, 0.2), s2 = c(0.2, 0.3, 0.5))
#' deconvolute_redeconv(mu %*% p, mu, sd = sqrt(mu))
#' }
#' @export
#' @seealso [deconvolute_rnasieve()], [run_competitor_batch()]
#' @family competitors
deconvolute_redeconv <- function(bulk, mean_signature_matrix, sd) {
  .competitor_uv("ReDeconv")
  bulk <- .competitor_bulk(bulk)
  inputs <- .competitor_signature(bulk, mean_signature_matrix)
  mu <- inputs$mu
  sd <- as.matrix(sd)
  if (!identical(dim(sd), dim(mu))) {
    cli::cli_abort(
      "{.arg sd} must have the dimensions of {.arg mean_signature_matrix}."
    )
  }
  .assert_no_missing(sd, "sd")
  sd <- sd[rownames(mu), colnames(mu), drop = FALSE]
  types <- colnames(mu)
  samples <- colnames(inputs$bulk)
  # Plain codes avoid spaces and accents in the files ReDeconv reads.
  codes <- paste0("type", seq_along(types))
  bulk_codes <- paste0("bulk_", seq_along(samples))
  write_inputs <- function(dir) {
    b <- inputs$bulk
    colnames(b) <- bulk_codes
    .write_gene_table(b, file.path(dir, "bulk.csv"))
    colnames(mu) <- codes
    colnames(sd) <- codes
    .write_gene_table(mu, file.path(dir, "signature_mean.csv"))
    .write_gene_table(sd, file.path(dir, "signature_sd.csv"))
  }
  tables <- .run_single_python_scenario(
    "ReDeconv",
    "run_redeconv.py",
    write_inputs,
    codes
  )
  est <- tables$estimates
  if (is.null(est) || any(colSums(est) <= 0)) {
    cli::cli_abort("ReDeconv returned no positive coefficient for a sample.")
  }
  est <- sweep(est, 2L, colSums(est), "/")
  dimnames(est) <- list(types, samples)
  .competitor_output(est, types, samples)
}

#' DECALS: constrained least squares with a sandwich interval
#'
#' Implements the estimator of Cai et al. (2024, JASA), for which no public
#' code exists; it is therefore a re-implementation from the paper, not a
#' wrapper. The bulk and each mean profile are divided by their panel
#' totals, `W = mu / s` with `s_j = sum_g mu_gj`, and the share of
#' transcripts `q` solves the constrained least-squares problem
#' `min ||x - W q||^2` subject to `q >= 0` and `sum(q) = 1`
#' (`quadprog::solve.QP()`, Goldfarb-Idnani). Cell proportions follow as
#' `p_j = (q_j / s_j) / sum_k (q_k / s_k)`. The interval is the Wald
#' interval of the sandwich variance of their Theorem 1, carried to
#' proportions by the delta method and clipped to `[0, 1]`.
#'
#' Without `Sigma`, the gene covariance of sample `i` is
#' `sigma_i^2 I` (the starting value of the paper). With `Sigma`, the
#' covariance of type `j` is carried to the relative scale by the delta
#' method and scaled by one factor per sample. The covariance regression of
#' the paper, which needs many bulk samples, is not implemented. For a zero
#' proportion the point estimate stays the constrained fit and the variance
#' is the one of the equality-constrained fit.
#'
#' @param bulk Numeric genes x samples matrix of bulk counts, with gene
#'   names as row names.
#' @param mean_signature_matrix Numeric genes x types matrix of mean counts
#'   per cell, with gene and cell-type names.
#' @param Sigma Optional genes x genes x types array of covariances of the
#'   counts per cell, with the dimnames of `mean_signature_matrix`. Default
#'   `NULL` (identity covariance).
#' @param level Confidence level. Default `0.95`.
#'
#' @return A numeric types x samples matrix of cell proportions with the
#'   attributes `lower` and `upper` (same shape) and `note` (covariance
#'   used and number of samples on a face of the simplex).
#'
#' @examples
#' if (requireNamespace("quadprog", quietly = TRUE)) {
#'   mu <- matrix(
#'     c(40, 5, 8, 3, 30, 6, 4, 2, 25),
#'     nrow = 3,
#'     dimnames = list(paste0("g", 1:3), c("A", "B", "C"))
#'   )
#'   p <- cbind(s1 = c(0.5, 0.3, 0.2), s2 = c(0.2, 0.3, 0.5))
#'   deconvolute_decals(mu %*% p, mu)
#' }
#' @export
#' @seealso [deconvolute_dwls()], [deconvolute_demixsc()]
#' @family competitors
deconvolute_decals <- function(
  bulk,
  mean_signature_matrix,
  Sigma = NULL,
  level = 0.95
) {
  .check_competitor_package("quadprog", "deconvolute_decals")
  bulk <- .competitor_bulk(bulk)
  inputs <- .competitor_signature(bulk, mean_signature_matrix)
  mu <- inputs$mu
  genes <- rownames(mu)
  types <- colnames(mu)
  k <- length(types)
  if (!is.numeric(level) || length(level) != 1L || level <= 0 || level >= 1) {
    cli::cli_abort("{.arg level} must be a number in (0, 1).")
  }
  if (!is.null(Sigma)) {
    if (!identical(dim(Sigma), c(length(genes), length(genes), k))) {
      cli::cli_abort(
        "{.arg Sigma} must be a genes x genes x types array matching {.arg mean_signature_matrix}."
      )
    }
    dimnames(Sigma) <- list(genes, genes, types)
  }
  s <- colSums(mu)
  w <- sweep(mu, 2L, s, "/")
  x <- inputs$bulk
  x <- sweep(x, 2L, colSums(x), "/")
  gram <- crossprod(w)
  m <- solve(gram)
  u <- diag(k) - m %*% matrix(1, k, k) / sum(m)
  a <- u %*% m %*% t(w)
  # Per type: Sigma~_j W and tr(Sigma~_j), Sigma~_j = P_j sigma_j P_j^T / s_j^2.
  parts <- lapply(types, function(tp) {
    if (is.null(Sigma)) {
      return(list(sw = w, tr = length(genes)))
    }
    sj <- Sigma[,, tp]
    v <- rowSums(sj)
    wj <- w[, tp]
    sw <- sj %*% w
    sw <- sw - outer(wj, colSums(v * w)) - outer(v, colSums(wj * w))
    sw <- sw + sum(v) * outer(wj, colSums(wj * w))
    list(
      sw = sw / s[[tp]]^2,
      tr = (sum(diag(sj)) - 2 * sum(wj * v) + sum(v) * sum(wj^2)) / s[[tp]]^2
    )
  })
  z <- stats::qnorm(1 - (1 - level) / 2)
  fits <- lapply(colnames(x), function(i) {
    q <- quadprog::solve.QP(
      gram,
      crossprod(w, x[, i]),
      cbind(1, diag(k)),
      c(1, rep(0, k)),
      meq = 1L
    )$solution
    q <- pmax(q, 0)
    sw <- Reduce(`+`, Map(function(pt, q2) q2 * pt$sw, parts, q^2))
    tr <- sum(q^2 * vapply(parts, `[[`, numeric(1), "tr"))
    # Without Sigma, sw = sum(q^2) W, so phi * sum(q^2) = RSS / (p - 1).
    den <- if (is.null(Sigma)) {
      (length(genes) - 1) * sum(q^2)
    } else {
      tr - sum(diag(a %*% sw))
    }
    phi <- sum((x[, i] - drop(w %*% q))^2) / den
    vq <- phi * u %*% m %*% crossprod(w, sw) %*% m %*% t(u)
    tot <- sum(q / s)
    p <- (q / s) / tot
    jac <- (diag(1 / s, k) - outer(p, 1 / s)) / tot
    se <- sqrt(pmax(diag(jac %*% vq %*% t(jac)), 0))
    list(p = p, lower = pmax(p - z * se, 0), upper = pmin(p + z * se, 1))
  })
  pick <- function(key) {
    out <- vapply(fits, `[[`, numeric(k), key)
    dimnames(out) <- list(types, colnames(x))
    out
  }
  est <- pick("p")
  face <- sum(colSums(est <= 1e-10) > 0)
  .competitor_output(
    est,
    types,
    colnames(x),
    lower = pick("lower"),
    upper = pick("upper"),
    note = paste0(
      if (is.null(Sigma)) "identity covariance" else "reference covariance",
      "; ",
      face,
      " of ",
      ncol(est),
      " samples on a face of the simplex"
    )
  )
}

# --------------------------------------------------------------------------
# Single-cell reference methods ----
# --------------------------------------------------------------------------

#' SCDC with a single-cell reference
#'
#' Wrapper around `SCDC::SCDC_prop_ONE()` (Dong et al., 2021), which models
#' the bulk as a weighted mixture of a reference basis built from raw
#' single-cell counts, with gene weights set by the cross-cell variance of
#' the basis and an iterative weighted non-negative least squares. Every
#' reference cell is treated as coming from one subject, so no subject
#' information is used. Settings are the upstream defaults of the single
#' reference use (`iter.max = 2000`, `nu = 1e-10`, `epsilon = 0.001`,
#' `weight.basis = TRUE`). This function is a wrapper: it adds no model of
#' its own.
#'
#' @param bulk Numeric genes x samples matrix of bulk counts, with gene
#'   names as row names (at least two samples).
#' @param reference_counts Numeric cells x genes matrix of raw single-cell
#'   counts, with gene names as column names; its genes must be row names of
#'   `bulk`.
#' @param cell_type Cell-type label of each row of `reference_counts`.
#'
#' @return A numeric types x samples matrix of cell proportions (rows are
#'   `sort(unique(cell_type))`). No interval is returned.
#'
#' @examples
#' \dontrun{
#' set.seed(1)
#' counts <- matrix(
#'   stats::rpois(60 * 6, rep(c(30, 5, 8, 4, 25, 6), each = 60)),
#'   nrow = 60,
#'   dimnames = list(NULL, paste0("g", 1:6))
#' )
#' cell_type <- rep(c("A", "B"), each = 30)
#' counts[cell_type == "B", ] <- counts[cell_type == "B", c(4:6, 1:3)]
#' bulk <- matrix(
#'   stats::rpois(6 * 3, 100),
#'   nrow = 6,
#'   dimnames = list(paste0("g", 1:6), paste0("s", 1:3))
#' )
#' deconvolute_scdc(bulk, counts, cell_type)
#' }
#' @export
#' @seealso [deconvolute_music()], [deconvolute_bayesprism()]
#' @family competitors
deconvolute_scdc <- function(bulk, reference_counts, cell_type) {
  .check_competitor_packages(c("SCDC", "Biobase"), "deconvolute_scdc")
  bulk <- .competitor_bulk(bulk)
  ref <- .competitor_reference(bulk, reference_counts, cell_type)
  bulk <- ref$bulk
  if (ncol(bulk) < 2L) {
    cli::cli_abort("{.fn deconvolute_scdc} needs at least two bulk samples.")
  }
  sc_pheno <- data.frame(
    cell_type = ref$cell_type,
    subject = "reference",
    row.names = rownames(ref$counts),
    stringsAsFactors = FALSE
  )
  sc_eset <- Biobase::ExpressionSet(
    assayData = t(ref$counts),
    phenoData = Biobase::AnnotatedDataFrame(sc_pheno)
  )
  bulk_eset <- Biobase::ExpressionSet(
    assayData = bulk,
    phenoData = Biobase::AnnotatedDataFrame(
      data.frame(sample_id = colnames(bulk), row.names = colnames(bulk))
    )
  )
  fit <- SCDC::SCDC_prop_ONE(
    bulk.eset = bulk_eset,
    sc.eset = sc_eset,
    ct.varname = "cell_type",
    sample = "subject",
    ct.sub = ref$types,
    iter.max = 2000,
    nu = 1e-10,
    epsilon = 0.001,
    weight.basis = TRUE
  )
  est <- fit$prop.est.mvw[colnames(bulk), ref$types, drop = FALSE]
  .competitor_output(t(est), ref$types, colnames(bulk))
}

#' BayesPrism on raw counts
#'
#' Wrapper around `BayesPrism::new.prism()` and `BayesPrism::run.prism()`
#' (Chu et al., 2022), which models the bulk counts as a sum of cell-type
#' specific expression drawn from a Dirichlet-multinomial reference and
#' samples the cell-type fractions by Gibbs sampling. Cell states equal
#' cell types, there is no malignant type, and the second Gibbs pass on the
#' updated reference is used; the final cell-type fractions are returned.
#'
#' The outlier filter of `new.prism()` is switched off (`outlier.cut = 1`,
#' `outlier.fraction = 1`): its default drops a gene exceeding 1% of the
#' mixture counts in more than 10% of the samples, a rule written for a
#' whole transcriptome that removes most genes of a small panel. This
#' function is a wrapper: it adds no model of its own.
#'
#' @param bulk Numeric genes x samples matrix of bulk counts, with gene
#'   names as row names.
#' @param reference_counts Numeric cells x genes matrix of raw single-cell
#'   counts, with gene names as column names.
#' @param cell_type Cell-type label of each row of `reference_counts`.
#' @param n_cores Number of cores passed to `run.prism()`. Default `1L`.
#' @param seed Seed of the Gibbs sampler, or `NULL` (default) to keep the
#'   package default.
#' @param intervals Logical. Attach equal-tailed credible intervals as the
#'   attributes `lower` and `upper`? Default `FALSE`. The fitted object of
#'   `BayesPrism` keeps the posterior mean and coefficient of variation only,
#'   so its final sampler is run a second time with the same seed and the
#'   retained draws are summarised by their quantiles.
#' @param level Probability content of the intervals. Default `0.95`.
#' @param mean_signature_matrix Optional genes x types matrix of mean counts
#'   per cell. `BayesPrism` estimates shares of the panel transcripts; when
#'   this matrix is given, its column sums `s_j` convert the estimate, and
#'   every posterior draw, to cell proportions as in [deconvolute_mead()].
#'
#' @return A numeric types x samples matrix (rows are
#'   `sort(unique(cell_type))`): transcript shares, or cell proportions when
#'   `mean_signature_matrix` is given. With `intervals = TRUE`, the attributes
#'   `lower` and `upper`.
#'
#' @examples
#' \dontrun{
#' deconvolute_bayesprism(bulk, reference_counts, cell_type, seed = 1L)
#' }
#' @export
#' @seealso [deconvolute_scdc()], [deconvolute_music()]
#' @family competitors
deconvolute_bayesprism <- function(
  bulk,
  reference_counts,
  cell_type,
  n_cores = 1L,
  seed = NULL,
  intervals = FALSE,
  level = 0.95,
  mean_signature_matrix = NULL
) {
  .check_competitor_package("BayesPrism", "deconvolute_bayesprism")
  if (!is.logical(intervals) || length(intervals) != 1L || is.na(intervals)) {
    cli::cli_abort("{.arg intervals} must be {.code TRUE} or {.code FALSE}.")
  }
  level <- .check_level(level)
  bulk <- .competitor_bulk(bulk)
  ref <- .competitor_reference(bulk, reference_counts, cell_type)
  mixture <- t(ref$bulk)
  prism <- BayesPrism::new.prism(
    reference = ref$counts,
    mixture = mixture,
    input.type = "count.matrix",
    cell.type.labels = ref$cell_type,
    cell.state.labels = ref$cell_type,
    key = NULL,
    outlier.cut = 1,
    outlier.fraction = 1
  )
  fit <- BayesPrism::run.prism(
    prism = prism,
    n.cores = n_cores,
    update.gibbs = TRUE,
    gibbs.control = if (is.null(seed)) list() else list(seed = seed)
  )
  theta <- BayesPrism::get.fraction(
    bp = fit,
    which.theta = "final",
    state.or.type = "type"
  )
  theta <- t(theta[rownames(mixture), ref$types, drop = FALSE])
  size <- if (is.null(mean_signature_matrix)) {
    stats::setNames(rep(1, length(ref$types)), ref$types)
  } else {
    .panel_cell_size(mean_signature_matrix, colnames(ref$counts), ref$types)
  }
  if (!intervals) {
    return(.competitor_output(
      .shares_to_cells(theta, size),
      ref$types,
      rownames(mixture)
    ))
  }
  control <- fit@control_param$gibbs.control
  kept <- seq_len(control$chain.length)[-seq_len(control$burn.in)]
  kept <- kept[seq(1L, length(kept), by = control$thinning)]
  # The sampler draws the types in the order of the fitted object, so that
  # order is kept until the draws have been checked.
  phi <- fit@reference.update@phi
  tail <- (1 - level) / 2
  summaries <- parallel::mclapply(
    seq_len(nrow(mixture)),
    function(n) {
      draws <- .bayesprism_draws(
        fit@prism@mixture[n, ],
        phi,
        control$alpha,
        kept,
        control$seed
      )
      draws <- draws[ref$types, , drop = FALSE]
      # Same sampler, same seed: the draws must average to the posterior mean
      # that BayesPrism returned.
      stopifnot(all(abs(rowMeans(draws) - theta[, n]) < 1e-8))
      draws <- .shares_to_cells(draws, size)
      rbind(
        rowMeans(draws),
        apply(draws, 1L, stats::quantile, probs = c(tail, 1 - tail))
      )
    },
    mc.cores = if (.Platform$OS.type == "windows") 1L else n_cores
  )
  failed <- vapply(summaries, inherits, logical(1), "try-error")
  if (any(failed)) {
    cli::cli_abort("The posterior draws of {sum(failed)} sample{?s} failed.")
  }
  pick <- function(k) {
    x <- vapply(summaries, function(x) x[k, ], numeric(length(ref$types)))
    matrix(
      x,
      nrow = length(ref$types),
      dimnames = list(ref$types, rownames(mixture))
    )
  }
  .competitor_output(
    pick(1L),
    ref$types,
    rownames(mixture),
    lower = pick(2L),
    upper = pick(3L)
  )
}

# Final Gibbs sampler of BayesPrism (`sample.theta_n()`, Chu et al. 2022) for
# one bulk sample, with the retained draws of the fractions kept instead of
# their first two moments. With the seed of the fit, the row means equal the
# posterior mean of `run.prism()`. Returns types x draws.
#' @noRd
.bayesprism_draws <- function(x, phi, alpha, kept, seed = NULL) {
  n_types <- nrow(phi)
  n_genes <- ncol(phi)
  run <- function() {
    theta <- rep(1 / n_types, n_types)
    out <- matrix(
      0,
      n_types,
      length(kept),
      dimnames = list(rownames(phi), NULL)
    )
    for (i in seq_len(max(kept))) {
      prob <- phi * theta
      z <- numeric(n_types)
      for (g in seq_len(n_genes)) {
        z <- z + stats::rmultinom(1L, x[[g]], prob[, g])[, 1L]
      }
      draw <- stats::rgamma(n_types, z + alpha)
      theta <- draw / sum(draw)
      column <- match(i, kept)
      if (!is.na(column)) {
        out[, column] <- theta
      }
    }
    out
  }
  if (is.null(seed)) run() else withr::with_seed(seed, run())
}

# Mean panel total of a cell of each type, from the mean signature.
#' @noRd
.panel_cell_size <- function(mean_signature_matrix, genes, types) {
  mu <- as.matrix(mean_signature_matrix)
  if (!all(genes %in% rownames(mu)) || !all(types %in% colnames(mu))) {
    cli::cli_abort(
      "{.arg mean_signature_matrix} must hold every gene and every cell type of the reference."
    )
  }
  size <- colSums(mu[genes, types, drop = FALSE])
  if (any(!is.finite(size)) || any(size <= 0)) {
    cli::cli_abort("Every cell type needs a positive total on the panel.")
  }
  size
}

# Transcript shares (types x samples) to cell proportions.
#' @noRd
.shares_to_cells <- function(shares, size) {
  cells <- shares / size[rownames(shares)]
  sweep(cells, 2L, colSums(cells), "/")
}

#' MuSiC: multi-subject single-cell deconvolution
#'
#' Wrapper around `MuSiC::music_prop()` (Wang et al., 2019), which models
#' the bulk as a weighted non-negative combination of cell-type mean
#' profiles estimated across subjects, with gene weights that favour genes
#' of low between-subject and within-subject variance. The weighted estimate
#' (`Est.prop.weighted`) is returned. This function is a wrapper: it adds no
#' model of its own.
#'
#' MuSiC estimates the between-subject variance of each gene, so the
#' reference needs at least two subjects, each with cells of the cell types
#' used.
#'
#' @param bulk Numeric genes x samples matrix of bulk counts, with gene
#'   names as row names.
#' @param reference_counts Numeric cells x genes matrix of raw single-cell
#'   counts, with gene names as column names.
#' @param cell_type Cell-type label of each row of `reference_counts`.
#' @param individual Subject label of each row of `reference_counts` (at
#'   least two distinct subjects).
#'
#' @return A numeric types x samples matrix of cell proportions (rows are
#'   `sort(unique(cell_type))`). No interval is returned.
#'
#' @examples
#' \dontrun{
#' deconvolute_music(bulk, reference_counts, cell_type, individual)
#' }
#' @export
#' @seealso [deconvolute_scdc()], [deconvolute_mead()]
#' @family competitors
deconvolute_music <- function(
  bulk,
  reference_counts,
  cell_type,
  individual
) {
  .check_competitor_packages(
    c("MuSiC", "SingleCellExperiment", "S4Vectors", "SummarizedExperiment"),
    "deconvolute_music"
  )
  bulk <- .competitor_bulk(bulk)
  ref <- .competitor_reference(bulk, reference_counts, cell_type, individual)
  if (length(unique(ref$individual)) < 2L) {
    cli::cli_abort(
      "{.fn deconvolute_music} needs at least two subjects in {.arg individual}."
    )
  }
  sce <- SingleCellExperiment::SingleCellExperiment(
    assays = list(counts = t(ref$counts)),
    colData = S4Vectors::DataFrame(
      cell_type = ref$cell_type,
      individual = ref$individual,
      row.names = rownames(ref$counts)
    )
  )
  # MuSiC 1.0.0 calls colData() without importing it, so it needs
  # SummarizedExperiment on the search path while it runs.
  fit <- withr::with_package(
    "SummarizedExperiment",
    MuSiC::music_prop(
      bulk.mtx = ref$bulk,
      sc.sce = sce,
      clusters = "cell_type",
      samples = "individual",
      select.ct = ref$types,
      verbose = FALSE
    )
  )
  est <- fit$Est.prop.weighted[colnames(ref$bulk), ref$types, drop = FALSE]
  .competitor_output(t(est), ref$types, colnames(ref$bulk))
}

# Fits MEAD on a genes x cells count matrix; returns the fit and the route
# taken for the gene-gene dependence set R01.
#' @noRd
# With `size`, the columns of the estimated signature are multiplied by the
# panel total per cell of each type (and the between-individual covariances
# accordingly). The coefficients are then cell numbers instead of transcript
# numbers, and `p_hat` and its delta-method standard errors refer to cell
# proportions. The gene weights are left as MEAD computed them.
.fit_mead <- function(bulk, counts, cell_type, individual, types, size = NULL) {
  if (length(unique(individual)) < 2L) {
    cli::cli_abort(
      "MEAD needs at least two reference individuals: it weights genes by their variance between individuals."
    )
  }
  .check_competitor_packages(
    c("MEAD", "SingleCellExperiment", "S4Vectors", "vashr", "Rfast"),
    "deconvolute_mead"
  )
  if (is.null(colnames(counts))) {
    colnames(counts) <- paste0("cell_", seq_len(ncol(counts)))
  }
  ref <- SingleCellExperiment::SingleCellExperiment(
    assays = list(counts = counts),
    colData = S4Vectors::DataFrame(
      cell_type = factor(cell_type, levels = types),
      individual = factor(individual)
    )
  )
  r01 <- tryCatch(MEAD::get_R01(bulk, alpha = 0.1), error = function(e) e)
  route <- "get_R01(alpha = 0.1)"
  if (inherits(r01, "error")) {
    route <- paste0("R01 = NULL (get_R01 failed: ", conditionMessage(r01), ")")
    r01 <- NULL
  }
  # filter.gene = FALSE prints "Filtering ref genes recommended"; the filter
  # stays off so that every method sees the same panel.
  data <- suppressMessages(MEAD::MEAD_preprocessing(
    bulk,
    ref,
    cell_types = types,
    filter.gene = FALSE,
    R01 = r01
  ))
  signature <- MEAD::MEAD_getX(data$ref, data$cell_types, data$individuals)
  if (is.null(size)) {
    size <- stats::setNames(rep(1, length(types)), types)
  }
  size <- size[colnames(signature$X)]
  fit <- MEAD::MEAD_est(
    data$bulk,
    sweep(signature$X, 2L, size, "*"),
    sweep(signature$V, 2L, as.numeric(tcrossprod(size)), "*"),
    signature$w,
    R01 = data$R01
  )
  list(fit = fit, route = route)
}

#' MEAD: estimation with between-individual covariance
#'
#' Wrapper around `MEAD::MEAD()` (Xie, Gui and Wang), which models the
#' bulk as a mixture of cell-type means estimated from a multi-individual
#' single-cell reference, with gene weights from the between-individual
#' variance and a heteroscedasticity-consistent covariance of the
#' estimator. The gene-gene dependence set comes from
#' `MEAD::get_R01(bulk, alpha = 0.1)`, falling back to `R01 = NULL`
#' (independent genes) when it fails; the route is recorded in the
#' attribute `note`. The gene filter is switched off, so that every method
#' sees the same panel; other settings are the defaults.
#'
#' MEAD divides each reference cell by its total over the supplied genes,
#' so its estimate `q` is the share of panel transcripts. It is converted
#' to cell proportions with the panel total per cell `s_j`, the column sums
#' of `mean_signature_matrix`:
#' `p_j = (q_j / s_j) / sum_k (q_k / s_k)`. Cells with no count on the
#' panel are dropped by MEAD and counted in the note. MEAD weights genes by
#' their variance between individuals, so it needs several individuals per
#' type and stops when the reference has a single one.
#'
#' With `intervals = TRUE`, the interval is the one of `MEAD::get_ci()`:
#' normal quantiles around the estimate with the sandwich standard error of
#' Theorem 3 of the paper, clipped to `[0, 1]`. It is computed on the scale
#' of cell proportions, by scaling the estimated signature by `s_j` before
#' the estimation step, so that the delta method of MEAD applies to `p`.
#'
#' @param bulk Numeric genes x samples matrix of bulk counts, with gene
#'   names as row names.
#' @param reference_counts Numeric cells x genes matrix of raw single-cell
#'   counts, with gene names as column names.
#' @param cell_type Cell-type label of each row of `reference_counts`.
#' @param individual Individual label of each row of `reference_counts`.
#' @param mean_signature_matrix Numeric genes x types matrix of mean counts
#'   per cell; its column sums give the conversion from transcript shares
#'   to cell proportions, and its column names fix the types.
#' @param intervals Logical. Attach the intervals of MEAD as the attributes
#'   `lower` and `upper`? Default `FALSE`.
#' @param level Confidence level of the intervals. Default `0.95`.
#'
#' @return A numeric types x samples matrix of cell proportions (rows in
#'   the order of `colnames(mean_signature_matrix)`) with the attribute
#'   `note`, and `lower` and `upper` when `intervals = TRUE`.
#'
#' @examples
#' \dontrun{
#' deconvolute_mead(
#'   bulk,
#'   reference_counts,
#'   cell_type,
#'   individual,
#'   mean_signature_matrix
#' )
#' }
#' @export
#' @seealso [deconvolute_music()], [run_competitor_batch()]
#' @family competitors
deconvolute_mead <- function(
  bulk,
  reference_counts,
  cell_type,
  individual,
  mean_signature_matrix,
  intervals = FALSE,
  level = 0.95
) {
  .check_competitor_package("MEAD", "deconvolute_mead")
  if (!is.logical(intervals) || length(intervals) != 1L || is.na(intervals)) {
    cli::cli_abort("{.arg intervals} must be {.code TRUE} or {.code FALSE}.")
  }
  level <- .check_level(level)
  bulk <- .competitor_bulk(bulk)
  ref <- .competitor_reference(bulk, reference_counts, cell_type, individual)
  mu <- as.matrix(mean_signature_matrix)
  types <- colnames(mu)
  if (is.null(types) || !setequal(types, ref$types)) {
    cli::cli_abort(
      "The column names of {.arg mean_signature_matrix} must be the cell types of {.arg cell_type}."
    )
  }
  if (!all(colnames(ref$counts) %in% rownames(mu))) {
    cli::cli_abort(
      "Every gene of {.arg reference_counts} must be a row name of {.arg mean_signature_matrix}."
    )
  }
  mu <- mu[colnames(ref$counts), types, drop = FALSE]
  empty <- sum(rowSums(ref$counts) == 0)
  fitted <- .fit_mead(
    ref$bulk,
    t(ref$counts),
    ref$cell_type,
    ref$individual,
    types,
    size = .panel_cell_size(mu, rownames(mu), types)
  )
  ci <- if (intervals) MEAD::get_ci(fitted$fit, alpha = 1 - level)
  .competitor_output(
    fitted$fit$p_hat,
    types,
    colnames(ref$bulk),
    lower = if (intervals) t(ci$ci_l),
    upper = if (intervals) t(ci$ci_r),
    note = paste0(
      "R01 from ",
      fitted$route,
      "; ",
      empty,
      " reference cells without a count on the panel"
    )
  )
}

#' @rdname deconvolute_mead
#'
#' @description
#' `pseudo_individuals()` splits the cells of each type at random into
#' `n_pseudo` groups of near-equal size, for a reference with a single donor.
#' The groups differ by sampling noise only: the gene weights of MEAD then
#' measure the precision of the mean, not donor variation.
#'
#' @param n_pseudo Number of pseudo-individuals. Default `4L`.
#' @param seed Seed of the random split, or `NULL` (default) to use the
#'   current random-number state. The state of the caller is restored when
#'   `seed` is given.
#' @param types Order in which the types are split, which fixes the random
#'   draws. Default `sort(unique(cell_type))`.
#'
#' @return `pseudo_individuals()` returns an integer vector in
#'   `seq_len(n_pseudo)`, one label per cell; pass it, pasted to a prefix,
#'   as `individual`. A cell whose type is not in `types` gets `0`.
#'
#' @examples
#' pseudo_individuals(rep(c("A", "B"), each = 6), n_pseudo = 3L, seed = 1L)
#' @export
pseudo_individuals <- function(
  cell_type,
  n_pseudo = 4L,
  seed = NULL,
  types = sort(unique(cell_type))
) {
  if (anyNA(cell_type)) {
    cli::cli_abort("{.arg cell_type} must not contain missing values.")
  }
  if (
    !is.numeric(n_pseudo) ||
      length(n_pseudo) != 1L ||
      !(n_pseudo >= 1) ||
      n_pseudo != round(n_pseudo)
  ) {
    cli::cli_abort("{.arg n_pseudo} must be one positive integer.")
  }
  split_cells <- function() {
    out <- integer(length(cell_type))
    for (ty in types) {
      idx <- which(cell_type == ty)
      out[idx] <- sample(rep_len(seq_len(n_pseudo), length(idx)))
    }
    out
  }
  if (is.null(seed)) split_cells() else withr::with_seed(seed, split_cells())
}

#' RNA-Sieve: likelihood deconvolution with marginal intervals
#'
#' Wrapper around the Python package `rnasieve` 0.1.4 (Erdmann-Pham et al.,
#' 2021), which models the bulk counts of each gene as Gaussian with a mean
#' and variance derived from the single-cell count distribution of each
#' type, and maximises the likelihood over the simplex. Marginal confidence
#' intervals come from the Godambe sandwich of the package
#' (`compute_marginal_confidence_intervals()`).
#'
#' The Python runner (in `inst/python`, executed with `uv`,
#' [https://docs.astral.sh/uv/](https://docs.astral.sh/uv/); the first call
#' creates a cached environment and needs internet access) uses
#' `model_from_raw_counts()` with the cell trimming, the gene filter and the
#' library-size normalisation switched off, so that every method sees the
#' same panel; `trim_percent` and `gene_thresh` switch the first two back on
#' (`rnasieve` itself defaults to `0.02` and `0.2`). It also corrects the proportion update of `rnasieve` 0.1.4,
#' whose constraints are passed to `cp.Minimize()` instead of
#' `cp.Problem()`: under the pinned `cvxpy` that raises an error the
#' package swallows, so the proportions never leave their start. When the
#' averaged Hessian is ill-conditioned (condition number of 1e6 or more),
#' `rnasieve` subsamples genes and the released interval can collapse to
#' `[0, 1]`. The default interval is therefore the asymptotic Gaussian
#' interval of the paper, with the Godambe (sandwich) variance computed on
#' all genes; `interval = "released"` returns the one of the package, and
#' `"fisher"` the one of the inverse empirical Fisher information.
#'
#' @param bulk Numeric genes x samples matrix of bulk counts, with gene
#'   names as row names.
#' @param reference_counts Numeric cells x genes matrix of raw single-cell
#'   counts, with gene names as column names.
#' @param cell_type Cell-type label of each row of `reference_counts`.
#' @param intervals Logical. Attach marginal intervals as the attributes
#'   `lower` and `upper`? Default `TRUE`.
#' @param level Confidence level of the intervals. Default `0.95`.
#' @param interval Variance of the intervals: `"godambe"` (default),
#'   `"released"` or `"fisher"`, see Details.
#' @param trim_percent Fraction of the cells trimmed per type by `rnasieve`
#'   (its `trim_percent`), in `[0, 1)`. Default `0` (no trimming); `0.02` is
#'   the default of `rnasieve`.
#' @param gene_thresh Sparsity filter of `rnasieve` (its `gene_thresh`), in
#'   `[0, 1)`: a gene is kept when it is detected in more than this fraction
#'   of the cells of at least one type. Default `0` (no filter); `0.2` is the
#'   default of `rnasieve`. The proportions then rest on the kept genes only.
#'
#' @return A numeric types x samples matrix of cell proportions (rows are
#'   `sort(unique(cell_type))`), with the attributes `lower` and `upper`
#'   when `intervals = TRUE`.
#'
#' @examples
#' \dontrun{
#' deconvolute_rnasieve(bulk, reference_counts, cell_type)
#' }
#' @export
#' @seealso [deconvolute_redeconv()], [run_competitor_batch()]
#' @family competitors
deconvolute_rnasieve <- function(
  bulk,
  reference_counts,
  cell_type,
  intervals = TRUE,
  level = 0.95,
  trim_percent = 0,
  gene_thresh = 0,
  interval = c("godambe", "released", "fisher")
) {
  interval <- match.arg(interval)
  .competitor_uv("RNA-Sieve")
  bulk <- .competitor_bulk(bulk)
  ref <- .competitor_reference(bulk, reference_counts, cell_type)
  if (!is.logical(intervals) || length(intervals) != 1L || is.na(intervals)) {
    cli::cli_abort("{.arg intervals} must be {.code TRUE} or {.code FALSE}.")
  }
  if (!is.numeric(level) || length(level) != 1L || level <= 0 || level >= 1) {
    cli::cli_abort("{.arg level} must be a number in (0, 1).")
  }
  for (arg in c("trim_percent", "gene_thresh")) {
    value <- get(arg)
    if (
      !is.numeric(value) || length(value) != 1L || !(value >= 0 && value < 1)
    ) {
      cli::cli_abort("{.arg {arg}} must be a number in [0, 1).")
    }
  }
  types <- ref$types
  samples <- colnames(ref$bulk)
  codes <- paste0("type", seq_along(types))
  write_inputs <- function(dir) {
    b <- ref$bulk
    colnames(b) <- paste0("bulk_", seq_along(samples))
    .write_gene_table(b, file.path(dir, "bulk.csv"))
    for (k in seq_along(types)) {
      cells <- t(ref$counts[ref$cell_type == types[[k]], , drop = FALSE])
      colnames(cells) <- paste0("cell_", seq_len(ncol(cells)))
      .write_gene_table(cells, file.path(dir, sprintf("reference_%d.csv", k)))
    }
  }
  tables <- .run_single_python_scenario(
    "RNA-Sieve",
    "run_rnasieve.py",
    write_inputs,
    codes,
    extra_args = c(
      "--level",
      format(level, digits = 15),
      "--trim-percent",
      format(trim_percent, digits = 15),
      "--gene-thresh",
      format(gene_thresh, digits = 15)
    )
  )
  suffix <- if (interval == "released") "" else paste0("_", interval)
  relabel <- function(x) {
    if (is.null(x)) {
      return(NULL)
    }
    dimnames(x) <- list(types, samples)
    x
  }
  .competitor_output(
    relabel(tables$estimates),
    types,
    samples,
    lower = if (intervals) relabel(tables[[paste0("lower", suffix)]]),
    upper = if (intervals) relabel(tables[[paste0("upper", suffix)]])
  )
}

# --------------------------------------------------------------------------
# Batch runner for simulation scenarios ----
# --------------------------------------------------------------------------

.second_generation_methods <- c("MEAD", "RNA-Sieve", "ReDeconv")

#' Run MEAD, RNA-Sieve and ReDeconv on a batch of scenarios
#'
#' Runs the three second-generation competitors on a list of simulated
#' scenarios and returns one long table. Every method runs from its
#' authors' code, with gene selection and preprocessing filters switched
#' off (the scenarios are synthetic) and every other default kept. MEAD is
#' fitted in R with [deconvolute_mead()]-style settings, RNA-Sieve and
#' ReDeconv by the Python runners of `inst/python` (see
#' [deconvolute_rnasieve()] and [deconvolute_redeconv()] for their models
#' and for the use of `uv`). The scenarios are independent fits.
#'
#' MEAD takes `R01` from `MEAD::get_R01(bulk, alpha = 0.1)` on the bulks of
#' the scenario and falls back to `R01 = NULL`, recording the route in
#' `status`. Its estimates and intervals (`MEAD::get_ci()`) are on the scale
#' of cell proportions, as in [deconvolute_mead()]. RNA-Sieve additionally returns the Fisher and Godambe
#' intervals recomputed on all genes, because the released interval collapses
#' to `[0, 1]` when the averaged Hessian is ill-conditioned.
#'
#' @param scenarios List of scenarios. Each is a list with `scenario_id`,
#'   `bulk` (genes x samples matrix, gene row names), `reference` (named
#'   list, one genes x cells matrix per cell type), `individual` (named
#'   list, the individual of each reference column), `mean_signature_matrix`
#'   (genes x types) and `Sigma` (genes x genes x types). The last two give
#'   the ReDeconv moments.
#' @param methods Subset of `c("MEAD", "RNA-Sieve", "ReDeconv")`.
#' @param level Confidence level of the intervals. Default `0.95`.
#' @param python_dir Directory of the uv project that holds the runners.
#'   Default: `inst/python` of the installed package.
#' @param workers Number of processes of the Python runners. MEAD follows
#'   the active [future::plan()].
#'
#' @return A tibble with `scenario_id`, `algorithm`, `replicate`,
#'   `celltype`, `estimate`, `lower`, `upper`, `elapsed_sec` (scenario time
#'   divided by its number of bulk samples) and `status`; RNA-Sieve rows add
#'   `lower_fisher`, `upper_fisher`, `lower_godambe` and `upper_godambe`.
#'
#' @examples
#' \dontrun{
#' run_competitor_batch(scenarios, methods = "RNA-Sieve", workers = 2L)
#' }
#' @export
#' @seealso [deconvolute_mead()], [deconvolute_rnasieve()],
#'   [deconvolute_redeconv()]
#' @family competitors
run_competitor_batch <- function(
  scenarios,
  methods = .second_generation_methods,
  level = 0.95,
  python_dir = .competitor_python_dir(),
  workers = 1L
) {
  methods <- match.arg(methods, .second_generation_methods, several.ok = TRUE)
  if (!is.numeric(level) || length(level) != 1L || level <= 0 || level >= 1) {
    cli::cli_abort("{.arg level} must be a number in (0, 1).")
  }
  scenarios <- lapply(scenarios, .check_competitor_scenario)
  ids <- vapply(scenarios, `[[`, character(1), "scenario_id")
  if (anyDuplicated(ids)) {
    cli::cli_abort("{.field scenario_id} must be unique across scenarios.")
  }

  python_methods <- intersect(methods, c("RNA-Sieve", "ReDeconv"))
  results <- list()
  if (length(python_methods) > 0L) {
    work_dir <- withr::local_tempdir(pattern = "decovart_competitors_")
    in_dir <- file.path(work_dir, "input")
    .write_competitor_inputs(scenarios, in_dir)
    for (method in python_methods) {
      started <- proc.time()[["elapsed"]]
      results[[method]] <- .run_python_competitor(
        method,
        scenarios,
        in_dir,
        file.path(work_dir, method),
        level,
        python_dir,
        workers
      )
      .log_competitor(method, results[[method]], started)
    }
  }
  if ("MEAD" %in% methods) {
    .check_competitor_package("furrr", "run_competitor_batch")
    started <- proc.time()[["elapsed"]]
    cli::cli_alert_info("MEAD: {length(scenarios)} scenarios.")
    results[["MEAD"]] <- dplyr::bind_rows(furrr::future_map(
      scenarios,
      .run_mead_scenario,
      level = level,
      .options = furrr::furrr_options(seed = TRUE)
    ))
    .log_competitor("MEAD", results[["MEAD"]], started)
  }
  dplyr::bind_rows(results[intersect(.second_generation_methods, methods)])
}

#' @noRd
.check_competitor_scenario <- function(scenario) {
  required <- c(
    "scenario_id",
    "bulk",
    "reference",
    "individual",
    "mean_signature_matrix",
    "Sigma"
  )
  missing <- setdiff(required, names(scenario))
  if (length(missing) > 0L) {
    cli::cli_abort("Each scenario needs {.field {missing}}.")
  }
  scenario$scenario_id <- as.character(scenario$scenario_id)
  bulk <- as.matrix(scenario$bulk)
  if (is.null(rownames(bulk))) {
    rownames(bulk) <- paste0("gene_", seq_len(nrow(bulk)))
  }
  colnames(bulk) <- paste0("bulk_", seq_len(ncol(bulk)))
  mu <- as.matrix(scenario$mean_signature_matrix)
  celltypes <- colnames(mu)
  if (is.null(celltypes)) {
    cli::cli_abort(
      "{.field mean_signature_matrix} needs cell-type column names."
    )
  }
  if (!setequal(names(scenario$reference), celltypes)) {
    cli::cli_abort(
      "{.field reference} must be named by the cell types of {.field mean_signature_matrix}."
    )
  }
  if (nrow(mu) != nrow(bulk) || dim(scenario$Sigma)[1L] != nrow(bulk)) {
    cli::cli_abort("Bulk, means and covariances must share the genes.")
  }
  rownames(mu) <- rownames(bulk)
  scenario$reference <- lapply(scenario$reference[celltypes], function(x) {
    x <- as.matrix(x)
    if (nrow(x) != nrow(bulk)) {
      cli::cli_abort("Every reference matrix must have one row per gene.")
    }
    rownames(x) <- rownames(bulk)
    x
  })
  scenario$individual <- scenario$individual[celltypes]
  scenario$bulk <- bulk
  scenario$mean_signature_matrix <- mu
  scenario
}

#' @noRd
.write_competitor_inputs <- function(scenarios, in_dir) {
  dir.create(in_dir, recursive = TRUE, showWarnings = FALSE)
  ids <- vapply(scenarios, `[[`, character(1), "scenario_id")
  utils::write.csv(
    data.frame(scenario_id = ids),
    file.path(in_dir, "manifest.csv"),
    row.names = FALSE
  )
  for (scenario in scenarios) {
    scenario_dir <- file.path(in_dir, scenario$scenario_id)
    dir.create(scenario_dir, showWarnings = FALSE)
    celltypes <- colnames(scenario$mean_signature_matrix)
    .write_gene_table(scenario$bulk, file.path(scenario_dir, "bulk.csv"))
    utils::write.csv(
      data.frame(celltype = celltypes),
      file.path(scenario_dir, "celltypes.csv"),
      row.names = FALSE
    )
    for (k in seq_along(celltypes)) {
      .write_gene_table(
        scenario$reference[[k]],
        file.path(scenario_dir, sprintf("reference_%d.csv", k))
      )
    }
    sd <- sqrt(apply(scenario$Sigma, 3L, diag))
    dimnames(sd) <- dimnames(scenario$mean_signature_matrix)
    .write_gene_table(
      scenario$mean_signature_matrix,
      file.path(scenario_dir, "signature_mean.csv")
    )
    .write_gene_table(sd, file.path(scenario_dir, "signature_sd.csv"))
  }
  invisible(in_dir)
}

#' @noRd
.run_python_competitor <- function(
  method,
  scenarios,
  in_dir,
  out_dir,
  level,
  python_dir,
  workers = 1L
) {
  script <- switch(
    method,
    "RNA-Sieve" = "run_rnasieve.py",
    "ReDeconv" = "run_redeconv.py"
  )
  extra_args <- if (identical(method, "RNA-Sieve")) {
    c("--level", format(level, digits = 15))
  } else {
    character()
  }
  # One line per finished scenario goes to stdout; tracebacks go to the
  # runner log in `out_dir`.
  status <- .run_python_runner(
    method,
    script,
    in_dir,
    out_dir,
    python_dir = python_dir,
    extra_args = extra_args,
    workers = workers
  )

  dplyr::bind_rows(lapply(scenarios, function(scenario) {
    row <- status[status$scenario_id == scenario$scenario_id, , drop = FALSE]
    n_bulk <- ncol(scenario$bulk)
    celltypes <- colnames(scenario$mean_signature_matrix)
    if (nrow(row) != 1L || row$status != "ok") {
      message <- if (nrow(row) == 1L) row$message else "no status reported"
      return(.competitor_rows(
        scenario$scenario_id,
        method,
        celltypes,
        n_bulk,
        estimate = NULL,
        elapsed = if (nrow(row) == 1L) row$elapsed_sec else NA_real_,
        status = paste("error:", message)
      ))
    }
    scenario_out <- file.path(out_dir, scenario$scenario_id)
    read_table <- function(name) {
      .read_runner_table(file.path(scenario_out, name), celltypes)
    }
    .competitor_rows(
      scenario$scenario_id,
      method,
      celltypes,
      n_bulk,
      estimate = read_table("estimates.csv"),
      lower = read_table("lower.csv"),
      upper = read_table("upper.csv"),
      extra = Filter(
        Negate(is.null),
        list(
          lower_fisher = read_table("lower_fisher.csv"),
          upper_fisher = read_table("upper_fisher.csv"),
          lower_godambe = read_table("lower_godambe.csv"),
          upper_godambe = read_table("upper_godambe.csv")
        )
      ),
      elapsed = row$elapsed_sec,
      status = "ok"
    )
  }))
}

# One log line per competitor: scenarios fitted, failures and wall time.
#' @noRd
.log_competitor <- function(method, rows, started) {
  status <- unique(rows[c("scenario_id", "status")])
  # MEAD's status also records its route ("ok; get_R01(...)"); failures
  # start with "error".
  failed <- status$scenario_id[startsWith(status$status, "error")]
  elapsed <- round(proc.time()[["elapsed"]] - started)
  cli::cli_alert_success(
    "{method}: {nrow(status)} scenarios in {elapsed} s, {length(failed)} failed."
  )
  if (length(failed) > 0L) {
    cli::cli_alert_warning("{method} failed on {.val {failed}}.")
  }
}

#' @noRd
.run_mead_scenario <- function(scenario, level) {
  celltypes <- colnames(scenario$mean_signature_matrix)
  n_bulk <- ncol(scenario$bulk)
  counts <- do.call(cbind, scenario$reference)
  colnames(counts) <- paste0("cell_", seq_len(ncol(counts)))
  cell_type <- rep(celltypes, vapply(scenario$reference, ncol, integer(1)))
  individual <- unlist(scenario$individual, use.names = FALSE)

  started <- proc.time()[["elapsed"]]
  fitted <- tryCatch(
    .fit_mead(
      scenario$bulk,
      counts,
      cell_type,
      individual,
      celltypes,
      size = .panel_cell_size(
        scenario$mean_signature_matrix,
        rownames(scenario$bulk),
        celltypes
      )
    ),
    error = function(e) e
  )
  elapsed <- proc.time()[["elapsed"]] - started
  if (inherits(fitted, "error")) {
    return(.competitor_rows(
      scenario$scenario_id,
      "MEAD",
      celltypes,
      n_bulk,
      estimate = NULL,
      elapsed = elapsed,
      status = paste0("error: ", conditionMessage(fitted))
    ))
  }
  fit <- fitted$fit
  ci <- MEAD::get_ci(fit, alpha = 1 - level)
  .competitor_rows(
    scenario$scenario_id,
    "MEAD",
    celltypes,
    n_bulk,
    estimate = fit$p_hat[celltypes, , drop = FALSE],
    lower = t(ci$ci_l)[celltypes, , drop = FALSE],
    upper = t(ci$ci_r)[celltypes, , drop = FALSE],
    elapsed = elapsed,
    status = paste0("ok; ", fitted$route)
  )
}

# One row per (bulk column, cell type); NULL matrices give NA columns.
#' @noRd
.competitor_rows <- function(
  scenario_id,
  algorithm,
  celltypes,
  n_bulk,
  estimate,
  lower = NULL,
  upper = NULL,
  extra = list(),
  elapsed,
  status
) {
  as_values <- function(x) {
    if (is.null(x)) {
      return(rep(NA_real_, n_bulk * length(celltypes)))
    }
    as.numeric(x)
  }
  rows <- tibble::tibble(
    scenario_id = scenario_id,
    algorithm = algorithm,
    replicate = rep(seq_len(n_bulk), each = length(celltypes)),
    celltype = rep(celltypes, times = n_bulk),
    estimate = as_values(estimate),
    lower = as_values(lower),
    upper = as_values(upper),
    elapsed_sec = elapsed / n_bulk,
    status = status
  )
  for (name in names(extra)) {
    rows[[name]] <- as_values(extra[[name]])
  }
  rows
}
