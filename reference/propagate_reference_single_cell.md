# Propagate the error of the reference into single-cell intervals

[`deconvolute_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_single_cell.md)
plugs in estimated reference moments and its intervals treat them as
known. This function redraws the moments from their sampling law, refits
every bulk at each draw, and combines two variances in ILR coordinates,
by the law of total variance: the one of the fit at the supplied moments
(bulk noise) and the one of the refits (reference error), as proposed by
Di Mari and Kuha (2026) for two-step estimators. The scale factors stay
profiled out, so the number of cells in the bulk is not needed.

Noise in the reference means also biases the composition, towards the
share of each cell type among the reference cells. A redraw adds that
noise a second time, so the mean shift of the refits estimates the bias;
`bias_correct = TRUE` subtracts it. The correction is first order: it
removes part of the bias when the cell types are hard to separate.

## Usage

``` r
propagate_reference_single_cell(
  y,
  mean_signature_matrix,
  Sigma,
  n_reference_cells,
  lambda = 0,
  n_draws = 100L,
  level = 0.95,
  bias_correct = TRUE,
  epsilon = 1e-06,
  itmax = 1000L,
  optimiser = c("lbfgsb", "newton", "marquardt")
)
```

## Arguments

- y:

  Bulk profile, or a gene-by-sample matrix of bulk profiles.

- mean_signature_matrix:

  Reference mean, \\G\times J\\.

- Sigma:

  Cell-level covariances, \\G\times G\times J\\.

- n_reference_cells:

  Number of reference cells of each type: one value, or one per column
  of `mean_signature_matrix`.

- lambda:

  Shrinkage intensity in \\\[0,1\]\\ used to estimate `Sigma`, one value
  or one per cell type. It must be positive when a cell type has no more
  cells than genes.

- n_draws:

  Number of reference draws.

- level:

  Confidence level.

- bias_correct:

  Subtract the mean shift of the refits?

- epsilon:

  Relative tolerance on the log-likelihood (L-BFGS-B), or on the
  log-likelihood and the step (Newton, Marquardt-Levenberg).

- itmax:

  Maximum number of iterations, an upper bound that a fit seldom
  reaches. L-BFGS-B can need several hundred iterations when the
  reference does not match the bulk sample; a fit that stops at the
  limit lies below the maximum, returns `convergence = 1` and gives a
  warning.

- optimiser:

  `"lbfgsb"` (default; L-BFGS-B on the closed simplex), `"newton"`
  (trust-region Newton in ILR coordinates) or `"marquardt"`
  (Marquardt-Levenberg in ILR coordinates).

## Value

A list with one row (or one array slice) per bulk: `estimate` (plug-in
composition), `estimate_corrected`, `interval` (type by bound by bulk),
`vcov_bulk` and `vcov_reference` (the two variances of the ILR
coordinates), `rho_draws` (coordinate by bulk by draw) and `n_failed`,
the refits that errored or stopped on a face of the simplex. The
interval is `NA`, with a warning, for a bulk whose own fit lies on a
face; `optimiser = "newton"` keeps every estimate inside the simplex.

## Details

At each draw, cell type \\j\\ receives `n_reference_cells[j]` Gaussian
cells with the supplied moments; their mean and their covariance, shrunk
towards its diagonal by `lambda`, replace the reference. All bulks share
the same draws, because a reference error moves them together: use
`rho_draws` for the covariance between bulks.

The draw covers the sampling of the cells only. It ignores the
variability between donors, which one reference sample cannot show. As a
sensitivity analysis, replace \\C_j\\ by the effective number
\\C_j/\\1+(C_j-1)\mathrm{ICC}\\\\ for an assumed intra-donor
correlation.
[`reference_bootstrap_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/reference_bootstrap_single_cell.md)
resamples the observed cells or donors instead and returns percentile
intervals, without bias correction.

## References

Di Mari R, Kuha J (2026). Estimating the variance-covariance matrix of
two-step estimates of latent variable models: a general simulation-based
approach. *Statistical Analysis and Data Mining*.
[doi:10.1002/sam.70094](https://doi.org/10.1002/sam.70094)

## See also

[`confint_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/confint_single_cell.md),
[`reference_bootstrap_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/reference_bootstrap_single_cell.md)

Other decovart_inference:
[`bootstrap_population()`](https://bastienchassagnol.github.io/DeCovarT/reference/bootstrap_population.md),
[`bootstrap_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/bootstrap_single_cell.md),
[`boundary_diagnostics()`](https://bastienchassagnol.github.io/DeCovarT/reference/boundary_diagnostics.md),
[`chi_bar_square_pvalue()`](https://bastienchassagnol.github.io/DeCovarT/reference/chi_bar_square_pvalue.md),
[`confint_ilr_backtransform()`](https://bastienchassagnol.github.io/DeCovarT/reference/confint_ilr_backtransform.md),
[`confint_population()`](https://bastienchassagnol.github.io/DeCovarT/reference/confint_population.md),
[`confint_profile_population()`](https://bastienchassagnol.github.io/DeCovarT/reference/confint_profile_population.md),
[`confint_profile_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/confint_profile_single_cell.md),
[`confint_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/confint_single_cell.md),
[`equivariance_check_population()`](https://bastienchassagnol.github.io/DeCovarT/reference/equivariance_check_population.md),
[`expected_vcov_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/expected_vcov_single_cell.md),
[`fit_firth_population()`](https://bastienchassagnol.github.io/DeCovarT/reference/fit_firth_population.md),
[`fit_firth_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/fit_firth_single_cell.md),
[`lrt_population()`](https://bastienchassagnol.github.io/DeCovarT/reference/lrt_population.md),
[`lrt_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/lrt_single_cell.md),
[`multistart_population()`](https://bastienchassagnol.github.io/DeCovarT/reference/multistart_population.md),
[`reference_bootstrap_population()`](https://bastienchassagnol.github.io/DeCovarT/reference/reference_bootstrap_population.md),
[`reference_bootstrap_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/reference_bootstrap_single_cell.md),
[`restricted_mle_population()`](https://bastienchassagnol.github.io/DeCovarT/reference/restricted_mle_population.md),
[`restricted_mle_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/restricted_mle_single_cell.md)

## Examples

``` r
mu <- cbind(ct1 = c(2, 2, 0.2, 0.2), ct2 = c(0.2, 0.2, 3, 3))
sigma <- array(rep(diag(0.05, 4), 2), c(4, 4, 2))
y <- 20 * drop(mu %*% c(0.7, 0.3)) + c(0.3, -0.2, 0.1, -0.1)
withr::local_seed(1)
propagate_reference_single_cell(y, mu, sigma,
  n_reference_cells = 50, n_draws = 5
)$interval
#> , , 1
#> 
#>          2.5%     97.5%
#> ct1 0.6872309 0.7077934
#> ct2 0.2922066 0.3127691
#> 
```
