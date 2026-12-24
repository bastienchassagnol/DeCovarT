# Parametric bootstrap for one single-cell bulk sample

Draws \\\boldsymbol{Y}^{(b)}\sim\mathcal{N}(\hat
c\tilde{\boldsymbol{\mu}}
\hat{\boldsymbol{p}},\hat\phi\boldsymbol{S}\_W(\hat{\boldsymbol{p}}))\\
and refits the profile model. Percentile intervals are returned for the
composition and for the two scales. The reference moments stay fixed.

With `mean_scale` and `variance_scale`, the scales are known: every
replicate is drawn at those scales and refitted with them held fixed.
`n_cells_sdlog > 0` then propagates an uncertain cell count: each
replicate multiplies both scales (\\c=an\\ and \\\phi=a^2n\\ are linear
in \\n\\) by a log-normal factor of mean one and that log-scale standard
deviation before drawing, and still refits at the supplied scales.

## Usage

``` r
bootstrap_single_cell(
  y,
  mean_signature_matrix,
  Sigma,
  n_boot = 200L,
  level = 0.95,
  epsilon = 1e-06,
  itmax = 1000L,
  optimiser = c("lbfgsb", "newton", "marquardt"),
  mean_scale = NULL,
  variance_scale = NULL,
  n_cells_sdlog = 0
)
```

## Arguments

- y:

  Bulk vector of length \\G\\.

- mean_signature_matrix:

  Reference mean, \\G\times J\\.

- Sigma:

  Cell-level covariances, \\G\times G\times J\\.

- n_boot:

  Number of replicates.

- level:

  Confidence level.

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

  Passed to
  [`deconvolute_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_single_cell.md)
  for the fit and every refit, so the bootstrap matches the estimator
  being assessed.

- mean_scale, variance_scale:

  Optional fixed scales. Supply both or neither.

- n_cells_sdlog:

  Log-scale standard deviation of the cell count, used with known scales
  only.

## Value

A list with `estimates`, `interval`, `n_failed` (refits that errored,
left as `NA` columns), `scales`, `scale_interval` and `fit`. `scales`
and `scale_interval` have rows `mean_scale` (\\c\\), `variance_scale`
(\\\phi\\), `platform_scale_a` (\\a=\phi/c\\) and `cell_count_n`
(\\n=c^{2}/\phi\\).

## See also

[`confint_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/confint_single_cell.md),
[`bootstrap_population()`](https://bastienchassagnol.github.io/DeCovarT/reference/bootstrap_population.md)

Other decovart_inference:
[`bootstrap_population()`](https://bastienchassagnol.github.io/DeCovarT/reference/bootstrap_population.md),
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
[`propagate_reference_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/propagate_reference_single_cell.md),
[`reference_bootstrap_population()`](https://bastienchassagnol.github.io/DeCovarT/reference/reference_bootstrap_population.md),
[`reference_bootstrap_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/reference_bootstrap_single_cell.md),
[`restricted_mle_population()`](https://bastienchassagnol.github.io/DeCovarT/reference/restricted_mle_population.md),
[`restricted_mle_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/restricted_mle_single_cell.md)

## Examples

``` r
mu <- matrix(c(2, 0.2, 0.2, 2, 0.2, 3, 0.2, 3), nrow = 4)
colnames(mu) <- c("ct1", "ct2")
sigma <- array(rep(diag(0.05, 4), 2), c(4, 4, 2))
y <- 20 * drop(mu %*% c(0.7, 0.3)) + c(0.3, -0.2, 0.1, -0.1)
withr::local_seed(1)
bootstrap_single_cell(y, mu, sigma, n_boot = 5)$interval
#>          2.5%     97.5%
#> ct1 0.7033580 0.7068358
#> ct2 0.2931642 0.2966420
```
