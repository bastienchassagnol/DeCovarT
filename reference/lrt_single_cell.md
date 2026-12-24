# Likelihood-ratio test for one single-cell composition

Compares the profiled maximum with the maximum on `fixed` (passed as
`null_value`). An interior null uses Wilks' chi-square. A null on a face
uses the chi-bar-square mixture of
[`chi_bar_square_pvalue()`](https://bastienchassagnol.github.io/DeCovarT/reference/chi_bar_square_pvalue.md).
The two technical scales are profiled out under both hypotheses, so the
degrees of freedom count composition constraints only.

## Usage

``` r
lrt_single_cell(
  y,
  mean_signature_matrix,
  Sigma,
  null_value,
  n_boundary = NULL,
  boundary_tol = 1e-06,
  epsilon = 1e-08,
  itmax = 1000L,
  mean_scale = NULL,
  variance_scale = NULL
)
```

## Arguments

- y:

  Bulk vector of length \\G\\.

- mean_signature_matrix:

  Reference mean, \\G\times J\\.

- Sigma:

  Cell-level covariances, \\G\times G\times J\\.

- null_value:

  Named hypothesised ratios.

- n_boundary, boundary_tol:

  As in
  [`lrt_population()`](https://bastienchassagnol.github.io/DeCovarT/reference/lrt_population.md).

- epsilon:

  Relative tolerance on the log-likelihood (L-BFGS-B), or on the
  log-likelihood and the step (Newton, Marquardt-Levenberg).

- itmax:

  Maximum number of iterations, an upper bound that a fit seldom
  reaches. L-BFGS-B can need several hundred iterations when the
  reference does not match the bulk sample; a fit that stops at the
  limit lies below the maximum, returns `convergence = 1` and gives a
  warning.

- mean_scale, variance_scale:

  Optional known scales, held under both hypotheses (see
  [`restricted_mle_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/restricted_mle_single_cell.md)).

## Value

A one-row data frame, as for
[`lrt_population()`](https://bastienchassagnol.github.io/DeCovarT/reference/lrt_population.md).

## See also

[`confint_profile_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/confint_profile_single_cell.md),
[`lrt_population()`](https://bastienchassagnol.github.io/DeCovarT/reference/lrt_population.md)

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
y <- 20 * drop(mu %*% c(1, 0)) + c(0.2, -0.1, 0.05, 0.05)
lrt_single_cell(y, mu, sigma, null_value = c(ct2 = 0))
#>     statistic n_boundary df_interior p_value loglik_full loglik_null
#> ct2         0          1           0     0.5    8.127704    8.127704
#>                     calibration
#> ct2 chi-bar-square (Self-Liang)
```
