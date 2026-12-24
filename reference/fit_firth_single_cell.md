# Firth fit of one single-cell bulk sample

Maximises the profile log-likelihood plus half the log determinant of
the observed profile information. The penalty uses the negative profile
Hessian, not an expected Fisher matrix. Scales stay concentrated out, so
the penalty does not add a third free scale. With `mean_scale` and
`variance_scale` the scales are known instead: the log-likelihood and
the penalty are those of the fixed-scale model.

## Usage

``` r
fit_firth_single_cell(
  y,
  mean_signature_matrix,
  Sigma,
  epsilon = 1e-08,
  itmax = 80L,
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

  Optional fixed scales. Supply both or neither.

## Value

A list with `coefficients`, `rho`, `loglik`, `penalty`,
`penalised_loglik`, `mean_scale`, `variance_scale` and `convergence`.

## See also

[`confint_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/confint_single_cell.md),
[`fit_firth_population()`](https://bastienchassagnol.github.io/DeCovarT/reference/fit_firth_population.md)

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
fit_firth_single_cell(y, mu, sigma)$coefficients
#>       ct1       ct2 
#> 0.7053266 0.2946734 
```
