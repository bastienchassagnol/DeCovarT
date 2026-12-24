# Profile-likelihood intervals for one single-cell bulk sample

Inverts the likelihood-ratio test for one coordinate of the profile
log-likelihood. The two scales are concentrated out at every trial
value. An endpoint that lands on a face is not a Wilks interval; use
[`lrt_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/lrt_single_cell.md)
for a boundary null.

## Usage

``` r
confint_profile_single_cell(
  y,
  mean_signature_matrix,
  Sigma,
  level = 0.95,
  celltypes = colnames(mean_signature_matrix),
  variance = c("ml", "reml"),
  epsilon = 1e-08,
  itmax = 1000L,
  mean_scale = NULL,
  variance_scale = NULL,
  contrast = NULL
)
```

## Arguments

- y:

  Bulk vector of length \\G\\.

- mean_signature_matrix:

  Reference mean, \\G\times J\\.

- Sigma:

  Cell-level covariances, \\G\times G\times J\\.

- level:

  Confidence level.

- celltypes:

  Cell types to profile. Defaults to every column.

- variance:

  `"ml"` (default) uses the \\\chi^2_1\\ cut-off. `"reml"` uses
  \\G\log\\1+F\_{1,\nu;1-\alpha}/\nu\\\\ with \\\nu=G-J\\, the exact
  cut-off of the profile likelihood ratio when a variance scale is
  profiled out of a linear model. Ignored when the scales are known.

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

  Optional known scales, as in
  [`restricted_mle_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/restricted_mle_single_cell.md);
  the interval then inverts the likelihood ratio at those scales with
  the \\\chi^2_1\\ cut-off.

- contrast:

  Optional linear contrasts \\\boldsymbol{u}^\top \boldsymbol{p}\\ to
  profile instead of the coordinates: a numeric vector of length \\J\\
  or a matrix with one row per contrast and one column per cell type.
  Each row must vary across cell types. The restricted fit holds
  \\\boldsymbol{u}^\top\boldsymbol{p}\\ fixed on the simplex, and the
  profile search runs over \\\[\min_j u_j, \max_j u_j\]\\. `celltypes`
  is then ignored.

## Value

A matrix with columns `estimate`, `lower` and `upper`, one row per cell
type, or per row of `contrast` when given.

## See also

[`confint_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/confint_single_cell.md),
[`lrt_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/lrt_single_cell.md)

Other decovart_inference:
[`bootstrap_population()`](https://bastienchassagnol.github.io/DeCovarT/reference/bootstrap_population.md),
[`bootstrap_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/bootstrap_single_cell.md),
[`boundary_diagnostics()`](https://bastienchassagnol.github.io/DeCovarT/reference/boundary_diagnostics.md),
[`chi_bar_square_pvalue()`](https://bastienchassagnol.github.io/DeCovarT/reference/chi_bar_square_pvalue.md),
[`confint_ilr_backtransform()`](https://bastienchassagnol.github.io/DeCovarT/reference/confint_ilr_backtransform.md),
[`confint_population()`](https://bastienchassagnol.github.io/DeCovarT/reference/confint_population.md),
[`confint_profile_population()`](https://bastienchassagnol.github.io/DeCovarT/reference/confint_profile_population.md),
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
confint_profile_single_cell(y, mu, sigma)
#>     estimate     lower     upper
#> ct1 0.705328 0.7025836 0.7080680
#> ct2 0.294672 0.2919320 0.2974164
```
