# Boundary and stationarity diagnostics for one DeCovarT fit

Separates three claims that a bare optimiser return code conflates: the
solver stopped, the iterate is genuinely stationary with the right local
curvature, and the estimate sits close to a simplex face. None of them
implies global uniqueness, which the DeCovarT log-likelihood does not
have for a single observed sample (see
[`vignette("01-2-population-inference")`](https://bastienchassagnol.github.io/DeCovarT/articles/01-2-population-inference.md)).

## Usage

``` r
boundary_diagnostics(
  p,
  y,
  mean_signature_matrix,
  Sigma,
  boundary_tol = 1e-08,
  score_tol = 1e-04
)
```

## Arguments

- p:

  Estimated proportions of length \\J\\.

- y:

  Numeric vector (or one-column matrix)
  \\\boldsymbol{y}\in\mathbb{R}^{G}\\.

- mean_signature_matrix:

  Numeric matrix \\\boldsymbol{\mu}\in\mathcal{M}\_{G\times J}\\
  (plug-in means).

- Sigma:

  Array of cell-type covariances in \\\mathcal{M}\_{G\times G\times
  J}\\.

- boundary_tol:

  Threshold on \\\min_j\hat{p}\_j\\ below which the estimate is flagged
  as near-boundary.

- score_tol:

  Threshold on the ILR score norm below which the iterate counts as
  stationary.

## Value

A one-row data frame of diagnostics.

## Details

Reported fields are the ILR score norm
\\\lVert\nabla\_{\boldsymbol{z}}\ell\rVert\\, the extreme eigenvalues
\\\lambda\_{\min}(\mathbf{H}\_{\boldsymbol{z}})\\ and
\\\lambda\_{\max}(\mathbf{H}\_{\boldsymbol{z}})\\ of the ILR Hessian (a
local maximum requires the Hessian to be negative definite, so both must
be strictly negative; \\\lambda\_{\min}\<0\<\lambda\_{\max}\\ is a
saddle), `boundary_distance` \\=\min_j\hat{p}\_j\\, and the flags
`near_boundary` and `local_maximum`.

`boundary_tol` is a **statistical** warning threshold for Wald / ILR
linearisation, deliberately much larger than the machine-precision guard
that decides whether a logarithm is representable. A fit with
\\\min_j\hat{p}\_j\ll 1\\ is not evidence of optimiser failure: the
solver may be correctly approaching a genuine boundary optimum. It *is*
evidence that interior Wald intervals should be replaced by the profile
or boundary-calibrated tests of
[`lrt_population()`](https://bastienchassagnol.github.io/DeCovarT/reference/lrt_population.md)
and
[`confint_profile_population()`](https://bastienchassagnol.github.io/DeCovarT/reference/confint_profile_population.md).

## See also

[`fit_population()`](https://bastienchassagnol.github.io/DeCovarT/reference/fit_population.md),
[`lrt_population()`](https://bastienchassagnol.github.io/DeCovarT/reference/lrt_population.md)

Other decovart_inference:
[`bootstrap_population()`](https://bastienchassagnol.github.io/DeCovarT/reference/bootstrap_population.md),
[`bootstrap_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/bootstrap_single_cell.md),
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
mu <- matrix(c(20, 40, 15, 40, 20, 25), nrow = 3)
colnames(mu) <- paste0("ct", 1:2)
Sigma <- array(c(diag(3), diag(3)), dim = c(3, 3, 2))
y <- drop(mu %*% c(0.6, 0.4))
boundary_diagnostics(c(0.6, 0.4), y, mu, Sigma)
#>   boundary_distance near_boundary score_norm min_eigenvalue max_eigenvalue
#> 1               0.4         FALSE  0.3916284      -200.5008      -200.5008
#>   local_maximum
#> 1         FALSE
```
