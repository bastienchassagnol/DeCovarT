# Expected-information covariance of the single-cell composition

Expected Fisher information of the single-cell model
\\\boldsymbol{y}\sim\mathcal{N}\_G(c\tilde{\boldsymbol{\mu}}\boldsymbol{p},
\phi\boldsymbol{S}\_W(\boldsymbol{p}))\\ at a composition
\\\boldsymbol{p}\\, with the two scales at their closed-form profile
values. The composition block is \$\$
I\_{p_jp_k}=\frac{c^2}{\phi}\tilde{\boldsymbol{\mu}}\_{\cdot j}^{\top}
\boldsymbol{W}\tilde{\boldsymbol{\mu}}\_{\cdot k}
+\frac12\operatorname{tr}(\boldsymbol{W}\boldsymbol{\Sigma}\_{W,j}
\boldsymbol{W}\boldsymbol{\Sigma}\_{W,k}),
\qquad\boldsymbol{W}=\boldsymbol{S}\_W(\boldsymbol{p})^{-1}, \$\$ the
scale blocks are those of
[`vignette("02-2-single-cell-inference")`](https://bastienchassagnol.github.io/DeCovarT/articles/02-2-single-cell-inference.md)
(\\I\_{c\phi}=0\\), and the Schur complement removing \\(c,\phi)\\ is
pushed to the ILR transformation by
\\\mathbf{J}\_{\boldsymbol{\psi}}=\mathbf{S}(\boldsymbol{p})\mathbf{V}\\.
[`vcov_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/vcov_single_cell.md)
returns the observed counterpart (inverse of minus the profile Hessian).
The expected version needs an interior composition: on a face
\\\mathbf{J}\_{\boldsymbol{\psi}}\\ loses rank and the information is
singular.

## Usage

``` r
expected_vcov_single_cell(p, y, mean_signature_matrix, Sigma)
```

## Arguments

- p:

  Composition on the open simplex, one entry per column of
  `mean_signature_matrix`.

- y:

  Bulk vector of length \\G\\.

- mean_signature_matrix:

  Reference mean, \\G\times J\\.

- Sigma:

  Cell-level covariances, \\G\times G\times J\\.

## Value

A list with `vcov_rho` (\\(J-1)\times(J-1)\\, ILR coordinates) and
`vcov` (\\J\times J\\, delta method to \\\boldsymbol{p}\\, rank
\\J-1\\).

## See also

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
mu <- matrix(c(20, 40, 15, 2, 40, 20, 25, 5, 10, 30, 5, 30), nrow = 4)
colnames(mu) <- c("ct1", "ct2", "ct3")
sigma <- array(rep(diag(4), 3), dim = c(4, 4, 3))
y <- 50 * drop(mu %*% c(0.5, 0.3, 0.2)) + c(3, -2, 1, -1)
expected_vcov_single_cell(c(0.5, 0.3, 0.2), y, mu, sigma)$vcov_rho
#>              [,1]         [,2]
#> [1,] 2.653917e-05 7.623583e-06
#> [2,] 7.623583e-06 3.744258e-05
```
