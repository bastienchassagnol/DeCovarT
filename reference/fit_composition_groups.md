# Logistic-normal model for two groups of single-cell fits

Second stage of the group comparison. Bulk \\i\\ contributes its ILR
estimate \\\hat{\boldsymbol{\rho}}\_i\\ and covariance
\\\boldsymbol{U}\_i\\ (`vcov_rho` of
[`deconvolute_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_single_cell.md),
which already carries the estimation of the two scales). Fit the bulks
with `optimiser = "newton"`: an exact zero has no ILR coordinates. With
\\D_i=\mathbb{I}(\text{bulk } i\text{ is treated})\\, \$\$
\boldsymbol{\rho}\_i\sim\mathcal{N}\_{J-1}(\boldsymbol{\beta}\_0+
\boldsymbol{\beta}\_1D_i,\boldsymbol{\Xi}\_{D_i}),\qquad
\hat{\boldsymbol{\rho}}\_i\mid\boldsymbol{\rho}\_i\sim
\mathcal{N}\_{J-1}(\boldsymbol{\rho}\_i,\boldsymbol{U}\_i). \$\$
`marginal = "gaussian"` integrates \\\boldsymbol{\rho}\_i\\ out in
closed form, giving
\\\mathcal{N}(\boldsymbol{\beta}\_0+\boldsymbol{\beta}\_1D_i,
\boldsymbol{\Xi}\_{D_i}+\boldsymbol{U}\_i)\\. `marginal = "nodes"`
integrates the profile likelihood of each bulk itself, from the fixed
nodes of
[`integration_nodes_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/integration_nodes_single_cell.md).
`vcov_rho = NULL` treats \\\hat{\boldsymbol{\rho}}\_i\\ as exact
(plug-in).

Covariances: `"spherical_group"` (default, \\\tau_d^2\mathbf{I}\\, one
variance per group), `"spherical"` (\\\tau^2\mathbf{I}\\, one variance
for both), `"diagonal"` (common diagonal) and `"none"`
(\\\boldsymbol{\Xi}\_d=\mathbf{0}\\). The default does not assume that
the two groups vary equally between samples. Nulls: `"ilr"`
(\\\boldsymbol{\beta}\_1=\mathbf{0}\\) and `"proportion"`
(\\\boldsymbol{\pi}\_1=\boldsymbol{\pi}\_0\\, mean compositions). With a
common covariance the two nulls coincide.

## Usage

``` r
fit_composition_groups(
  rho,
  vcov_rho = NULL,
  group,
  covariance = c("spherical_group", "spherical", "diagonal", "none"),
  null = c("none", "ilr", "proportion"),
  marginal = c("gaussian", "nodes"),
  integration_nodes = NULL,
  nodes = NULL,
  cell_types = NULL,
  V = NULL,
  n_starts = 3L,
  seed = 1L
)
```

## Arguments

- rho:

  \\N\times(J-1)\\ matrix of ILR estimates.

- vcov_rho:

  List of \\N\\ covariances \\\boldsymbol{U}\_i\\, a
  \\(J-1)\times(J-1)\times N\\ array, or `NULL`.

- group:

  Logical or 0/1 indicator \\D_i\\ (1 = treated arm).

- covariance:

  Between-sample covariance structure.

- null:

  `"none"` (full model), `"ilr"` or `"proportion"`.

- marginal:

  `"gaussian"` or `"nodes"`.

- integration_nodes:

  List of
  [`integration_nodes_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/integration_nodes_single_cell.md)
  results, one per bulk, for `marginal = "nodes"`.

- nodes:

  Standard normal nodes for the mean composition
  ([`standard_normal_nodes()`](https://bastienchassagnol.github.io/DeCovarT/reference/standard_normal_nodes.md)).
  By default, Gauss-Hermite of order 7 up to six ILR coordinates, and
  \\2^{14}\\ randomised Halton draws (shifted with `seed`) above six.

- cell_types:

  Optional names of the \\J\\ types.

- V:

  ILR basis;
  [`helmert_basis()`](https://bastienchassagnol.github.io/DeCovarT/reference/helmert_basis.md)
  by default.

- n_starts:

  Number of starts of the optimiser.

- seed:

  Seed of the jittered starts.

## Value

An object of class `decovart_groups`: `beta0`, `beta1`, `sd` (two rows,
between-sample standard deviations per coordinate), `mean_composition`
(\\\boldsymbol{\pi}\_0,\boldsymbol{\pi}\_1\\), `contrast`
(\\\boldsymbol{\vartheta}=\boldsymbol{\pi}\_1- \boldsymbol{\pi}\_0\\),
`loglik`, `par`, `vcov` (inverse Hessian of the free parameters, `NULL`
when singular), `convergence` and the inputs.

## See also

Other decovart_group_inference:
[`contrast_composition_groups()`](https://bastienchassagnol.github.io/DeCovarT/reference/contrast_composition_groups.md),
[`integration_nodes_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/integration_nodes_single_cell.md),
[`log_marginal_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/log_marginal_single_cell.md),
[`mean_composition_logistic_normal()`](https://bastienchassagnol.github.io/DeCovarT/reference/mean_composition_logistic_normal.md),
[`standard_normal_nodes()`](https://bastienchassagnol.github.io/DeCovarT/reference/standard_normal_nodes.md),
[`test_composition_groups()`](https://bastienchassagnol.github.io/DeCovarT/reference/test_composition_groups.md)

## Examples

``` r
rho <- rbind(c(0.1, 0.0), c(0.2, -0.1), c(0.0, 0.1),
             c(0.8, 0.3), c(0.7, 0.2), c(0.9, 0.4))
U <- rep(list(diag(0.01, 2)), 6)
fit <- fit_composition_groups(rho, U, group = rep(0:1, each = 3))
fit$contrast
#>      type1      type2      type3 
#>  0.2256165 -0.1220615 -0.1035551 
```
