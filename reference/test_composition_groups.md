# Omnibus test of a composition change between two groups

Likelihood-ratio statistic
\\T\_{\mathrm{LR}}=2\\\ell(\hat{\boldsymbol{\theta}})-
\ell(\hat{\boldsymbol{\theta}}\_0)\\\\ of
[`fit_composition_groups()`](https://bastienchassagnol.github.io/DeCovarT/reference/fit_composition_groups.md)
for \\H_0:\boldsymbol{\beta}\_1=\mathbf{0}\\ (`estimand = "ilr"`) or
\\H_0:\mathbf{V}^{\top}(\boldsymbol{\pi}\_1-\boldsymbol{\pi}\_0)=\mathbf{0}\\
(`estimand = "proportion"`), both with \\d=J-1\\ constraints. The
reference law is \\\chi^2_d\\ (Wilks) and, with
`calibration = "bootstrap"`, a parametric bootstrap under the fitted
null that keeps each \\\boldsymbol{U}\_i\\ fixed (summary level,
Gaussian marginal only), with Monte Carlo p-value \\(1+\\\\T_b\ge
T\\)/(B+1)\\. With one variance per group, the `"proportion"` null has
no closed form: it is solved at every evaluation, so the bootstrap is
slower than with `covariance = "spherical"`; use `cores`.

## Usage

``` r
test_composition_groups(
  rho,
  vcov_rho = NULL,
  group,
  covariance = c("spherical_group", "spherical", "diagonal", "none"),
  estimand = c("proportion", "ilr"),
  marginal = c("gaussian", "nodes"),
  integration_nodes = NULL,
  nodes = NULL,
  calibration = c("chisq", "bootstrap"),
  n_boot = 1000L,
  cores = 1L,
  seed = 1L,
  cell_types = NULL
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

- estimand:

  `"proportion"` or `"ilr"`.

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

- calibration:

  `"chisq"` or `"bootstrap"` (both are reported with the bootstrap).

- n_boot:

  Bootstrap replicates.

- cores:

  Forked workers for the bootstrap
  ([`parallel::mclapply()`](https://rdrr.io/r/parallel/mclapply.html)).

- seed:

  Seed of the jittered starts.

- cell_types:

  Optional names of the \\J\\ types.

## Value

A list with `table` (one row: `statistic`, `df`, `p_chisq`, `p_boot`,
`n_boot`), `full`, `null` and `boot` (bootstrap statistics).

## See also

Other decovart_group_inference:
[`contrast_composition_groups()`](https://bastienchassagnol.github.io/DeCovarT/reference/contrast_composition_groups.md),
[`fit_composition_groups()`](https://bastienchassagnol.github.io/DeCovarT/reference/fit_composition_groups.md),
[`integration_nodes_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/integration_nodes_single_cell.md),
[`log_marginal_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/log_marginal_single_cell.md),
[`mean_composition_logistic_normal()`](https://bastienchassagnol.github.io/DeCovarT/reference/mean_composition_logistic_normal.md),
[`standard_normal_nodes()`](https://bastienchassagnol.github.io/DeCovarT/reference/standard_normal_nodes.md)

## Examples

``` r
rho <- rbind(c(0.1, 0.0), c(0.2, -0.1), c(0.0, 0.1),
             c(0.8, 0.3), c(0.7, 0.2), c(0.9, 0.4))
U <- rep(list(diag(0.01, 2)), 6)
test_composition_groups(rho, U, group = rep(0:1, each = 3))$table
#>     estimand      covariance marginal statistic df      p_chisq p_boot n_boot
#> 1 proportion spherical_group gaussian   21.9737  2 1.692279e-05     NA      0
```
