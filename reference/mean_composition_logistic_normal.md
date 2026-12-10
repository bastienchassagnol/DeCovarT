# Mean composition of a logistic-normal law

\\\boldsymbol{\pi}=E\\\boldsymbol{\psi}(\boldsymbol{Z})\\ for
\\\boldsymbol{Z}\sim\mathcal{N}\_{J-1}(\boldsymbol{\beta},
\boldsymbol{\Xi})\\ and
\\\boldsymbol{\psi}(\boldsymbol{z})=\operatorname{softmax}
(\mathbf{V}\boldsymbol{z})\\. By Jensen's inequality
\\\boldsymbol{\pi}\\ differs from
\\\boldsymbol{\psi}(\boldsymbol{\beta})\\ as soon as
\\\boldsymbol{\Xi}\neq\mathbf{0}\\. The expectation is a weighted sum
over the fixed nodes of
[`standard_normal_nodes()`](https://bastienchassagnol.github.io/DeCovarT/reference/standard_normal_nodes.md).

## Usage

``` r
mean_composition_logistic_normal(
  location,
  covariance = NULL,
  V = NULL,
  nodes = NULL,
  ...
)
```

## Arguments

- location:

  ILR location \\\boldsymbol{\beta}\\ (length \\J-1\\).

- covariance:

  \\(J-1)\times(J-1)\\ covariance \\\boldsymbol{\Xi}\\, or `NULL` for
  zero.

- V:

  ILR basis;
  [`helmert_basis()`](https://bastienchassagnol.github.io/DeCovarT/reference/helmert_basis.md)
  by default.

- nodes:

  Output of
  [`standard_normal_nodes()`](https://bastienchassagnol.github.io/DeCovarT/reference/standard_normal_nodes.md);
  built from `...` when `NULL`.

- ...:

  Passed to
  [`standard_normal_nodes()`](https://bastienchassagnol.github.io/DeCovarT/reference/standard_normal_nodes.md).

## Value

Numeric vector \\\boldsymbol{\pi}\\ on the simplex.

## See also

Other decovart_group_inference:
[`contrast_composition_groups()`](https://bastienchassagnol.github.io/DeCovarT/reference/contrast_composition_groups.md),
[`fit_composition_groups()`](https://bastienchassagnol.github.io/DeCovarT/reference/fit_composition_groups.md),
[`integration_nodes_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/integration_nodes_single_cell.md),
[`log_marginal_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/log_marginal_single_cell.md),
[`standard_normal_nodes()`](https://bastienchassagnol.github.io/DeCovarT/reference/standard_normal_nodes.md),
[`test_composition_groups()`](https://bastienchassagnol.github.io/DeCovarT/reference/test_composition_groups.md)

## Examples

``` r
mean_composition_logistic_normal(c(0, 0), diag(0.5, 2))
#> [1] 0.3333335 0.3333335 0.3333330
isometric_logistic(c(0, 0))
#> [1] 0.3333333 0.3333333 0.3333333
```
