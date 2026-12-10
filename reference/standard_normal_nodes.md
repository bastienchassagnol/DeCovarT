# Fixed nodes of the standard normal in \\d\\ dimensions

Nodes \\\boldsymbol{\varepsilon}\_k\\ and weights \\w_k\\ such that
\\\sum_k w_k f(\boldsymbol{\varepsilon}\_k)\\ approximates \\E
f(\boldsymbol{\varepsilon})\\,
\\\boldsymbol{\varepsilon}\sim\mathcal{N}\_d(\mathbf{0},\mathbf{I})\\.
`"gauss_hermite"` is the tensor product of `order` one-dimensional
Gauss-Hermite nodes (\\\mathrm{order}^d\\ nodes); `"qmc"` maps a Halton
sequence of length `n_draws` through
[`stats::qnorm()`](https://rdrr.io/r/stats/Normal.html), with a
Cranley-Patterson random shift when `seed` is given; `"mc"` draws
`n_draws` normal vectors. The nodes are fixed, so every function
averaged over them is smooth in its parameters and can be optimised.

## Usage

``` r
standard_normal_nodes(
  d,
  method = c("gauss_hermite", "qmc", "mc"),
  order = 7L,
  n_draws = 1024L,
  seed = NULL
)
```

## Arguments

- d:

  Dimension.

- method:

  `"gauss_hermite"`, `"qmc"` or `"mc"`.

- order:

  Gauss-Hermite nodes per dimension.

- n_draws:

  Number of quasi- or pseudo-random points.

- seed:

  Optional seed (shift of the Halton points, or the draws).

## Value

A list with `nodes` (a \\K\times d\\ matrix), `weights` (length \\K\\,
summing to one) and `method`.

## See also

Other decovart_group_inference:
[`contrast_composition_groups()`](https://bastienchassagnol.github.io/DeCovarT/reference/contrast_composition_groups.md),
[`fit_composition_groups()`](https://bastienchassagnol.github.io/DeCovarT/reference/fit_composition_groups.md),
[`integration_nodes_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/integration_nodes_single_cell.md),
[`log_marginal_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/log_marginal_single_cell.md),
[`mean_composition_logistic_normal()`](https://bastienchassagnol.github.io/DeCovarT/reference/mean_composition_logistic_normal.md),
[`test_composition_groups()`](https://bastienchassagnol.github.io/DeCovarT/reference/test_composition_groups.md)

## Examples

``` r
n <- standard_normal_nodes(2L, "gauss_hermite", order = 5L)
sum(n$weights * n$nodes[, 1]^2)
#> [1] 1
```
