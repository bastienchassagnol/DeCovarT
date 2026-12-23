# Fixed integration nodes of one bulk's profile likelihood

Prepares the exact marginal of
[`fit_composition_groups()`](https://bastienchassagnol.github.io/DeCovarT/reference/fit_composition_groups.md)
(`marginal = "nodes"`). Nodes are placed at
\\\boldsymbol{\rho}\_k=\hat{\boldsymbol{\rho}}+\mathbf{L}
\boldsymbol{\varepsilon}\_k\\, with \\\mathbf{L}\mathbf{L}^{\top}=
s^2\boldsymbol{U}\\ and \\\boldsymbol{\varepsilon}\_k\\ from
[`standard_normal_nodes()`](https://bastienchassagnol.github.io/DeCovarT/reference/standard_normal_nodes.md),
and carry the log weights \$\$ \log
w_k+\ell^{\ast}(\boldsymbol{\rho}\_k)-\ell^{\ast}(\hat{\boldsymbol{\rho}})
-\log\varphi_d(\boldsymbol{\varepsilon}\_k)+\log\lvert\mathbf{L}\rvert,
\$\$ so that \\\int
e^{\ell^{\ast}(\boldsymbol{\rho})-\ell^{\ast}(\hat{\boldsymbol{\rho}})}
\varphi_d(\boldsymbol{\rho};\boldsymbol{m},\boldsymbol{\Xi})\\d\boldsymbol{\rho}\\
is a weighted sum for any \\(\boldsymbol{m},\boldsymbol{\Xi})\\. The
profile log-likelihood \\\ell^{\ast}\\ is evaluated once per node, never
inside the second-stage optimiser. The profile likelihood is not a
density in \\\boldsymbol{\rho}\\; the integral is an integrated profile
likelihood.

## Usage

``` r
integration_nodes_single_cell(
  y,
  mean_signature_matrix,
  Sigma,
  rho,
  vcov_rho,
  method = c("gauss_hermite", "qmc", "mc"),
  order = 5L,
  n_draws = 512L,
  inflation = 1,
  seed = NULL
)
```

## Arguments

- y:

  Bulk vector of length \\G\\.

- mean_signature_matrix:

  Reference mean, \\G\times J\\.

- Sigma:

  Cell-level covariances, \\G\times G\times J\\.

- rho:

  ILR estimate \\\hat{\boldsymbol{\rho}}\\ of the bulk.

- vcov_rho:

  Its covariance \\\boldsymbol{U}\\.

- method:

  `"gauss_hermite"`, `"qmc"` or `"mc"`.

- order:

  Gauss-Hermite nodes per dimension.

- n_draws:

  Number of quasi- or pseudo-random points.

- inflation:

  Scale \\s\\ of the node cloud.

- seed:

  Optional seed (shift of the Halton points, or the draws).

## Value

A list with `nodes` (\\K\times(J-1)\\), `log_weight` and `loglik_hat`.

## See also

Other decovart_group_inference:
[`contrast_composition_groups()`](https://bastienchassagnol.github.io/DeCovarT/reference/contrast_composition_groups.md),
[`fit_composition_groups()`](https://bastienchassagnol.github.io/DeCovarT/reference/fit_composition_groups.md),
[`log_marginal_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/log_marginal_single_cell.md),
[`mean_composition_logistic_normal()`](https://bastienchassagnol.github.io/DeCovarT/reference/mean_composition_logistic_normal.md),
[`standard_normal_nodes()`](https://bastienchassagnol.github.io/DeCovarT/reference/standard_normal_nodes.md),
[`test_composition_groups()`](https://bastienchassagnol.github.io/DeCovarT/reference/test_composition_groups.md)

## Examples

``` r
mu <- matrix(c(20, 40, 15, 2, 40, 20, 25, 5, 10, 30, 5, 30), nrow = 4)
sigma <- array(rep(diag(4), 3), dim = c(4, 4, 3))
y <- 50 * drop(mu %*% c(0.5, 0.3, 0.2)) + c(3, -2, 1, -1)
fit <- deconvolute_single_cell(y, mu, sigma, optimiser = "newton")
nd <- integration_nodes_single_cell(
  y, mu, sigma, fit$rho, fit$vcov_rho, order = 5L
)
nrow(nd$nodes)
#> [1] 25
```
