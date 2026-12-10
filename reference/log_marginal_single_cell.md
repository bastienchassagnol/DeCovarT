# Integrated profile likelihood of one bulk by adaptive Gauss-Hermite

The log marginal of one bulk in the group model of
[`fit_composition_groups()`](https://bastienchassagnol.github.io/DeCovarT/reference/fit_composition_groups.md),
\$\$ \log\int
e^{\ell^{\ast}(\boldsymbol{\rho})-\ell^{\ast}(\hat{\boldsymbol{\rho}})}
\varphi_d(\boldsymbol{\rho};\boldsymbol{m},\boldsymbol{\Xi})\\d\boldsymbol{\rho},
\$\$ at one group mean \\\boldsymbol{m}\\ and covariance
\\\boldsymbol{\Xi}\\:

- `"gaussian"`: closed form of the quadratic profile
  \\\ell^{\ast}(\boldsymbol{\rho})-\ell^{\ast}(\hat{\boldsymbol{\rho}})\approx
  -\tfrac12(\boldsymbol{\rho}-\hat{\boldsymbol{\rho}})^{\top}\boldsymbol{U}^{-1}
  (\boldsymbol{\rho}-\hat{\boldsymbol{\rho}})\\, the marginal of
  `marginal = "gaussian"` up to the constant
  \\\tfrac12\log\lvert2\pi\boldsymbol{U}\rvert\\; exact only when the
  integrand's mass sits where the quadratic holds, near
  \\\hat{\boldsymbol{\rho}}\\;

- `"laplace"`: Laplace approximation at the mode
  \\\boldsymbol{\rho}^{\ast}\\ of the integrand, found by Newton steps
  on the analytic score and Hessian of the profile;

- `"adaptive"`: adaptive Gauss-Hermite rule of `order` points per
  dimension, centred at \\\boldsymbol{\rho}^{\ast}\\ and scaled by
  \\\mathbf{L}\mathbf{L}^{\top}=\boldsymbol{A}^{-1}\\,
  \\\boldsymbol{A}=-\nabla^2\ell^{\ast}(\boldsymbol{\rho}^{\ast})+\boldsymbol{\Xi}^{-1}\\
  (Liu and Pierce, 1994). Order 1 is the Laplace approximation.

The fixed nodes of
[`integration_nodes_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/integration_nodes_single_cell.md)
sit on \\\mathcal{N}(\hat{\boldsymbol{\rho}},\boldsymbol{U})\\; when
\\\boldsymbol{m}\\ is far from \\\hat{\boldsymbol{\rho}}\\ in units of
\\\boldsymbol{U}\\ the integrand's mass leaves that cloud. The adaptive
rule follows the mass.

## Usage

``` r
log_marginal_single_cell(
  y,
  mean_signature_matrix,
  Sigma,
  rho,
  vcov_rho = NULL,
  location,
  covariance,
  method = c("adaptive", "laplace", "gaussian"),
  order = 3L,
  V = NULL,
  max_iter = 50L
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

- location:

  Group mean \\\boldsymbol{m}\\ (ILR coordinates).

- covariance:

  Group covariance \\\boldsymbol{\Xi}\\ (\\(J-1)\times(J-1)\\).

- method:

  `"gaussian"`, `"laplace"` or `"adaptive"`.

- order:

  Points per dimension of the adaptive rule.

- V:

  ILR basis (default
  [`helmert_basis()`](https://bastienchassagnol.github.io/DeCovarT/reference/helmert_basis.md)).

- max_iter:

  Newton steps for the mode.

## Value

A list with `value` (the log marginal), `mode`
(\\\boldsymbol{\rho}^{\ast}\\, `NULL` for `"gaussian"`), `precision`
(\\\boldsymbol{A}\\), `loglik_hat`
(\\\ell^{\ast}(\hat{\boldsymbol{\rho}})\\), `n_eval` (profile
evaluations of the rule) and `converged`.

## See also

Other decovart_group_inference:
[`contrast_composition_groups()`](https://bastienchassagnol.github.io/DeCovarT/reference/contrast_composition_groups.md),
[`fit_composition_groups()`](https://bastienchassagnol.github.io/DeCovarT/reference/fit_composition_groups.md),
[`integration_nodes_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/integration_nodes_single_cell.md),
[`mean_composition_logistic_normal()`](https://bastienchassagnol.github.io/DeCovarT/reference/mean_composition_logistic_normal.md),
[`standard_normal_nodes()`](https://bastienchassagnol.github.io/DeCovarT/reference/standard_normal_nodes.md),
[`test_composition_groups()`](https://bastienchassagnol.github.io/DeCovarT/reference/test_composition_groups.md)

## Examples

``` r
mu <- matrix(c(20, 40, 15, 2, 40, 20, 25, 5, 10, 30, 5, 30), nrow = 4)
sigma <- array(rep(diag(0.5, 4), 3), c(4, 4, 3))
y <- 10 * drop(mu %*% c(0.5, 0.3, 0.2)) + c(0.6, -0.4, 0.2, -0.3)
fit <- deconvolute_single_cell(y, mu, sigma, optimiser = "newton")
m <- fit$rho + 0.1
log_marginal_single_cell(y, mu, sigma, fit$rho, fit$vcov_rho, m,
  diag(0.04, 2), "adaptive", order = 3L)$value
#> [1] -10.50744
```
