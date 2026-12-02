# Held-out Gaussian log-score

Mean log density of held-out cells under \\N_G(\mu,\Sigma)\\, \$\$\ell =
\frac{1}{\|\mathcal T\|}\sum\_{c\in\mathcal T}
\log\phi_G(x_c;\mu,\Sigma).\$\$ Its expectation is maximised at the true
mean and covariance whatever the law of the cells, so it is a legitimate
loss for choosing a covariance estimate even for non-Gaussian cells. It
is the selector used by
[`estimate_covariance_shrinkage()`](https://bastienchassagnol.github.io/DeCovarT/reference/estimate_covariance_shrinkage.md).

## Usage

``` r
heldout_gaussian_logscore(mu, sigma, x_test)
```

## Arguments

- mu:

  Mean vector, length \\G\\.

- sigma:

  Covariance matrix, \\G\times G\\.

- x_test:

  Held-out cells (cells x genes).

## Value

The mean log density per held-out cell (a scalar), or `-Inf` when
`sigma` is not numerically positive definite.

## See also

[`estimate_covariance_shrinkage()`](https://bastienchassagnol.github.io/DeCovarT/reference/estimate_covariance_shrinkage.md),
[`covariance_error()`](https://bastienchassagnol.github.io/DeCovarT/reference/covariance_error.md)

## Examples

``` r
set.seed(1)
x <- matrix(stats::rnorm(200 * 3), 200, 3)
heldout_gaussian_logscore(rep(0, 3), diag(3), x)
#> [1] -4.266433
```
