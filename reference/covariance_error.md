# Error of a covariance estimate against a known truth

Summaries used in simulations where \\\Sigma\\ is known:

- `frobenius`:

  relative error
  \\\lVert\hat\Sigma-\Sigma\rVert_F/\lVert\Sigma\rVert_F\\;

- `logdet`:

  \\\log\det\hat\Sigma-\log\det\Sigma\\;

- `condition`:

  condition number of \\\hat\Sigma\\;

- `principal_angle`:

  only when `n_factors` is given: largest principal angle, in degrees,
  between the leading `n_factors` eigenvectors of \\\hat\Sigma\\ and of
  \\\Sigma\\
  ([`principal_angles()`](https://bastienchassagnol.github.io/DeCovarT/reference/principal_angles.md)).

`logdet` is `NA` when either matrix is not positive definite. No loss
that needs \\\hat\Sigma^{-1}\\ or \\\Sigma^{-1}\hat\Sigma\\ (such as
Stein's loss) is returned: estimates from fewer cells than genes are
singular, and the relative Frobenius error stays defined for them.

## Usage

``` r
covariance_error(sigma_hat, sigma_true, n_factors = NULL)
```

## Arguments

- sigma_hat:

  Estimated covariance (\\G\times G\\).

- sigma_true:

  True covariance (\\G\times G\\, positive definite).

- n_factors:

  Optional subspace dimension for `principal_angle`.

## Value

A named numeric vector.

## See also

[`estimate_covariance_shrinkage()`](https://bastienchassagnol.github.io/DeCovarT/reference/estimate_covariance_shrinkage.md),
[`estimate_covariance_factor()`](https://bastienchassagnol.github.io/DeCovarT/reference/estimate_covariance_factor.md),
[`principal_angles()`](https://bastienchassagnol.github.io/DeCovarT/reference/principal_angles.md)

## Examples

``` r
sigma <- diag(4) + 0.3
covariance_error(sigma, sigma, n_factors = 1)
#>       frobenius          logdet       condition principal_angle 
#>             0.0             0.0             2.2             0.0 
```
