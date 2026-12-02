# Generalised and weighted least squares with a frozen covariance

Minimises \\(\boldsymbol y-\boldsymbol\mu\boldsymbol p)^{\top}
\boldsymbol V^{-1}(\boldsymbol y-\boldsymbol\mu\boldsymbol p)\\ on the
simplex, with a covariance \\\boldsymbol V\\ that does not depend on
\\\boldsymbol p\\. The problem is the constrained least squares of
[`deconvolute_ratios_deconrnaseq()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_ratios_Marquardt_Levenberg.md)
on the whitened system \\\boldsymbol L^{-1}\boldsymbol
y\approx\boldsymbol L^{-1} \boldsymbol\mu\boldsymbol p\\, with
\\\boldsymbol V=\boldsymbol L \boldsymbol L^{\top}\\.
`deconvolute_ratios_gls()` uses the dense \\\boldsymbol V\\ (whitening
of correlated genes); `deconvolute_ratios_wls()` keeps its diagonal only
(one weight per gene). Neither uses the derivative of the covariance in
\\\boldsymbol p\\: the gap between these estimators and the likelihood
of DeCovarT, at the same \\\boldsymbol V\\, isolates the information
carried by \\\partial\boldsymbol V/\partial p_j\\.

The frozen covariance is either supplied (`Sigma` a \\G\times G\\
matrix) or built from type covariances (`Sigma` a \\G\times G\times J\\
array) at a fixed composition `p_frozen`, under the population law
\\\sum_jp_j^2\boldsymbol\Sigma_j\\ or the single-cell law
\\\sum_jp_j\boldsymbol\Sigma\_{W,j}\\. The scale of \\\boldsymbol V\\
does not change the estimate.

## Usage

``` r
deconvolute_ratios_gls(
  y,
  mean_signature_matrix,
  Sigma,
  p_frozen = NULL,
  law = c("population", "single_cell")
)

deconvolute_ratios_wls(
  y,
  mean_signature_matrix,
  Sigma,
  p_frozen = NULL,
  law = c("population", "single_cell")
)
```

## Arguments

- y:

  Bulk profile (length \\G\\).

- mean_signature_matrix:

  Means \\\boldsymbol\mu\\ (\\G\times J\\).

- Sigma:

  Frozen covariance (\\G\times G\\) or type covariances (\\G\times
  G\times J\\).

- p_frozen:

  Composition at which an array `Sigma` is frozen, for instance the
  barycentre or the true composition (oracle). Ignored when `Sigma` is a
  matrix.

- law:

  `"population"` or `"single_cell"`, for an array `Sigma`.

## Value

Named composition on the simplex.

## See also

[`deconvolute_ratios_deconrnaseq()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_ratios_Marquardt_Levenberg.md),
[`fisher_split()`](https://bastienchassagnol.github.io/DeCovarT/reference/fisher_split.md)

## Examples

``` r
mu <- cbind(c(20, 22, 5), c(22, 20, 6))
v <- diag(3) + 0.3
y <- drop(mu %*% c(0.7, 0.3)) + c(0.4, -0.2, 0.1)
deconvolute_ratios_gls(y, mu, v)
#> [1] 0.5583333 0.4416667
deconvolute_ratios_wls(y, mu, v)
#> [1] 0.5555556 0.4444444
```
