# Covariance estimate under a known covariance family

Fits the cell-type covariances with the cell-type labels known (a
supervised fit, not clustering):

- a `mclust` model name (`"EII"`, `"VII"`, ..., `"VVV"`): one Gaussian
  per type under that Celeux-Govaert family, the EDDA classifier of
  Bensmail and Celeux (1996): the `mclust` M-step with the known labels,
  which gives the covariances of
  `mclust::MclustDA(modelType = "EDDA", G = 1)` (that function itself
  refuses any type with \\C_j\le G\\, even for pooled families). When
  [`family_minimum_cells()`](https://bastienchassagnol.github.io/DeCovarT/reference/family_minimum_cells.md)
  says the estimate does not exist for these panel sizes, `mclust` is
  not called.

- `"best"`: the same, with the family chosen by BIC,
  \\2\ell-(JG+\nu)\log n\\ with \\\nu\\ free covariance parameters,
  among the families whose estimate exists (the model selection of
  `MclustDA`).

- `"block"`: within each type, the correlations are averaged inside each
  gene module (`blocks`, a genes x types matrix of module labels) and
  set to zero between modules; the variances are the sample variances.

- `"factor"`: Gaussian factor analysis with an isotropic residual at
  `n_factors` factors, per type
  ([`estimate_covariance_factor()`](https://bastienchassagnol.github.io/DeCovarT/reference/estimate_covariance_factor.md)).

## Usage

``` r
estimate_covariance_family(
  x,
  family = c(.mclust_families, "best", "block", "factor"),
  n_factors = NULL,
  blocks = NULL
)
```

## Arguments

- x:

  List of cells x genes matrices, one per cell type.

- family:

  A `mclust` model name, `"best"`, `"block"` or `"factor"`.

- n_factors:

  Number of factors for `"factor"`.

- blocks:

  Genes x types matrix of module labels for `"block"`.

## Value

A genes x genes x types array, or `NULL` when the estimate does not
exist
([`family_minimum_cells()`](https://bastienchassagnol.github.io/DeCovarT/reference/family_minimum_cells.md)
tells which case), the fit fails or an estimate is not positive
definite. With a `mclust` family or `"best"`, the attribute `"family"`
names the fitted family.

## References

Bensmail H, Celeux G (1996). Regularized Gaussian discriminant analysis
through eigenvalue decomposition. *Journal of the American Statistical
Association* 91, 1743-1748.

## See also

[`family_minimum_cells()`](https://bastienchassagnol.github.io/DeCovarT/reference/family_minimum_cells.md),
[`estimate_covariance_shrinkage()`](https://bastienchassagnol.github.io/DeCovarT/reference/estimate_covariance_shrinkage.md),
[`estimate_covariance_factor()`](https://bastienchassagnol.github.io/DeCovarT/reference/estimate_covariance_factor.md),
[`generate_gpcm_covariances()`](https://bastienchassagnol.github.io/DeCovarT/reference/generate_gpcm_covariances.md),
[`generate_block_covariance()`](https://bastienchassagnol.github.io/DeCovarT/reference/generate_block_covariance.md)

## Examples

``` r
set.seed(1)
x <- lapply(1:3, function(j) matrix(rnorm(40 * 6), 40))
if (requireNamespace("mclust", quietly = TRUE)) {
  dim(estimate_covariance_family(x, "EEE"))
}
#> [1] 6 6 3
dim(estimate_covariance_family(x, "factor", n_factors = 1))
#> [1] 6 6 3
```
