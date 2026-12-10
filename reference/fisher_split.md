# Mean and covariance parts of the expected information

Splits the expected Fisher information of the composition into its mean
(Mahalanobis) part and its covariance part, under the population law
\\\boldsymbol V(\boldsymbol p)=\sum_jp_j^2\boldsymbol\Sigma_j\\ or the
single-cell law \\\boldsymbol V(\boldsymbol p)=\boldsymbol
S_W(\boldsymbol p)/n\\. Both parts are projected on the tangent space of
the simplex, \\\mathbf I_T=\mathbf V^{\top}\mathbf I\mathbf V\\ with the
Helmert basis \\\mathbf V\\
([`helmert_basis()`](https://bastienchassagnol.github.io/DeCovarT/reference/helmert_basis.md)),
where the information is invariant to the choice of contrast basis. The
covariance share is \\f\_{\mathrm{cov}}=\mathrm{tr}\\\mathbf
I_T^{\mathrm{cov}}/ \mathrm{tr}\\\mathbf I_T\\, and along a contrast
\\\boldsymbol d\\ (\\\mathbf 1^{\top}\boldsymbol d=0\\),
\\f\_{\mathrm{cov}}(\boldsymbol d)=\boldsymbol d^{\top}\mathbf
I^{\mathrm{cov}}\boldsymbol d/\boldsymbol d^{\top}\mathbf I\boldsymbol
d\\.

## Usage

``` r
fisher_split(
  p,
  mean_signature_matrix,
  Sigma,
  law = c("population", "single_cell"),
  n_cells = 1,
  direction = NULL,
  basis = NULL
)
```

## Arguments

- p:

  Composition (length \\J\\, on the simplex).

- mean_signature_matrix:

  Per-cell means \\\tilde{\boldsymbol\mu}\\ (\\G\times J\\).

- Sigma:

  Covariances (\\G\times G\times J\\): purified-profile
  \\\boldsymbol\Sigma_j\\ for the population law, per-cell
  \\\boldsymbol\Sigma\_{W,j}\\ for the single-cell law.

- law:

  `"population"` or `"single_cell"`.

- n_cells:

  Number of cells \\n\\ (single-cell law only).

- direction:

  Optional contrast \\\boldsymbol d\\ (length \\J\\, summing to zero).

- basis:

  Optional orthonormal contrast basis (\\J\times(J-1)\\, columns summing
  to zero), for instance the balances of a sequential binary partition.
  `NULL` uses
  [`helmert_basis()`](https://bastienchassagnol.github.io/DeCovarT/reference/helmert_basis.md).
  Traces, hence `f_cov`, do not depend on this choice; the entries of
  `tangent` do.

## Value

A list with the \\J\times J\\ blocks `mean`, `cov`, `total`; `tangent`,
the same three blocks projected on the simplex; `f_cov`;
`f_cov_direction` and `direction_information` (mean, cov, total) when
`direction` is given; and `efficient` (tangent, scales estimated) for
the single-cell law.

## See also

[`expected_fisher_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/expected_fisher_single_cell.md),
[`expected_fisher_population()`](https://bastienchassagnol.github.io/DeCovarT/reference/expected_fisher_population.md),
[`describe_simulation_scenario()`](https://bastienchassagnol.github.io/DeCovarT/reference/describe_simulation_scenario.md)

## Examples

``` r
mu <- cbind(c(20, 22), c(22, 20))
r <- array(c(1, 0, 0, 1, 1, 0, 0, 1), c(2, 2, 2))
# Equal covariances: no covariance information under the single-cell
# law, some under the population law away from p = 1/2.
fisher_split(c(0.85, 0.15), mu, r, law = "single_cell")$f_cov
#> [1] 0
fisher_split(c(0.85, 0.15), mu, r, law = "population")$f_cov
#> [1] 0.2474747
```
