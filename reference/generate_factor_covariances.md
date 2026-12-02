# Low-rank factor covariances with a size direction

One covariance per cell type, the sum of three labelled parts,
\$\$\boldsymbol\Sigma_j=\tau^2\boldsymbol u_j\boldsymbol u_j^{\top}
+\mathbf U_j\boldsymbol\Lambda\mathbf U_j^{\top}+\sigma^2\mathbf I,\$\$
a size-like direction \\\boldsymbol u_j=\boldsymbol\mu\_{\cdot j}/
\lVert\boldsymbol\mu\_{\cdot j}\rVert\\ (a cell-wide factor moves every
gene along the mean profile), a biological subspace \\\mathbf U_j\\ of
dimension \\d\\ with spectrum \\\boldsymbol\Lambda\\, and an isotropic
residual. \\\mathbf U_1\\ is drawn orthogonal to every size direction,
and \\\mathbf U_j\\ (\\j\ge2\\) is \\\mathbf U_1\\ rotated by the
principal angles `angle`
([`rotate_subspace()`](https://bastienchassagnol.github.io/DeCovarT/reference/rotate_subspace.md)):
all types share the spectrum and differ in orientation only (an EEV-type
construction on the biological part). The orthogonality to the size
directions is a simulation convention that makes the three parts
identifiable, not a biological statement.

## Usage

``` r
generate_factor_covariances(
  mean_signature_matrix,
  n_factors = 2L,
  factor_variances = c(3, 1.5),
  size_variance = 1,
  residual_variance = 0.5,
  angle = 60,
  seed = NULL
)
```

## Arguments

- mean_signature_matrix:

  Means (\\G\times J\\), used for the size directions and the names.

- n_factors:

  Dimension \\d\\ of the biological subspace, at most the Ledermann
  bound
  [`max_latent_dimension()`](https://bastienchassagnol.github.io/DeCovarT/reference/max_latent_dimension.md)
  so that the factor part stays identifiable even under a diagonal
  residual.

- factor_variances:

  Spectrum \\\boldsymbol\Lambda\\ (length \\d\\).

- size_variance:

  \\\tau^2\\; `0` drops the size part.

- residual_variance:

  \\\sigma^2\\.

- angle:

  Principal angle(s), in degrees, between \\\mathbf U_1\\ and every
  other \\\mathbf U_j\\; one value, or one per type \\j\ge2\\. Both
  principal angles take that value.

- seed:

  Optional seed.

## Value

A list with arrays `total`, `size`, `biological`, `residual` (\\G\times
G\times J\\, `total` their sum), `subspaces` (list of \\\mathbf U_j\\)
and `angles` (principal angles to \\\mathbf U_1\\, degrees).

## See also

[`rotate_subspace()`](https://bastienchassagnol.github.io/DeCovarT/reference/rotate_subspace.md),
[`generate_gpcm_covariances()`](https://bastienchassagnol.github.io/DeCovarT/reference/generate_gpcm_covariances.md),
[`perturb_covariances_fcov()`](https://bastienchassagnol.github.io/DeCovarT/reference/perturb_covariances_fcov.md)

## Examples

``` r
mu <- generate_mean_signature_matrix(20, 3, seed = 1, nonnegative = TRUE,
  target_gram = matrix(c(1, .9, .1, .9, 1, .1, .1, .1, 1), 3))
fac <- generate_factor_covariances(mu, angle = 60, seed = 2)
fac$angles
#> [1]  0 60 60
```
