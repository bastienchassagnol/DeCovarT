# Covariance families of the volume-shape-orientation decomposition

Builds one \\G\times G\\ covariance per cell type,
\\\boldsymbol\Sigma_j=\lambda_j\mathbf D_j\mathbf A_j\mathbf
D_j^{\top}\\, with volume \\\lambda_j=\|\boldsymbol\Sigma_j\|^{1/G}\\,
shape \\\mathbf A_j\\ diagonal with determinant one, and orientation
\\\mathbf D_j\\ orthogonal (Celeux and Govaert, 1995). The family name
gives, in order, whether volume, shape and orientation are Equal across
types, Variable, or the Identity:

- `"VII"`: \\\lambda_j\mathbf I\\, spherical, volumes vary;

- `"VEI"`: \\\lambda_j\mathbf B\\, diagonal, one shape, volumes vary;

- `"VVI"`: diagonal, volumes and shapes vary;

- `"EEE"`: one ellipsoid shared by every type;

- `"VEE"`: \\\lambda_j\mathbf C\\, one shape and orientation, volumes
  vary;

- `"EEV"`: same volume and shape, orientation varies;

- `"VVE"`: same orientation, volume and shape vary.

VII, VEI and VEE are the varying-volume models that Celeux and Govaert
(1995) recommend in their conclusion.

## Usage

``` r
generate_gpcm_covariances(
  family = c("VII", "VEI", "VVI", "EEE", "VEE", "EEV", "VVE"),
  n_genes,
  n_celltypes,
  volumes = seq(1, 2, length.out = n_celltypes),
  shape_spread = 0.5,
  gene_names = NULL,
  seed = NULL
)
```

## Arguments

- family:

  One of `"VII"`, `"VEI"`, `"VVI"`, `"EEE"`, `"VEE"`, `"EEV"`, `"VVE"`.

- n_genes, n_celltypes:

  Dimensions \\G\\ and \\J\\.

- volumes:

  Volumes \\\lambda_j\\ (recycled to \\J\\); the first is used for every
  type when the volume is Equal.

- shape_spread:

  Standard deviation of the log eigenvalues of \\\mathbf A_j\\ before
  they are normalised to a unit determinant.

- gene_names:

  Optional gene names.

- seed:

  Optional seed.

## Value

A list with `sigma` (\\G\times G\times J\\), `volume` (length \\J\\),
`shape` (\\G\times J\\, the diagonal of each \\\mathbf A_j\\),
`orientation` (list of \\\mathbf D_j\\) and `family`.

## See also

[`generate_factor_covariances()`](https://bastienchassagnol.github.io/DeCovarT/reference/generate_factor_covariances.md),
[`generate_block_covariance()`](https://bastienchassagnol.github.io/DeCovarT/reference/generate_block_covariance.md)

## Examples

``` r
eev <- generate_gpcm_covariances("EEV", n_genes = 5, n_celltypes = 3, seed = 1)
apply(eev$sigma, 3, function(s) round(eigen(s)$values, 3))
#>      celltype_1 celltype_2 celltype_3
#> [1,]      2.081      2.081      2.081
#> [2,]      1.105      1.105      1.105
#> [3,]      1.028      1.028      1.028
#> [4,]      0.685      0.685      0.685
#> [5,]      0.617      0.617      0.617
```
