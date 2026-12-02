# Largest identifiable number of latent factors

A factor model \\\Sigma=BB^\top+\Psi\\ with \\d\\ factors has, after
removing the \\d(d-1)/2\\ rotations of \\B\\, \\Gd-d(d-1)/2\\ loading
parameters plus \\G\\ uniquenesses (diagonal \\\Psi\\) or one (isotropic
\\\Psi=\sigma^2I\\). It cannot have more free parameters than an
unrestricted covariance, \\G(G+1)/2\\:

- `"diagonal"`:

  \\(G-d)^2\ge G+d\\, the Ledermann bound,
  \\d\le\lfloor(2G+1-\sqrt{8G+1})/2\rfloor\\ (3 for \\G=6\\);

- `"isotropic"`:

  \\d\le G-1\\ (probabilistic PCA).

With `n_cells` given, the rank of the sample scatter adds \\d\le n-1\\:
directions beyond it are not seen in the data.

## Usage

``` r
max_latent_dimension(
  n_genes,
  residual = c("diagonal", "isotropic"),
  n_cells = NULL
)
```

## Arguments

- n_genes:

  Number of genes \\G\\.

- residual:

  `"diagonal"` or `"isotropic"`.

- n_cells:

  Optional number of cells \\n\\.

## Value

The largest admissible \\d\\ (an integer, possibly 0).

## See also

[`estimate_covariance_factor()`](https://bastienchassagnol.github.io/DeCovarT/reference/estimate_covariance_factor.md),
[`generate_factor_covariances()`](https://bastienchassagnol.github.io/DeCovarT/reference/generate_factor_covariances.md)

## Examples

``` r
max_latent_dimension(6)
#> [1] 3
max_latent_dimension(20, "isotropic", n_cells = 10)
#> [1] 9
```
