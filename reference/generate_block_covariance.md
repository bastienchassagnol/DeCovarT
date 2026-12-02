# Gene-module (block) covariances

Each cell type groups the genes into modules: genes of one module share
a correlation `within`, genes of different modules are uncorrelated, and
every gene has variance `variance`. The module membership is drawn per
cell type (a random permutation of the module labels), so two types
share the same block sizes and correlation but couple different genes.

## Usage

``` r
generate_block_covariance(
  n_genes,
  n_celltypes,
  block_sizes,
  within = 0.5,
  variance = 1,
  shared_membership = FALSE,
  gene_names = NULL,
  seed = NULL
)
```

## Arguments

- n_genes, n_celltypes:

  Dimensions \\G\\ and \\J\\.

- block_sizes:

  Module sizes summing to \\G\\.

- within:

  Within-module correlation, in \\(-1/(b-1),1)\\ for a block of size
  \\b\\; recycled to \\J\\.

- variance:

  Gene variance.

- shared_membership:

  If `TRUE`, every type uses the same modules (only `within` then
  differs between types).

- gene_names:

  Optional gene names.

- seed:

  Optional seed.

## Value

A list with `sigma` (\\G\times G\times J\\) and `membership` (\\G\times
J\\ module labels).

## See also

[`generate_gpcm_covariances()`](https://bastienchassagnol.github.io/DeCovarT/reference/generate_gpcm_covariances.md)

## Examples

``` r
blk <- generate_block_covariance(6, 2, block_sizes = c(3, 3), within = 0.6, seed = 1)
blk$membership
#>      [,1] [,2]
#> [1,]    1    1
#> [2,]    2    1
#> [3,]    1    2
#> [4,]    2    2
#> [5,]    1    1
#> [6,]    2    2
```
