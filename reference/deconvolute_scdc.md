# SCDC with a single-cell reference

Wrapper around
[`SCDC::SCDC_prop_ONE()`](https://rdrr.io/pkg/SCDC/man/SCDC_prop_ONE.html)
(Dong et al., 2021), which models the bulk as a weighted mixture of a
reference basis built from raw single-cell counts, with gene weights set
by the cross-cell variance of the basis and an iterative weighted
non-negative least squares. Every reference cell is treated as coming
from one subject, so no subject information is used. Settings are the
upstream defaults of the single reference use (`iter.max = 2000`,
`nu = 1e-10`, `epsilon = 0.001`, `weight.basis = TRUE`). This function
is a wrapper: it adds no model of its own.

## Usage

``` r
deconvolute_scdc(bulk, reference_counts, cell_type)
```

## Arguments

- bulk:

  Numeric genes x samples matrix of bulk counts, with gene names as row
  names (at least two samples).

- reference_counts:

  Numeric cells x genes matrix of raw single-cell counts, with gene
  names as column names; its genes must be row names of `bulk`.

- cell_type:

  Cell-type label of each row of `reference_counts`.

## Value

A numeric types x samples matrix of cell proportions (rows are
`sort(unique(cell_type))`). No interval is returned.

## See also

[`deconvolute_music()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_music.md),
[`deconvolute_bayesprism()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_bayesprism.md)

Other competitors:
[`deconvolute_bayesprism()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_bayesprism.md),
[`deconvolute_decals()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_decals.md),
[`deconvolute_demixsc()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_demixsc.md),
[`deconvolute_dwls()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_dwls.md),
[`deconvolute_mead()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_mead.md),
[`deconvolute_music()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_music.md),
[`deconvolute_redeconv()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_redeconv.md),
[`deconvolute_rnasieve()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_rnasieve.md),
[`run_competitor_batch()`](https://bastienchassagnol.github.io/DeCovarT/reference/run_competitor_batch.md)

## Examples

``` r
if (FALSE) { # \dontrun{
set.seed(1)
counts <- matrix(
  stats::rpois(60 * 6, rep(c(30, 5, 8, 4, 25, 6), each = 60)),
  nrow = 60,
  dimnames = list(NULL, paste0("g", 1:6))
)
cell_type <- rep(c("A", "B"), each = 30)
counts[cell_type == "B", ] <- counts[cell_type == "B", c(4:6, 1:3)]
bulk <- matrix(
  stats::rpois(6 * 3, 100),
  nrow = 6,
  dimnames = list(paste0("g", 1:6), paste0("s", 1:3))
)
deconvolute_scdc(bulk, counts, cell_type)
} # }
```
