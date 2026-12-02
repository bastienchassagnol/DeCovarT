# MuSiC: multi-subject single-cell deconvolution

Wrapper around
[`MuSiC::music_prop()`](https://rdrr.io/pkg/MuSiC/man/music_prop.html)
(Wang et al., 2019), which models the bulk as a weighted non-negative
combination of cell-type mean profiles estimated across subjects, with
gene weights that favour genes of low between-subject and within-subject
variance. The weighted estimate (`Est.prop.weighted`) is returned. This
function is a wrapper: it adds no model of its own.

## Usage

``` r
deconvolute_music(bulk, reference_counts, cell_type, individual)
```

## Arguments

- bulk:

  Numeric genes x samples matrix of bulk counts, with gene names as row
  names.

- reference_counts:

  Numeric cells x genes matrix of raw single-cell counts, with gene
  names as column names.

- cell_type:

  Cell-type label of each row of `reference_counts`.

- individual:

  Subject label of each row of `reference_counts` (at least two distinct
  subjects).

## Value

A numeric types x samples matrix of cell proportions (rows are
`sort(unique(cell_type))`). No interval is returned.

## Details

MuSiC estimates the between-subject variance of each gene, so the
reference needs at least two subjects, each with cells of the cell types
used.

## See also

[`deconvolute_scdc()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_scdc.md),
[`deconvolute_mead()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_mead.md)

Other competitors:
[`deconvolute_bayesprism()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_bayesprism.md),
[`deconvolute_decals()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_decals.md),
[`deconvolute_demixsc()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_demixsc.md),
[`deconvolute_dwls()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_dwls.md),
[`deconvolute_mead()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_mead.md),
[`deconvolute_redeconv()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_redeconv.md),
[`deconvolute_rnasieve()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_rnasieve.md),
[`deconvolute_scdc()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_scdc.md),
[`run_competitor_batch()`](https://bastienchassagnol.github.io/DeCovarT/reference/run_competitor_batch.md)

## Examples

``` r
if (FALSE) { # \dontrun{
deconvolute_music(bulk, reference_counts, cell_type, individual)
} # }
```
