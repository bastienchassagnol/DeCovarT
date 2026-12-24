# BayesPrism on raw counts

Wrapper around
[`BayesPrism::new.prism()`](https://rdrr.io/pkg/BayesPrism/man/new.prism.html)
and
[`BayesPrism::run.prism()`](https://rdrr.io/pkg/BayesPrism/man/run.prism.html)
(Chu et al., 2022), which models the bulk counts as a sum of cell-type
specific expression drawn from a Dirichlet-multinomial reference and
samples the cell-type fractions by Gibbs sampling. Cell states equal
cell types, there is no malignant type, and the second Gibbs pass on the
updated reference is used; the final cell-type fractions are returned.

## Usage

``` r
deconvolute_bayesprism(
  bulk,
  reference_counts,
  cell_type,
  n_cores = 1L,
  seed = NULL,
  intervals = FALSE,
  level = 0.95,
  mean_signature_matrix = NULL
)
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

- n_cores:

  Number of cores passed to `run.prism()`. Default `1L`.

- seed:

  Seed of the Gibbs sampler, or `NULL` (default) to keep the package
  default.

- intervals:

  Logical. Attach equal-tailed credible intervals as the attributes
  `lower` and `upper`? Default `FALSE`. The fitted object of
  `BayesPrism` keeps the posterior mean and coefficient of variation
  only, so its final sampler is run a second time with the same seed and
  the retained draws are summarised by their quantiles.

- level:

  Probability content of the intervals. Default `0.95`.

- mean_signature_matrix:

  Optional genes x types matrix of mean counts per cell. `BayesPrism`
  estimates shares of the panel transcripts; when this matrix is given,
  its column sums `s_j` convert the estimate, and every posterior draw,
  to cell proportions as in
  [`deconvolute_mead()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_mead.md).

## Value

A numeric types x samples matrix (rows are `sort(unique(cell_type))`):
transcript shares, or cell proportions when `mean_signature_matrix` is
given. With `intervals = TRUE`, the attributes `lower` and `upper`.

## Details

The outlier filter of `new.prism()` is switched off (`outlier.cut = 1`,
`outlier.fraction = 1`): its default drops a gene exceeding 1% of the
mixture counts in more than 10% of the samples, a rule written for a
whole transcriptome that removes most genes of a small panel. This
function is a wrapper: it adds no model of its own.

## See also

[`deconvolute_scdc()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_scdc.md),
[`deconvolute_music()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_music.md)

Other competitors:
[`deconvolute_decals()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_decals.md),
[`deconvolute_demixsc()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_demixsc.md),
[`deconvolute_dwls()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_dwls.md),
[`deconvolute_mead()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_mead.md),
[`deconvolute_music()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_music.md),
[`deconvolute_redeconv()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_redeconv.md),
[`deconvolute_rnasieve()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_rnasieve.md),
[`deconvolute_scdc()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_scdc.md),
[`run_competitor_batch()`](https://bastienchassagnol.github.io/DeCovarT/reference/run_competitor_batch.md)

## Examples

``` r
if (FALSE) { # \dontrun{
deconvolute_bayesprism(bulk, reference_counts, cell_type, seed = 1L)
} # }
```
