# RNA-Sieve: likelihood deconvolution with marginal intervals

Wrapper around the Python package `rnasieve` 0.1.4 (Erdmann-Pham et al.,
2021), which models the bulk counts of each gene as Gaussian with a mean
and variance derived from the single-cell count distribution of each
type, and maximises the likelihood over the simplex. Marginal confidence
intervals come from the Godambe sandwich of the package
(`compute_marginal_confidence_intervals()`).

## Usage

``` r
deconvolute_rnasieve(
  bulk,
  reference_counts,
  cell_type,
  intervals = TRUE,
  level = 0.95,
  trim_percent = 0,
  gene_thresh = 0,
  interval = c("godambe", "released", "fisher")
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

- intervals:

  Logical. Attach marginal intervals as the attributes `lower` and
  `upper`? Default `TRUE`.

- level:

  Confidence level of the intervals. Default `0.95`.

- trim_percent:

  Fraction of the cells trimmed per type by `rnasieve` (its
  `trim_percent`), in `[0, 1)`. Default `0` (no trimming); `0.02` is the
  default of `rnasieve`.

- gene_thresh:

  Sparsity filter of `rnasieve` (its `gene_thresh`), in `[0, 1)`: a gene
  is kept when it is detected in more than this fraction of the cells of
  at least one type. Default `0` (no filter); `0.2` is the default of
  `rnasieve`. The proportions then rest on the kept genes only.

- interval:

  Variance of the intervals: `"godambe"` (default), `"released"` or
  `"fisher"`, see Details.

## Value

A numeric types x samples matrix of cell proportions (rows are
`sort(unique(cell_type))`), with the attributes `lower` and `upper` when
`intervals = TRUE`.

## Details

The Python runner (in `inst/python`, executed with `uv`,
<https://docs.astral.sh/uv/>; the first call creates a cached
environment and needs internet access) uses `model_from_raw_counts()`
with the cell trimming, the gene filter and the library-size
normalisation switched off, so that every method sees the same panel;
`trim_percent` and `gene_thresh` switch the first two back on
(`rnasieve` itself defaults to `0.02` and `0.2`). It also corrects the
proportion update of `rnasieve` 0.1.4, whose constraints are passed to
`cp.Minimize()` instead of `cp.Problem()`: under the pinned `cvxpy` that
raises an error the package swallows, so the proportions never leave
their start. When the averaged Hessian is ill-conditioned (condition
number of 1e6 or more), `rnasieve` subsamples genes and the released
interval can collapse to `[0, 1]`. The default interval is therefore the
asymptotic Gaussian interval of the paper, with the Godambe (sandwich)
variance computed on all genes; `interval = "released"` returns the one
of the package, and `"fisher"` the one of the inverse empirical Fisher
information.

## See also

[`deconvolute_redeconv()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_redeconv.md),
[`run_competitor_batch()`](https://bastienchassagnol.github.io/DeCovarT/reference/run_competitor_batch.md)

Other competitors:
[`deconvolute_bayesprism()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_bayesprism.md),
[`deconvolute_decals()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_decals.md),
[`deconvolute_demixsc()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_demixsc.md),
[`deconvolute_dwls()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_dwls.md),
[`deconvolute_mead()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_mead.md),
[`deconvolute_music()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_music.md),
[`deconvolute_redeconv()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_redeconv.md),
[`deconvolute_scdc()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_scdc.md),
[`run_competitor_batch()`](https://bastienchassagnol.github.io/DeCovarT/reference/run_competitor_batch.md)

## Examples

``` r
if (FALSE) { # \dontrun{
deconvolute_rnasieve(bulk, reference_counts, cell_type)
} # }
```
