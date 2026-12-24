# MEAD: estimation with between-individual covariance

Wrapper around [`MEAD::MEAD()`](https://rdrr.io/pkg/MEAD/man/MEAD.html)
(Xie, Gui and Wang), which models the bulk as a mixture of cell-type
means estimated from a multi-individual single-cell reference, with gene
weights from the between-individual variance and a
heteroscedasticity-consistent covariance of the estimator. The gene-gene
dependence set comes from `MEAD::get_R01(bulk, alpha = 0.1)`, falling
back to `R01 = NULL` (independent genes) when it fails; the route is
recorded in the attribute `note`. The gene filter is switched off, so
that every method sees the same panel; other settings are the defaults.

`pseudo_individuals()` splits the cells of each type at random into
`n_pseudo` groups of near-equal size, for a reference with a single
donor. The groups differ by sampling noise only: the gene weights of
MEAD then measure the precision of the mean, not donor variation.

## Usage

``` r
deconvolute_mead(
  bulk,
  reference_counts,
  cell_type,
  individual,
  mean_signature_matrix,
  intervals = FALSE,
  level = 0.95
)

pseudo_individuals(
  cell_type,
  n_pseudo = 4L,
  seed = NULL,
  types = sort(unique(cell_type))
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

- individual:

  Individual label of each row of `reference_counts`.

- mean_signature_matrix:

  Numeric genes x types matrix of mean counts per cell; its column sums
  give the conversion from transcript shares to cell proportions, and
  its column names fix the types.

- intervals:

  Logical. Attach the intervals of MEAD as the attributes `lower` and
  `upper`? Default `FALSE`.

- level:

  Confidence level of the intervals. Default `0.95`.

- n_pseudo:

  Number of pseudo-individuals. Default `4L`.

- seed:

  Seed of the random split, or `NULL` (default) to use the current
  random-number state. The state of the caller is restored when `seed`
  is given.

- types:

  Order in which the types are split, which fixes the random draws.
  Default `sort(unique(cell_type))`.

## Value

A numeric types x samples matrix of cell proportions (rows in the order
of `colnames(mean_signature_matrix)`) with the attribute `note`, and
`lower` and `upper` when `intervals = TRUE`.

`pseudo_individuals()` returns an integer vector in `seq_len(n_pseudo)`,
one label per cell; pass it, pasted to a prefix, as `individual`. A cell
whose type is not in `types` gets `0`.

## Details

MEAD divides each reference cell by its total over the supplied genes,
so its estimate `q` is the share of panel transcripts. It is converted
to cell proportions with the panel total per cell `s_j`, the column sums
of `mean_signature_matrix`: `p_j = (q_j / s_j) / sum_k (q_k / s_k)`.
Cells with no count on the panel are dropped by MEAD and counted in the
note. MEAD weights genes by their variance between individuals, so it
needs several individuals per type and stops when the reference has a
single one.

With `intervals = TRUE`, the interval is the one of
[`MEAD::get_ci()`](https://rdrr.io/pkg/MEAD/man/get_ci.html): normal
quantiles around the estimate with the sandwich standard error of
Theorem 3 of the paper, clipped to `[0, 1]`. It is computed on the scale
of cell proportions, by scaling the estimated signature by `s_j` before
the estimation step, so that the delta method of MEAD applies to `p`.

## See also

[`deconvolute_music()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_music.md),
[`run_competitor_batch()`](https://bastienchassagnol.github.io/DeCovarT/reference/run_competitor_batch.md)

Other competitors:
[`deconvolute_bayesprism()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_bayesprism.md),
[`deconvolute_decals()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_decals.md),
[`deconvolute_demixsc()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_demixsc.md),
[`deconvolute_dwls()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_dwls.md),
[`deconvolute_music()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_music.md),
[`deconvolute_redeconv()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_redeconv.md),
[`deconvolute_rnasieve()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_rnasieve.md),
[`deconvolute_scdc()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_scdc.md),
[`run_competitor_batch()`](https://bastienchassagnol.github.io/DeCovarT/reference/run_competitor_batch.md)

## Examples

``` r
if (FALSE) { # \dontrun{
deconvolute_mead(
  bulk,
  reference_counts,
  cell_type,
  individual,
  mean_signature_matrix
)
} # }
pseudo_individuals(rep(c("A", "B"), each = 6), n_pseudo = 3L, seed = 1L)
#>  [1] 1 1 3 3 2 2 3 2 3 1 1 2
```
