# DWLS: dampened weighted least squares

Wrapper around
[`DWLS::solveDampenedWLS()`](https://rdrr.io/pkg/DWLS/man/solveDampenedWLS.html)
(Tsoucas et al., 2019), which models each bulk profile as a non-negative
mixture of the columns of a signature matrix and minimises a weighted
least-squares criterion whose weights are damped by a grid search over
the gene weights. It is called once per sample on the supplied mean
signature; the MAST signature construction of DWLS is not used. This
function is a wrapper: it adds no model of its own.

## Usage

``` r
deconvolute_dwls(bulk, mean_signature_matrix)
```

## Arguments

- bulk:

  Numeric genes x samples matrix of bulk counts, with gene names as row
  names.

- mean_signature_matrix:

  Numeric genes x types matrix of mean expression per cell, with gene
  and cell-type names; its genes must be row names of `bulk`.

## Value

A numeric types x samples matrix of cell proportions (rows in the order
of `colnames(mean_signature_matrix)`, columns in the order of
`colnames(bulk)`). No interval is returned.

## Details

The solver draws gene subsets with its own fixed seeds; the
random-number state of the caller is restored.

## See also

[`deconvolute_demixsc()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_demixsc.md),
[`deconvolute_decals()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_decals.md),
[`deconvolute_redeconv()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_redeconv.md)

Other competitors:
[`deconvolute_bayesprism()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_bayesprism.md),
[`deconvolute_decals()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_decals.md),
[`deconvolute_demixsc()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_demixsc.md),
[`deconvolute_mead()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_mead.md),
[`deconvolute_music()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_music.md),
[`deconvolute_redeconv()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_redeconv.md),
[`deconvolute_rnasieve()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_rnasieve.md),
[`deconvolute_scdc()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_scdc.md),
[`run_competitor_batch()`](https://bastienchassagnol.github.io/DeCovarT/reference/run_competitor_batch.md)

## Examples

``` r
if (requireNamespace("DWLS", quietly = TRUE)) {
  # DWLS fits on gene subsets: give it more genes than cell types.
  mu <- matrix(
    c(40, 5, 8, 12, 3, 20, 3, 30, 6, 15, 25, 4, 4, 2, 25, 6, 18, 30),
    nrow = 6,
    dimnames = list(paste0("g", 1:6), c("A", "B", "C"))
  )
  p <- cbind(s1 = c(0.5, 0.3, 0.2), s2 = c(0.2, 0.3, 0.5))
  deconvolute_dwls(mu %*% p, mu)
}
#>    s1  s2
#> A 0.5 0.2
#> B 0.3 0.3
#> C 0.2 0.5
```
