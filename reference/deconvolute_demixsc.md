# DeMixSC weighted non-negative least squares

Models each bulk profile as `a_i * sum_j p_ji * mu_j`, a non-negative
combination of the mean signature, and fits it by the iterated weighted
non-negative least squares of DeMixSC (Guo et al.): starting from the
unweighted fit, the gene weights
`w_g = 1 / (yhat_g^2 + (y_g - yhat_g)^2 + c_reg)` are recomputed and the
fit repeated until the largest change of the coefficients, relative to
their sum, is below `1e-6` (at most 100 steps). The coefficients are
divided by their sum to give proportions.

## Usage

``` r
deconvolute_demixsc(bulk, mean_signature_matrix, c_reg = 2)
```

## Arguments

- bulk:

  Numeric genes x samples matrix of bulk counts, with gene names as row
  names.

- mean_signature_matrix:

  Numeric, non-negative genes x types matrix of mean counts per cell,
  with gene and cell-type names.

- c_reg:

  Positive constant of the weights. Default `2`.

## Value

A numeric types x samples matrix of cell proportions. The attribute
`note` counts the samples whose reweighting did not converge (empty
string when all did). No interval is returned.

## Details

This function is a wrapper in the sense that it reproduces the published
weighting, not the package `DeMixSC`. DeMixSC also calibrates a
gene-wise platform adjustment on bulk and pseudo-bulk libraries of the
same samples; no such benchmark pair exists here, so that step is absent
and every gene enters the fit. `c_reg` has the units of a squared
expression value, so bulk and signature must be on the same linear
scale. MuSiC weights, which need at least two subjects, are not used.

## See also

[`deconvolute_dwls()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_dwls.md),
[`deconvolute_decals()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_decals.md)

Other competitors:
[`deconvolute_bayesprism()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_bayesprism.md),
[`deconvolute_decals()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_decals.md),
[`deconvolute_dwls()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_dwls.md),
[`deconvolute_mead()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_mead.md),
[`deconvolute_music()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_music.md),
[`deconvolute_redeconv()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_redeconv.md),
[`deconvolute_rnasieve()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_rnasieve.md),
[`deconvolute_scdc()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_scdc.md),
[`run_competitor_batch()`](https://bastienchassagnol.github.io/DeCovarT/reference/run_competitor_batch.md)

## Examples

``` r
if (requireNamespace("nnls", quietly = TRUE)) {
  mu <- matrix(
    c(40, 5, 8, 3, 30, 6, 4, 2, 25),
    nrow = 3,
    dimnames = list(paste0("g", 1:3), c("A", "B", "C"))
  )
  p <- cbind(s1 = c(0.5, 0.3, 0.2), s2 = c(0.2, 0.3, 0.5))
  deconvolute_demixsc(mu %*% p, mu)
}
#>    s1  s2
#> A 0.5 0.2
#> B 0.3 0.3
#> C 0.2 0.5
#> attr(,"note")
#> [1] ""
```
