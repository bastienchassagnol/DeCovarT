# ReDeconv: deconvolution with reference moments

Wrapper around the Python package `redeconv` 1.2.1 (Lu et al.), which
models a bulk profile as a mixture of cell-type profiles weighted by the
mean and standard deviation of their counts per cell, with iterative
reweighting (the default `ReDeconv()` entry point). The reference
moments are supplied, which bypasses the signature-gene selection and
the transcriptome-size normalisation of ReDeconv: every gene is used.
ReDeconv clips negative coefficients and rescales the positive ones; the
estimates are rescaled here to sum to one. This function is a wrapper
around a Python runner shipped in `inst/python`, executed with `uv`
(<https://docs.astral.sh/uv/>); the first call creates a cached Python
environment, which needs internet access.

## Usage

``` r
deconvolute_redeconv(bulk, mean_signature_matrix, sd)
```

## Arguments

- bulk:

  Numeric genes x samples matrix of bulk counts, with gene names as row
  names.

- mean_signature_matrix:

  Numeric genes x types matrix of mean counts per cell, with gene and
  cell-type names.

- sd:

  Numeric genes x types matrix of standard deviations of the counts per
  cell, same dimensions and names as `mean_signature_matrix`.

## Value

A numeric types x samples matrix of cell proportions. No interval is
returned.

## See also

[`deconvolute_rnasieve()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_rnasieve.md),
[`run_competitor_batch()`](https://bastienchassagnol.github.io/DeCovarT/reference/run_competitor_batch.md)

Other competitors:
[`deconvolute_bayesprism()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_bayesprism.md),
[`deconvolute_decals()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_decals.md),
[`deconvolute_demixsc()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_demixsc.md),
[`deconvolute_dwls()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_dwls.md),
[`deconvolute_mead()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_mead.md),
[`deconvolute_music()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_music.md),
[`deconvolute_rnasieve()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_rnasieve.md),
[`deconvolute_scdc()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_scdc.md),
[`run_competitor_batch()`](https://bastienchassagnol.github.io/DeCovarT/reference/run_competitor_batch.md)

## Examples

``` r
if (FALSE) { # \dontrun{
mu <- matrix(
  c(40, 5, 8, 3, 30, 6, 4, 2, 25),
  nrow = 3,
  dimnames = list(paste0("g", 1:3), c("A", "B", "C"))
)
p <- cbind(s1 = c(0.5, 0.3, 0.2), s2 = c(0.2, 0.3, 0.5))
deconvolute_redeconv(mu %*% p, mu, sd = sqrt(mu))
} # }
```
