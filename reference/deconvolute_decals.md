# DECALS: constrained least squares with a sandwich interval

Implements the estimator of Cai et al. (2024, JASA), for which no public
code exists; it is therefore a re-implementation from the paper, not a
wrapper. The bulk and each mean profile are divided by their panel
totals, `W = mu / s` with `s_j = sum_g mu_gj`, and the share of
transcripts `q` solves the constrained least-squares problem
`min ||x - W q||^2` subject to `q >= 0` and `sum(q) = 1`
([`quadprog::solve.QP()`](https://rdrr.io/pkg/quadprog/man/solve.QP.html),
Goldfarb-Idnani). Cell proportions follow as
`p_j = (q_j / s_j) / sum_k (q_k / s_k)`. The interval is the Wald
interval of the sandwich variance of their Theorem 1, carried to
proportions by the delta method and clipped to `[0, 1]`.

## Usage

``` r
deconvolute_decals(bulk, mean_signature_matrix, Sigma = NULL, level = 0.95)
```

## Arguments

- bulk:

  Numeric genes x samples matrix of bulk counts, with gene names as row
  names.

- mean_signature_matrix:

  Numeric genes x types matrix of mean counts per cell, with gene and
  cell-type names.

- Sigma:

  Optional genes x genes x types array of covariances of the counts per
  cell, with the dimnames of `mean_signature_matrix`. Default `NULL`
  (identity covariance).

- level:

  Confidence level. Default `0.95`.

## Value

A numeric types x samples matrix of cell proportions with the attributes
`lower` and `upper` (same shape) and `note` (covariance used and number
of samples on a face of the simplex).

## Details

Without `Sigma`, the gene covariance of sample `i` is `sigma_i^2 I` (the
starting value of the paper). With `Sigma`, the covariance of type `j`
is carried to the relative scale by the delta method and scaled by one
factor per sample. The covariance regression of the paper, which needs
many bulk samples, is not implemented. For a zero proportion the point
estimate stays the constrained fit and the variance is the one of the
equality-constrained fit.

## See also

[`deconvolute_dwls()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_dwls.md),
[`deconvolute_demixsc()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_demixsc.md)

Other competitors:
[`deconvolute_bayesprism()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_bayesprism.md),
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
if (requireNamespace("quadprog", quietly = TRUE)) {
  mu <- matrix(
    c(40, 5, 8, 3, 30, 6, 4, 2, 25),
    nrow = 3,
    dimnames = list(paste0("g", 1:3), c("A", "B", "C"))
  )
  p <- cbind(s1 = c(0.5, 0.3, 0.2), s2 = c(0.2, 0.3, 0.5))
  deconvolute_decals(mu %*% p, mu)
}
#>    s1  s2
#> A 0.5 0.2
#> B 0.3 0.3
#> C 0.2 0.5
#> attr(,"lower")
#>    s1  s2
#> A 0.5 0.2
#> B 0.3 0.3
#> C 0.2 0.5
#> attr(,"upper")
#>    s1  s2
#> A 0.5 0.2
#> B 0.3 0.3
#> C 0.2 0.5
#> attr(,"note")
#> [1] "identity covariance; 0 of 2 samples on a face of the simplex"
```
