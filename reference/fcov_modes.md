# Random modes for the fixed-mean-information construction

Draws \\Q\\ modes \\\mathbf E_q=\boldsymbol S^{1/2}\mathbf H_q
\boldsymbol S^{1/2}\\ with \\\mathbf H_q\\ symmetric, traceless and of
unit Frobenius norm (so \\\mathrm{tr}(\boldsymbol S^{-1}\mathbf
E_q)=0\\: the covariance information also survives when the scales are
estimated), and loadings \\\boldsymbol a_q\\ in the orthogonal
complement of \\\boldsymbol p_0\\. With \\Q\ge J-1\\ and independent
\\\mathbf H_q\\, every contrast receives covariance information.

With `spectrum = "flat"` (two modes, even \\G\\), the whitened modes are
\\\mathbf H_q=\mathbf U\mathbf H_q^0\mathbf U^{\top}\\ with \\\mathbf
H_1^0=\mathrm{diag}(\mathbf I,-\mathbf I)/\sqrt G\\, \\\mathbf H_2^0\\
the block swap \\\[\mathbf 0,\mathbf I;\mathbf I,\mathbf 0\]/\sqrt G\\
and one random rotation \\\mathbf U\\. Both have every eigenvalue equal
to \\\pm1/\sqrt G\\, the smallest spectral norm at unit Frobenius norm,
and they anticommute. With \\\boldsymbol S=\mathbf I\\ and \\\boldsymbol
p_0\\ the barycentre, the perturbed covariances of
[`perturb_covariances_fcov()`](https://bastienchassagnol.github.io/DeCovarT/reference/perturb_covariances_fcov.md)
then share one spectrum and differ in orientation (EEV family), and
\\t\_{\max}=\sqrt{3G/2}\\ for three types.

## Usage

``` r
fcov_modes(
  base,
  p0,
  n_modes = length(p0) - 1L,
  seed = NULL,
  spectrum = c("random", "flat")
)
```

## Arguments

- base:

  Base covariance \\\boldsymbol S\\.

- p0:

  Anchor composition.

- n_modes:

  Number of modes \\Q\\.

- seed:

  Optional seed.

- spectrum:

  `"random"` (Gaussian symmetric modes) or `"flat"` (eigenvalues
  \\\pm1/\sqrt G\\; needs `n_modes = 2` and an even number of genes).

## Value

A list with `modes` (list of \\G\times G\\) and `loadings` (\\J\times
Q\\).

## See also

[`perturb_covariances_fcov()`](https://bastienchassagnol.github.io/DeCovarT/reference/perturb_covariances_fcov.md)

## Examples

``` r
m <- fcov_modes(diag(4), rep(1, 3) / 3, n_modes = 2, seed = 1)
round(m$loadings, 3)
#>        [,1]   [,2]
#> [1,]  0.816  0.000
#> [2,] -0.408 -0.707
#> [3,] -0.408  0.707
flat <- fcov_modes(diag(4), rep(1, 3) / 3, seed = 1, spectrum = "flat")
round(eigen(flat$modes[[1]])$values, 3)
#> [1]  0.5  0.5 -0.5 -0.5
```
