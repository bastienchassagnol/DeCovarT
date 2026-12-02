# Shrinkage covariance estimate tuned by held-out log-score

Estimates the covariance of one cell type as
\$\$\hat\Sigma\_\lambda=(1-\lambda)S+\lambda T,\$\$ with \\S\\ the
sample covariance and \\T=\mathrm{diag}(S)\\ (`target = "diagonal"`) or
\\T=\bar s I\\, \\\bar s\\ the mean sample variance
(`target = "isotropic"`). The weight \\\lambda\\ is chosen on
`lambda_grid` by the \\K\\-fold held-out Gaussian log-score
([`heldout_gaussian_logscore()`](https://bastienchassagnol.github.io/DeCovarT/reference/heldout_gaussian_logscore.md)),
the folds splitting cells. No closed-form (Schafer-Strimmer) weight is
used: only the grid.

The whole grid is scored from one eigendecomposition per training set.
The eigenvectors of \\(1-\lambda)M+\lambda I\\ do not depend on
\\\lambda\\; its eigenvalues are \\(1-\lambda)\ell_i+\lambda\\ on the
range of \\M\\ and \\\lambda\\ on its null space. For the diagonal
target \\M\\ is the training correlation and cells are standardised with
the training standard deviations (shrinking the correlation towards
\\I\\ is the same as shrinking the covariance towards its diagonal); for
the isotropic target \\M=S/\bar s\\.

With fewer training cells than genes the training scatter is singular
and \\\lambda=0\\ has log-score `-Inf`; it is then excluded
automatically.

## Usage

``` r
estimate_covariance_shrinkage(
  x,
  target = c("diagonal", "isotropic"),
  lambda_grid = seq(0, 1, by = 0.02),
  n_folds = 5L,
  seed = NULL
)
```

## Arguments

- x:

  Numeric matrix of one cell type, cells x genes.

- target:

  Shrinkage target, `"diagonal"` or `"isotropic"`.

- lambda_grid:

  Candidate weights in \\\[0,1\]\\.

- n_folds:

  Number of cross-validation folds (over cells).

- seed:

  Optional integer seed for the fold assignment. When `NULL` the current
  RNG stream is used; nothing is set.

## Value

A list with

- `sigma`:

  \\G\times G\\ estimate refitted on all cells at the chosen weight
  (symmetric positive definite whenever the chosen weight is positive or
  \\S\\ is non-singular).

- `lambda`:

  Chosen weight.

- `path`:

  Data frame with `lambda`, `score` (mean held-out log-score over folds,
  `-Inf` where undefined) and `se` (standard error of the fold means).

- `target`:

  The target used.

## See also

[`heldout_gaussian_logscore()`](https://bastienchassagnol.github.io/DeCovarT/reference/heldout_gaussian_logscore.md),
[`estimate_covariance_factor()`](https://bastienchassagnol.github.io/DeCovarT/reference/estimate_covariance_factor.md),
[`covariance_error()`](https://bastienchassagnol.github.io/DeCovarT/reference/covariance_error.md)

## Examples

``` r
set.seed(1)
x <- matrix(stats::rnorm(40 * 6), 40, 6)
fit <- estimate_covariance_shrinkage(x, lambda_grid = seq(0.1, 1, 0.1))
fit$lambda
#> [1] 0.5
```
