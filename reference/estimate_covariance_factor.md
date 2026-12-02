# Maximum-likelihood Gaussian factor analysis by EM

Fits \\\Sigma=BB^\top+\Psi\\ with \\B\\ a \\G\times q\\ loading matrix
by the EM algorithm of Rubin and Thayer (1982). With
\\\beta=(I+B^\top\Psi^{-1}B)^{-1}B^\top\Psi^{-1}\\ and \\S\\ the sample
covariance (divisor \\n\\), one step is \\B\leftarrow
S\beta^\top(I-\beta B+\beta S\beta^\top)^{-1}\\,
\\\Psi\leftarrow\mathrm{diag}(S-B\beta S)\\. The inverse and determinant
of \\\Sigma\\ use the Woodbury identity, so only \\q\times q\\ systems
are factorised. The start is the probabilistic PCA solution. The
log-likelihood is non-decreasing along the EM path (returned as
`loglik_trace`).

`structure` sets the constraints on \\\Psi\\:

- `"unrestricted"`:

  \\\Psi\\ diagonal with one uniqueness per gene (general factor
  analysis).

- `"isotropic"`:

  \\\Psi=\sigma^2 I\\. This is the covariance of probabilistic PCA
  (Tipping and Bishop 1999) as a constrained case.

- `"fixed_loadings"`:

  \\B\\ is supplied (`loadings`) and only \\\Psi\\ is estimated, for
  confirmatory use.

**Non-identifiability.** For any orthogonal \\R\\, \\BR\\ gives the same
\\\Sigma\\, so the loadings are identified only up to rotation (and
sign). Only `sigma`, which is invariant, is meant to be used downstream;
compare loadings through their column space (for example
[`principal_angles()`](https://bastienchassagnol.github.io/DeCovarT/reference/principal_angles.md)),
not entry by entry. Uniquenesses are floored at `1e-6` times the mean
sample variance because the likelihood is unbounded as a uniqueness
tends to zero when \\n\<G\\.

## Usage

``` r
estimate_covariance_factor(
  x,
  n_factors,
  structure = c("unrestricted", "isotropic", "fixed_loadings"),
  loadings = NULL,
  max_iter = 500L,
  tol = 1e-08
)
```

## Arguments

- x:

  Numeric matrix of one cell type, cells x genes.

- n_factors:

  Number of factors \\q\\, \\1\le q\<G\\. Optional for
  `"fixed_loadings"`, where it must equal `ncol(loadings)`.

- structure:

  One of `"unrestricted"`, `"isotropic"`, `"fixed_loadings"`.

- loadings:

  \\G\times q\\ matrix \\B\\, required for `"fixed_loadings"` and used
  only there.

- max_iter:

  Maximum number of EM iterations.

- tol:

  Stop when the relative change of the log-likelihood,
  \\\|\Delta\ell\|/(\|\ell\|+1)\\, falls below `tol`.

## Value

A list with `sigma` (\\G\times G\\), `loadings` (\\G\times q\\;
identified up to rotation), `uniquenesses` (length \\G\\), `loglik`
(total Gaussian log-likelihood of the cells at the sample mean),
`loglik_trace` (log-likelihood at each iteration), `iterations` and
`converged`.

## References

Rubin DB, Thayer DT (1982). EM algorithms for ML factor analysis.
*Psychometrika* 47, 69-76.

Tipping ME, Bishop CM (1999). Probabilistic principal component
analysis. *Journal of the Royal Statistical Society B* 61, 611-622.

## See also

[`estimate_covariance_shrinkage()`](https://bastienchassagnol.github.io/DeCovarT/reference/estimate_covariance_shrinkage.md),
[`covariance_error()`](https://bastienchassagnol.github.io/DeCovarT/reference/covariance_error.md)

## Examples

``` r
set.seed(1)
b <- matrix(stats::rnorm(8 * 2), 8, 2)
x <- matrix(stats::rnorm(500 * 2), 500, 2) %*% t(b) +
  matrix(stats::rnorm(500 * 8, sd = 0.5), 500, 8)
fit <- estimate_covariance_factor(x, n_factors = 2)
fit$converged
#> [1] TRUE
```
