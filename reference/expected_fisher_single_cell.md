# Expected information of the composition under the single-cell law

Expected Fisher information of the cell fractions \\\boldsymbol p\\ for
one bulk of the single-cell mixture, \\\boldsymbol y\sim
N(c\tilde{\boldsymbol\mu}\boldsymbol p, \phi\boldsymbol S_W(\boldsymbol
p))\\, with \\c^2/\phi=n\\:
\$\$I\_{jk}=n\\\tilde{\boldsymbol\mu}\_{\cdot j}^{\top}\boldsymbol
S_W^{-1}\tilde{\boldsymbol\mu}\_{\cdot
k}+\tfrac12\mathrm{Tr}(\boldsymbol
S_W^{-1}\boldsymbol\Sigma\_{W,j}\boldsymbol S_W^{-1}\boldsymbol
\Sigma\_{W,k}).\$\$ The mean part grows with the number of cells \\n\\;
the covariance part does not depend on it. With `nuisance = "free"`, the
two scales \\c\\ and \\\phi\\ are estimated with \\\boldsymbol p\\ and
the result is the Schur complement
\\I\_{pp}-I\_{p\eta}I\_{\eta\eta}^{-1}I\_{\eta p}\\ (efficient
information), which does not depend on the capture ratio.

This is the single-cell counterpart of
[`expected_fisher_population()`](https://bastienchassagnol.github.io/DeCovarT/reference/expected_fisher_population.md),
whose covariance is quadratic in \\\boldsymbol p\\.
[`fisher_split()`](https://bastienchassagnol.github.io/DeCovarT/reference/fisher_split.md)
returns the two parts, their projection on the simplex and the share
carried by the covariance.

## Usage

``` r
expected_fisher_single_cell(
  p,
  mean_signature_matrix,
  Sigma,
  n_cells = 1,
  nuisance = c("fixed", "free")
)
```

## Arguments

- p:

  Composition (length \\J\\, on the simplex).

- mean_signature_matrix:

  Per-cell means \\\tilde{\boldsymbol\mu}\\ (\\G\times J\\).

- Sigma:

  Per-cell covariances \\\boldsymbol\Sigma\_{W,j}\\ (\\G\times G\times
  J\\).

- n_cells:

  Number of cells \\n=c^2/\phi\\ of the bulk.

- nuisance:

  `"fixed"` (scales known, plug-in) or `"free"` (scales estimated;
  efficient information).

## Value

A \\J\times J\\ information matrix.

## See also

[`fisher_split()`](https://bastienchassagnol.github.io/DeCovarT/reference/fisher_split.md),
[`expected_fisher_population()`](https://bastienchassagnol.github.io/DeCovarT/reference/expected_fisher_population.md),
[`expected_vcov_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/expected_vcov_single_cell.md)

## Examples

``` r
mu <- cbind(c(20, 22), c(22, 20))
sigma <- array(c(1, 0.5, 0.5, 1, 1, -0.5, -0.5, 1), c(2, 2, 2))
expected_fisher_single_cell(c(0.5, 0.5), mu, sigma, n_cells = 1000)
#>          [,1]     [,2]
#> [1,] 884001.2 880000.8
#> [2,] 880000.8 884001.2
```
