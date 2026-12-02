# Principal angles between two subspaces

Angles \\0\le\theta_1\le\dots\le\theta_d\le\pi/2\\ between the column
spaces of `u1` and `u2`, from the singular values of \\\mathbf
Q_1^{\top}\mathbf Q_2\\, with \\\mathbf Q_k\\ orthonormal bases (Bjorck
and Golub, 1973).

## Usage

``` r
principal_angles(u1, u2, degrees = TRUE)
```

## Arguments

- u1, u2:

  Matrices with the same number of rows.

- degrees:

  Return degrees (`TRUE`) or radians.

## Value

Numeric vector of length \\\min(\mathrm{rank})\\.

## See also

[`rotate_subspace()`](https://bastienchassagnol.github.io/DeCovarT/reference/rotate_subspace.md),
[`generate_factor_covariances()`](https://bastienchassagnol.github.io/DeCovarT/reference/generate_factor_covariances.md)

## Examples

``` r
u1 <- diag(4)[, 1:2]
u2 <- rotate_subspace(u1, angles = c(30, 60), seed = 1)
principal_angles(u1, u2)
#> [1] 30 60
```
