# Rotate a subspace by prescribed principal angles

Returns an orthonormal basis \\\mathbf U_2=\mathbf U_1\mathbf C+ \mathbf
Q\mathbf S\\ with \\\mathbf C=\mathrm{diag}(\cos\theta_k)\\, \\\mathbf
S=\mathrm{diag}(\sin\theta_k)\\ and \\\mathbf Q\\ orthonormal and
orthogonal to \\\mathbf U_1\\ (and to `avoid`). The principal angles
between \\\mathbf U_1\\ and \\\mathbf U_2\\ are then exactly `angles`,
and any spectrum carried by the two bases is unchanged.

## Usage

``` r
rotate_subspace(u, angles, avoid = NULL, degrees = TRUE, seed = NULL)
```

## Arguments

- u:

  Orthonormal basis \\\mathbf U_1\\ (\\G\times d\\).

- angles:

  Principal angles, length \\d\\ (or one value, recycled).

- avoid:

  Optional matrix whose columns \\\mathbf Q\\ must also be orthogonal to
  (for instance the size directions).

- degrees:

  Whether `angles` are in degrees.

- seed:

  Optional seed for the draw of \\\mathbf Q\\.

## Value

Orthonormal \\G\times d\\ matrix.

## See also

[`principal_angles()`](https://bastienchassagnol.github.io/DeCovarT/reference/principal_angles.md)

## Examples

``` r
u1 <- diag(6)[, 1:2]
u2 <- rotate_subspace(u1, 45, seed = 2)
principal_angles(u1, u2)
#> [1] 45 45
```
