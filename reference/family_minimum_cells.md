# Free parameters and minimum cells of a Celeux-Govaert family

For the parsimonious families \\\Sigma_j=\lambda_jD_jA_jD_j^\top\\ of
Celeux and Govaert (1995) fitted with **known** cell-type labels (the
classification approach, EDDA), returns the number of free covariance
parameters (Table 1 of the paper, \\\beta=G(G+1)/2\\, \\K=J\\) and the
condition under which the maximum-likelihood estimate exists:

- `"pooled"`:

  EEE: one covariance, estimated from the pooled scatter,
  \\\sum_j(C_j-1)\ge G\\;

- `"per_type"`:

  VEE, EVE, VVE, EEV, VEV, EVV, VVV: the M-step of `mclust` works with
  each type's scatter matrix and fails ("cannot compute M-step") when
  one is singular, so \\C_j\ge G+1\\. For VEE the likelihood itself only
  needs the pooled rank; the condition is that of the `mclust`
  algorithm;

- `"diagonal"`:

  spherical and diagonal families: \\C_j\ge2\\.

Mixing proportions are not covariance parameters and are not counted.

## Usage

``` r
family_minimum_cells(family, n_genes, n_celltypes, n_cells = NULL)
```

## Arguments

- family:

  A `mclust` model name (`"EII"`, ..., `"VVV"`).

- n_genes, n_celltypes:

  \\G\\ and \\J\\.

- n_cells:

  Optional cells per type (length 1 or \\J\\); when given, `feasible`
  says whether the condition holds.

## Value

A list with `parameters`, `condition`, `min_cells` (per type, for a
balanced panel) and `feasible` (`NA` without `n_cells`).

## References

Celeux G, Govaert G (1995). Gaussian parsimonious clustering models.
*Pattern Recognition* 28, 781-793.

## See also

[`estimate_covariance_family()`](https://bastienchassagnol.github.io/DeCovarT/reference/estimate_covariance_family.md),
[`max_latent_dimension()`](https://bastienchassagnol.github.io/DeCovarT/reference/max_latent_dimension.md)

## Examples

``` r
family_minimum_cells("EEV", n_genes = 20, n_celltypes = 3)
#> $parameters
#> [1] 590
#> 
#> $condition
#> [1] "per_type"
#> 
#> $min_cells
#> [1] 21
#> 
#> $feasible
#> [1] NA
#> 
family_minimum_cells("EEE", 50, 3, n_cells = 10)$feasible
#> [1] FALSE
```
