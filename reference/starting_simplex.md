# Open-simplex start for ILR solvers

The convolution log-likelihood is not globally concave, so the start can
change which basin the solver enters. Draw several independent Dirichlet
starts (different RNG streams or
[`multistart_population()`](https://bastienchassagnol.github.io/DeCovarT/reference/multistart_population.md))
rather than a single draw when probing multimodality.

## Usage

``` r
starting_simplex(
  n_celltypes,
  initial_p = NULL,
  nms = NULL,
  y = NULL,
  mean_signature_matrix = NULL,
  dirichlet_alpha = 1,
  floor = 0.001
)
```

## Arguments

- n_celltypes:

  Integer \\J\\.

- initial_p:

  One of:

  - `NULL` (default): the `"lsei"` start when `y` and
    `mean_signature_matrix` are given, the barycentre otherwise;

  - `"lsei"` (aliases `"qp"`, `"deconrnaseq"`): mean-only simplex QP
    from
    [`deconvolute_ratios_deconrnaseq()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_ratios_Marquardt_Levenberg.md),
    floored at `floor` and renormalised, so the start stays off the
    faces where the ILR transformation is flat;

  - `"barycentre"`: equi-balanced \\(1/J,\ldots,1/J)\\;

  - a numeric vector of length \\J\\: used as-is after
    [`repair_simplex()`](https://bastienchassagnol.github.io/DeCovarT/reference/repair_simplex.md);

  - `"dirichlet"`: one Dirichlet\\(\alpha,\ldots,\alpha)\\ draw (see
    `dirichlet_alpha`).

- nms:

  Optional names (cell-type colnames).

- y, mean_signature_matrix:

  Bulk and signature, required for a QP start.

- dirichlet_alpha:

  Positive concentration, recycled to length \\J\\. The default `1` is
  uniform on the simplex. \\\alpha\>1\\ concentrates mass near the
  barycentre; \\\alpha\<1\\ puts extra mass near faces (boundary-biased
  restarts).

- floor:

  Smallest proportion of the `"lsei"` start (default `1e-3`). An exact
  zero would put the start at an infinite ILR coordinate, where
  Newton-Raphson stalls.

## Value

A length-\\J\\ open-simplex vector.

## See also

[`multistart_population()`](https://bastienchassagnol.github.io/DeCovarT/reference/multistart_population.md),
[`deconvolute_ratios_deconrnaseq()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_ratios_Marquardt_Levenberg.md)

## Examples

``` r
starting_simplex(3L)
#> [1] 0.3333333 0.3333333 0.3333333
mu <- matrix(c(20, 40, 15, 40, 20, 25), nrow = 3)
starting_simplex(2L, y = drop(mu %*% c(1, 0)), mean_signature_matrix = mu)
#> [1] 0.999000999 0.000999001
withr::local_seed(1)
starting_simplex(3L, "dirichlet")
#> [1] 0.4362097 0.2441529 0.3196374
```
