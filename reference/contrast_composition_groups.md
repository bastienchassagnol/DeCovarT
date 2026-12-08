# Two-sided per-type contrasts between two groups

For each type \\j\\, the contrast of mean proportions
\\\vartheta_j=\pi\_{1j}-\pi\_{0j}\\ of a full
[`fit_composition_groups()`](https://bastienchassagnol.github.io/DeCovarT/reference/fit_composition_groups.md)
fit, a 95 % marginal interval and the two-sided p-value of
\\H\_{0j}:\vartheta_j=0\\. No multiplicity adjustment.

- `"wald"`: delta method on the inverse Hessian; also returns the ILR
  pivot contrast \\\boldsymbol{u}\_j^{\top}\boldsymbol{\beta}\_1\\
  (\\\boldsymbol{u}\_j\propto\mathbf{V}^{\top}(\boldsymbol{e}\_j-
  \mathbf{1}/J)\\), which equals a scaled centred log-ratio contrast.

- `"profile"`: constrained refits along \\\vartheta_j\\, inverted at the
  \\\chi^2_1\\ quantile; the p-value is the \\\chi^2_1\\ tail of the
  profile statistic at zero.

- `"bootstrap"`: parametric bootstrap from the full fit (summary level,
  Gaussian marginal), percentile interval, and the p-value obtained by
  inverting that interval, \\\min\\1,2\min(\\\\\vartheta^\ast_b\le0\\+1,
  \\\\\vartheta^\ast_b\ge0\\+1)/(B+1)\\\\.

## Usage

``` r
contrast_composition_groups(
  fit,
  method = c("wald", "profile", "bootstrap"),
  level = 0.95,
  n_boot = 1000L,
  cores = 1L,
  seed = 1L
)
```

## Arguments

- fit:

  A full model (`null = "none"`) from
  [`fit_composition_groups()`](https://bastienchassagnol.github.io/DeCovarT/reference/fit_composition_groups.md).

- method:

  `"wald"`, `"profile"` or `"bootstrap"`.

- level:

  Confidence level.

- n_boot, cores, seed:

  Bootstrap settings.

## Value

A data frame with `cell_type`, `estimand`, `estimate`, `lower`, `upper`,
`p_value`, `method`, and `lower_type`, `upper_type`. For the profile, an
end is `"profile"` when the deviance crosses the \\\chi^2_1\\ cut-off
and `"boundary"` when it stays below the cut-off up to the feasible
limit \\\pi\_{1j}=\pi\_{0j}+v\in(0,1)\\: the profile is flat towards a
face of the simplex, and the end is the limit reached.

## See also

Other decovart_group_inference:
[`fit_composition_groups()`](https://bastienchassagnol.github.io/DeCovarT/reference/fit_composition_groups.md),
[`integration_nodes_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/integration_nodes_single_cell.md),
[`mean_composition_logistic_normal()`](https://bastienchassagnol.github.io/DeCovarT/reference/mean_composition_logistic_normal.md),
[`standard_normal_nodes()`](https://bastienchassagnol.github.io/DeCovarT/reference/standard_normal_nodes.md),
[`test_composition_groups()`](https://bastienchassagnol.github.io/DeCovarT/reference/test_composition_groups.md)

## Examples

``` r
rho <- rbind(c(0.1, 0.0), c(0.2, -0.1), c(0.0, 0.1),
             c(0.8, 0.3), c(0.7, 0.2), c(0.9, 0.4))
U <- rep(list(diag(0.01, 2)), 6)
fit <- fit_composition_groups(rho, U, group = rep(0:1, each = 3))
contrast_composition_groups(fit, "wald")
#>   cell_type   estimand   estimate      lower       upper      p_value method
#> 1     type1 proportion  0.2256165  0.1792249  0.27200809 1.544179e-21   wald
#> 2     type2 proportion -0.1220615 -0.1588750 -0.08524794 8.107384e-11   wald
#> 3     type3 proportion -0.1035551 -0.1435613 -0.06354880 3.909543e-07   wald
#> 4     type1  ilr_pivot  0.7562179  0.5961875  0.91624830 2.011272e-20   wald
#> 5     type2  ilr_pivot -0.4562179 -0.6162483 -0.29618748 2.303552e-08   wald
#> 6     type3  ilr_pivot -0.3000000 -0.4600304 -0.13996965 2.385630e-04   wald
#>   lower_type upper_type
#> 1       wald       wald
#> 2       wald       wald
#> 3       wald       wald
#> 4       wald       wald
#> 5       wald       wald
#> 6       wald       wald
```
