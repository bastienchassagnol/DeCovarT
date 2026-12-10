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
  profile statistic at zero. With `estimand = "ilr_pivot"` the profiled
  quantity is the ILR pivot
  \\\boldsymbol{u}\_j^{\top}\boldsymbol{\beta}\_1\\, a linear constraint
  \\\boldsymbol{\beta}\_1=\mathbf{Q}\boldsymbol{a}+ v\boldsymbol{u}\_j\\
  with no feasible limit.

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
  seed = 1L,
  estimand = c("proportion", "ilr_pivot")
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

- estimand:

  Profiled quantity of `method = "profile"`: the difference of mean
  proportions (`"proportion"`) or the ILR pivot (`"ilr_pivot"`). Ignored
  by the other methods.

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
[`log_marginal_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/log_marginal_single_cell.md),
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
#> 1     type1 proportion  0.2256165  0.1792249  0.27200805 1.544210e-21   wald
#> 2     type2 proportion -0.1220614 -0.1588749 -0.08524792 8.107452e-11   wald
#> 3     type3 proportion -0.1035550 -0.1435613 -0.06354878 3.909561e-07   wald
#> 4     type1  ilr_pivot  0.7562178  0.5961874  0.91624815 2.011308e-20   wald
#> 5     type2  ilr_pivot -0.4562178 -0.6162482 -0.29618739 2.303567e-08   wald
#> 6     type3  ilr_pivot -0.3000000 -0.4600304 -0.13996959 2.385637e-04   wald
#>   lower_type upper_type
#> 1       wald       wald
#> 2       wald       wald
#> 3       wald       wald
#> 4       wald       wald
#> 5       wald       wald
#> 6       wald       wald
```
