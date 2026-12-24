# Parallel deconvolution of a bulk expression matrix

For each column \\\boldsymbol{y}\_{\cdot i}\\ of the bulk matrix
\\\boldsymbol{Y}\in\mathcal{M}\_{G\times N}\\, estimates
\\\hat{\boldsymbol{p}}\_{\cdot i}\\ with every supplied algorithm.
Samples are iterated with `furrr` when `cores > 1`; algorithms are
sequential, so workers are never nested. When covariance information is
provided, DeCovarT methods maximise
\\\ell\_{\boldsymbol{y}\\\|\\\boldsymbol{\zeta}}(\boldsymbol{p})\\ under
\\\boldsymbol{y}\\\|\\(\boldsymbol{\zeta},\boldsymbol{p})\sim
\mathcal{N}\_{G}( \boldsymbol{\mu}\boldsymbol{p},
\boldsymbol{\Sigma}(\boldsymbol{p}) )\\.

## Usage

``` r
deconvolute_ratios(
  signature_matrix,
  bulk_expression,
  true_ratios = NULL,
  Sigma = NULL,
  deconvolution_functions = NULL,
  standardise = FALSE,
  scaled = FALSE,
  cores = getOption("mc.cores", 1L),
  coverage_interval = "wilson",
  verbose = FALSE,
  progress_every = 10L,
  likelihood = population_likelihood(),
  nuisance_true = NULL,
  nuisance_nominal = NULL,
  label = NULL
)
```

## Arguments

- signature_matrix:

  Mean signature \\\boldsymbol{\mu}\in\mathcal{M}\_{G\times J}\\
  (rownames = genes, colnames = cell types).

- bulk_expression:

  Bulk matrix \\\boldsymbol{Y}\in\mathcal{M}\_{G\times N}\\ (rownames =
  genes, colnames = samples).

- true_ratios:

  Optional ground-truth proportions: a length-\\J\\ numeric vector
  (recycled over samples) or a numeric matrix \\J\times N\\ (or
  \\N\times J\\).

- Sigma:

  Optional array \\(\boldsymbol{\Sigma}\_j)\_{j}\in\mathcal{M}\_{G\times
  G\times J}\\ of cell-type covariances (numeric; off-diagonals may be
  negative).

- deconvolution_functions:

  Named list; each element has `FUN`, optional `additional_parameters`,
  and an optional `ci` list (`methods`, `level`, `n_boot`, `n_draws`,
  `optimiser`) naming the interval methods to evaluate at that solver's
  estimate: `wald`, `ilr`, `profile`, `bootstrap` and `oracle` (Wald
  half-width at the true composition); for the single-cell model,
  `wald_reml`, `ilr_reml` and `profile_reml` add the REML calibration.
  Solvers that return a list read the estimate from `coefficients`, or
  from `composition` for
  [`deconvolute_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_single_cell.md).
  An optional `scales` entry, `"true"` or `"nominal"`, plugs known
  single-cell scales into each fit: `FUN` receives `mean_scale` and
  `variance_scale` (if it has those arguments) from the bulk's column of
  `nuisance_true` or from `nuisance_nominal`, and the likelihood is
  evaluated at those scales. An optional `working_sigma` function maps
  `Sigma` to the covariances that method assumes (for instance their
  diagonals); the fit, its diagnostics and its intervals then use that
  working model.

- standardise:

  If `TRUE`, apply a **gene-wise** affine z-score computed once from
  \\\boldsymbol{\mu}\\ to bulk, means and covariances (see Details).
  Cell-type-wise or sample-wise transforms are not supported.

- scaled:

  Deprecated. `TRUE` (log2 mixing) always errors.

- cores:

  Number of `furrr` workers for the **sample** loop. Defaults to
  `getOption("mc.cores", 1L)`. Use `cores = 1` to stay sequential (CRAN
  examples and nested callers). With `cores > 1`, `.map_samples()` uses
  `furrr_options(seed = TRUE)`, which assigns an independent
  L'Ecuyer-CMRG stream per worker (R 4.1 / `future` streams). Do not
  offset a shared seed by the sample index.

- coverage_interval:

  Passed to
  [`compute_benchmark_metrics()`](https://bastienchassagnol.github.io/DeCovarT/reference/compute_benchmark_metrics.md)
  (`"wilson"`, `"wald"`, or `"agresti_coull"`).

- verbose:

  If `TRUE`, emit progress for sequential sample loops (every
  `progress_every` samples). Parallel `furrr` runs log a one-line notice
  instead of per-sample ticks.

- progress_every:

  Sample-progress interval when `verbose` is `TRUE` and `cores = 1`.
  Defaults to `10L`.

- likelihood:

  A likelihood object,
  [`population_likelihood()`](https://bastienchassagnol.github.io/DeCovarT/reference/population_likelihood.md)
  (default, the Gaussian convolution) or
  [`single_cell_likelihood()`](https://bastienchassagnol.github.io/DeCovarT/reference/population_likelihood.md)
  (the mixture of cells with its scales profiled out), or its
  constructor. It sets the log-likelihood, score and curvature used for
  the per-sample diagnostics, the Wald standard errors and the interval
  menu.

- nuisance_true:

  Optional \\2\times N\\ matrix of the true scales \\(c,\phi)\\ of the
  single-cell model, for the coverage of their intervals.

- nuisance_nominal:

  Optional named vector (`mean_scale`, `variance_scale`): the scales a
  user would assume, for methods with `scales = "nominal"`.

- label:

  Optional scenario label. When given, one line per solver reports the
  label, the solver, the number of bulks, the elapsed time and the
  number of fits with no finite estimate.

## Value

A named list from
[`compute_benchmark_metrics()`](https://bastienchassagnol.github.io/DeCovarT/reference/compute_benchmark_metrics.md)
with `regression` (global and cell-type subtables), `monte_carlo`,
`optimisation` (per-sample elapsed time, memory, KKT residual, and
\\\hat{\boldsymbol{p}}\\) and `intervals` (coverage and width per
interval method). First-generation solvers still call
[`repair_simplex()`](https://bastienchassagnol.github.io/DeCovarT/reference/repair_simplex.md);
the three native DeCovarT transformations (ILR or \\p/\sum p\\) already
lie on the simplex. When `Sigma` is supplied, Newton-Raphson,
Marquardt-Levenberg, L-BFGS-B, BFGS (gradient), simulated annealing, the
Firth fits and
[`deconvolute_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_single_cell.md)
attach Wald standard errors (ILR expected Fisher for the population
model, the profile Hessian for the single-cell model) so `monte_carlo`
can report coverage, mean model SE, and the SE/SD ratio. Those SEs are
the expected-Fisher delta-method bounds used by
[`confint.decovart_fit()`](https://bastienchassagnol.github.io/DeCovarT/reference/fit_population.md),
not diagonal entries of the observed Hessian. Mean-only solvers (NNLS,
LSEI) leave Wald columns missing: those estimators do not use the
convolution likelihood.

## References

Erkkilä T, Lehmusvaara S, Ruusuvuori P, Visakorpi T, Shmulevich I,
Lähdesmäki H (2010). “Probabilistic Analysis of Gene Expression
Measurements from Heterogeneous Tissues.” *Bioinformatics*, **26**.
[doi:10.1093/bioinformatics/btq406](https://doi.org/10.1093/bioinformatics/btq406)
. Ahn J, Yuan Y, Parmigiani G, Suraokar MB, Diao L, Wistuba II, Wang W
(2013). “DeMix: Deconvolution for Mixed Cancer Transcriptomes Using Raw
Measured Data.” *Bioinformatics (Oxford, England)*, **29**.
[doi:10.1093/bioinformatics/btt301](https://doi.org/10.1093/bioinformatics/btt301)
. Wang Z, Cao S, Morris JS, Ahn J, Liu R, Tyekucheva S, Gao F, Li B, Lu
W, Tang X, Wistuba II, Bowden M, Mucci L, Loda M, Parmigiani G, Holmes
CC, Wang W (2018). “Transcriptome Deconvolution of Heterogeneous Tumor
Samples with Immune Infiltration.” *iScience*, **9**.
[doi:10.1016/j.isci.2018.10.028](https://doi.org/10.1016/j.isci.2018.10.028)
. Anghel CV, Quon G, Haider S, Nguyen F, Deshwar AG, Morris QD, Boutros
PC (2015). “ISOpureR: An R Implementation of a Computational
Purification Algorithm of Mixed Tumour Profiles.” *BMC Bioinformatics*,
**16**.
[doi:10.1186/s12859-015-0597-x](https://doi.org/10.1186/s12859-015-0597-x)
. Ogundijo OE, Wang X (2017). “A Sequential Monte Carlo Approach to Gene
Expression Deconvolution.” *PLOS ONE*, **12**.
[doi:10.1371/journal.pone.0186167](https://doi.org/10.1371/journal.pone.0186167)
. Hafemeister C, Satija R (2019). “Normalization and variance
stabilization of single-cell RNA-seq data using regularized negative
binomial regression.” *Genome Biology*, **20**(1), 296.
[doi:10.1186/s13059-019-1874-1](https://doi.org/10.1186/s13059-019-1874-1)
. Chion M, Leroy A (2023). “A Bayesian Framework for Multivariate
Differential Analysis Accounting for Missing Data.” arXiv.
[doi:10.48550/arxiv.2307.08975](https://doi.org/10.48550/arxiv.2307.08975)
. Newman A, Liu C, Green M, Gentles A, Feng W, Xu Y, Hoang C, Diehn M,
Alizadeh A (2015). “Robust Enumeration of Cell Subsets from Tissue
Expression Profiles.” *Nature methods*, **12**.
[doi:10.1038/nmeth.3337](https://doi.org/10.1038/nmeth.3337) .

## See also

[`deconvolute_ratios_Marquardt_Levenberg()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_ratios_Marquardt_Levenberg.md)

## Examples

``` r
withr::local_seed(1)
genes <- paste0("g", 1:2)
cts <- paste0("ct", 1:2)
mu <- matrix(c(20, 22, 22, 20), nrow = 2, dimnames = list(genes, cts))
Sigma <- array(
  c(1, 0, 0, 1, 1, 0, 0, 1),
  dim = c(2, 2, 2),
  dimnames = list(genes, genes, cts)
)
Y <- simulate_bulk_mixture(mu, Sigma, p = c(0.5, 0.5), n = 2)$Y
deconvolute_ratios(
  signature_matrix = mu,
  bulk_expression = Y,
  true_ratios = c(0.5, 0.5),
  Sigma = Sigma,
  deconvolution_functions = list(
    "nnls" = list(FUN = deconvolute_ratios_nnls)
  ),
  cores = 1
)
#> $regression
#> $regression$global
#> # A tibble: 2 × 9
#>   sample_id algorithm     tv   rmse angular  sdid  maxae reconstitution_mae
#>   <chr>     <chr>      <dbl>  <dbl>   <dbl> <dbl>  <dbl>              <dbl>
#> 1 sample_1  nnls      0.0691 0.0691  0.0875 0.370 0.0691                 NA
#> 2 sample_2  nnls      0.0186 0.0186  0.0237 0.193 0.0186                 NA
#> # ℹ 1 more variable: reconstitution_cor <dbl>
#> 
#> $regression$cell_type
#> # A tibble: 2 × 5
#>   algorithm cell_type pearson presence_f1 false_positive_mass
#>   <chr>     <chr>       <dbl>       <dbl>               <dbl>
#> 1 nnls      ct1            NA           1                   0
#> 2 nnls      ct2            NA           1                   0
#> 
#> 
#> $monte_carlo
#> # A tibble: 2 × 15
#>   algorithm cell_type    bias empirical_sd mean_model_sd mean_model_se
#>   <chr>     <chr>       <dbl>        <dbl>         <dbl>         <dbl>
#> 1 nnls      ct1        0.0439       0.0357            NA            NA
#> 2 nnls      ct2       -0.0439       0.0357            NA            NA
#> # ℹ 9 more variables: se_sd_ratio <dbl>, theoretical_se <dbl>, rmse <dbl>,
#> #   coverage <dbl>, coverage_lower <dbl>, coverage_upper <dbl>,
#> #   coverage_interval <chr>, mean_interval_width <dbl>, mcse_coverage <dbl>
#> 
#> $optimisation
#> # A tibble: 2 × 15
#>   sample_id algorithm elapsed_sec memory_bytes kkt_residual numerical_converged
#>   <chr>     <chr>           <dbl>        <dbl>        <dbl> <lgl>              
#> 1 sample_1  nnls         0.001000   1416499200      0.247   TRUE               
#> 2 sample_2  nnls         0          1417940992      0.00866 TRUE               
#> # ℹ 9 more variables: theoretical_converged <lgl>, n_zero <int>,
#> #   loglik_regret <dbl>, local_maximum <lgl>, min_eigenvalue <dbl>,
#> #   max_eigenvalue <dbl>, converged <list>, ct1 <dbl>, ct2 <dbl>
#> 
#> $intervals
#> # A tibble: 0 × 0
#> 
```
