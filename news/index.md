# Changelog

## DeCovarT 3.0.0

### New features

- [`propagate_reference_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/propagate_reference_single_cell.md)
  propagates the error of an estimated reference into the intervals of
  the single-cell model: it redraws the reference moments, refits every
  bulk, adds the variance of the refits and corrects their mean shift.
- `deconvolute_mead(intervals = TRUE)` returns the sandwich interval of
  MEAD on the scale of cell proportions.
  `deconvolute_bayesprism(intervals = TRUE)` returns credible intervals
  from the posterior draws of its final Gibbs sampler, and its argument
  `mean_signature_matrix` converts transcript shares to cell
  proportions. `deconvolute_rnasieve(interval = )` chooses between the
  Godambe interval on all genes (default), the released one and the
  Fisher one.
- [`confint_profile_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/confint_profile_single_cell.md)
  starts every restricted fit from the full estimate, with the curvature
  of the log-likelihood there, keeps absent cell types at exactly zero,
  and searches each end point outwards from the estimate. The bounds are
  unchanged (differences below 1e-6), and an interval with 500 genes
  takes seconds instead of minutes.
  [`deconvolute_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_single_cell.md)
  and the Hessians are also faster, with the same results.

### Bug fixes

- [`fixed_cell_counts()`](https://bastienchassagnol.github.io/DeCovarT/reference/fixed_cell_counts.md)
  keeps the names of its proportions.
- [`deconvolute_ratios_deconrnaseq()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_ratios_Marquardt_Levenberg.md),
  and the WLS, GLS and default starts that call it, no longer stop when
  the default solver of
  [`limSolve::lsei()`](https://rdrr.io/pkg/limSolve/man/lsei.html)
  fails: the quadratic-programming solver takes over. The failure
  concerned 1 to 3% of the bulks with 16 cell types.
- [`deconvolute_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_single_cell.md)
  no longer stops with “The GLS mean scale is not positive” because of
  its least-squares start: a profiled fit does not use the scales at
  that start, and begins at equal proportions when they are not
  positive. The failure needs a reference that does not match the bulk
  sample; every other fit is unchanged.
- The single-cell fits, tests and intervals allow 1,000 iterations
  instead of 100, and
  [`deconvolute_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_single_cell.md)
  gives a warning when L-BFGS-B stops at the limit. With 16 cell types
  and a reference that does not match the bulk samples, the former limit
  stopped L-BFGS-B up to 40 log-likelihood units below the maximum,
  without a warning; every fit that converged is unchanged.
- [`deconvolute_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_single_cell.md)
  returns `convergence = 0` when the line search of L-BFGS-B fails on
  rounding errors at the maximum: a second run checks that nothing is
  left to gain. About 1% of the fits returned the code 52 of
  [`optim()`](https://rdrr.io/r/stats/optim.html) with the right
  estimate.
- [`run_competitor_batch()`](https://bastienchassagnol.github.io/DeCovarT/reference/run_competitor_batch.md)
  and
  [`deconvolute_mead()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_mead.md)
  stop when the reference has a single individual, since MEAD weights
  genes by their variance between individuals. The batch runner returns
  MEAD estimates as cell proportions, no longer as shares of panel
  transcripts.

### Breaking changes

- [`deconvolute_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_single_cell.md),
  [`bootstrap_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/bootstrap_single_cell.md)
  and
  [`propagate_reference_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/propagate_reference_single_cell.md)
  fit by L-BFGS-B by default, instead of Newton-Raphson:
  `optimiser = c("lbfgsb", "newton", "marquardt")`. Both solvers reach
  the same estimate when it lies inside the simplex. L-BFGS-B is faster,
  and it returns an exact zero for an absent cell type; such a fit has
  no ILR coordinates, so `rho` and the covariances are `NA` (the
  covariances were `NULL`). Use `optimiser = "newton"` when the ILR
  coordinates are needed, as before
  [`fit_composition_groups()`](https://bastienchassagnol.github.io/DeCovarT/reference/fit_composition_groups.md).
  The Wald, ILR, Firth and profile intervals and the likelihood-ratio
  tests still use Newton-Raphson. The bootstraps allow 100 iterations
  per refit instead of 40.
- [`fit_composition_groups()`](https://bastienchassagnol.github.io/DeCovarT/reference/fit_composition_groups.md)
  and
  [`test_composition_groups()`](https://bastienchassagnol.github.io/DeCovarT/reference/test_composition_groups.md)
  estimate one between-sample variance per group by default
  (`covariance = "spherical_group"`) instead of one variance for both
  groups (`covariance = "spherical"`).
- In
  [`run_simulation_benchmark()`](https://bastienchassagnol.github.io/DeCovarT/reference/run_simulation_benchmark.md),
  the bootstrap intervals of the single-cell model refit by L-BFGS-B
  unless `ci$optimiser` names another solver.
- Population-level functions are renamed with a `_population` suffix,
  with no alias, so that a population function cannot be mistaken for
  its single-cell counterpart: `fit_decovart()` -\>
  [`fit_population()`](https://bastienchassagnol.github.io/DeCovarT/reference/fit_population.md),
  `confint_decovart()` -\>
  [`confint_population()`](https://bastienchassagnol.github.io/DeCovarT/reference/confint_population.md),
  `confint_profile_decovart()` -\>
  [`confint_profile_population()`](https://bastienchassagnol.github.io/DeCovarT/reference/confint_profile_population.md),
  `fit_firth_decovart()` -\>
  [`fit_firth_population()`](https://bastienchassagnol.github.io/DeCovarT/reference/fit_firth_population.md),
  `restricted_mle_decovart()` -\>
  [`restricted_mle_population()`](https://bastienchassagnol.github.io/DeCovarT/reference/restricted_mle_population.md),
  `lrt_decovart()` -\>
  [`lrt_population()`](https://bastienchassagnol.github.io/DeCovarT/reference/lrt_population.md),
  `bootstrap_decovart()` -\>
  [`bootstrap_population()`](https://bastienchassagnol.github.io/DeCovarT/reference/bootstrap_population.md),
  `reference_bootstrap_decovart()` -\>
  [`reference_bootstrap_population()`](https://bastienchassagnol.github.io/DeCovarT/reference/reference_bootstrap_population.md),
  `multistart_decovart()` -\>
  [`multistart_population()`](https://bastienchassagnol.github.io/DeCovarT/reference/multistart_population.md),
  `equivariance_check_decovart()` -\>
  [`equivariance_check_population()`](https://bastienchassagnol.github.io/DeCovarT/reference/equivariance_check_population.md),
  `expected_fisher_unconstrained()` -\>
  [`expected_fisher_population()`](https://bastienchassagnol.github.io/DeCovarT/reference/expected_fisher_population.md),
  `vcov_ilr_delta()` -\>
  [`vcov_ilr_population()`](https://bastienchassagnol.github.io/DeCovarT/reference/vcov_ilr_population.md).
- [`simulate_bulk_from_cells()`](https://bastienchassagnol.github.io/DeCovarT/reference/simulate_bulk_from_cells.md)
  no longer draws the cell counts from a multinomial law: they are set
  to `n * p` by the largest-remainder rule
  ([`fixed_cell_counts()`](https://bastienchassagnol.github.io/DeCovarT/reference/fixed_cell_counts.md)),
  so repeated bulks vary through the expression of the cells only, and
  `p_realised` equals `p` up to rounding.
- [`describe_simulation_scenario()`](https://bastienchassagnol.github.io/DeCovarT/reference/describe_simulation_scenario.md)
  computes `f_cov` on the tangent space of the simplex, and gains
  `law = c("population", "single_cell")` and `n_cells`.
- The default start of the likelihood solvers is the `lsei` estimate,
  floored at `1e-3` and renormalised, under both laws:
  `starting_simplex(initial_p = NULL)` (with `y` and the signature),
  [`deconvolute_ratios_Newton_Raphson()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_ratios_Marquardt_Levenberg.md),
  [`deconvolute_ratios_L_BFGS_B()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_ratios_Marquardt_Levenberg.md),
  [`multistart_population()`](https://bastienchassagnol.github.io/DeCovarT/reference/multistart_population.md)
  (first start) and
  [`deconvolute_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_single_cell.md)
  with known scales. The population solvers started at the barycentre
  and the single-cell solver at the free-scale NNLS estimate, whose
  exact zeros put Newton-Raphson on a face where the ILR chart is flat.
  The barycentre remains available with `initial_p = "barycentre"`.
- [`covariance_error()`](https://bastienchassagnol.github.io/DeCovarT/reference/covariance_error.md)
  no longer returns Stein’s loss: it needs with a non-singular estimate,
  which fails as soon as a type has fewer reference cells than genes.
  The relative Frobenius error, the log-determinant ratio, the condition
  number and the principal angle remain.
- [`estimate_covariance_family()`](https://bastienchassagnol.github.io/DeCovarT/reference/estimate_covariance_family.md)
  accepts every Celeux-Govaert family of `mclust` and `"best"` (family
  chosen by BIC), and returns `NULL` without calling `mclust` when the
  estimate does not exist for the panel sizes. New
  [`family_minimum_cells()`](https://bastienchassagnol.github.io/DeCovarT/reference/family_minimum_cells.md)
  gives the free covariance parameters (Table 1 of Celeux and
  Govaert, 1995) and the existence condition with known labels; new
  [`max_latent_dimension()`](https://bastienchassagnol.github.io/DeCovarT/reference/max_latent_dimension.md)
  gives the Ledermann bound (diagonal residual) or (isotropic residual)
  on the number of factors, now enforced by
  [`estimate_covariance_factor()`](https://bastienchassagnol.github.io/DeCovarT/reference/estimate_covariance_factor.md)
  and
  [`generate_factor_covariances()`](https://bastienchassagnol.github.io/DeCovarT/reference/generate_factor_covariances.md).
  [`generate_gpcm_covariances()`](https://bastienchassagnol.github.io/DeCovarT/reference/generate_gpcm_covariances.md)
  gains the varying-volume families VEI and VEE. The `mclust` M-step is
  run on data scaled to unit mean variance and the covariances are
  scaled back: the iterative M-steps (VEE, VVE) returned non-finite
  covariances for variances near 1000 and 100 genes.
- [`run_simulation_benchmark()`](https://bastienchassagnol.github.io/DeCovarT/reference/run_simulation_benchmark.md)
  describes each scenario under the law of its `likelihood`: with
  [`single_cell_likelihood()`](https://bastienchassagnol.github.io/DeCovarT/reference/population_likelihood.md),
  the descriptors (`f_cov` and the Fisher terms) use the single-cell law
  and the scenario’s `n_cells`.

### Fisher information under the two laws

- [`fisher_split()`](https://bastienchassagnol.github.io/DeCovarT/reference/fisher_split.md)
  returns the mean and covariance parts of the expected information
  under the population or the single-cell law, their projection on the
  simplex, the covariance share `f_cov`, a directional split, and the
  efficient information when the scales are estimated.
- [`expected_fisher_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/expected_fisher_single_cell.md)
  is the single-cell counterpart of
  [`expected_fisher_population()`](https://bastienchassagnol.github.io/DeCovarT/reference/expected_fisher_population.md).
- `fisher_split(basis = )` projects on a given orthonormal contrast
  basis, for instance the balances of a sequential binary partition,
  instead of the Helmert basis.

### Covariance structures and estimation

- New generators:
  [`generate_gpcm_covariances()`](https://bastienchassagnol.github.io/DeCovarT/reference/generate_gpcm_covariances.md)
  (volume, shape and orientation families),
  [`generate_block_covariance()`](https://bastienchassagnol.github.io/DeCovarT/reference/generate_block_covariance.md)
  (gene modules),
  [`generate_factor_covariances()`](https://bastienchassagnol.github.io/DeCovarT/reference/generate_factor_covariances.md)
  (size direction, low-rank subspace and isotropic residual),
  [`rotate_subspace()`](https://bastienchassagnol.github.io/DeCovarT/reference/rotate_subspace.md)
  and
  [`principal_angles()`](https://bastienchassagnol.github.io/DeCovarT/reference/principal_angles.md).
- [`perturb_covariances_fcov()`](https://bastienchassagnol.github.io/DeCovarT/reference/perturb_covariances_fcov.md)
  and
  [`fcov_modes()`](https://bastienchassagnol.github.io/DeCovarT/reference/fcov_modes.md)
  build covariances that reach a target covariance share of the
  information at fixed mean information. `fcov_modes(spectrum = "flat")`
  draws two anticommuting modes with eigenvalues +/- 1/sqrt(G): on an
  isotropic base the perturbed covariances form an EEV family with t_max
  = sqrt(3G/2).
- [`hierarchical_eev_design()`](https://bastienchassagnol.github.io/DeCovarT/reference/hierarchical_eev_design.md)
  builds a four-type design in two pairs whose within-pair contrasts
  carry chosen covariance shares of the single-cell information, through
  two commuting gene involutions on a heteroscedastic base;
  `family = "EEE"` gives the matched common-covariance control.
- [`estimate_covariance_family()`](https://bastienchassagnol.github.io/DeCovarT/reference/estimate_covariance_family.md)
  fits the covariances under a known family (Celeux-Govaert families by
  the mclust M-step, gene modules, factor models at a given rank).
- New estimators:
  [`estimate_covariance_shrinkage()`](https://bastienchassagnol.github.io/DeCovarT/reference/estimate_covariance_shrinkage.md)
  (diagonal or isotropic target, penalty chosen by held-out Gaussian
  log-score on a grid) and
  [`estimate_covariance_factor()`](https://bastienchassagnol.github.io/DeCovarT/reference/estimate_covariance_factor.md)
  (Gaussian factor analysis by EM), with
  [`heldout_gaussian_logscore()`](https://bastienchassagnol.github.io/DeCovarT/reference/heldout_gaussian_logscore.md)
  and
  [`covariance_error()`](https://bastienchassagnol.github.io/DeCovarT/reference/covariance_error.md).

### Baselines and competitors

- [`deconvolute_ratios_gls()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_ratios_gls.md)
  and
  [`deconvolute_ratios_wls()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_ratios_gls.md):
  least squares on the simplex with a covariance frozen at a given
  composition.
- [`deconvolute_ratios_ols()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_ratios_Marquardt_Levenberg.md):
  unconstrained least squares, negative coefficients set to zero, then
  divided by their sum.
- [`deconvolute_ratios_cibersort()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_ratios_Marquardt_Levenberg.md)
  standardises the signature (global mean and standard deviation) and
  the bulk before the nu-SVR, as CIBERSORT does. Before, a baseline
  shared by every type went to the SVR intercept; estimates of earlier
  runs differ.
- Wrappers of published methods, moved from the analysis scripts into
  the package:
  [`deconvolute_decals()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_decals.md),
  [`deconvolute_dwls()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_dwls.md),
  [`deconvolute_demixsc()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_demixsc.md),
  [`deconvolute_scdc()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_scdc.md),
  [`deconvolute_music()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_music.md),
  [`deconvolute_bayesprism()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_bayesprism.md),
  [`deconvolute_mead()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_mead.md),
  [`deconvolute_rnasieve()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_rnasieve.md),
  [`deconvolute_redeconv()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_redeconv.md)
  and
  [`run_competitor_batch()`](https://bastienchassagnol.github.io/DeCovarT/reference/run_competitor_batch.md).
  Third-party packages are in Suggests; the Python runners are in
  `inst/python`.

### Vignettes

- The simulation vignettes follow the order of the paper:
  `R3-bivariate-single-cell` is now `R1-bivariate-single-cell`,
  `R1-bivariate-toy` is `R2-bivariate-population`, and
  `R2-advanced-simulation` is `R3-advanced-simulation`. The former
  addresses of these pages are not redirected.
- New `R4-simbu-pseudobulk` (Figure 3 of the article): bulk samples
  summed from the annotated cells of colorectal tumours, 18 scenarios
  and 18 methods, 95% intervals of four of them, and five sensitivity
  analyses (patients or a cohort absent from the reference, cell size,
  absent cell types, scale factors).
- The covariance-driven scenario (§2.3: article R2-covariance-driven,
  `scripts/fig03_variance_covariance_driven.R` and its plot books) is
  removed: the matched core (§2.4) replaces it. The former URLs redirect
  to the matched core.
- The single-cell scenario with two lineages (former §2.5) is archived
  as appendix S7, with the technical stress test planned on top of the
  matched core; appendix S9 plans the hierarchical bridge.
- New 03-3 (measurement and expression models, moved from 05-1), 04-3
  (covariance structures and the covariance share of the information)
  and 04-4 (gene networks with a target overlap, moved from 04-1).
- 02-2 gains several absent types, calibration by simulation under the
  null, an estimated regularised reference, and the parametric bootstrap
  at fixed parameters; 03-2 drops the graphical lasso and the
  nonparanormal route.
- New 02-3 (population and single-cell laws: one model class, two
  generative mechanisms). It names the class shared by both laws
  (heteroscedastic multivariate Gaussian regression with
  composition-dependent mean and covariance), shows that both are curved
  Gaussian exponential subfamilies rather than generalised linear
  models, derives the random-profile and fixed-composition mechanisms,
  discusses random labels and random compositions, and receives the
  bridge section moved from 02-1 (labels unchanged).
- Terminology aligned across vignettes and the article: random-profile
  model (population), fixed-composition aggregation model (single cell);
  “mixture of cells” kept for random cell labels; the GLM sections of
  01-2 and 05-1 now say what does and does not carry over.
- 01-1 gains an appendix on technical scales and on dependent profiles
  and random compositions for the population law; 01-2 gains
  perspectives on propagating the uncertainty of the reference; 02-2
  gains identifiability, existence and consistency for the single-cell
  law, a table of four asymptotic regimes, and the relation to `MEAD`’s
  composition regression.
- 03-1 gains the asymptotic flavours behind its tail statements (cells,
  small dispersion, genes on a dependency graph, samples, reference
  cells), the residual-based gene removal and spillover compensation of
  `cellGeometry`, and corrected statements on `ReDeconv` and `MEAD`;
  04-3 names the Slepian–Bangs formula and the score split behind
  `f_cov`; 05-1 separates the errors-in-variables problem from the three
  methods that model it and revises the `RNA-Sieve` and `ReDeconv`
  comparisons; 05-3 links its composition regression to the two-arm
  contrasts and summarises `imply` for repeated bulks of one individual.
- Simulation vignettes are numbered by the article subsection they
  support: §2.2 (bivariate toy, and its single-cell law) and §2.4
  (matched core, and its continuation on reference estimation).
- Ledger checks V55 (model class, scales, information, MEAD, ReDeconv,
  random labels, Markov versus dependency graphs) and V56 (signature
  spillover and compensation).

## DeCovarT 2.7.0

### Comparing two groups of bulk samples

- New two-level logistic-normal model for two groups of single-cell
  fits:
  [`fit_composition_groups()`](https://bastienchassagnol.github.io/DeCovarT/reference/fit_composition_groups.md),
  [`test_composition_groups()`](https://bastienchassagnol.github.io/DeCovarT/reference/test_composition_groups.md)
  (omnibus likelihood ratio, chi-square or parametric bootstrap),
  [`contrast_composition_groups()`](https://bastienchassagnol.github.io/DeCovarT/reference/contrast_composition_groups.md)
  (per-type contrasts of mean proportions: delta method, profile
  inversion, bootstrap),
  [`mean_composition_logistic_normal()`](https://bastienchassagnol.github.io/DeCovarT/reference/mean_composition_logistic_normal.md),
  [`standard_normal_nodes()`](https://bastienchassagnol.github.io/DeCovarT/reference/standard_normal_nodes.md)
  and
  [`integration_nodes_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/integration_nodes_single_cell.md)
  (integrated profile likelihood on fixed nodes). Theory in
  [`vignette("02-2-single-cell-inference")`](https://bastienchassagnol.github.io/DeCovarT/articles/02-2-single-cell-inference.md),
  section “Comparing two groups”.
- The profile intervals of
  [`contrast_composition_groups()`](https://bastienchassagnol.github.io/DeCovarT/reference/contrast_composition_groups.md)
  start from the delta-method standard error, stay inside the feasible
  range and return `lower_type`/`upper_type`: `"boundary"` when the
  profile is flat up to a face of the simplex.
- The summary-level bootstrap of
  [`test_composition_groups()`](https://bastienchassagnol.github.io/DeCovarT/reference/test_composition_groups.md)
  and
  [`contrast_composition_groups()`](https://bastienchassagnol.github.io/DeCovarT/reference/contrast_composition_groups.md)
  also works with one ILR coordinate (J = 2).
- [`expected_vcov_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/expected_vcov_single_cell.md)
  returns the expected-information covariance of the composition (Schur
  complement over the two scales), the counterpart of the observed
  [`vcov_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/vcov_single_cell.md).

### Starting points of the Newton fit

- `multistart_decovart(initial_p =)` sets the first start (barycentre by
  default, or a numeric estimate such as that of another method, or
  `"qp"`), and `solver = deconvolute_single_cell` restarts the
  single-cell fit. The result also returns `best_start` and `fit`, the
  full solver output of the best start.
- `deconvolute_single_cell(initial_p = "lbfgsb")` starts Newton from the
  L-BFGS-B fit. On the Suppinger gastruloid bulks, Newton from its
  default start stopped below the L-BFGS-B likelihood in most fits at 96
  h; from six starts or from the L-BFGS-B fit it never did.

### Single-cell model at known scales

- [`deconvolute_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_single_cell.md),
  `vcov_single_cell(scales_known = TRUE)`,
  [`fit_firth_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/fit_firth_single_cell.md),
  [`bootstrap_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/bootstrap_single_cell.md),
  [`confint_profile_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/confint_profile_single_cell.md),
  [`restricted_mle_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/restricted_mle_single_cell.md)
  and
  [`lrt_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/lrt_single_cell.md)
  accept known scales (`mean_scale`, `variance_scale`). With known
  scales only the composition is estimated, so G = J genes suffice; with
  profiled scales the fit still needs G \> J.
  [`simulate_bulk_from_cells()`](https://bastienchassagnol.github.io/DeCovarT/reference/simulate_bulk_from_cells.md)
  no longer requires G \> J.
- `deconvolute_single_cell(optimiser = "marquardt")` and
  `bootstrap_single_cell(optimiser = "marquardt")`: Marquardt-Levenberg
  (`marqLevAlg`) in ILR coordinates, through the driver now shared with
  [`deconvolute_ratios_Marquardt_Levenberg()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_ratios_Marquardt_Levenberg.md).
- `bootstrap_single_cell(n_cells_sdlog =)` redraws the cell count of
  each replicate from a log-normal law, so the interval carries an
  uncertain cell count.
- `single_cell_likelihood(mean_scale, variance_scale)` evaluates the
  model at known scales. In
  [`deconvolute_ratios()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_ratios.md),
  a method entry may carry `scales = "true"` (the true scales of each
  bulk) or `"nominal"` (the design value, `nuisance_nominal`), and
  `working_sigma` (the covariances that method assumes, for instance
  their diagonals). The simulator reads `n_cells_cv` to draw one
  log-normal cell count per bulk.
- The `oracle` interval of the single-cell likelihood (simulation
  benchmark) now uses the expected Fisher information at the true
  composition
  ([`expected_fisher_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/expected_fisher_single_cell.md)),
  as the population one does. The observed information at the truth,
  used before, is not positive definite when the score is not zero
  there, and the interval was then missing.

### Simulation study

- New scenario `scripts/fig05_bivariate_single_cell.R` and vignette
  `R3-bivariate-single-cell` (§2.4): the bivariate toy on the
  single-cell model. The two-lineage scenario becomes
  `scripts/fig06_single_cell_hierarchical.R` and vignette
  `R4-single-cell-hierarchical` (§2.5).
- The RNA-Sieve runner installs a corrected `_minimize_alpha`: under
  cvxpy 1.6 the released update never moved the proportions from their
  start. Competitor results of figures 3 and 6 computed before this fix
  score RNA-Sieve’s start.
- Vignette TikZ diagrams are compiled locally to SVG
  (`scripts/dev/compile_vignette_tikz.R`); the TikZ source stays in the
  vignette, hidden.
- The three-dimensional `rgl` book (`loglik_rgl.pdf`) is drawn only for
  the bivariate two-gene scenario (figure 2: two cell types, and never
  more than three). Figures with more cell types keep the 2-D
  log-likelihood surfaces. `rgl` and `png` stay in Suggests.

## DeCovarT 2.6.0

### Gaussian draws from Cholesky factors

- [`simulate_bulk_from_cells()`](https://bastienchassagnol.github.io/DeCovarT/reference/simulate_bulk_from_cells.md),
  [`simulate_bulk_mixture()`](https://bastienchassagnol.github.io/DeCovarT/reference/simulate_bulk_mixture.md),
  [`simulate_reference_replicates()`](https://bastienchassagnol.github.io/DeCovarT/reference/simulate_reference_replicates.md)
  and the population and single-cell parametric bootstraps draw from the
  upper Cholesky factor of the covariance (`mu + Z R`), computed once
  per cell type, in place of
  [`MASS::mvrnorm()`](https://rdrr.io/pkg/MASS/man/mvrnorm.html). The
  law is the same; the numbers for a given seed differ from 2.5.0.
- Cause: [`MASS::mvrnorm()`](https://rdrr.io/pkg/MASS/man/mvrnorm.html)
  takes a full eigendecomposition (LAPACK `dsyevr`). Under OpenBLAS
  0.3.20 (Ubuntu 22.04) on an Intel Xeon w9-3575X, `dsyevr` stopped with
  “error code 1” on well-conditioned G = 200 covariances of figure 5: 6
  failures in 1,004 calls with the SkylakeX kernel, 13 in 502 with
  Nehalem, 2 with Sandybridge or Prescott, none with Haswell. With the
  reference LAPACK on the OpenBLAS kernels the same six calls failed;
  with the reference BLAS none did. The fault is in the OpenBLAS BLAS
  kernels, not in R, MASS or LAPACK. Draft reports are in
  `scripts/reports/`.

### Reproducible scenarios

- [`run_simulation_benchmark()`](https://bastienchassagnol.github.io/DeCovarT/reference/run_simulation_benchmark.md)
  gains `seed` (scenario `i` runs under `withr::with_seed(seed + i)`)
  and `scenarios` (run a subset of rows, keeping their index for the
  seed). A failed scenario is reproduced exactly with `scenarios = i`.
- `deconvolute_ratios(label =)` logs one line per solver: the scenario
  label, the solver, the number of bulks, the elapsed time and the fits
  with no estimate. `run_simulation_benchmark(verbose = TRUE)` sets it.

## DeCovarT 2.5.0

### Breaking changes

- **Likelihood objects replace the `model` string**, in the manner of
  `glm(family = binomial)`.
  [`population_likelihood()`](https://bastienchassagnol.github.io/DeCovarT/reference/population_likelihood.md)
  and
  [`single_cell_likelihood()`](https://bastienchassagnol.github.io/DeCovarT/reference/population_likelihood.md)
  return an object of class `decovart_likelihood` holding the simulator,
  log-likelihood, score, Wald standard errors, curvature check,
  parameter rows and interval menu of each model.
  [`deconvolute_ratios()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_ratios.md)
  and
  [`run_simulation_benchmark()`](https://bastienchassagnol.github.io/DeCovarT/reference/run_simulation_benchmark.md)
  take `likelihood =` (the object or its constructor) in place of
  `model = "population" | "single_cell"`.
- `benchmark_likelihood()`, exported in 2.4.0, is removed; its functions
  are fields of the likelihood objects and take `(p, y, mu, Sigma)`.

### Boundary estimates

- L-BFGS-B works on the closed orthant and returns exact zeros: one zero
  proportion (a face), two (an edge), up to J - 1 (a vertex, one cell
  type making up the whole sample). Newton-Raphson in ILR coordinates
  never does. At any such estimate the Wald, ILR and oracle intervals
  are undefined and are `NA`, the scale rows of the single-cell model
  included.
- The figure 5 crash at G = 200 was a shape error, not a failure of an
  interval derivation: on a boundary estimate the empty single-cell
  interval had the J composition rows only, while interior ones also had
  the four scale rows. Every bulk now has the rows of
  `likelihood$parameters()`.
- The optimisation table gains `n_zero` (zero proportions per bulk) and
  the interval table `n_boundary` (bulks with a zero proportion): Wald
  and ILR coverage is over interior estimates only.
- The population simulator now draws from `generative_mean` and
  `generative_sigma` when a scenario sets them, as the single-cell one
  already did; population scenarios do not set them, so their bulks are
  unchanged.
- Profile intervals refit from the bulk and do not depend on the solver;
  the figure scripts now request them under Newton-Raphson only.

## DeCovarT 2.4.0

- **Benchmark interval tables tolerate a missing parameter row.** When
  one bulk’s interval omitted a parameter (seen with L-BFGS-B at G = 200
  in figure 5),
  [`compute_benchmark_metrics()`](https://bastienchassagnol.github.io/DeCovarT/reference/compute_benchmark_metrics.md)
  stopped with a subscript error. That bulk now counts as having no
  interval for the parameter. A sample whose optimiser returns no finite
  estimate is counted separately in `n_numerical_failures`, and its
  convergence record is `"numerical failure"`.

- **Exported for scripts, so none needs `:::` or
  [`get()`](https://rdrr.io/r/base/get.html).**
  [`scale_covariances_to_overlap()`](https://bastienchassagnol.github.io/DeCovarT/reference/scale_covariances_to_overlap.md),
  [`hellinger_gaussian()`](https://bastienchassagnol.github.io/DeCovarT/reference/hellinger_gaussian.md)
  (formerly `.hellinger_gaussian()`),
  [`kkt_residual()`](https://bastienchassagnol.github.io/DeCovarT/reference/kkt_residual.md)
  (formerly `.kkt_residual()`) and `benchmark_likelihood()` (formerly
  `.benchmark_model()`).

- **No package-level mutable state.** `cli` and `withr` move to Imports.
  The plain-text fallback of the `.ui_*` wrappers is removed and the
  package calls `cli` directly. The single-slot Cholesky cache of the
  covariance mixture is removed. Estimates are unchanged. Newton fits
  take 1.1 to 1.4 times as long at G = 20 (about 0.1 s per 200 fits); at
  G = 200 repeated timings ranged from 0.6 to 1.5 times, because the
  identity check on the covariance array costs about as much as the
  factorisation it saves. The qrng-missing note is shown once through
  `cli`’s own frequency control; its
  [`runif()`](https://rdrr.io/r/stats/Uniform.html) fallback no longer
  changes the caller’s random state. `.with_seed()` delegates to
  [`withr::with_seed()`](https://withr.r-lib.org/reference/with_seed.html).

- New test `test-linear-algebra.R` fails when BLAS / LAPACK return wrong
  Cholesky factors or inverses. This happens with OpenBLAS 0.3.20 on
  Intel Xeon w9-3575X (set `OPENBLAS_CORETYPE=Haswell` before R starts).
  SkylakeX repairs [`chol()`](https://rdrr.io/r/base/chol.html) and
  [`solve()`](https://rdrr.io/r/base/solve.html) but not every `dsyevr`
  call; Haswell is the kernel for which both were correct.

- **Simulation benchmarks rebuilt (figures 2, 3 and the new figure 5).**

  - [`deconvolute_ratios_L_BFGS_B()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_ratios_Marquardt_Levenberg.md)
    now runs L-BFGS-B on the closure chart p = w / sum(w), w \>= 0, and
    maximises the convolution likelihood itself: box KKT points are
    simplex KKT points and exact zeros are reachable. The former fit
    renormalised a box-constrained surrogate, whose faces were not
    stationary (KKT residual about 0.1). A stick-breaking box was tried
    first and rejected: once a stick is exhausted the later coordinates
    have no gradient, and the solver stopped at vertices up to 2.19
    log-likelihood units below the maximum (0.0008 at most for the
    closure chart).
  - `deconvolute_single_cell(optimiser = "lbfgsb")` maximises the
    profile log-likelihood on the same chart; `bootstrap_decovart()` and
    [`bootstrap_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/bootstrap_single_cell.md)
    gain `optimiser`, so bootstrap refits use the optimiser of the
    estimate.
  - [`rescale_single_cell_moments()`](https://bastienchassagnol.github.io/DeCovarT/reference/rescale_single_cell_moments.md):
    the cell size now scales the covariance quadratically, S_j^2
    Sigma_j^theta, as it scales every gene of a cell; the overlap of two
    types of equal size no longer depends on that size.
  - `scale_covariances_to_overlap(pairs = )` calibrates the mean overlap
    of selected pairs of types (siblings of a lineage).
  - New
    [`simulate_reference_replicates()`](https://bastienchassagnol.github.io/DeCovarT/reference/simulate_reference_replicates.md):
    an independent reference panel of individuals (and cells) per type,
    for benchmark methods that estimate the reference moments
    themselves.
  - `run_simulation_benchmark(model = "single_cell", return_data = TRUE, reference = )`
    simulates bulks from cells, scores the realised fractions and the
    two scales, and returns the bulks and a reference panel. Each
    deconvolution entry accepts a `ci` list; the new `intervals` table
    reports, per method and interval construction (Wald, ILR, profile,
    bootstrap, oracle, and the single-cell REML variants), the coverage
    with its Wilson Monte Carlo interval, the mean and median width and
    the share of intervals leaving \[0, 1\].
  - Figure scripts: `scripts/fig02_bivariate_toy.R`,
    `scripts/fig03_variance_covariance_driven.R` and the new
    `scripts/fig05_single_cell_hierarchical.R` (four cell types in two
    lineages, 32 + 1 scenarios) share one layout: run size from
    `DECOVART_N_REPLICATES`, `DECOVART_N_BOOT`, `DECOVART_N_REFERENCE`,
    `DECOVART_CORES` and `DECOVART_POSTPROCESS_ONLY`;
    `figXX_benchmark.rds` with every result and `figXX_plot_data.rds`
    keyed by figure file stem. Figures 3 and 5 add MEAD (R package),
    RNA-Sieve and ReDeconv (Python, through a `uv` project in
    `scripts/benchmark_metrics/python/`) with gene filters off; DECALS
    has no public code and is not run.
  - Single-cell intervals and bootstraps also cover the platform scale a
    = phi / c and the cell count n = c^2 / phi (rows `platform_scale_a`
    and `cell_count_n`), formed on the log scale so both stay positive;
    the benchmark scores them against the true a and n.
  - [`generate_random_network_skeleton()`](https://bastienchassagnol.github.io/DeCovarT/reference/generate_random_network_skeleton.md)
    accepts `block_sizes` for a stochastic block model with fixed,
    contiguous blocks, and returns the block of every gene as attribute
    `"block"`. Figures 3 and 5 use three blocks of equal size; in figure
    5 the two siblings of a lineage share one skeleton (block model for
    types 1-2, scale-free for types 3-4) and differ only by 5% of sign
    flips on the lineage’s edge weights.
  - Figures 2, 3 and 5 run NNLS next to `lsei`; figures 3 and 5 add the
    robust linear model
    ([`deconvolute_ratios_rlm()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_ratios_Marquardt_Levenberg.md)).
    RNA-Sieve is scored with its released interval and with the paper’s
    Fisher and Godambe intervals recomputed on all genes.
  - `scripts/auxiliary/` is split into `scripts/benchmark_metrics/` and
    `scripts/visualisation/`; the vignette figure scripts move to
    `vignettes/scripts/` (later merged into
    `scripts/theory_illustrations/`); the bibliography tools in
    `scripts/curate_bibliography/` are a `uv` project.
  - Theory vignettes are reorganised into population and single-cell
    references, each split into generative model and optimisation, then
    inference: `theory-population-generative-optimisation`,
    `theory-population-inference`,
    `theory-single-cell-generative-optimisation` and the new
    `theory-single-cell-inference`. New vignette
    `fig05-single-cell-hierarchical`.

- **Fixes to the interval and test machinery, found by simulation.**
  `scripts/benchmark_metrics/check_confidence_interval_coverage.R`
  checks the information matrices against independent computations and
  the coverage of every interval method (300 replicates).

  - `restricted_mle_decovart()` and
    [`restricted_mle_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/restricted_mle_single_cell.md)
    used BFGS from the barycentre; with pooled columns the first step
    could jump to a vertex, where the likelihood is flat, and stop there
    (an estimate of (1, 0) for a true (0.7, 0.3)). Both now run the
    trust-region Newton driver on the face with the pooled analytic
    Hessian (`.fit_on_face()`). This affects `lrt_decovart()`,
    `confint_profile_decovart()`, `bootstrap_decovart()` and the pooled
    `confint_decovart()` menu.
  - A profile interval whose upper end reaches the face returned the
    estimate instead of 1; a failed refit now gives `NA` with a warning.
  - A null `p_j = 1` fixes J - 1 coordinates on faces; the
    chi-bar-square tests now count them.
  - `vcov_single_cell(scales_known = TRUE)` gives the covariance of a
    fixed-scale or two-stage fit instead of the profile covariance.
  - The reference bootstraps regenerate the bulk from the fitted model
    and refit it with the resampled moments; drawing it from the
    resampled moments hid the reference error (coverage 0.76 instead of
    0.92).
  - Bootstraps report `n_failed`.
  - `confint_single_cell(variance = "reml")` and
    `confint_profile_single_cell(variance = "reml")` correct for the G -
    J residual degrees of freedom of the variance scale (covariance
    inflated by G / (G - J), Student-t quantiles, chi-square interval
    for phi, exact linear-model profile cut-off). With G = 10 the
    default `"ml"` intervals cover 0.84 to 0.93 at the 0.95 level.

- **Smaller, flatter internals.** `equicorrelation_gram()` is no longer
  exported: `generate_mean_signature_matrix(target_cosine = )` builds
  the same Gram matrix, and its generated means are unchanged bit for
  bit. The gene frames, the Cholesky test, the two precision-inversion
  loops, the one-line metrics and the convergence helpers of the
  benchmark are merged or inlined. Every solver returns one convergence
  record (`code`, `iterations`, `message`, `rdm`);
  [`compute_benchmark_metrics()`](https://bastienchassagnol.github.io/DeCovarT/reference/compute_benchmark_metrics.md)
  loses the unused `lower` and `upper` arguments. A seeded gene frame
  restores the global random state. Simulated covariances are now
  inverted through the Cholesky factor of the precision (exactly
  symmetric, three to five times faster than QR, no less accurate);
  simulated datasets change in their last bits, and through
  [`MASS::mvrnorm()`](https://rdrr.io/pkg/MASS/man/mvrnorm.html) in
  their draws, so benchmarks must be rerun.

- **Confidence intervals for both mixture models.** `confint_decovart()`
  chooses an interval for the population convolution. The default maps a
  Wald interval for the ILR coordinate through the inverse chart
  ([`confint_ilr_backtransform()`](https://bastienchassagnol.github.io/DeCovarT/reference/confint_ilr_backtransform.md)).
  `wald` is the delta method, `firth` is a Jeffreys-penalised Wald
  interval, `profile` inverts the likelihood ratio, and `bootstrap` /
  `reference` are the existing resamples.
  [`confint.decovart_fit()`](https://bastienchassagnol.github.io/DeCovarT/reference/fit_population.md)
  is unchanged and remains the per-column delta method.
  [`confint_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/confint_single_cell.md)
  uses the same names for the profile likelihood. Intervals for the
  composition come from the Schur complement that removes the two
  scales; intervals for the scales come from the complementary Schur
  complement, on the log scale by default.
  [`deconvolute_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_single_cell.md)
  now returns `vcov`, `vcov_rho` and `vcov_nuisance`. Higher-order and
  sandwich corrections for a plug-in covariance are not included. With
  several donors in every cell type the reference bootstrap resamples
  donors and keeps the bulk fixed; otherwise it resamples columns within
  each type and regenerates the bulk. Cell-type labels are not shuffled.

- **Single-cell mixture, separate from the population convolution.**
  Cell-level moments and the bulk sum of cells are
  [`rescale_single_cell_moments()`](https://bastienchassagnol.github.io/DeCovarT/reference/rescale_single_cell_moments.md)
  and
  [`simulate_bulk_from_cells()`](https://bastienchassagnol.github.io/DeCovarT/reference/simulate_bulk_from_cells.md).
  [`deconvolute_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_single_cell.md)
  starts from a free-scale non-negative least-squares fit, then profiles
  the mean and variance scales out in closed form and runs
  Newton-Raphson on the profile log-likelihood of the ILR coordinates
  ([`profile_loglik_single_cell_ilr()`](https://bastienchassagnol.github.io/DeCovarT/reference/profile_loglik_single_cell_ilr.md),
  exact score, Schur-complement Hessian). One loop reaches the joint
  maximum; the former scale/composition alternation needed up to 95
  outer updates. `profile = FALSE` keeps the two-stage plug-in fit for
  comparison. The fit requires `G > J`. Default reference: raw cell
  covariance and cell fractions. The population log-likelihood is
  unchanged (`p^2` covariance weights).

- **Shared ILR chart and Newton driver.** The simplex chart
  ([`helmert_basis()`](https://bastienchassagnol.github.io/DeCovarT/reference/helmert_basis.md),
  [`isometric_logistic()`](https://bastienchassagnol.github.io/DeCovarT/reference/isometric_logistic.md),
  [`repair_simplex()`](https://bastienchassagnol.github.io/DeCovarT/reference/repair_simplex.md),
  …) is in `R/02_00_ilr_chart.R`; the cached covariance factorisation
  and the `nlminb` trust-region driver are in
  `R/02_00_likelihood_core.R`. Files specific to the `p^2` convolution
  carry a `population_` tag (`R/01_01_population_toy_simulation.R`,
  `R/02_02_population_decovart_estimate_ratios.R`,
  `R/02_03_population_decovart_fit.R`). The Newton driver now sets
  `abs.tol = 0`: PORT’s absolute-function test assumes a nonnegative
  objective, and a negative log-likelihood can cross zero.

- **Benchmark code split into run, metrics and visualisation.**
  `R/04_01_run_benchmark.R` fits every algorithm to every sample;
  `R/04_02_run_simulation_benchmark.R` runs the scenario grid;
  `R/04_03_performance_metrics_global.R` scores the whole composition
  vector; `R/04_04_performance_metrics_celltype.R` scores each cellular
  ratio across replicates (Pearson, presence F1, bias, coverage). Plots
  move to `R/05_01_monte_carlo_plots.R` and
  `R/05_02_algorithm_similarity.R`, with a third call graph. Entropy,
  MixSim overlap, Jeffreys divergence and the () parser move to the
  scenario files (`01_03`, `01_04`);
  [`repair_simplex()`](https://bastienchassagnol.github.io/DeCovarT/reference/repair_simplex.md)
  to the estimation file.

- **Removed from the package.** `plot_correlation_Heatmap()` (its input
  columns no longer exist in benchmark output), `check_true_theta()` (a
  wrapper of the internal parser), `spd_affine_invariant_distance()`
  (folded into
  [`compute_average_riemannian()`](https://bastienchassagnol.github.io/DeCovarT/reference/compute_average_riemannian.md)),
  `compute_glmnet_gene_scores()` (moved, with its cross-validated
  variant, to `scripts/experimental/compute_glmnet_gene_scores.R`, since
  removed), and the unexported file writers. Scores that do not apply in
  a benchmark table are now `NA` instead of the string `"irrelevant"`.
  The package no longer writes files (srr G4.0 is now not applicable).

- **Script helpers out of `R/`.** `write_simulation_artefacts()`,
  `read_simulation_artefacts()`, the fig02 / fig03 factor orders and
  display labels, and the expected-Fisher Wald refresh move to
  `scripts/auxiliary/benchmark_artefacts.R`. The figure-book scripts
  become `scripts/visualisation/05_03` to `05_06`, loaded together by
  `scripts/visualisation/load_visualisation.R`. The fig02, fig03 and
  regen scripts now source that loader: before, they called the book
  functions without sourcing the files that define them.

- **Bug fix: Hessian for four or more cell types.**
  [`hessian_loglik_unconstrained()`](https://bastienchassagnol.github.io/DeCovarT/reference/hessian_loglik_unconstrained.md)
  filled its lower triangle with `H[lower.tri(H)] <- H[upper.tri(H)]`,
  which pairs the wrong entries as soon as (J): the returned matrix was
  neither symmetric nor the Hessian. Newton–Raphson (the
  `fit_decovart()` default), Marquardt–Levenberg,
  [`hessian_loglik_constrained()`](https://bastienchassagnol.github.io/DeCovarT/reference/hessian_loglik_constrained.md)
  and the eigenvalues of
  [`boundary_diagnostics()`](https://bastienchassagnol.github.io/DeCovarT/reference/boundary_diagnostics.md)
  were affected for (J); the score and the Fisher (Wald) covariance were
  not. The score, Hessian and expected Fisher information are now
  vectorised around one shared information block (about six times
  faster), and a (J=4) test checks the Hessian against `numDeriv`.

- **Dense covariance only; structured backends move to
  `scripts/experimental/`.** `new_decovart_covariance()`,
  `sigma_logdet()`, `sigma_solve()`, `sigma_quadform()`,
  `sigma_trace_precision_times()` and
  `covariance_structure_from_graph_model()` leave the package, and
  [`.sigma_p_factorisation()`](https://bastienchassagnol.github.io/DeCovarT/reference/dot-sigma_p_factorisation.md)
  loses its `backend` argument. The appendix S2 script sources
  `scripts/experimental/covariance_backends.R`. `Matrix` is no longer
  imported.

- **Fixed-covariance GLS competitor removed.** `fixed_gls_covariance()`
  and
  [`deconvolute_ratios_gls()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_ratios_gls.md)
  leave the package; the S4 script and the S1 vignette compute the
  mean-only GLS fit locally.

- **Inference split by geometry.** `R/03_01_interior_intervals.R` (Wald
  and profile-likelihood intervals), `R/03_02_boundary_tests.R`
  (restricted MLE on faces, chi-bar-square, likelihood-ratio tests,
  boundary diagnostics) and `R/03_03_resampling_inference.R` (parametric
  and reference bootstraps, equivariance check). `multistart_decovart()`
  moves next to
  [`starting_simplex()`](https://bastienchassagnol.github.io/DeCovarT/reference/starting_simplex.md).

- **Simpler inference interface.** `restricted_mle_decovart()` is now
  the single fitting engine: `y` may be a vector or a (GN) matrix of
  replicates, and `fixed = NULL` gives the unrestricted MLE on the
  closed simplex. The `bulk_expression` argument of `lrt_decovart()`,
  `confint_profile_decovart()`, `bootstrap_decovart()`,
  `equivariance_check_decovart()` and `reference_bootstrap_decovart()`
  is removed: pass replicates as the columns of `y`. Constrained ratios
  must be named by cell types (integer indices are no longer accepted).
  `reference_bootstrap_decovart()` takes a named list of purified
  matrices only (`cell_type_labels` removed).
  `profile_loglik_decovart()` and the internal `.inner_product()` are
  removed.

- **File layout and dropped ALR helpers.** Source files now follow the
  article: `01_` simulations, `02_` optimisation and estimation, `03_`
  intervals, `04_` benchmarks. `additive_logistic()`,
  `additive_log_ratio()` and their Jacobian and Hessian leave the
  package; solvers use the isometric log-ratio chart. Figure scripts
  that still draw an ALR surface keep those two maps under
  `scripts/auxiliary/`.

- **Confidence intervals: regularity, geometry and the three tests.**
  The MLE vignette and the article appendix now state the regularity
  conditions of the large-sample approximation (interior truth, fixed
  dimension, replication over biological samples, not genes), add the
  small-dispersion limit in the number of cells for one bulk sample,
  compare Wald, likelihood-ratio and score tests and their inversion
  into intervals, treat nuisance scales through the envelope theorem and
  parameter orthogonality, and describe higher-order corrections
  (modified likelihood root, Bartlett). The logit-scale Wald route and
  the variational sandwich are removed. The article now splits each
  model into optimisation and inference, moves the chart choice, the
  single-cell fit and the robust variants to the appendix, derives
  Fisher scoring as iteratively reweighted least squares, and groups the
  perspectives into modelling, optimisation and estimating-equation
  inference (GEE, GMM, HC corrections).

- **`reference_bootstrap_decovart()` loses `method = "dirichlet"`.** The
  Dirichlet composition sweep measured performance across random
  mixtures, not uncertainty for one observed bulk, so it is removed
  together with its `dirichlet_alpha` argument and `p_simulated` output.
  The function now always needs `y` or `bulk_expression` and resamples
  donors (default) or cells within each cell type, with replacement.
  Random Dirichlet starting points of the solvers are unchanged.

- **Fig02 performance books.** Twelve meta-scenario pages (small then
  large CLD; homoscedastic then heteroscedastic; balanced / moderately /
  highly unbalanced), each a 2-by-2 of correlation corners ((0,0)),
  ((-0.8,-0.8)), ((0.8,0.8)), ((-0.8,0.8)). Similarity heatmaps cluster
  paired (p) within each corner and draw a dendrogram on the **right**,
  flush with the tiles. Wald forests omit NNLS, LSEI, and SA. Whiskers
  use the expected-Fisher SE at the true composition
  (`confint.decovart_fit` / `vcov_ilr_delta`; constant per scenario)
  together with the empirical Monte Carlo SD; bold two-line `geom_label`
  boxes (one per solver, vertically centred between the two cell types)
  report RMSE and coverage, which coincide for (p_1) and (p_2) on the
  unit simplex. Rainclouds plot (p) with vertical lines at the true
  proportions on a 30-inch canvas and translucent slabs. A 12-page
  solver-dot book uses the same 9-by-9 correlation factorial as the RMSE
  heatmaps (enrichplot-style: colour RMSE, size Aitchison; horizontal
  y-axis labels). ggplot `data` for each book (not rgl) is written to
  `output/fig02/ggplot_rds/`. Scenario factors are relevelled with
  `forcats` (Suggests) when artefacts are read.

- **Fig02 density books.** Kernel-density rasters fill the gene-axis
  window (no inner white frame). Bulk pages drop the 95% Gaussian
  ellipses with a (^2_2) footnote. ILR profiles use () so unbalanced
  compositions are not cropped, and plot the relative likelihood L/\max
  L on a log10 y-axis with `annotation_logticks()`. Page titles follow
  the same CLD / variance / composition order as the performance books.
  Log-likelihood outputs split into `loglik_surface_p.pdf` (ratio
  lattice), `loglik_ilr_profile.pdf` (ILR () profile with MLE), and
  `loglik_rgl.pdf` plus interactive `loglik_rgl.html`.

- **Fig03 covariance-driven grid.** G=20, J=3. Graph generators are
  scale-free and cluster (stochastic block model) only: a 2^{2}
  assignment on the mean-collinear types, type 3 held at scale-free,
  times three *target MixSim average overlaps* (global covariance scale,
  precision zeros kept; 4\times 3\times 3=36 scenarios).
  `hybrid_config.rds` stores `graph_generators` (model + `graph_params`
  per cell type) alongside `true_theta`, plus realised `BarOmega`,
  f\_{\mathrm{cov}}, and pairwise AIRM distance. Convolution-likelihood
  solvers attach interior simplex standard errors from
  `vcov_ilr_delta()` inside
  [`deconvolute_ratios()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_ratios.md)
  (the same object as
  [`vcov.decovart_fit()`](https://bastienchassagnol.github.io/DeCovarT/reference/fit_population.md)
  /
  [`confint.decovart_fit()`](https://bastienchassagnol.github.io/DeCovarT/reference/fit_population.md)).
  Mean-only solvers (NNLS, LSEI) leave coverage, mean model SE, and
  `se_sd_ratio` missing. The ALR helper `vcov_alr_delta()` has been
  removed.

- **Fig03 latent-space and resource books.**
  `save_hybrid_latent_projection_book()` writes a 16-page 2-D book
  (extreme MixSim overlap () extreme Shannon composition () four CT1/CT2
  topologies). The top row is independent Thomson
  [`factanal()`](https://rdrr.io/r/stats/factanal.html) scores per type;
  the bottom row is a shared MCFA plane on convolution draws, MCFA on an
  unsupervised mixture with weights (), and supervised `MclustDR`.
  Runtime and memory rainclouds (`save_hybrid_runtime_book()`,
  `save_hybrid_memory_book()`) use one page per composition, facet
  overlap, and log10 y with a rug of Monte Carlo draws. Fig02 has the
  matching pair `save_bivariate_runtime_book()` /
  `save_bivariate_memory_book()` (correlation corners on the x-axis).

- **Overlap in moderate dimension.**
  [`compute_average_overlap()`](https://bastienchassagnol.github.io/DeCovarT/reference/compute_average_overlap.md)
  uses MixSim Davies quadrature for G\<4 and stratified Sobol Monte
  Carlo
  ([`overlap_gaussian_mc()`](https://bastienchassagnol.github.io/DeCovarT/reference/overlap_gaussian_mc.md),
  default 10^4 draws per component) when G\ge 4.
  [`scale_covariances_to_overlap()`](https://bastienchassagnol.github.io/DeCovarT/reference/scale_covariances_to_overlap.md)
  calibrates a global covariance scale to a target average overlap.
  Affine-invariant Riemannian distance of the \Sigma_j is
  `riemannian_sigma`. Theory:
  `vignettes/theory-distance-covariance.qmd`.

- **Faceted plots.**
  [`theme_decovart_facets()`](https://bastienchassagnol.github.io/DeCovarT/reference/theme_decovart_facets.md)
  (black strips, panel border, after the
  atlas-feature-selection-benchmark `theme_features`) is the default for
  forest, raincloud, metric tiles, and similarity heatmaps. Fig02 PDFs
  are written under `output/fig02/density_visualisations/` and
  `output/fig02/performance_visualisations/` at a wide canvas and 320
  dpi.

- **Simulation artefacts.** `write_simulation_artefacts()` /
  `read_simulation_artefacts()` persist the design grid, scenario
  descriptors (including Jeffreys), `\theta`, and ADEMP metrics as four
  RDS files keyed by `ID`. The written config uses the canonical design
  columns (`proportions`, `centroids`) and drops `true_theta` (stored in
  the theta artefact) and `scenario_idx` (encoded in `ID`). Fig02 IDs
  are `B{idx}_{Ho|He}_{Ba|Mo|Hi}_{Sm|Lg}`.

- **Scenario descriptors.**
  [`describe_simulation_scenario()`](https://bastienchassagnol.github.io/DeCovarT/reference/describe_simulation_scenario.md)
  now reports `max_cosine`, `mean_euclidean` (centroid / CLD gap),
  unweighted pairwise Hellinger (`hellinger`; the distance is symmetric)
  plus optional `hellinger_weighted`, and keeps Jeffreys as a
  supplementary column on the descriptors artefact.

- **Bivariate figures.** Purified and bulk 2-D densities fill the
  gene-axis window with a
  [`MASS::kde2d()`](https://rdrr.io/pkg/MASS/man/kde2d.html) raster
  (viridis). Purified pages keep red-circle / green-triangle centroids
  and exact 95% Gaussian ellipses (`gaussian_confidence_ellipse()`);
  bulk pages keep centroids only. Bulk pages collect a shared legend
  with
  [`cowplot::get_legend()`](https://wilkelab.org/cowplot/reference/get_legend.html).
  Log-likelihood books evaluate ((p_1,p_2)) on a ratio lattice (not gene
  space): ggplot rasters versus a true
  [`rgl::persp3d()`](https://dmurdoch.github.io/rgl/dev/reference/persp3d.html)
  surface that marks the simulation proportions.
  `plot_mc_raincloud(include_dots = FALSE, max_rows = …)` avoids the
  `quadprog` long-vector crash on the 972-scenario grid.

- **Negative bulk.** `.prepare_deconvolution_inputs()` warns on negative
  expression instead of aborting.
  [`run_simulation_benchmark()`](https://bastienchassagnol.github.io/DeCovarT/reference/run_simulation_benchmark.md)
  no longer floors Gaussian draws at 0.

- **Scenario 3 (variance-driven).** Fixed Gram \cos(\mu_1,\mu_2)=0.9,
  \cos(\mu_j,\mu_3)=0.1; 2^3 graph assignments (Erdős–Rényi /
  scale-free) \times three precision cushions; compositions from
  [`composition_from_entropy()`](https://bastienchassagnol.github.io/DeCovarT/reference/composition_from_entropy.md)
  at H^{\star}\in\\1,0.5,0.1\\; solvers LSEI, CIBERSORT, L-BFGS-B,
  Newton–Raphson, Marquardt–Levenberg (n=50, G=10). Descriptor docs use
  one callout per family in the synthetic-scenarios vignette.
  `kappa_sigma_p` is now returned beside the reciprocal ratio.
  `generate_mean_signature_matrix(nonnegative = TRUE)` uses a
  disjoint-support frame so signatures stay nonnegative. Graph
  precisions are completed by a uniform spectral shift and extra-loaded
  until both \Omega and \Sigma=\Omega^{-1} admit a Cholesky factor
  (support and signs of W unchanged). Failed \hat p entries are treated
  as absent when scoring presence F1.
  `simulate_bulk_mixture(truncate_negative = TRUE)` floors bulk
  coordinates at 0 (used by
  [`run_simulation_benchmark()`](https://bastienchassagnol.github.io/DeCovarT/reference/run_simulation_benchmark.md)).

- **Terminal UI.** Optional Suggests `cli` formats messages, warnings
  and errors (`cli_alert_*` / `cli_abort`, with base
  [`message()`](https://rdrr.io/r/base/message.html) /
  [`stop()`](https://rdrr.io/r/base/stop.html) fallback).
  `run_simulation_benchmark(verbose = TRUE)` logs each scenario row;
  grids of 10 or fewer scenarios also tick every 10 inferred samples.

- **Documentation layout.** Paper scenarios live in the
  `fig02-bivariate-toy` and `fig03-variance-driven` articles (one script
  each: `scripts/fig02_bivariate_toy.R`,
  `scripts/fig03_variance_driven.R`). Regular-case MLE checks and
  identifiability sit in Appendix S1. ADEMP / Nature Methods reporting
  is at the end of
  `vignettes/theory-synthetic-scenarios-mean-covariance.qmd`.

- **Monte Carlo figures.**
  [`pivot_mc_estimates()`](https://bastienchassagnol.github.io/DeCovarT/reference/pivot_mc_estimates.md),
  [`plot_mc_raincloud()`](https://bastienchassagnol.github.io/DeCovarT/reference/plot_mc_raincloud.md)
  (`ggplot2` + `ggdist` horizontal rainclouds of \hat p_j-p_j^{\star}),
  [`plot_mc_forest()`](https://bastienchassagnol.github.io/DeCovarT/reference/plot_mc_forest.md)
  (ADEMP summaries with Wilson whiskers on the coverage rate),
  [`plot_algorithm_similarity()`](https://bastienchassagnol.github.io/DeCovarT/reference/plot_algorithm_similarity.md)
  (`geom_tile` + `hclust(1-r)`), and
  [`plot_mc_metric_dots()`](https://bastienchassagnol.github.io/DeCovarT/reference/plot_mc_metric_dots.md)
  (faceted min-max scores; no default composite). Optional Suggests:
  `ggdist`, `ggdendro`. `ComplexHeatmap` remains for linked multi-omics
  grids only.

- **Solver starts.**
  [`starting_simplex()`](https://bastienchassagnol.github.io/DeCovarT/reference/starting_simplex.md)
  (used by all ILR maps) accepts the barycentre (default), a Dirichlet
  draw (`initial_p = "dirichlet"`, `dirichlet_alpha = 1` uniform on the
  simplex; \alpha\>1 centre-biased; \alpha\<1 face-biased; several
  independent draws for multistarts), or a mean-only simplex QP
  (`initial_p = "qp"` via
  [`deconvolute_ratios_deconrnaseq()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_ratios_Marquardt_Levenberg.md)).
  `multistart_decovart()` uses the Dirichlet path.

- **Fixed-covariance GLS competitor.**
  [`deconvolute_ratios_gls()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_ratios_gls.md)
  wraps [`MASS::lm.gls()`](https://rdrr.io/pkg/MASS/man/lm.gls.html)
  with a known G\times G residual covariance; `fixed_gls_covariance()`
  builds the global-diagonal W at a declared p (default 1/J).
  Unconstrained OLS (`deconvolute_ratios_lsfit`) has been removed.

- **ILR / Helmert simplex chart.** Frequentist solvers and
  [`vcov.decovart_fit()`](https://bastienchassagnol.github.io/DeCovarT/reference/fit_population.md)
  now use isometric log-ratio coordinates on a Helmert basis
  ([`helmert_basis()`](https://bastienchassagnol.github.io/DeCovarT/reference/helmert_basis.md),
  [`isometric_logistic()`](https://bastienchassagnol.github.io/DeCovarT/reference/isometric_logistic.md),
  [`isometric_log_ratio()`](https://bastienchassagnol.github.io/DeCovarT/reference/isometric_logistic.md),
  [`jacobian_isometric_logistic()`](https://bastienchassagnol.github.io/DeCovarT/reference/jacobian_isometric_logistic.md),
  [`hessian_isometric_logistic()`](https://bastienchassagnol.github.io/DeCovarT/reference/hessian_isometric_logistic.md),
  `vcov_ilr_delta()`). No cell type is pinned as a reference; changing
  the ILR basis by an orthogonal rotation leaves (), (()) and (())
  unchanged. Additive log-ratio maps remain exported for the derivatives
  vignette appendix. Restricted MLE assembly treats a fully constrained
  face without calling ILR on an empty coordinate, and an unrestricted
  fit that sits near a face is compared with the exact-face restricted
  MLE so the reported point can be the closed-simplex supremum.

- **Gram-matrix mean signatures.**
  [`generate_mean_signature_matrix()`](https://bastienchassagnol.github.io/DeCovarT/reference/generate_mean_signature_matrix.md)
  realises a target cosine Gram via the symmetric square root
  (=s,QR^{1/2}) (`equicorrelation_gram()` or `target_gram`). Pairwise
  cosines match (R) exactly; the previous shared-plus-private blend is
  documented as an appendix construction that does not hit () at finite
  (J).

- **Identifiability.** Full column rank of () is sufficient but not
  necessary: identical means remain identifiable when the cell-type
  covariances differ. The article and MLE vignette now state injectivity
  of (p(p,(p))).

- **Benchmark metrics and sample-level parallelism.**
  [`compute_benchmark_metrics()`](https://bastienchassagnol.github.io/DeCovarT/reference/compute_benchmark_metrics.md)
  now returns a three-block list: composition / regression scores
  (global TV, RMSE, angular distance, SDID, MaxAE; cell-type Pearson,
  presence F1, and false-positive mass), ADEMP Monte Carlo summaries,
  and optimisation / runtime diagnostics (simplex KKT residual,
  numerical versus theoretical convergence, per-sample elapsed time, and
  `ps` PSS memory). Coverage of the Monte Carlo coverage *rate* uses a
  Wilson interval by default
  ([`coverage_mc_interval()`](https://bastienchassagnol.github.io/DeCovarT/reference/coverage_mc_interval.md);
  Wald and Agresti–Coull optional).
  [`run_simulation_benchmark()`](https://bastienchassagnol.github.io/DeCovarT/reference/run_simulation_benchmark.md)
  also returns `theta_true` (the convolution parameters), `descriptors`
  / `supplementary` from
  [`describe_simulation_scenario()`](https://bastienchassagnol.github.io/DeCovarT/reference/describe_simulation_scenario.md),
  and `call` ([`match.call()`](https://rdrr.io/r/base/match.call.html)).
  MixSim `BarOmega` and averaged pairwise Hellinger are kept in
  `descriptors`; Jeffreys overlap is supplementary.
  [`deconvolute_ratios()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_ratios.md)
  iterates bulk columns with `furrr` when `cores > 1`, using
  L’Ecuyer-CMRG streams (`furrr_options(seed = TRUE)`). Scenario rows
  are sequential, so workers are never nested. There is no composite
  global score.

- **Structure-aware covariance backends.** New
  `new_decovart_covariance()` wraps with a declared `structure`
  (`"dense"`, `"block"`, `"band"`, `"sparse"`, `"diag_lowrank"`) and
  exposes operators `sigma_logdet()`, `sigma_solve()`,
  `sigma_quadform()` and `sigma_trace_precision_times()` that return the
  log-determinant and solves without materialising a dense precision.
  Block Cholesky (disconnected modules / stochastic block model), banded
  Cholesky (band / AR), sparse Cholesky with a cached symbolic ordering
  (Erdős–Rényi, scale-free, small-world), and the Woodbury /
  matrix-determinant-lemma path for diagonal-plus-low-rank covariances
  (shared regulatory programs; `Sigma = W W^T + Psi`) each match the
  dense default to machine precision.
  `covariance_structure_from_graph_model()` maps a network topology to
  the recommended backend, and
  [`.sigma_p_factorisation()`](https://bastienchassagnol.github.io/DeCovarT/reference/dot-sigma_p_factorisation.md)
  gains an optional `backend` argument. Band and sparse backends use the
  imported `Matrix` package. See the new “Structure-aware covariance
  backends” section of `vignette("theory-decovart-generative-model")`
  and `scripts/supp_S2_covariance_inversion.R`.

## DeCovarT 2.3.1

- **CRAN resubmission.** Tests no longer write under the package tree.
  The bivariate toy scenario is built in memory by
  `new_bivariate_toy_scenario()` in `tests/testthat/helper.R`; the
  former `fixtures/make-useful-things.R` writer and its golden RDS files
  are gone. CRAN Quarto vignettes do not execute
  [`library(DeCovarT)`](https://github.com/bastienchassagnol/DeCovarT)
  during rebuild (Windows CLI subprocess cannot see `R CMD build`’s
  temporary library).

## DeCovarT 2.3.0

- **Log-likelihood evaluation.**
  [`loglik_multivariate()`](https://bastienchassagnol.github.io/DeCovarT/reference/loglik_multivariate.md)
  now uses the cached Cholesky factor with
  [`backsolve()`](https://rdrr.io/r/base/backsolve.html) for the
  Mahalanobis term, matching `mvtnorm::dmvnorm(..., log = TRUE)` up to
  ((2)), rather than a dense (^({}){-1}). The inverse remains cached for
  the analytic score and Hessian.

- **Corrected log-likelihood (breaking numerical change).**
  [`loglik_multivariate()`](https://bastienchassagnol.github.io/DeCovarT/reference/loglik_multivariate.md)
  implemented instead of the Gaussian , doubling the determinant
  contribution. The objective now matches
  `mvtnorm::dmvnorm(..., log = TRUE)` up to , and holds exactly, so the
  objective and the Wald / Fisher inference are finally consistent.
  [`gradient_loglik_unconstrained()`](https://bastienchassagnol.github.io/DeCovarT/reference/gradient_loglik_unconstrained.md)
  and
  [`hessian_loglik_unconstrained()`](https://bastienchassagnol.github.io/DeCovarT/reference/hessian_loglik_unconstrained.md)
  halve their determinant terms accordingly; residual terms and
  `expected_fisher_unconstrained()` are unchanged. Reported
  log-likelihood values, AIC and likelihood-ratio statistics all change;
  point estimates move only slightly. The article and the derivatives
  vignette were updated in step.

- **Likelihood-ratio and boundary inference.** New `lrt_decovart()`,
  `confint_profile_decovart()`, `profile_loglik_decovart()`,
  `restricted_mle_decovart()`,
  [`chi_bar_square_pvalue()`](https://bastienchassagnol.github.io/DeCovarT/reference/chi_bar_square_pvalue.md)
  and `bootstrap_decovart()`. Testing the absence of a cell type puts
  the null on a simplex face, where Wilks’ theorem fails and ALR Wald
  intervals are undefined; the null law is the chi-bar-square mixture of
  Chernoff (1954) and Self and Liang (1987), with a restricted
  parametric bootstrap when the binomial weights cannot be justified.
  Profile intervals are reparametrisation-invariant and stay inside .
  `reference_bootstrap_decovart()` resamples the experimental units of a
  *labelled* reference: donors within each cell type (default), cells
  within each cell type, or Dirichlet draws of the composition.
  Gene-order and cell-type-label shuffles of an averaged signature are
  not inferential procedures; `equivariance_check_decovart()` only
  verifies that permuting signature columns relabels .

- **Boundary and multimodality diagnostics.** New
  [`boundary_diagnostics()`](https://bastienchassagnol.github.io/DeCovarT/reference/boundary_diagnostics.md)
  and `multistart_decovart()`, wired into
  `fit_decovart(n_starts =, boundary_tol =)` and stored in
  `fit$diagnostics`. The realised log-likelihood is not globally concave
  (a worked indefinite-Hessian counterexample is in the new vignette),
  so `converged`, `local_maximum`, `near_boundary` and `multimodal` are
  reported as separate claims. A near-boundary estimate is flagged as a
  caution about Wald linearisation, not as optimiser failure.

- **Numerical stability of `additive_logistic()`.** Now evaluated
  through the log-sum-exp shift instead of `exp(rho) / sum(exp(rho))`,
  which overflowed to `NaN` for and could make non-factorisable when the
  MLE approached a simplex face.

- **New vignette** `vignette("DeCovarT-MLE-properties")`:
  identifiability, existence, failure of uniqueness for one observed
  sample, population consistency through the Kullback–Leibler divergence
  and the Fisher information metric, affine (but not logarithmic)
  equivariance, the four strata of the simplex and their tangent cones,
  and why replication is what makes the asymptotics meaningful.

## DeCovarT 2.2.3

- **Optional heatmap stack.** Moved `ComplexHeatmap`, `circlize`, and
  `viridis` from Imports to Suggests. `plot_correlation_Heatmap()`
  guards with
  [`requireNamespace()`](https://rdrr.io/r/base/ns-load.html) and a
  clear install message. Removed `Additional_repositories` (Bioconductor
  is a standard CRAN dependency source; that field was causing the
  availability `? ?` NOTE).

## DeCovarT 2.2.2

- **CRAN resubmission.** Quarto Markdown tables in the two CRAN
  vignettes (no `tinytable` during vignette rebuild on Windows);
  absolute pkgdown URLs for articles excluded from the tarball; Rd
  figure widths in pixels; `cran-comments` clarifies DESCRIPTION
  Hunspell false positives.

## DeCovarT 2.2.0

- **Model-fit wrapper.** Added `fit_decovart()`, an S3 wrapper in the
  style of standard R model fits (`print`, `summary`, `coef`, `fitted`,
  `residuals`, `vcov`, `nobs`, `confint`, `plot`). This makes DeCovarT
  more versatile and easier for the R statistical community to adopt.
  [`deconvolute_ratios()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_ratios.md)
  remains the multi-algorithm benchmark tibble. There is no `formula` /
  [`predict()`](https://rdrr.io/r/stats/predict.html) method: the
  estimator is a variance model, not OLS for bulk expression.

- **`fit_decovart()` solvers.** Marquardt–Levenberg, L-BFGS-B and
  Newton–Raphson only; ALR maps already land on the simplex (no
  [`repair_simplex()`](https://bastienchassagnol.github.io/DeCovarT/reference/repair_simplex.md)
  on these three).

- **Gene-wise `standardise`.** Affine z-score of bulk, means and
  covariances (equivariant MLE). Log2 mixing (`scaled = TRUE`) is
  rejected (Jensen / CIBERSORT linear space).

- **Wald `vcov`.** Expected Fisher information of the multivariate
  normal convolution, mapped to the simplex by the ALR delta method.

- **Methods paper on the site.** pkgdown embeds `article/main.pdf` via
  the [embedpdf](https://github.com/jmgirard/embedpdf) Quarto extension
  (`vignette` *DeCovarT methods paper*).

## DeCovarT 2.0.0

- **Release** aligned with the GitHub `v2.0.0` tag and the first CRAN
  submission, focused on numerical stability and optimiser cost in
  `R/03_03_DeCovarT_estimate_ratios_frequentist.R` (documented in
  `vignette("generative-model-derivatives")`, section *Numerical
  speed-ups and solver safeguards*). The CRAN tarball ships the
  use-cases and softmax/ALR vignettes; remaining articles stay on the
  pkgdown site.

- **Newton–Raphson evaluation budget.** Removed an erroneous
  `eval.max = 1` control passed to
  [`stats::nlminb()`](https://rdrr.io/r/stats/nlminb.html) in
  [`deconvolute_ratios_Newton_Raphson()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_ratios_Marquardt_Levenberg.md),
  which capped the *entire* run at a single objective evaluation and
  silently returned the equi-balanced start.

- **Cached Cholesky factorisation of
  \boldsymbol{\Sigma}(\boldsymbol{p}).** New internal
  [`.sigma_p_factorisation()`](https://bastienchassagnol.github.io/DeCovarT/reference/dot-sigma_p_factorisation.md)
  assembles the mixture covariance once per trial point, shares
  [`chol()`](https://rdrr.io/r/base/chol.html) /
  [`chol2inv()`](https://rdrr.io/r/base/chol2inv.html) across the
  log-likelihood, gradient and Hessian, and uses a Cholesky-based
  log-determinant (verified against `numDeriv`).

- **Analytic gradient for L-BFGS-B.**
  [`deconvolute_ratios_L_BFGS_B()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_ratios_Marquardt_Levenberg.md)
  now passes the unconstrained analytic score instead of finite
  differences, with finite-penalty guards when box-constrained line
  searches drive \boldsymbol{\Sigma}(\boldsymbol{p}) near-singular.

- **`marqLevAlg` Hessian sign under maximisation.** When
  `minimize = FALSE`, `marqLevAlg` only negates `fn` / `gr`; the
  analytic Hessian must be negated by hand so the Commenges et al. RDM
  criterion can fire. Reported upstream as
  [VivianePhilipps/marqLevAlgParallel#3](https://github.com/VivianePhilipps/marqLevAlgParallel/issues/3).

- **Documentation.** Expanded use-cases and feature-selection vignettes;
  CRAN-oriented `DESCRIPTION` (MIT licence, arXiv method reference
  <doi:10.48550/arXiv.2309.09557>).

## DeCovarT 1.0.0

- First **stabilised** release of DeCovarT (semver `1.0.0`), marking the
  end of the exploratory `0.x` series. The core ALR-based frequentist
  deconvolution API, analytic score equations, and simulation tooling
  are now treated as a stable public surface for downstream use and
  paper reproduction.

- **Analytic derivatives, numerically verified.** The unconstrained and
  constrained log-likelihood gradients and Hessians (and the additive
  logistic Jacobian / Hessian) are derived in closed form and
  unit-tested against `numDeriv` finite differences. Earlier faulty
  numerical / finite-difference-only paths that could mislead
  Marquardt–Levenberg and related optimisers have been replaced by these
  verified analytic expressions (see
  `vignette("generative-model-derivatives")` and
  `tests/testthat/test-03_03_DeCovarT.R`).

- **Simulation framework beyond the bivariate toy.** Synthetic first-
  and second-order moments now support arbitrary gene panels (G\gg 2)
  and multi-type mixtures: AutoGeneS-style mean signatures with a cosine
  dial, graph-constrained precisions (ER, hub/star, scale-free, SBM,
  small-world), and bulk convolution via
  [`simulate_bulk_mixture()`](https://bastienchassagnol.github.io/DeCovarT/reference/simulate_bulk_mixture.md).
  A hybrid multi-topology reference scenario (G=50, J=3) in
  `scripts/generate_random_markov_network.R` and
  `vignette("synthetic-scenarios")` stresses feature selection under EE
  / DE / differential-modality-like blocks (scDD / `muscat`-inspired
  taxonomy).

- Feature-selection metrics
  ([`compute_average_overlap()`](https://bastienchassagnol.github.io/DeCovarT/reference/compute_average_overlap.md),
  [`compute_average_jeffreys()`](https://bastienchassagnol.github.io/DeCovarT/reference/compute_average_jeffreys.md),
  `compute_glmnet_gene_scores()`) and a shared `check_true_theta()`
  validator complete the end-to-end simulation → pre-screen → NSGA-II
  refinement loop documented in `vignette("feature-selection")`.

## DeCovarT 0.1.0

- First official release of DeCovarT: bulk transcriptomic deconvolution
  that accounts for gene-gene covariance in purified reference
  populations.
