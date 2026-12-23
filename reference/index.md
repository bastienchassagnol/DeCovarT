# Package index

## Simplex chart

Shared by both generative models (`R/02_00_ilr_chart.R`): simplex
repair, the Helmert basis and the isometric log-ratio (ILR) chart with
its first and second derivatives.

- [`repair_simplex()`](https://bastienchassagnol.github.io/DeCovarT/reference/repair_simplex.md)
  : Repair a numeric vector onto the unit simplex
- [`helmert_basis()`](https://bastienchassagnol.github.io/DeCovarT/reference/helmert_basis.md)
  : Helmert contrast matrix for isometric log-ratio coordinates
- [`isometric_logistic()`](https://bastienchassagnol.github.io/DeCovarT/reference/isometric_logistic.md)
  [`isometric_log_ratio()`](https://bastienchassagnol.github.io/DeCovarT/reference/isometric_logistic.md)
  : Isometric logistic transform (ILR coordinates to the simplex)
- [`jacobian_isometric_logistic()`](https://bastienchassagnol.github.io/DeCovarT/reference/jacobian_isometric_logistic.md)
  : Jacobian of the inverse ILR transformation
- [`hessian_isometric_logistic()`](https://bastienchassagnol.github.io/DeCovarT/reference/hessian_isometric_logistic.md)
  : Hessian tensor of the inverse ILR transformation

## Population references: Gaussian convolution

Bulk covariance (\_j p_j^2_j) (article Section “Population-level
references”).

### Optimisation

Log-likelihood, score and Hessian, the solver family (Newton–Raphson by
default, with the PORT trust region of
[`stats::nlminb`](https://rdrr.io/r/stats/nlminb.html)), starting values
and multistarts (`R/02_02_population_decovart_estimate_ratios.R`,
`R/02_03_population_decovart_fit.R`).

- [`fit_population()`](https://bastienchassagnol.github.io/DeCovarT/reference/fit_population.md)
  [`print(`*`<decovart_fit>`*`)`](https://bastienchassagnol.github.io/DeCovarT/reference/fit_population.md)
  [`summary(`*`<decovart_fit>`*`)`](https://bastienchassagnol.github.io/DeCovarT/reference/fit_population.md)
  [`print(`*`<summary.decovart_fit>`*`)`](https://bastienchassagnol.github.io/DeCovarT/reference/fit_population.md)
  [`coef(`*`<decovart_fit>`*`)`](https://bastienchassagnol.github.io/DeCovarT/reference/fit_population.md)
  [`fitted(`*`<decovart_fit>`*`)`](https://bastienchassagnol.github.io/DeCovarT/reference/fit_population.md)
  [`residuals(`*`<decovart_fit>`*`)`](https://bastienchassagnol.github.io/DeCovarT/reference/fit_population.md)
  [`vcov(`*`<decovart_fit>`*`)`](https://bastienchassagnol.github.io/DeCovarT/reference/fit_population.md)
  [`nobs(`*`<decovart_fit>`*`)`](https://bastienchassagnol.github.io/DeCovarT/reference/fit_population.md)
  [`confint(`*`<decovart_fit>`*`)`](https://bastienchassagnol.github.io/DeCovarT/reference/fit_population.md)
  [`plot(`*`<decovart_fit>`*`)`](https://bastienchassagnol.github.io/DeCovarT/reference/fit_population.md)
  : Fit the DeCovarT Gaussian-convolution model
- [`deconvolute_ratios_cibersort()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_ratios_Marquardt_Levenberg.md)
  [`deconvolute_ratios_rlm()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_ratios_Marquardt_Levenberg.md)
  [`deconvolute_ratios_nnls()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_ratios_Marquardt_Levenberg.md)
  [`deconvolute_ratios_ols()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_ratios_Marquardt_Levenberg.md)
  [`deconvolute_ratios_deconrnaseq()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_ratios_Marquardt_Levenberg.md)
  [`deconvolute_ratios_Marquardt_Levenberg()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_ratios_Marquardt_Levenberg.md)
  [`deconvolute_ratios_simulated_annealing()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_ratios_Marquardt_Levenberg.md)
  [`deconvolute_ratios_L_BFGS_B()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_ratios_Marquardt_Levenberg.md)
  [`deconvolute_ratios_Newton_Raphson()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_ratios_Marquardt_Levenberg.md)
  [`deconvolute_ratios_gradient_descent()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_ratios_Marquardt_Levenberg.md)
  : DeCovarT MLE of cellular proportions for one bulk sample
- [`starting_simplex()`](https://bastienchassagnol.github.io/DeCovarT/reference/starting_simplex.md)
  : Open-simplex start for ILR solvers
- [`multistart_population()`](https://bastienchassagnol.github.io/DeCovarT/reference/multistart_population.md)
  : Refit DeCovarT from several random starts to probe multimodality
- [`loglik_multivariate()`](https://bastienchassagnol.github.io/DeCovarT/reference/loglik_multivariate.md)
  : Unconstrained DeCovarT log-likelihood
- [`gradient_loglik_unconstrained()`](https://bastienchassagnol.github.io/DeCovarT/reference/gradient_loglik_unconstrained.md)
  : Gradient \\\nabla\_{\boldsymbol{p}}\ell\\ of the unconstrained
  log-likelihood
- [`hessian_loglik_unconstrained()`](https://bastienchassagnol.github.io/DeCovarT/reference/hessian_loglik_unconstrained.md)
  : Hessian \\\mathbf{H}\\ of the unconstrained log-likelihood
- [`gradient_loglik_constrained()`](https://bastienchassagnol.github.io/DeCovarT/reference/gradient_loglik_constrained.md)
  : Constrained gradient via the chain rule
- [`hessian_loglik_constrained()`](https://bastienchassagnol.github.io/DeCovarT/reference/hessian_loglik_constrained.md)
  : Constrained Hessian of \\\ell\circ\boldsymbol{\psi}\\

### Inference

Confidence intervals and tests (`R/03_01` to `R/03_03`): the
[`confint_population()`](https://bastienchassagnol.github.io/DeCovarT/reference/confint_population.md)
menu (ILR back-transformation by default, Wald, Firth, profile
likelihood, parametric and reference bootstraps), restricted fits on
simplex faces and chi-bar-square tests.

- [`confint_population()`](https://bastienchassagnol.github.io/DeCovarT/reference/confint_population.md)
  : Choose a confidence interval for a pooled DeCovarT composition
- [`confint_ilr_backtransform()`](https://bastienchassagnol.github.io/DeCovarT/reference/confint_ilr_backtransform.md)
  : Confidence intervals by mapping a Wald region through the ILR
  transformation
- [`expected_fisher_population()`](https://bastienchassagnol.github.io/DeCovarT/reference/expected_fisher_population.md)
  : Expected Fisher information of unconstrained \\\boldsymbol{p}\\
- [`vcov_ilr_population()`](https://bastienchassagnol.github.io/DeCovarT/reference/vcov_ilr_population.md)
  : Cramer–Rao / ILR delta-method covariance of \\\hat{\boldsymbol{p}}\\
- [`fit_firth_population()`](https://bastienchassagnol.github.io/DeCovarT/reference/fit_firth_population.md)
  : Firth-penalised DeCovarT fit
- [`confint_profile_population()`](https://bastienchassagnol.github.io/DeCovarT/reference/confint_profile_population.md)
  : Profile-likelihood confidence intervals for cellular ratios
- [`restricted_mle_population()`](https://bastienchassagnol.github.io/DeCovarT/reference/restricted_mle_population.md)
  : Maximum likelihood on the closed simplex, optionally on a face
- [`lrt_population()`](https://bastienchassagnol.github.io/DeCovarT/reference/lrt_population.md)
  : Likelihood-ratio test for cellular ratios
- [`chi_bar_square_pvalue()`](https://bastienchassagnol.github.io/DeCovarT/reference/chi_bar_square_pvalue.md)
  : Chi-bar-square tail probability for boundary likelihood-ratio tests
- [`boundary_diagnostics()`](https://bastienchassagnol.github.io/DeCovarT/reference/boundary_diagnostics.md)
  : Boundary and stationarity diagnostics for one DeCovarT fit
- [`bootstrap_population()`](https://bastienchassagnol.github.io/DeCovarT/reference/bootstrap_population.md)
  : Parametric bootstrap for DeCovarT proportions and boundary tests
- [`reference_bootstrap_population()`](https://bastienchassagnol.github.io/DeCovarT/reference/reference_bootstrap_population.md)
  : Reference-based bootstrap for signature and composition uncertainty
- [`equivariance_check_population()`](https://bastienchassagnol.github.io/DeCovarT/reference/equivariance_check_population.md)
  : Permutation-equivariance check for a labelled reference

## Single-cell references: fixed-composition aggregation of independent cells

Bulk covariance (*j p_j*{W,j}) with a mean scale (c) and a variance
scale () (article Section “Single-cell references”).

### Optimisation

Free-scale least-squares start, closed-form scales, and Newton–Raphson
on the profile log-likelihood
(`R/02_02_single_cell_decovart_estimate_ratios.R`).

- [`deconvolute_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_single_cell.md)
  : Single-cell deconvolution of one bulk sample
- [`single_cell_nuisance_scales()`](https://bastienchassagnol.github.io/DeCovarT/reference/single_cell_nuisance_scales.md)
  : Stage-i scales for one single-cell bulk sample
- [`loglik_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/loglik_single_cell.md)
  : Log-likelihood of one single-cell bulk sample
- [`profile_loglik_single_cell_ilr()`](https://bastienchassagnol.github.io/DeCovarT/reference/profile_loglik_single_cell_ilr.md)
  [`gradient_profile_loglik_single_cell_ilr()`](https://bastienchassagnol.github.io/DeCovarT/reference/profile_loglik_single_cell_ilr.md)
  [`hessian_profile_loglik_single_cell_ilr()`](https://bastienchassagnol.github.io/DeCovarT/reference/profile_loglik_single_cell_ilr.md)
  : Profile log-likelihood of one single-cell bulk sample in ILR
  coordinates

### Inference

The
[`confint_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/confint_single_cell.md)
menu, with intervals for the composition and for the two scales
(`R/03_04_single_cell_inference.R`).

- [`confint_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/confint_single_cell.md)
  : Confidence intervals for one single-cell bulk sample
- [`vcov_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/vcov_single_cell.md)
  : Observed information of one single-cell fit
- [`fit_firth_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/fit_firth_single_cell.md)
  : Firth fit of one single-cell bulk sample
- [`confint_profile_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/confint_profile_single_cell.md)
  : Profile-likelihood intervals for one single-cell bulk sample
- [`restricted_mle_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/restricted_mle_single_cell.md)
  : Maximum likelihood on a face of the single-cell model
- [`lrt_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/lrt_single_cell.md)
  : Likelihood-ratio test for one single-cell composition
- [`bootstrap_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/bootstrap_single_cell.md)
  : Parametric bootstrap for one single-cell bulk sample
- [`reference_bootstrap_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/reference_bootstrap_single_cell.md)
  : Reference bootstrap for the single-cell mixture
- [`propagate_reference_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/propagate_reference_single_cell.md)
  : Propagate the error of the reference into single-cell intervals

### Group comparisons

Logistic-normal means of several samples, quadrature nodes, and tests
and contrasts of group compositions
(`R/03_05_single_cell_group_inference.R`).

- [`standard_normal_nodes()`](https://bastienchassagnol.github.io/DeCovarT/reference/standard_normal_nodes.md)
  : Fixed nodes of the standard normal in \\d\\ dimensions
- [`mean_composition_logistic_normal()`](https://bastienchassagnol.github.io/DeCovarT/reference/mean_composition_logistic_normal.md)
  : Mean composition of a logistic-normal law
- [`integration_nodes_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/integration_nodes_single_cell.md)
  : Fixed integration nodes of one bulk's profile likelihood
- [`log_marginal_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/log_marginal_single_cell.md)
  : Integrated profile likelihood of one bulk by adaptive Gauss-Hermite
- [`fit_composition_groups()`](https://bastienchassagnol.github.io/DeCovarT/reference/fit_composition_groups.md)
  : Logistic-normal model for two groups of single-cell fits
- [`test_composition_groups()`](https://bastienchassagnol.github.io/DeCovarT/reference/test_composition_groups.md)
  : Omnibus test of a composition change between two groups
- [`contrast_composition_groups()`](https://bastienchassagnol.github.io/DeCovarT/reference/contrast_composition_groups.md)
  : Two-sided per-type contrasts between two groups
- [`expected_vcov_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/expected_vcov_single_cell.md)
  : Expected-information covariance of the single-cell composition

## Fisher information under the two laws

Mean (Mahalanobis) and covariance parts of the expected information,
their projection on the simplex and the covariance share (f\_{})
(`R/03_06_fisher_information.R`).

- [`fisher_split()`](https://bastienchassagnol.github.io/DeCovarT/reference/fisher_split.md)
  : Mean and covariance parts of the expected information
- [`expected_fisher_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/expected_fisher_single_cell.md)
  : Expected information of the composition under the single-cell law

## Generative models

### Population references

Mean signatures with prescribed pairwise cosines, graph-constrained
cell-type covariances, and bulk samples drawn from the Gaussian
convolution (`R/01_01_population_toy_simulation.R`,
`R/01_02_generate_synthetic_networks.R`).

- [`generate_mean_signature_matrix()`](https://bastienchassagnol.github.io/DeCovarT/reference/generate_mean_signature_matrix.md)
  : Generate mean profiles from a target Gram matrix
- [`simulate_hierarchical_grn_moments()`](https://bastienchassagnol.github.io/DeCovarT/reference/simulate_hierarchical_grn_moments.md)
  : Simulate GRN first- and second-order moments
- [`simulate_bulk_mixture()`](https://bastienchassagnol.github.io/DeCovarT/reference/simulate_bulk_mixture.md)
  : Simulate bulk mixtures from a multivariate Gaussian convolution

### Single-cell references

Cell-size conventions, the four-scenario design, and bulk samples drawn
as sums of a fixed number of cells of each type
(`R/01_01_single_cell_toy_simulation.R`,
`R/01_02_single_cell_generate_synthetic_networks.R`).

- [`simulate_bulk_from_cells()`](https://bastienchassagnol.github.io/DeCovarT/reference/simulate_bulk_from_cells.md)
  : Simulate a bulk sample as a sum of single cells
- [`fixed_cell_counts()`](https://bastienchassagnol.github.io/DeCovarT/reference/fixed_cell_counts.md)
  : Deterministic cell counts of a bulk sample
- [`rescale_single_cell_moments()`](https://bastienchassagnol.github.io/DeCovarT/reference/rescale_single_cell_moments.md)
  : Cell-size conventions for a single-cell reference
- [`single_cell_scenario_design()`](https://bastienchassagnol.github.io/DeCovarT/reference/single_cell_scenario_design.md)
  : Four single-cell simulation scenarios

### Covariance structures

Covariances with a prescribed volume, shape and orientation, gene
modules, low-rank subspaces at given principal angles, and the
perturbation that targets a covariance share of the information
(`R/01_07_covariance_structures.R`).

- [`generate_gpcm_covariances()`](https://bastienchassagnol.github.io/DeCovarT/reference/generate_gpcm_covariances.md)
  : Covariance families of the volume-shape-orientation decomposition
- [`generate_block_covariance()`](https://bastienchassagnol.github.io/DeCovarT/reference/generate_block_covariance.md)
  : Gene-module (block) covariances
- [`generate_factor_covariances()`](https://bastienchassagnol.github.io/DeCovarT/reference/generate_factor_covariances.md)
  : Low-rank factor covariances with a size direction
- [`rotate_subspace()`](https://bastienchassagnol.github.io/DeCovarT/reference/rotate_subspace.md)
  : Rotate a subspace by prescribed principal angles
- [`principal_angles()`](https://bastienchassagnol.github.io/DeCovarT/reference/principal_angles.md)
  : Principal angles between two subspaces
- [`perturb_covariances_fcov()`](https://bastienchassagnol.github.io/DeCovarT/reference/perturb_covariances_fcov.md)
  : Covariances with a target covariance share of the Fisher information
- [`fcov_modes()`](https://bastienchassagnol.github.io/DeCovarT/reference/fcov_modes.md)
  : Random modes for the fixed-mean-information construction
- [`hierarchical_eev_design()`](https://bastienchassagnol.github.io/DeCovarT/reference/hierarchical_eev_design.md)
  : Hierarchical four-type design with covariance-identified contrasts

### Covariance estimation

Shrinkage with a penalty chosen by held-out log-score, Gaussian factor
analysis, and covariance error metrics
(`R/03_07_covariance_estimation.R`).

- [`estimate_covariance_shrinkage()`](https://bastienchassagnol.github.io/DeCovarT/reference/estimate_covariance_shrinkage.md)
  : Shrinkage covariance estimate tuned by held-out log-score
- [`estimate_covariance_factor()`](https://bastienchassagnol.github.io/DeCovarT/reference/estimate_covariance_factor.md)
  : Maximum-likelihood Gaussian factor analysis by EM
- [`estimate_covariance_family()`](https://bastienchassagnol.github.io/DeCovarT/reference/estimate_covariance_family.md)
  : Covariance estimate under a known covariance family
- [`family_minimum_cells()`](https://bastienchassagnol.github.io/DeCovarT/reference/family_minimum_cells.md)
  : Free parameters and minimum cells of a Celeux-Govaert family
- [`max_latent_dimension()`](https://bastienchassagnol.github.io/DeCovarT/reference/max_latent_dimension.md)
  : Largest identifiable number of latent factors
- [`heldout_gaussian_logscore()`](https://bastienchassagnol.github.io/DeCovarT/reference/heldout_gaussian_logscore.md)
  : Held-out Gaussian log-score
- [`covariance_error()`](https://bastienchassagnol.github.io/DeCovarT/reference/covariance_error.md)
  : Error of a covariance estimate against a known truth

### Reference panels

Independent purified profiles or cells per individual, for benchmark
methods that estimate the reference moments themselves
(`R/01_06_reference_replicates.R`).

- [`simulate_reference_replicates()`](https://bastienchassagnol.github.io/DeCovarT/reference/simulate_reference_replicates.md)
  : Simulate an independent reference panel

## Benchmark

### Run

Fit every algorithm to every bulk sample, over a scenario grid
(`R/04_01_run_benchmark.R`, `R/04_02_run_simulation_benchmark.R`).

- [`deconvolute_ratios()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_ratios.md)
  : Parallel deconvolution of a bulk expression matrix
- [`run_simulation_benchmark()`](https://bastienchassagnol.github.io/DeCovarT/reference/run_simulation_benchmark.md)
  : Simulate bulk mixtures and benchmark deconvolution algorithms
- [`describe_simulation_scenario()`](https://bastienchassagnol.github.io/DeCovarT/reference/describe_simulation_scenario.md)
  : Describe a Gaussian-convolution simulation scenario

### Baselines and competitors

Frozen-covariance least squares
(`R/02_01_first_generation_deconvolution.R`) and wrappers of published
methods (`R/02_04_competitor_deconvolution.R`; third-party packages in
Suggests, Python runners in `inst/python`).

- [`deconvolute_ratios_gls()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_ratios_gls.md)
  [`deconvolute_ratios_wls()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_ratios_gls.md)
  : Generalised and weighted least squares with a frozen covariance
- [`deconvolute_decals()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_decals.md)
  : DECALS: constrained least squares with a sandwich interval
- [`deconvolute_dwls()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_dwls.md)
  : DWLS: dampened weighted least squares
- [`deconvolute_demixsc()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_demixsc.md)
  : DeMixSC weighted non-negative least squares
- [`deconvolute_scdc()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_scdc.md)
  : SCDC with a single-cell reference
- [`deconvolute_music()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_music.md)
  : MuSiC: multi-subject single-cell deconvolution
- [`deconvolute_bayesprism()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_bayesprism.md)
  : BayesPrism on raw counts
- [`deconvolute_mead()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_mead.md)
  [`pseudo_individuals()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_mead.md)
  : MEAD: estimation with between-individual covariance
- [`deconvolute_rnasieve()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_rnasieve.md)
  : RNA-Sieve: likelihood deconvolution with marginal intervals
- [`deconvolute_redeconv()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_redeconv.md)
  : ReDeconv: deconvolution with reference moments
- [`run_competitor_batch()`](https://bastienchassagnol.github.io/DeCovarT/reference/run_competitor_batch.md)
  : Run MEAD, RNA-Sieve and ReDeconv on a batch of scenarios

### Metrics

Global and per-cell-type performance scores, Monte Carlo coverage
(`R/04_03`, `R/04_04`), and scenario descriptors: entropy of the
composition, overlap and divergences between cell-type distributions
(`R/01_03` to `R/01_05`).

- [`compute_benchmark_metrics()`](https://bastienchassagnol.github.io/DeCovarT/reference/compute_benchmark_metrics.md)
  : Compute deconvolution benchmark metrics
- [`population_likelihood()`](https://bastienchassagnol.github.io/DeCovarT/reference/population_likelihood.md)
  [`single_cell_likelihood()`](https://bastienchassagnol.github.io/DeCovarT/reference/population_likelihood.md)
  : Likelihood objects for the benchmark
- [`kkt_residual()`](https://bastienchassagnol.github.io/DeCovarT/reference/kkt_residual.md)
  : Simplex KKT / projected-score residual
- [`coverage_mc_interval()`](https://bastienchassagnol.github.io/DeCovarT/reference/coverage_mc_interval.md)
  : Monte Carlo interval for an empirical coverage probability
- [`compute_shannon_entropy()`](https://bastienchassagnol.github.io/DeCovarT/reference/compute_shannon_entropy.md)
  : Normalised Shannon entropy of a discrete distribution
- [`composition_from_entropy()`](https://bastienchassagnol.github.io/DeCovarT/reference/composition_from_entropy.md)
  : One-dominant composition with a target normalised Shannon entropy
- [`compute_average_overlap()`](https://bastienchassagnol.github.io/DeCovarT/reference/compute_average_overlap.md)
  : Average pairwise overlap of a Gaussian mixture
- [`overlap_gaussian_mc()`](https://bastienchassagnol.github.io/DeCovarT/reference/overlap_gaussian_mc.md)
  : MixSim-style pairwise overlap via stratified Sobol Monte Carlo
- [`compute_average_riemannian()`](https://bastienchassagnol.github.io/DeCovarT/reference/compute_average_riemannian.md)
  : Mean pairwise AIRM distance of component covariances
- [`compute_average_jeffreys()`](https://bastienchassagnol.github.io/DeCovarT/reference/compute_average_jeffreys.md)
  : Average pairwise Jeffreys divergence of a Gaussian mixture
- [`hellinger_gaussian()`](https://bastienchassagnol.github.io/DeCovarT/reference/hellinger_gaussian.md)
  : Hellinger distance between two multivariate Gaussians
- [`scale_covariance_array()`](https://bastienchassagnol.github.io/DeCovarT/reference/scale_covariance_array.md)
  : Scale component covariances, keeping precision zeros
- [`scale_covariances_to_overlap()`](https://bastienchassagnol.github.io/DeCovarT/reference/scale_covariances_to_overlap.md)
  : Calibrate a global covariance scale to a target MixSim BarOmega

### Visualisation

Monte Carlo plots and algorithm-similarity heatmaps of a benchmark
(`R/05_01_monte_carlo_plots.R`, `R/05_02_algorithm_similarity.R`).

- [`pivot_mc_estimates()`](https://bastienchassagnol.github.io/DeCovarT/reference/pivot_mc_estimates.md)
  : Pivot Monte Carlo proportion estimates to a long table
- [`plot_mc_raincloud()`](https://bastienchassagnol.github.io/DeCovarT/reference/plot_mc_raincloud.md)
  : Horizontal raincloud of Monte Carlo proportion estimates
- [`plot_mc_forest()`](https://bastienchassagnol.github.io/DeCovarT/reference/plot_mc_forest.md)
  : Forest plot of ADEMP Monte Carlo summaries
- [`plot_mc_metric_dots()`](https://bastienchassagnol.github.io/DeCovarT/reference/plot_mc_metric_dots.md)
  : Faceted dot plot of several ADEMP metrics
- [`algorithm_similarity()`](https://bastienchassagnol.github.io/DeCovarT/reference/algorithm_similarity.md)
  : Algorithm-similarity correlation from a Monte Carlo benchmark
- [`plot_algorithm_similarity()`](https://bastienchassagnol.github.io/DeCovarT/reference/plot_algorithm_similarity.md)
  : Tile heatmap of algorithm-similarity correlations
- [`theme_decovart_facets()`](https://bastienchassagnol.github.io/DeCovarT/reference/theme_decovart_facets.md)
  : Faceted ggplot2 theme (black strips, panel border)
