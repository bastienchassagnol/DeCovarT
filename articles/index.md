# Articles

### Notation

Symbols shared by the vignettes. An article embeds only the groups it
uses; this page is the full table.

- [Notation](https://bastienchassagnol.github.io/DeCovarT/articles/notation.md):

  Symbols shared by the vignettes, grouped by role.

### External resources

- [External resources: manuscript, presentations, and
  preprints](https://bastienchassagnol.github.io/DeCovarT/articles/decovart-paper-slides.md):

  Manuscript, slide decks, and preprints linked from the package site.

### Theory 1 · Population-level references

Gaussian convolution of population profiles: the generative model, its
derivatives and the two solvers, then the MLE properties and the
confidence intervals.

- [1.1 Population-level DeCovarT: generative model, derivatives and
  optimisation on the
  simplex](https://bastienchassagnol.github.io/DeCovarT/articles/01-1-population-generative-optimisation.md):

  The population model, its derivatives, and optimisation on the
  simplex.

- [1.2 Population-level DeCovarT inference: MLE properties, confidence
  intervals and the relation to
  GLMs](https://bastienchassagnol.github.io/DeCovarT/articles/01-2-population-inference.md):

  Sampling properties, intervals, and how far the fit is from a
  generalised linear model.

### Theory 2 · Single-cell references

Fixed-composition aggregation of independent cells with two technical
scales: reference moments, alignment strategies and the profile fit,
then the profile information, the intervals and the REML calibration,
and the comparison with the population law.

- [2.1 Single-cell DeCovarT: reference moments, alignment strategies and
  the profile
  fit](https://bastienchassagnol.github.io/DeCovarT/articles/02-1-single-cell-generative-optimisation.md):

  How a single-cell reference is aligned with a bulk sample.

- [2.2 Single-cell DeCovarT inference: profile information, intervals
  and the REML
  calibration](https://bastienchassagnol.github.io/DeCovarT/articles/02-2-single-cell-inference.md):

  Profile information, intervals, and the REML scale calibration.

- [2.3 Population and single-cell DeCovarT: one model class, two
  generative
  mechanisms](https://bastienchassagnol.github.io/DeCovarT/articles/02-3-population-single-cell-bridge.md):

  The statistical class shared by the two DeCovarT laws, the mechanism
  behind each covariance, and the information each carries.

### Theory 3 · Estimating the reference: genes and covariances

Which genes enter the reference, and how each cell type’s covariance is
estimated before it is plugged into the likelihood.

- [3.1 Gene selection for the
  reference](https://bastienchassagnol.github.io/DeCovarT/articles/03-1-feature-selection.md):

  Which genes should enter a single-cell reference, and why.

- [3.2 Cell-type covariance for the DeCovarT
  plug-in](https://bastienchassagnol.github.io/DeCovarT/articles/03-2-covariance-network-estimation.md):

  Which within-type covariance DeCovarT needs, how it is estimated, and
  how the choice is checked.

- [3.3 Measurement and expression models of single-cell
  counts](https://bastienchassagnol.github.io/DeCovarT/articles/03-3-measurement-expression-models.md):

  What a single-cell reference measures, and which part of its second
  moments a bulk inherits.

### Theory 4 · Benchmark design

Synthetic mean profiles, scenario descriptors and ADEMP; the distances
and overlap scores that describe a scenario; covariance structures with
a target covariance share of the Fisher information; gene networks with
a target overlap.

- [4.1 Simulating synthetic pseudo-bulk mixtures for
  benchmarking](https://bastienchassagnol.github.io/DeCovarT/articles/04-1-synthetic-scenarios.md):

  How synthetic pseudo-bulk mixtures are built for the benchmark.

- [4.2 Distances, overlap, and covariance
  information](https://bastienchassagnol.github.io/DeCovarT/articles/04-2-distances-overlap-metrics.md):

  Distances and overlap scores for the synthetic scenarios.

- [4.3 Covariance structures and the covariance share of the Fisher
  information](https://bastienchassagnol.github.io/DeCovarT/articles/04-3-covariance-structures.md):

  Cell-type covariances with a prescribed geometry, and covariances that
  target the share of the information carried by the covariance.

- [4.4 Gene networks with a target
  overlap](https://bastienchassagnol.github.io/DeCovarT/articles/04-4-network-overlap.md):

  Sparse precision networks per cell type, scaled to a target MixSim
  overlap.

### Theory 5 · Review and perspectives

- [5.1 Deconvolution with reference distributions: a review of methods
  that use more than the
  mean](https://bastienchassagnol.github.io/DeCovarT/articles/05-1-review-distribution-aware.md):

  Methods that deconvolve a bulk using more than the mean.

- [5.2 A Bayesian DeCovarT: latent purified profiles, the Wiener filter
  and variational
  EM](https://bastienchassagnol.github.io/DeCovarT/articles/05-2-bayesian-wiener.md):

  Latent purified profiles, a Wiener filter, and a Bayesian fit.

- [5.3 DeCovarT extensions roadmap: lineages, covariates, modalities and
  beyond](https://bastienchassagnol.github.io/DeCovarT/articles/05-3-extensions-roadmap.md):

  Planned extensions: lineages, covariates, and further modalities.

- [5.4 DeCovarT as a mixture model: links with designed mixture
  experiments](https://bastienchassagnol.github.io/DeCovarT/articles/05-4-mixture-experiments.md):

  Links between the convolution and designed mixture experiments.

### Simulation study (article §2)

The simulation scenarios of the DeCovarT article. **§2.2** Bivariate toy
(J = 2, G = 2): factorial sweep of gene–gene correlation, mean distance,
and composition. **§2.3** Covariance-driven hybrid (J = 3, G = 20):
fixed Gram (cosines 0.9 / 0.1), 2^2 scale-free / cluster-SBM assignments
on the mean-collinear types \times three target MixSim average overlaps
(precision zeros kept), Shannon H^{\star} compositions. **§2.2
(single-cell law)** Bivariate toy on the single-cell model (J = 2, G =
2): known technical scales (oracle or nominal cell count), three cell
counts per bulk, the same correlation sweep, three optimisers. **§2.4**
Matched core (J = 3, G = 20): population and single-cell laws on the
same means, compositions and covariances; **§2.4 (continued)** reference
estimation: how much of that covariance survives a regularised estimate.
The numbers are those of the article’s Results subsections.

- [§2.2 Bivariate toy model (G = 2 genes, J = 2 cell
  types)](https://bastienchassagnol.github.io/DeCovarT/articles/R1-bivariate-toy.md):

  A two-gene, two-type simulation used as a toy benchmark.

- [§2.3 Covariance-driven scenario (G = 20, J =
  3)](https://bastienchassagnol.github.io/DeCovarT/articles/R2-covariance-driven.md):

  A twenty-gene simulation driven by covariance, not only the mean.

- [§2.2 (single-cell law) Bivariate toy, single-cell model (G = 2, J =
  2)](https://bastienchassagnol.github.io/DeCovarT/articles/R3-bivariate-single-cell.md):

  The two-gene, two-type toy of §2.2 rebuilt on the single-cell model:
  same means, compositions and correlations, fixed cell counts, known
  technical scales.

- [§2.4 Matched core: where the covariance adds information (G = 40 to
  160, J =
  4)](https://bastienchassagnol.github.io/DeCovarT/articles/R2-matched-core.md):

  Four cell types in two pairs, one contrast informed mostly by the
  covariance, one mostly by the means, one by the means alone: a ladder
  of estimators from least squares to the full single-cell likelihood,
  fitted on the same bulks.

- [§2.4 (continued) Reference estimation: how much covariance survives
  regularisation](https://bastienchassagnol.github.io/DeCovarT/articles/R4-reference-estimation.md):

  Covariances estimated from a finite reference panel, under twelve
  covariance truths, four gene counts and four panel sizes, for the
  single-cell and the population laws.

### Supplementary appendix

Regular-case MLE checks in the open simplex, identifiability edge cases,
covariance / scaling / misspecification studies, and a synthetic
scenario for comparing gene-screening strategies, and two simulation
perspectives for single-cell references (network and technical stress;
hierarchical bridge), not run.

- [Appendix S1 — Regular-case MLE properties and
  identifiability](https://bastienchassagnol.github.io/DeCovarT/articles/S1-identifiability.md):

  Regular-case properties of the estimator, and when it is identified.

- [Appendix S2 — Covariance Inversion
  Strategies](https://bastienchassagnol.github.io/DeCovarT/articles/S2-covariance-inversion.md):

  Ways to invert a cell-type covariance inside the likelihood.

- [Appendix S3 — Solver
  Scalability](https://bastienchassagnol.github.io/DeCovarT/articles/S3-scaling.md):

  How the solver scales as genes, types, and samples grow.

- [Appendix S4 — Covariance Modelling
  Assumptions](https://bastienchassagnol.github.io/DeCovarT/articles/S4-covariance-modeling.md):

  Assumptions used when the cell-type covariances are modelled.

- [Appendix S5 — Model Mis-specification (Description
  Only)](https://bastienchassagnol.github.io/DeCovarT/articles/S5-misspecification.md):

  Planned checks of what happens when the model is wrong.

- [Appendix S6 — Synthetic scenario for comparing gene-screening
  strategies](https://bastienchassagnol.github.io/DeCovarT/articles/S6-feature-screening-scenario.md):

  A simulation design for comparing gene-screening strategies.

- [Appendix S7: single-cell scenario with gene networks and technical
  factors
  (perspective)](https://bastienchassagnol.github.io/DeCovarT/articles/S7-single-cell-network-driven.md):

  An archived four-type simulation with two lineages of single cells,
  and the technical stress test planned on top of the matched core.

- [Appendix S9: hierarchical bridge between the population and
  single-cell laws
  (perspective)](https://bastienchassagnol.github.io/DeCovarT/articles/S9-hierarchical-bridge-scenario.md):

  A simulation design with biological replicates, where both covariance
  layers are present and the population law is recovered as the number
  of cells grows.
