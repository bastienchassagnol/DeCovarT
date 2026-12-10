---
description: Statistical modelling, resampling, bootstrap, permutation, and model review
globs: "**/*.{R,r,Rmd,qmd,tex}"
alwaysApply: false
paths:
  - "**/*.{R,r,Rmd,qmd,tex}"
---
# Statistical modelling and LLM review

Statistical correctness takes priority over framework convenience.

## Source hierarchy

For non-trivial models:

1. Estimand, outcome type, design, dependence, sample size, missingness,
   covariates.
2. Primary literature, textbooks, official package documentation.
3. Practitioner review (commentary only — verify before treating as fact):
   - Adrian Olszewski (LinkedIn recent activity)
   - R Clinical Research / `r.clin.res` (Medium)
   - Natalie Rodrigue (LinkedIn)
4. Social posts are search leads and warnings, not primary evidence.

Do not choose a model because an R package makes it convenient.

## Cross-validation and predictive validation

**Small-to-medium** independent data (house rule):

- Consider **LOOCV** when computation is practical and the resampling unit is
  truly the observation.
- Never use observation-level LOOCV when the unit should be subject, cluster,
  site, batch, or time block.

**Larger** samples, many hyperparameters, or heavy tuning:

- Prefer **nested k-fold cross-validation** (inner loop tuning/selection, outer
  loop generalisation). Justify fold count and stratification.
- Keep feature selection and tuning out of the outer evaluation fold.

**R workflow:**

- Prefer **`mlr3`** (`mlr3`, `mlr3learners`, `mlr3tuning`, `mlr3resampling`)
  for resampling and tuning pipelines — explicit tasks/learners/resamplers,
  closer to scikit-learn than monolithic workflows.
- Do **not** default to **`tidymodels`** for inference or resampling merely for
  a unified API. `rsample::loo_cv()` exists; the issue is integration and fit
  for the problem, not literal absence of LOOCV.
- Review: https://mansthulin.se/posts/tidymodels/#missing-feature-cross-validation

## Bootstrap inference

Identify the random unit in the design before resampling.

References:

- https://modernstatisticswithr.com/modchapter.html#bootstrap
- https://mansthulin.se/posts/tidymodels/#missing-feature-resampling-regression-models
- https://mthulin.github.io/boot.pval/

- Prefer coherent bootstrap p-values and intervals; do not mix incompatible
  procedures without explanation.
- Use enough replicates; assess Monte Carlo error near decision boundaries.

**`boot.pval::boot_summary()`:**

- `lm` / `nls`: residual bootstrap supported; case bootstrap available.
- `glm`: documented method is **case** bootstrap only — do **not** use residual
  bootstrap via `boot.pval` for GLMs.

**GLMs and related:**

- Prefer **`glmPerm`** (and its documented procedures) for GLM bootstrap /
  permutation-style inference when that package matches the model and target.
- Verify current `glmPerm` documentation before implementation.

**Regression generally:**

- Residual resampling for `lm`/`nls` when predictors are fixed and assumptions
  hold; case/row resampling when rows are random or heteroscedasticity makes
  case bootstrap preferable.
- Resample clusters, not rows, for grouped/repeated data.

## Permutation inference (nuisance covariates)

Do not conflate bootstrap with permutation.

- **Freedman–Lane**: fit reduced (nuisance) model → permute residuals under valid
  exchangeability → refit full model → null distribution. Not a `boot.pval`
  method.
- Respect blocking for clustered/repeated designs.
- Do not transplant linear-model residual permutation to GLMs without a
  method whose documentation establishes residual definition and calibration.
- Reference: https://pmc.ncbi.nlm.nih.gov/articles/PMC4010955/

## Dimensionality and clustering

- Do not use elbow/scree alone to choose \(k\) or component count.
- Clustering: prefer stability (`clav` bootstrap overlap, agreement across \(k\))
  plus interpretability — see clav.bryer.org articles.
- PCA/components: stability or predictive criteria; do not claim `clav` selects
  PCA unless current docs say so.

## Calibration plots

- QQ plots use **`qqplotr`** (`stat_qq_band()`, `stat_qq_line()`,
  `stat_qq_point()`): `bandType = "ts"` for normal residuals; for
  p-values, `-log10 p` against `distribution = "exp"`,
  `dparams = list(rate = log(10))`, `bandType = "pointwise"`. Say that the
  band assumes independent units.
- Draw the histogram of the **unadjusted** p-values (bins of 0.05, line at
  pi0 m / 20) before any multiplicity correction; split it by a
  power covariate (mean expression) when power varies.
- A null calibration on real data permutes labels within the design's
  strata; one permutation is one draw.
- Details: `data-visualisation` skill, `references/differential-expression.md`.

## Power and sample size

Plan before data collection; never report observed (post hoc) power.

- **Effect size:** the smallest effect of interest (clinical or biological
  relevance, prior literature), not a pilot estimate; conventions (Cohen's
  d 0.2/0.5/0.8, f 0.10/0.25/0.40, r 0.1/0.3/0.5) only as a labelled last
  resort.
- **Closed form:** `pwr` (t, proportions, correlation, ANOVA, chi-squared,
  linear model f²) and `pwrss` (more designs, including non-inferiority);
  factorial and repeated-measures ANOVA with `Superpower`.
- **Simulation** for GLMs, mixed models, clustered or longitudinal designs,
  survival and interactions: simulate from the planned analysis model
  (`simr::powerSim()` / `powerCurve()` for `lme4` fits, or a hand-written
  loop). At least 1,000 replicates, 5,000 or more near the decision point;
  report the Monte Carlo interval; check the type I error under the null
  with the same code.
- **Omics:** `RNASeqPower` (bulk RNA-seq, depth and replicates) and `PROPER`
  (simulation-based, FDR-controlled DE); power is defined at the planned FDR.
- **Always** report a sensitivity analysis (power or minimal detectable
  effect across plausible sizes and variances), inflate enrolment by
  1/(1 − dropout), treat the design effect 1 + (m − 1) ICC as a planning
  approximation only, and compute power at the alpha implied by the
  multiplicity strategy below.

## Multiplicity

State which family each test belongs to before analysis.

- **Exploratory, many tests (omics, screening):** control the false
  discovery rate, not the family-wise error rate: power matters more than
  protection against any single false positive. Benjamini–Hochberg by
  default; `IHW` when an independent covariate (mean expression, coverage)
  predicts power. Report the FDR level and the number tested.
- **Confirmatory, few ordered hypotheses (primary and key secondary
  endpoints):** pre-specify a hierarchical (fixed-sequence or gatekeeping)
  or graphical procedure that controls the FWER and passes alpha along the
  hierarchy. Reference R package:
  [`graphicalMCP`](https://cran.r-project.org/package=graphicalMCP).
  Background:
  - [Parker and Weir 2020, non-adjustment in multi-arm trials of distinct treatments](https://pmc.ncbi.nlm.nih.gov/articles/PMC7534018/)
    (when separate questions need no joint adjustment)
  - [Gatekeeping, fixed-sequence and fallback procedures](https://onbiostatistics.blogspot.com/2012/07/multiplicity-adjustments-gatekeeping.html)
  - [Ristl et al. 2016, fallback tests for co-primary endpoints](https://doi.org/10.1002/sim.6911)
  - [Dmitrienko, Tamhane and Bretz, chapter 5](https://web.njit.edu/~wguo/Math654_2012/DTB_Chapter5.pdf)
  - [Dmitrienko, IBS course 2013](https://www.biometrische-gesellschaft.de/fileadmin/AG_Daten/Weiterbildung/PDFs/IBS_course_Dmitrienko_2013.pdf)
- Do not mix the two in one family; do not switch strategy after seeing
  results.

## Model-review checklist

Estimand, design, sampling unit, link/distribution, interactions, confounding,
clustering, missing data, influence, multiplicity, calibration, uncertainty,
sensitivity, leakage from tuning/selection.

No normality test as automatic gatekeeper. Prefer estimates and intervals over
significance-only reporting. Draw those intervals with
`ggdist::geom_pointinterval()` at 50%, 90% and 95% (`data-visualisation`).
Predefine simulation DGP, metrics, RNG, and replications before interpreting
benchmarks.
