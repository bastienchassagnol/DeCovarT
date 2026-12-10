# §2.4 (continued) Reference estimation: how much covariance survives regularisation

The [matched
core](https://bastienchassagnol.github.io/DeCovarT/articles/R2-matched-core.md)
asks when a known covariance improves deconvolution. Real covariances
are not known: they are estimated from a reference panel of C_j cells
per type (single-cell law) or C_j purified profiles (population law),
and regularised because C_j is often smaller than the number of genes G.
This experiment asks which regularisation keeps the covariance
information that the matched core shows to be useful. The covariance
truths now carry biological structure: latent factors, a size direction,
gene modules, and the parsimonious families of Celeux and Govaert
([4.3](https://bastienchassagnol.github.io/DeCovarT/articles/04-3-covariance-structures.md)).
Construction and benchmark live in
`scripts/fig08_reference_estimation.R`; figures and numbers come from
`scripts/fig08_figures.R` (seeds `20261201`, `20261202`).

> **Status**
>
> Full run made on 1 December 2026 (12 truths, 4 gene counts, 4 panel
> sizes, 20 panels each, both arms; 7 h 20 min on 40 workers). After the
> run,
> [`estimate_covariance_family()`](https://bastienchassagnol.github.io/DeCovarT/reference/estimate_covariance_family.md)
> was changed to fit `mclust` on rescaled data: the iterative VEE and
> VVE M-steps returned non-finite covariances at these variances (about
> 1000 per gene) for G=100. The VEE and VVE truths were rerun with the
> same panels. Numbers below come from `scripts/fig08_figures.R`
> (`logs/fig08_summary_numbers_rescaled_2026-12-01.log`) and
> `scripts/fig08_angle_bias.R` (`logs/fig08_angle_bias_2026-12-01.log`).

## Design

| Element | Setting |
|----|----|
| Means | Gram cosines 0.8 (types 1 and 2) and 0.1, mean scale 10\sqrt{G/20}, so that mean and covariance information both grow with G |
| Composition | moderately unbalanced (Shannon entropy 0.5), n=1000 cells, known scales |
| Truths | VII, VEI, VVI, EEE, VEE, EEV, VVE; three gene modules; size direction plus two factors at 60°; two factors plus isotropic residual at 30°, 60°, 90° |
| Scale | one scalar per truth: mean per-gene variance equal to the \kappa=1008 of the first matched core (version 3 of [§2.4](https://bastienchassagnol.github.io/DeCovarT/articles/R2-matched-core.md)) |
| Arms | single cell, reference cells \sim\mathcal N(\tilde{\boldsymbol\mu}\_{\cdot j},\boldsymbol\Sigma\_{W,j}); population, purified profiles \sim\mathcal N(\tilde{\boldsymbol\mu}\_{\cdot j},\boldsymbol\Sigma\_{B,j}), \boldsymbol\Sigma\_{B,j}=\boldsymbol\Sigma\_{W,j}/(n_0p\_{0j}) |
| Axes | G\in\\20,50,100,200\\ \times C_j\in\\10,20,50,200\\ |
| Replicates | 20 reference panels per cell; 100 bulks per (truth, G, arm), shared across C_j and panels |

Table 1: Design of the reference-estimation experiment.

The covariance share of each truth is measured, not set: under the
single-cell law, families whose types share one covariance (EEE) carry
no covariance information, and the population law keeps its
concentration signal
([2.3](https://bastienchassagnol.github.io/DeCovarT/articles/02-3-population-single-cell-bridge.html#nte-bridge-concentration)).
The means are the true ones in both arms, so that every difference
between estimators comes from the covariance.

## Estimators

| Estimator | Function | Structure assumed |
|----|----|----|
| Oracle | true \boldsymbol\Sigma_j | none (benchmark) |
| Isotropic shrinkage | `estimate_covariance_shrinkage(target = "isotropic")` | \lambda by 5-fold held-out log-score |
| Diagonal shrinkage | `estimate_covariance_shrinkage(target = "diagonal")` | same, towards the diagonal |
| Oracle family | [`estimate_covariance_family()`](https://bastienchassagnol.github.io/DeCovarT/reference/estimate_covariance_family.md): EDDA with the known labels (Celeux–Govaert families), block averaging (modules), `estimate_covariance_factor(structure = "isotropic")` at the oracle rank (factor truths) | the true family, not its parameters |
| EDDA (BIC) | `estimate_covariance_family(family = "best")` | the Celeux–Govaert family with the largest BIC among those whose estimate exists |

Table 2: Covariance estimators.

The labels of the reference cells are known: every Celeux–Govaert fit is
a supervised one, the EDDA classifier of Bensmail and Celeux
([1996](#ref-bensmailRegularizedGaussianDiscriminant1996)) (one Gaussian
per type, the family constraint across types), not a clustering.
[`estimate_covariance_family()`](https://bastienchassagnol.github.io/DeCovarT/reference/estimate_covariance_family.md)
runs the M-step of `mclust` with the one-hot labels, which gives the
covariances of `mclust::MclustDA(modelType = "EDDA", G = 1)` exactly;
`MclustDA()` itself refuses any type with C_j\le G, even when the pooled
estimate of EEE exists. EDDA (BIC) selects the family as chapter 4 of
Scrucca et al. ([2023](#ref-scruccaModelbasedClustering2023)) does, by
BIC, among the families whose estimate exists for the panel.

Each estimate is plugged into DeCovarT under the arm’s law (default
start: the floored `lsei` estimate) and into GLS frozen at the
barycentre; NNLS, which uses no covariance, is the floor. Covariance
metrics follow
[`covariance_error()`](https://bastienchassagnol.github.io/DeCovarT/reference/covariance_error.md):
the relative Frobenius error
\lVert\widehat{\boldsymbol\Sigma}\_j-\boldsymbol\Sigma_j\rVert_F/\lVert\boldsymbol\Sigma_j\rVert_F,
which stays defined when the estimate is singular (fewer cells than
genes), the log-determinant and condition number, the largest principal
angle of the leading subspace at the oracle rank, and the participation
and entropic effective ranks.

![Three design factors, 12 covariance truths, four gene counts and four
reference panel sizes, with fixed settings brought by a dashed arrow,
feed 20 reference panels per setting: reference cells in the single-cell
arm, purified profiles in the population arm. Five covariance estimators
follow, oracle, isotropic and diagonal shrinkage, oracle family and EDDA
with BIC; each estimate is plugged into DeCovarT and GLS frozen at the
barycentre with NNLS as floor, and scored by relative Frobenius error,
RMSE ratio to the true covariance and leading-subspace
angle.](figures/tikz/fig-reference-estimation-design.svg)

Figure 1: Reference-estimation design: 12 covariance truths, four gene
counts and four panel sizes; 20 reference panels per setting in each
arm. Each covariance estimate is plugged into DeCovarT and frozen GLS,
with NNLS as floor, and scored on the covariance itself and on the
deconvolution error.

## Results

### How much covariance information the truths carry

Under the single-cell law the true covariances carry little of the
information: the share f\_{\mathrm{cov}} is zero for EEE (one shared
covariance), between 0.013 and 0.048 for the other Celeux–Govaert
families, and at most 0.106 (three modules, G=50). For the factor truths
it falls as G grows, from 0.073 to 0.011 for two factors at 90° and from
0.077 to 0.012 for the size factor, because the factors keep rank two or
three while the mean information grows with G. Under the population law
the share is between 0.14 and 0.37 at every G, including EEE (0.22 to
0.29), where it comes only from the concentration signal
([2.3](https://bastienchassagnol.github.io/DeCovarT/articles/02-3-population-single-cell-bridge.html#nte-bridge-concentration)).

### Which Celeux–Govaert families

The conclusion of Celeux and Govaert ([1995,
792](#ref-celeuxGaussianParsimoniousClustering1995)) recommends the
families with varying volumes and a common shape and orientation, VII,
VEI and VEE, for parsimony and stable estimation. They are truths here,
next to EEV (orientation only) and VVE (shape), which serve as
contrasts. In VII, VEI and VEE the bulk covariance depends on
\boldsymbol p only through \sum_jp_j\lambda_j, so their covariance
information is of rank one, as for the VII arm of the first matched core
(version 3 of
[§2.4](https://bastienchassagnol.github.io/DeCovarT/articles/R2-matched-core.md);
ledger V54g covers VII; VEI and VEE follow by the same argument, not
checked separately). Their single-cell shares are 0.022 (VII), 0.015 to
0.016 (VEI) and 0.013 to 0.018 (VEE), against 0.024 to 0.048 for EEV.

### When the oracle family exists

With known labels, the maximum-likelihood estimate of a family exists
when the scatter matrices it inverts have full rank: \sum_j(C_j-1)\ge G
for EEE, C_j\ge G+1 for each type for VEE, EEV and VVE as `mclust` fits
them, and C_j\ge2 for the spherical and diagonal families (ledger V54c;
[`family_minimum_cells()`](https://bastienchassagnol.github.io/DeCovarT/reference/family_minimum_cells.md)).

| Truth         | Condition          | G=20 | 50  | 100 | 200  |
|---------------|--------------------|------|-----|-----|------|
| EEE           | \sum_j(C_j-1)\ge G | 10   | 20  | 50  | 200  |
| VEE, EEV, VVE | C_j\ge G+1         | 50   | 200 | 200 | none |

Table 3: Smallest panel size of the design (C_j\in\\10,20,50,200\\) at
which the oracle-family estimate exists, by the condition and in the
run; the two agree in all 64 (family, G, C_j) cells.

Isotropic and diagonal shrinkage returned an estimate on every panel.
The oracle family failed on 100% of the panels where the condition fails
and on none where it holds ([Table 3](#tbl-re-exist)). Before `mclust`
was fitted on rescaled data, VEE and VVE also failed at G=100, C_j=200
(100% and 50% of panels), where the estimate exists: a numerical
failure, not an existence one. The free-parameter count of Table 1 of
Celeux and Govaert (ledger V54b) is not the binding constraint: EEV has
590 covariance parameters at G=20, and 21 cells per type (1,260 observed
values in all) suffice, because the condition bears on the rank of each
type’s scatter matrix. All the summaries below are over the panels that
returned an estimate, which favours the oracle family at small C_j.

### Which family EDDA (BIC) selects

EDDA (BIC) fits every family whose estimate exists for the panel and
keeps the largest BIC, as chapter 4 of the `mclust` book does. It
chooses parsimonious families:

- VII truth: VII on 99% to 100% of panels. VEI and VVI truths: VEI on
  89% to 100%. VEE and VVE truths: VII on 95% to 100%, with VEE on 5% of
  the VVE panels at C_j=200.
- EEE and EEV truths: EII on 88% to 99% of panels at every C_j.
- Factor and size truths: EII on 84% to 96% up to C_j=50; at C_j=200,
  EII on 48% to 74%, with EVE (24% to 25%) or EEI (25%, two factors at
  30°). Block truth: VII or EII up to C_j=50, EVE on 62% at
  200. 

BIC recovers the volumes and the diagonal shapes, not the correlations.
At these panel sizes the penalty \nu\log\sum_jC_j of an ellipsoidal
family, with \nu of order G^2/2, outweighs its gain in likelihood
(interpretation, not tested).

### Covariance loss

| Estimator           | C_j=10 | 20    | 50    | 200   |
|---------------------|--------|-------|-------|-------|
| isotropic shrinkage | 0.475  | 0.467 | 0.441 | 0.373 |
| diagonal shrinkage  | 0.616  | 0.537 | 0.460 | 0.341 |
| oracle family       | 0.752  | 0.579 | 0.384 | 0.229 |
| EDDA (BIC)          | 0.478  | 0.470 | 0.468 | 0.412 |

Table 4: Relative Frobenius error of the covariance estimate,
single-cell arm, median over the 48 (truth, G) settings of the median
over panels.

Isotropic shrinkage has the smallest error at C_j=10 and 20, and the
oracle family at C_j=50 and 200 ([Table 4](#tbl-re-frobenius),
[Fig. 2](#fig-re-frobenius)). The oracle-family medians cover only the
panels where its estimate exists, which leaves out the ellipsoidal
families at most G up to C_j=50; at C_j=10 its error is driven by the
probabilistic PCA fits of the factor truths. Diagonal shrinkage
overtakes isotropic shrinkage at C_j=200. EDDA (BIC) improves little
with C_j, because the spherical and diagonal families it selects are
biased for every truth with correlations.

### Deconvolution error

| Arm         | Estimator           | C_j=10 | 20   | 50   | 200  |
|-------------|---------------------|--------|------|------|------|
| single cell | isotropic shrinkage | 1.06   | 1.05 | 1.04 | 1.02 |
| single cell | diagonal shrinkage  | 1.26   | 1.10 | 1.04 | 1.02 |
| single cell | oracle family       | 1.08   | 1.04 | 1.01 | 1.01 |
| single cell | EDDA (BIC)          | 1.06   | 1.04 | 1.03 | 1.03 |
| population  | isotropic shrinkage | 1.11   | 1.10 | 1.09 | 1.09 |
| population  | diagonal shrinkage  | 1.59   | 1.23 | 1.10 | 1.05 |
| population  | oracle family       | 1.30   | 1.10 | 1.04 | 1.00 |
| population  | EDDA (BIC)          | 1.12   | 1.08 | 1.07 | 1.05 |

Table 5: RMSE of DeCovarT with the estimated covariance divided by its
RMSE with the true covariance; median over the 48 (truth, G) settings of
each arm (over those where the estimate exists for the oracle family) of
the median over panels.

| Arm         | Estimator           | C_j=10 | 20   | 50   | 200  |
|-------------|---------------------|--------|------|------|------|
| single cell | isotropic shrinkage | 0.88   | 0.88 | 0.92 | 0.96 |
| single cell | diagonal shrinkage  | 0.08   | 0.63 | 0.94 | 0.96 |
| single cell | oracle family       | 0.64   | 0.79 | 0.87 | 0.91 |
| single cell | EDDA (BIC)          | 0.79   | 0.94 | 0.96 | 0.96 |
| population  | isotropic shrinkage | 0.83   | 0.83 | 0.85 | 0.94 |
| population  | diagonal shrinkage  | 0.10   | 0.71 | 0.85 | 0.94 |
| population  | oracle family       | 0.48   | 0.79 | 0.79 | 0.87 |
| population  | EDDA (BIC)          | 0.83   | 0.83 | 0.88 | 0.88 |

Table 6: Share of the (truth, G) settings in which DeCovarT with the
estimated covariance has a lower median RMSE than NNLS.

- Under the single-cell law every estimator ends within 3% of the oracle
  RMSE at C_j=200, and isotropic shrinkage and EDDA (BIC) are within 6%
  from C_j=10 ([Table 5](#tbl-re-ratio)). The small covariance share
  leaves little to lose.
- Under the population law estimation costs more at C_j=10: 11% for
  isotropic shrinkage, 12% for EDDA (BIC), 30% for the oracle family and
  59% for diagonal shrinkage, which then loses to NNLS in 90% of
  settings ([Table 6](#tbl-re-nnls)). A likely cause (not tested):
  diagonal shrinkage pulls the estimate towards a diagonal target, and
  its gene variances estimated from 10 profiles enter the quadratic
  variance \sum_jp_j^2\boldsymbol\Sigma\_{B,j}. Isotropic shrinkage
  stays 9% above the oracle at C_j=200.
- The oracle family reaches the oracle RMSE at C_j=200 in both arms
  (ratios 1.01 and 1.00), but it beats NNLS less often than isotropic
  shrinkage there (0.91 and 0.87 against 0.96 and 0.94;
  [Fig. 3](#fig-re-rmse)).

### Latent structure and the angle bias

Small panels hide the angle between the type-1 and type-2 subspaces. Up
to C_j=20 the oracle family (probabilistic PCA at the true rank) gives
an angle between 68° and 88° whatever the true angle (medians per G). At
C_j=200 it recovers 35.5°, 39.2°, 44.8° and 55.5° for a true 30° at
G=20,50,100,200, between 63° and 72° for a true 60°, and 88° to 89° for
a true 90° ([Fig. 4](#fig-re-angle)). Isotropic shrinkage keeps the
eigenvectors of the sample covariance, as probabilistic PCA does, so
where its leading subspace is defined its angle is the same; on small
panels it shrinks to a sphere and the subspace is undefined.

The bias does not come from the code.
[`eigen()`](https://rdrr.io/r/base/eigen.html) returns orthonormal
eigenvectors, and principal angles do not depend on the basis chosen for
a subspace. It comes from the sample eigenvectors. For a spike \ell (in
units of the residual variance) and \gamma=G/C_j, the squared cosine
between the sample and the true eigenvector tends to
c^2=(1-\gamma/(\ell-1)^2)/(1+\gamma/(\ell-1)), and is zero below the
threshold \ell-1=\sqrt\gamma (ledger V54f). Paul
([2007](#ref-paulAsymptoticsSampleEigenstructure2007)) and Baik et al.
([2005](#ref-baikPhaseTransitionLargest2005)) give this limit. A sample
eigenvector from few cells is partly a random direction, and two random
two-dimensional subspaces of \mathbb R^G are nearly orthogonal: the
median largest principal angle between them is 83° to 88° for G=20 to
200. Orthogonal factors are not easier to recover; a true 90° equals the
random-subspace angle, so it alone looks unbiased.

`scripts/fig08_angle_bias.R` quantifies the bias on the low-rank truths
(spikes 7 and 4, 200 panels per cell, [Fig. 5](#fig-re-angle-bias)). The
median bias, estimated minus true angle, is +48° (G=20) to +58° (G=200)
for a true 30° at C_j=10, and +5° to +25° at C_j=200; for a true 60°,
+22° to +28° and +3° to +12°; for a true 90°, -5° to -1°. The
spiked-covariance prediction \arccos(c_7c_4\cos\theta) follows the same
pattern but is too low on small panels: 49.8° against 55.2° observed for
a true 30° at G=C_j=200, 60.1° against 77.6° at G=20, C_j=10. It is an
asymptotic limit (G and C_j large at a fixed ratio), and the simulation
is the evidence.

![Grid of line charts of relative Frobenius error against reference
cells per type on log scales, one line and marker shape per estimator,
rows by covariance truth and columns by gene
count.](figures/fig08/fig08a_frobenius_reference.svg)

Figure 2: Relative Frobenius error of each estimator against the number
of reference cells per type, median over 20 panels with the
interquartile range, single-cell arm; rows: covariance truth; columns:
number of genes; both axes on log scales.

![Grid of line charts of RMSE against reference cells per type, one line
per estimator, with dashed oracle and dotted NNLS reference
lines.](figures/fig08/fig08b_rmse_reference.svg)

Figure 3: RMSE of DeCovarT with each estimated covariance against the
number of reference cells per type; dashed line: oracle covariance;
dotted line: NNLS. Rows: truth; columns: arm and number of genes.

![Scatter of estimated against true subspace angle with a dashed
identity line, by reference size and gene count, coloured and shaped by
estimator.](figures/fig08/fig08c_latent_angle.svg)

Figure 4: Angle between the leading two-dimensional subspaces of the
estimated type-1 and type-2 covariances, against the true angle, for the
low-rank truths; dashed line: identity. Points are dodged horizontally;
isotropic shrinkage and the oracle family coincide where both are
defined. EDDA (BIC) is not shown: the families it selects have a shared,
axis-aligned or undefined orientation. Rows: reference cells per type;
columns: number of genes.

![Grid of panels by true angle and gene count: observed median angles
fall from near 90 degrees towards the true angle as reference cells
grow, above an orange prediction line, with a dotted line near 85 to 88
degrees for random subspaces.](figures/fig08/fig08d_angle_bias.svg)

Figure 5: Bias of the estimated angle on the low-rank truths: median
(points) and interquartile range over 200 panels of the largest
principal angle between the leading two-dimensional sample subspaces of
types 1 and 2 (blue), the spiked-covariance prediction (orange line),
the median angle between two random subspaces (dotted) and the true
angle (dashed). Rows: true angle; columns: number of genes; x axis on a
log scale.

## Caveats

- The means are true. Estimated means add a second source of reference
  error, of variance \sum_jp_j^2\sigma^2/C_j
  ([3.1](https://bastienchassagnol.github.io/DeCovarT/articles/03-1-feature-selection.html#eq-fs-var-d)).
- Cells are Gaussian: no count layer and no size variation.
- The oracle family knows the family and the rank. EDDA (BIC) chooses
  the family from the data, among the Celeux–Govaert families only: it
  has no factor or block model.
- The ten truths other than VEE and VVE were fitted before
  [`estimate_covariance_family()`](https://bastienchassagnol.github.io/DeCovarT/reference/estimate_covariance_family.md)
  rescaled the data for `mclust`. On VEE and VVE the rescaling changed
  only the oracle-family fits at G=100, C_j=200 (which then existed);
  the EDDA (BIC) choices stayed the same, so the other truths were not
  rerun.
- In a full run, the first truth (VII) is drawn with the
  Mersenne-Twister generator and the later ones with L’Ecuyer-CMRG,
  because `furrr` changes the session’s generator; a partial rerun sets
  `FIG08_RNG_KIND` to draw the same truths
  (`scripts/fig08_reference_estimation.R`).

### See also

- Known covariances: [matched
  core](https://bastienchassagnol.github.io/DeCovarT/articles/R2-matched-core.md)
- Covariance structures:
  [4.3](https://bastienchassagnol.github.io/DeCovarT/articles/04-3-covariance-structures.md)
- Estimators and penalties:
  [3.2](https://bastienchassagnol.github.io/DeCovarT/articles/03-2-covariance-network-estimation.md)

### References

Baik, Jinho, Gérard Ben Arous, and Sandrine Péché. 2005. ‘Phase
Transition of the Largest Eigenvalue for Nonnull Complex Sample
Covariance Matrices’. *The Annals of Probability* 33 (5): 1643–97.
<https://doi.org/10.1214/009117905000000233>.

Bensmail, Halima, and Gilles Celeux. 1996. ‘Regularized Gaussian
Discriminant Analysis Through Eigenvalue Decomposition’. *Journal of the
American Statistical Association* 91 (436): 1743–48.
<https://doi.org/10.1080/01621459.1996.10476746>.

Celeux, Gilles, and Gérard Govaert. 1995. ‘Gaussian Parsimonious
Clustering Models’. *Pattern Recognition* 28 (5): 781–93.
<https://doi.org/10.1016/0031-3203(94)00125-6>.

Paul, Debashis. 2007. ‘Asymptotics of Sample Eigenstructure for a Large
Dimensional Spiked Covariance Model’. *Statistica Sinica* 17 (4):
1617–42.
<https://www3.stat.sinica.edu.tw/statistica/j17n4/j17n418/j17n418.html>.

Scrucca, Luca, Chris Fraley, T. Brendan Murphy, and Adrian E. Raftery.
2023. *Model-Based Clustering, Classification, and Density Estimation
Using Mclust in R*. Chapman; Hall/CRC.
<https://doi.org/10.1201/9781003277965>.
