# R4-simbu-pseudobulk

Show the code

``` r

library(DeCovarT)
```

The bulk samples of
[R1](https://bastienchassagnol.github.io/DeCovarT/articles/R1-bivariate-single-cell.md),
[R2](https://bastienchassagnol.github.io/DeCovarT/articles/R2-bivariate-population.md)
and
[R3](https://bastienchassagnol.github.io/DeCovarT/articles/R3-advanced-simulation.md)
are drawn from the Gaussian law that DeCovarT fits. Those of this
vignette are sums of real cells: the raw counts of 250 to 4,000
annotated cells of a colorectal cancer atlas ([Lee, Hong, et al.
2020](#ref-leeLineagedependentGeneExpression2020); [Lee, Cho, et al.
2020](#ref-leeSingleCellRNA2020)), drawn in known numbers. The counts
keep the skewness, the zeros and the gene–gene dependence of the atlas,
and the composition of every bulk sample is known. The simulation
answers three questions.

1.  With an exact reference, what error remains for each method, and how
    much of it does the gene–gene covariance remove?
2.  Do the 95% intervals of four methods contain the true proportion 95%
    of the time?
3.  What remains of both answers when the bulk samples come from
    patients absent from the reference, when the reference loses the
    size of the cells, or when the bulk lacks a cell type of the
    reference?

This is the simulation of Figure 3 of the article and of Appendix D of
its supplement ([Fig. 1](#fig-simbu-pseudobulk-design)).

![Flow chart. 44,162 annotated cells from the tumours of 23 patients
feed 18 scenarios, which cross two resolutions (8 broad or 16 fine cell
types), three compositions (balanced, tumour cells at 0.70, CD4 T cells
at 0.70) and three numbers of cells (250, 1000, 4000), with 500 genes
and fixed cell counts. Eighteen methods are fitted, four of them with
95% intervals. Five arrows lead to the sensitivity analyses: other
patients, another cohort, a reference without the cell sizes, absent
cell types, and known scale
factors.](figures/tikz/fig-simbu-pseudobulk-design.svg)

Figure 1: Pseudo-bulk factorial: two resolutions of the annotation,
three compositions and three numbers of cells (18 scenarios of 100 bulk
samples). The same cells give the signatures and the bulk samples. Five
sensitivity analyses then remove one favourable condition each.

## Generative model

### From annotated cells to a bulk sample

Let \boldsymbol x\_{jk} be the raw counts of cell k among the C_j cells
of type j. A bulk sample of n cells holds m_j=np_j cells of type j,
rounded by largest remainders so that the counts sum to n
([`fixed_cell_counts()`](https://bastienchassagnol.github.io/DeCovarT/reference/fixed_cell_counts.md)),
and sums them:

\boldsymbol y_i=\sum\_{j=1}^{J}\sum\_{l=1}^{m_j}\boldsymbol
x\_{jk\_{ijl}}, \qquad k\_{ijl}\sim\mathcal U\\1,\ldots,C_j\\,\\
\text{independent}. \tag{1}

The estimand is the realised composition p_j^\star=m_j/n, the same in
every bulk sample of a scenario. The cells are drawn with replacement,
because a bulk sample may need more cells of one type than the atlas
holds: 2,800 CD4⁺ T cells at n=4000, against 342 stalk-like endothelial
cells in the whole atlas.

Write \tilde{\boldsymbol\mu}\_{\cdot j} and \boldsymbol S_j for the mean
and the covariance (divisor C_j) of the cells of type j. Given these
cells,

\mathbb E(\boldsymbol y_i)=n\\\tilde{\boldsymbol\mu}\boldsymbol p^\star,
\qquad \operatorname{Var}(\boldsymbol
y_i)=n\sum\_{j=1}^{J}p_j^\star\boldsymbol S_j . \tag{2}

These are the two moments of the [single-cell
model](https://bastienchassagnol.github.io/DeCovarT/articles/02-1-single-cell-generative-optimisation.md),
with c_i=\phi_i=n. The model is right about both, and wrong about the
shape: a sum of 250 cells with five cells of a rare type is not
Gaussian.

### What `SimBu` does, and what we change

`SimBu` applies [Eq. 1](#eq-r4-generator). We keep this rule and change
three of its options ([Table 1](#tbl-r4-simbu)).

| Option of `SimBu` | Here | Reason |
|----|----|----|
| Scaling factor of each cell, for the RNA content of its type | none | the raw counts already carry it: 2,311 UMIs per CD8 T or NK cell, 20,458 per tumour cell |
| Sequencing depth, by rarefaction or multiplication | none | the total of a bulk sample then follows its composition, as in a library whose depth is not equalised |
| Compositions drawn at random | three fixed compositions | the bulk samples of a scenario then differ only by the cells drawn, so their spread is the sampling error of a method |

Table 1: `SimBu` against the sampler of this vignette.

### An exact reference

The signatures are computed on the very cells that make the bulk
samples. The reference carries no error, and no platform or batch effect
separates it from the bulk. The main design therefore measures the error
that remains in the best case, and the [sensitivity
analyses](#sec-r4-sensitivity) remove the favourable conditions one at a
time.

Each cell type has one mean and one covariance, over all patients. A
bulk sample mixes the cells of 23 patients, whereas a real one comes
from a single patient. The model ignores the variability between
patients, and the main design does not show the cost of this omission;
the nested cross-validation does.

### Cells, cell types and genes

The cells come from the tumours of 23 patients with colorectal cancer
(GSE132465). We group 22 labels of the authors into 16 fine cell types,
and these into 8 broad ones ([Table 2](#tbl-r4-types)).

| Broad cell type   | Fine cell types                         |  Cells |
|-------------------|-----------------------------------------|-------:|
| Tumour epithelial | tumour (CMS1 to CMS4)                   | 17,469 |
| Fibroblast, mural | fibroblast, myofibroblast, pericyte     |  1,854 |
| Endothelial       | tip-like EC, stalk-like EC              |    696 |
| Myeloid           | SPP1⁺ macrophage, pro-inflammatory, cDC |  5,774 |
| B                 | B                                       |  2,049 |
| Plasma            | plasma                                  |  1,841 |
| CD4 T             | CD4⁺ T, regulatory T, T helper 17       |  8,884 |
| CD8 T, NK         | CD8⁺ T, NK                              |  5,595 |

Table 2: Hierarchy of the cell types and number of cells in the
reference cohort. Labels, cells of the second cohort and UMIs per cell
are in Appendix D of the supplement.

Each resolution has its own panel of 500 genes. The permutation [omnibus
test](https://bastienchassagnol.github.io/DeCovarT/articles/03-1-feature-selection.html#sec-fs-omnibus)
on the cell type keeps almost every gene (12,827 of 13,179 at the broad
resolution), because 44,162 cells give the test a high power. We
therefore rank the genes that pass by the share of their deviance that
the cell type explains, and keep the first 500.

### Factorial design

The scenarios cross three factors ([Table 3](#tbl-r4-factorial)).

| Factor | Levels |
|----|----|
| Resolution | 8 broad cell types; 16 fine cell types |
| Composition | balanced, 1/J each; tumour cells at 0.70; CD4 T cells at 0.70 (CD4⁺ T at the fine resolution). The other types share the rest equally |
| Number of cells n | 250; 1,000; 4,000 |
| Fixed | 500 genes per resolution; raw counts; 100 bulk samples per scenario |
| **Total** | 2\times3\times3=\mathbf{18} scenarios, 1,800 bulk samples |

Table 3: Pseudo-bulk factorial.

The two dominant types answer different questions. The profile of a
tumour cell is unlike the others. That of a CD4⁺ T cell is close to
those of its sister cell types, so the error on the rare sisters depends
on the noise of the dominant one. Scenario identifiers read
`<resolution>_<composition>_<n>`, with `independent` for the tumour
cells and `sister` for the CD4 T cells, for example `fine_sister_1000`.

Show the code

``` r

# Cells of the two cohorts and gene panels, once (32 cores, about 10 min):
#   Rscript scripts/fig03_simbu_prepare.R cores=32
# Bulk samples, DeCovarT, comparators, intervals, table of results:
#   Rscript scripts/fig03_simbu_pseudobulk.R cores=44
# Second cohort, with the reference of the first one:
#   Rscript scripts/fig03_simbu_pseudobulk.R bulk_cells=kul3 n_cells=1000 \
#     n_bulk=50 out=output/D_simbu_sensitivity/external
# The other sensitivity analyses, then one table of all of them:
#   Rscript scripts/D_simbu_sensitivity.R
source("scripts/fig03_simbu_functions.R")
types <- c("Tumour", "CD4+ T", "Regulatory T", "T helper 17")
fixed_cell_counts(250, compositions(types, "Tumour", "CD4+ T")$sister)
```

## Inference

### What each method needs

Every method receives the same bulk samples and the same genes, and runs
under the conditions stated in its paper ([Table 4](#tbl-r4-methods)).

| Error model | Method | Reads | 95% interval |
|:---|:---|:---|:---|
| least squares | NNLS | means | none |
|  | `lsei`, DECALS | means | none (see below) |
| weighted or generalised least squares | RLM, DWLS, DeMixSC | means | none |
|  | WLS, GLS | means; variances, or covariances shrunk as in DeCovarT | none |
|  | SCDC | cells | none |
|  | MuSiC | cells, donors | none |
| support vectors | CIBERSORT | means | none |
| semi-supervised | DICEPro | means | none |
| likelihood, independent genes | ReDeconv, diagonal likelihood | means, variances | none |
|  | RNA-Sieve | cells, all bulk samples | Godambe |
| likelihood, with covariance | DeCovarT | means, covariances | profile likelihood ratio |
| sandwich, GEE | MEAD | cells, donors, all bulk samples | sandwich |
| Bayesian | BayesPrism | cells | credible |

Table 4: The 18 methods, on 17 rows because `lsei` is the point
estimator of DECALS. The diagonal likelihood is DeCovarT without the
covariances (\lambda=1). Versions and settings are in Appendix C of the
supplement.

MuSiC and MEAD weight the genes by their variance between donors ([Wang
et al. 2019](#ref-wangBulkTissueCell2019); [Xie et al.
2026](#ref-xieStatisticalInferenceCell2026)), so they need several of
them. The patients are the donors, and only those with at least five
cells of every type enter: 18 of 23 at the broad resolution, 9 at the
fine one.

DECALS estimates its covariance from the bulk samples: it regresses the
products of the residuals of two genes on the squared proportions ([Cai
et al. 2024](#ref-caiStatisticalInferenceCelltype2024), eq. 6). This
regression needs at least as many bulk samples as cell types, of varying
composition. The composition is fixed within a scenario, so we report
the estimates of DECALS and no interval.

MEAD and RNA-Sieve also learn from the bulk samples: the 100 samples of
a scenario enter one fit.

DeCovarT shrinks each within-type covariance towards its diagonal. The
shrinkage intensity \lambda, on a grid from 0.01 to 1, maximises the
profile log-likelihood summed over the bulk samples of the scenario; the
true compositions are not used.

### Shares of the RNA and proportions of the cells

`lsei`, WLS, GLS, DECALS and MEAD impose a unit sum on their
coefficients. The number of cells of a bulk sample is unknown to them,
so the unit sum holds for the shares of the RNA only. With
S_j=\sum_g\tilde\mu\_{gj} the total of a cell of type j over the panel,
both sides are divided by their totals and the shares q_j are converted
back:

\frac{\boldsymbol y_i}{\mathbf 1^\top\boldsymbol y_i}\approx
\sum\_{j=1}^{J}q_j\frac{\tilde{\boldsymbol\mu}\_{\cdot j}}{S_j}, \qquad
q_j=\frac{p_jS_j}{\sum_kp_kS_k}, \qquad
p_j=\frac{q_j/S_j}{\sum_kq_k/S_k} \tag{3}

(ledger V70a, V70b). BayesPrism also estimates shares of the RNA, and
its posterior draws are converted one by one. The step matters here: a
tumour cell holds on average 20,458 UMIs and a CD8 T or NK cell 2,311.
Tumour cells at 0.70 of the cells therefore supply 0.87 of the RNA over
all the genes, and 0.44 over the broad panel, where plasma cells hold
the most.

### Interval constructions

Four methods give a 95% interval ([Table 5](#tbl-r4-intervals)).

| Method | Construction |
|:---|:---|
| DeCovarT | inversion of the likelihood-ratio test of p_j=p_j^0, with the other proportions and the scale factors maximised again ([inference](https://bastienchassagnol.github.io/DeCovarT/articles/02-2-single-cell-inference.md)) |
| RNA-Sieve | Gaussian interval with the Godambe variance of its paper, on all the genes ([Erdmann-Pham et al. 2021](#ref-erdmann-phamLikelihoodbasedDeconvolutionBulk2021)) |
| MEAD | sandwich variance of its paper, carried from the shares to the proportions by the delta method |
| BayesPrism | 2.5% and 97.5% quantiles of the 250 draws kept by its last Gibbs sampler ([Chu et al. 2022](#ref-chuCellTypeGeneExpression2022)) |

Table 5: The four 95% intervals.

The coverage of a scenario is the share of its intervals, over the cell
types and the 100 bulk samples, that contain the true proportion. The
intervals of one bulk sample are dependent, so its Monte Carlo standard
error is clustered by bulk sample.

### Sensitivity analyses

Five analyses remove one favourable condition each, and a sixth locates
the loss with new patients ([Table 6](#tbl-r4-sensitivity)).

| Analysis | Question | Design |
|:---|:---|:---|
| Nested cross-validation | What if the bulk samples come from other patients? | Outer loop: 4 folds, 5 or 6 test patients each. Inner loop: 12 training patients give the panel and the signatures, 5 or 6 others the calibration. Five random partitions, the same at both resolutions |
| Means against covariances | Which part of the reference causes the loss with new patients? | Same splits; the means, the covariances or both come from the test patients; \lambda=0.01 and 1 |
| Second cohort | What if they come from another cohort? | Reference of the main design; bulk samples from the 6 patients of GSE144735, 50 per scenario, n=1000 |
| Cell size | What if the reference loses the RNA content of the cells? | Signatures from raw counts, from cells normalised to one library size, and from normalised cells rescaled by [`rescale_single_cell_moments()`](https://bastienchassagnol.github.io/DeCovarT/reference/rescale_single_cell_moments.md) |
| Absent types | Does the boundary test keep its level with 8 or 16 types? | One or two types at zero, 400 bulk samples; power at 0.5, 1, 2 and 5% |
| Scale factors | What does profiling out c_i and \phi_i cost? | Interval widths with profiled and with known scale factors; \phi_i=n or 4n |

Table 6: Sensitivity analyses, all at n=1000 unless stated.

The nested cross-validation is the only split of the data. Every step
that learns from the reference (gene panel, signatures, \lambda) sees
the 12 training patients alone. The calibration patients then answer a
second question: can the under-coverage be repaired? One factor per
interval method stretches the intervals around their estimate until they
contain 95% of the true proportions of the calibration patients; the
factor is applied, unchanged, to the test patients.

### Run size

| Constant | Meaning | Value |
|----|----|----|
| `n_bulk` | bulk samples per scenario | 100 |
| `PANEL_SIZE` | genes of each panel | 500 |
| `LAMBDA_GRID` | shrinkage intensities | 0.01, 0.05, 0.1, 0.25, 0.375, 0.5, 0.625, 0.75, 0.9, 1 |
| `N_PARTITIONS`, `N_FOLDS`, `N_BUILD` | nested cross-validation: partitions, outer folds, training patients | 5, 4, 12 |
| `BULKS_PER_COMPOSITION` | bulk samples per composition in each set of patients | 5 |

Table 7: Run-size constants of `scripts/fig03_simbu_functions.R`,
`scripts/fig03_simbu_pseudobulk.R` and `scripts/D_simbu_sensitivity.R`.

The panel size of [Table 7](#tbl-r4-run-size) is a compromise: in a
pilot on the fine resolution, 1,000 genes lowered the RMSE by at most
17%, for fits six times longer.

## Results

The numbers below are printed by `scripts/fig03_simbu_summary_numbers.R`
and `scripts/check_fig03_simulation.R`, those of the sensitivity
analyses by `scripts/D_simbu_sensitivity_summary_numbers.R`. No method
failed on any scenario.

### Error of the estimates

![Two heat maps of correlations, with trees, and a dot plot of the error
of 17 rows of methods in six columns. DeCovarT, GLS, WLS, ReDeconv, the
diagonal likelihood and RNA-Sieve have errors close to each other, which
fall by the same factor when the number of cells grows. MEAD, SCDC and
DICEPro have errors that barely move with the number of
cells.](figures/fig03_simbu_pseudobulk/panels_bc.svg)

Figure 2: Similarity of the mean profiles (b) and root mean squared
error of the proportions (c). In b, Pearson correlation of the mean
negative-binomial Pearson residuals over the 500 genes of each panel,
with an average-linkage tree on one minus the correlation; frames, fine
types of one broad type. In c, one row per method, one column per
resolution and composition, one symbol per number of cells; dashed line,
DeCovarT at n=1000; bands, error model; log scale.

| Method              | n=250 | n=1000 | n=4000 |   All |
|:--------------------|------:|-------:|-------:|------:|
| GLS                 |  1.06 |   1.07 |   1.05 |  1.06 |
| ReDeconv            |  1.00 |   1.11 |   1.15 |  1.08 |
| Diagonal likelihood |  1.02 |   1.11 |   1.15 |  1.09 |
| WLS                 |  1.08 |   1.16 |   1.19 |  1.14 |
| RNA-Sieve           |  1.06 |   1.17 |   1.22 |  1.15 |
| DeMixSC             |  1.12 |   1.27 |   1.36 |  1.25 |
| DWLS                |  1.16 |   1.32 |   1.36 |  1.28 |
| BayesPrism          |  1.41 |   1.55 |   1.59 |  1.51 |
| RLM                 |  1.84 |   2.18 |   2.28 |  2.09 |
| MuSiC               |  1.64 |   2.49 |   4.21 |  2.58 |
| MEAD                |  2.12 |   3.88 |   7.72 |  3.99 |
| CIBERSORT           |  2.95 |   4.44 |   6.26 |  4.34 |
| NNLS                |  4.44 |   6.94 |  10.13 |  6.78 |
| `lsei`, DECALS      |  4.85 |   7.47 |  10.78 |  7.31 |
| SCDC                |  5.18 |  10.58 |  21.78 | 10.61 |
| DICEPro             |  7.65 |  11.32 |  23.59 | 12.69 |

Table 8: RMSE of each method over that of DeCovarT, geometric mean over
the six scenarios of each number of cells and over the 18 scenarios. The
RMSE of every scenario is in Appendix D of the supplement.

DeCovarT has the lowest RMSE in 14 of the 18 scenarios
([Fig. 2](#fig-r4-error)), and is 1 to 4% above the lowest in the other
four (ReDeconv in three of them, GLS in one). [Table 8](#tbl-r4-ratio)
gives the errors of the other methods relative to that of DeCovarT. We
compare two methods through the paired differences of their squared
errors over the 100 bulk samples of a scenario. No method has a lower
error than DeCovarT at \|z\|\>2 in any scenario. At 1,000 and 4,000
cells the error of DeCovarT is lower than that of every method at z\>2
in the 12 scenarios, but for GLS in one. At 250 cells the ranking of the
weighted methods is within the Monte Carlo error: ReDeconv is not
separated from DeCovarT in any of the six scenarios.

### What lowers the error

Four pairs of methods differ by one ingredient
([Table 9](#tbl-r4-ladder)).

| Ingredient | Comparison | n=250 | n=1000 | n=4000 | All |
|:---|:---|---:|---:|---:|---:|
| Weights of the genes | `lsei` / WLS | 4.51 | 6.42 | 9.06 | 6.40 |
| Covariance, in the weights | WLS / GLS | 1.02 | 1.09 | 1.13 | 1.08 |
| Covariance that follows the composition | GLS / DeCovarT | 1.06 | 1.07 | 1.05 | 1.06 |
| Covariance, in the likelihood | diagonal / DeCovarT | 1.02 | 1.11 | 1.15 | 1.09 |

Table 9: Ratio of the RMSE without each ingredient to the RMSE with it,
geometric means.

The weights matter most. Ten of the 500 genes hold 90 to 99% of the
summed variance of the bulk samples, so an unweighted fit follows these
ten genes. The covariance comes second, and its gain grows with the
number of cells. This trend comes in part from the pilot estimate: with
the covariance of the true composition, WLS has 1.14, 1.16 and 1.16
times the error of GLS, almost the same ratio at the three sizes. At 250
cells the composition at which the covariance is evaluated is too
uncertain to bring that gain; at 4,000 cells DeCovarT equals GLS with
the covariance of the true composition (ratio 1.00).

The gain is not specific to the sister cell types. On the 16 fine types
at 4,000 cells, leaving the covariance out multiplies the error by 1.18
within the broad types, and by 1.14 on their sums.

### Distance to the Cramér–Rao bound

The bound is computed under the Gaussian law of DeCovarT, at the true
composition, with both scale factors estimated
([`fisher_split()`](https://bastienchassagnol.github.io/DeCovarT/reference/fisher_split.md)).
The RMSE of DeCovarT is 1.19 to 1.41 times this bound at 250 cells, 1.02
to 1.16 times at 1,000, and 0.98 to 1.04 times at 4,000. A Gaussian
likelihood is thus efficient on sums of counts once a few thousand cells
are summed, and loses up to 40% on small sums.

The fourth moments of the counts explain this excess. The variance of
the squared Mahalanobis norm of a bulk sample is 2.6 to 5.6 times its
Gaussian value at 250 cells, 1.3 to 2.0 times at 1,000 and 1.1 to 1.4
times at 4,000. A sandwich variance that replaces the Gaussian variance
of the score by its variance over 1,000 new bulk samples predicts 1.19
to 1.38, 1.05 to 1.12 and 1.00 to 1.04 times the bound (part 6 of
`scripts/check_fig03_simulation.R`).

The covariance-derivative term of the information does not depend on n,
whereas the Mahalanobis term grows with it. The share of the first falls
from 16–42% at 250 cells to 5–16% at 1,000 and 1–5% at 4,000. In this
design the covariance therefore acts through the weights of the genes,
and not through its change with the composition, as it does between the
sister types of
[R3](https://bastienchassagnol.github.io/DeCovarT/articles/R3-advanced-simulation.md).

### Errors that more cells do not reduce

From 1,000 to 4,000 cells a consistent method halves its error. DeCovarT
does (ratio 0.48), and so do GLS, WLS, the diagonal likelihood,
ReDeconv, RNA-Sieve, DWLS, RLM, BayesPrism and DeMixSC (0.47 to 0.51).
NNLS, `lsei` and CIBERSORT gain less (0.67 to 0.69), and four methods
keep most of their error.

| Method | RMSE at 4,000 over 1,000 cells | Share of the bias in the squared error at 4,000 | Origin |
|:---|---:|---:|:---|
| SCDC | 0.98 | 96% | its default divides each gene of the reference by a standard deviation, but not the bulk; without this option the RMSE falls from 0.032–0.105 to 0.007–0.012 |
| DICEPro | 0.99 | 51% | fits one unknown component, which the bulk samples do not contain, on standardised genes |
| MEAD | 0.95 | 95% | averages the profiles of the patients, whereas the bulk samples pool the cells |
| MuSiC | 0.80 | 81% | same as MEAD |

Table 10: Methods with an error floor.

The exact reference is therefore not exact for MuSiC and MEAD, and the
design favours the methods that pool the cells. WLS measures the effect:
with the mean of the patients’ profiles as signature, its RMSE at 4,000
cells rises from 0.003–0.004 to 0.004–0.018, against 0.006–0.024 for
MuSiC and 0.013–0.037 for MEAD. CIBERSORT is a different case: when CD4
T cells hold 70% of the sample, it gives them 28 to 40% and spreads the
rest over the other lymphocytes, whatever the number of cells.

### Sister cell types

![Dot plots of the estimates of CD4, T helper 17, regulatory and CD8 T
cells for ten methods. The estimates of DeCovarT, GLS, WLS, ReDeconv and
RNA-Sieve gather around the true proportions; those of lsei pile up at
zero for the three rare types. Below, the mean intervals of four
methods, and the coverage of their intervals against the mean
width.](figures/fig03_simbu_pseudobulk/panels_def.svg)

Figure 3: Estimates of four T cell types when CD4⁺ T cells hold 70% of
the sample, n=1000 (d); mean bounds of the 95% intervals on the same
bulk samples (e); coverage against mean width over the 18 scenarios (f).
In d, one quantile dot per two bulk samples; dashed line, true
proportion. In e, circle, mean estimate; number, coverage; arrow,
interval cut at the edge. In f, one symbol per scenario; the other
methods are in grey.

With CD4⁺ T cells at 0.70, the regulatory T, T helper 17 and CD8⁺ T
cells hold 2% each, 20 cells out of 1,000, and their profiles correlate
with that of the CD4⁺ T cells at 0.67, 0.81 and 0.70. `lsei` sets each
of these three types to zero in 46 to 60% of the bulk samples, and WLS,
GLS and DeCovarT in at most 2% ([Fig. 3](#fig-r4-intervals) d). The
estimates of MuSiC and MEAD are shifted: 0.3% of regulatory T cells on
average for MuSiC and 5.3% of T helper 17 cells for MEAD, instead of 2%.

### Shrinkage intensity and scale factors

The bulk likelihood selects \lambda=0.01, the lowest value of the grid,
in the 18 scenarios. The covariance of the reference is that of the
cells that make the bulk samples, so nothing calls for shrinkage. The
medians of \hat c_i/n lie between 0.990 and 1.005, and those of
\hat\phi_i/n between 0.93 and 0.98: the maximum-likelihood estimator of
a variance divides by G and not by G-J, which explains 1.6% (8 types) or
3.2% (16 types) of that shortfall.

### Coverage and width of the intervals

| Method | n=250 | n=1000 | n=4000 |
|:---|---:|---:|---:|
| DeCovarT | 0.83 (0.80–0.88), 0.037 | 0.91 (0.88–0.94), 0.020 | 0.94 (0.93–0.96), 0.010 |
| RNA-Sieve | 0.85 (0.75–0.93), 0.052 | 0.97 (0.93–1.00), 0.054 | 1.00 (1.00–1.00), 0.054 |
| MEAD | 0.64 (0.44–0.89), 0.086 | 0.60 (0.37–0.89), 0.078 | 0.56 (0.28–0.89), 0.095 |
| BayesPrism | 0.16 (0.12–0.17), 0.007 | 0.16 (0.14–0.17), 0.004 | 0.17 (0.14–0.18), 0.002 |

Table 11: Coverage of the nominal 95% intervals, mean and range over the
six scenarios of each number of cells, and mean width.

The intervals of DeCovarT contain too few of the true proportions when a
cell type has few cells ([Table 11](#tbl-r4-coverage)). Their coverage
is 0.80 with at most 12 cells of the type in the bulk sample, 0.90 with
13 to 50, and 0.93 to 0.94 with more. The true proportion lies below the
interval as often as above it, so a bias does not explain these misses.
The widths are 0.93 to 0.99 times that of a Gaussian interval at the
Cramér–Rao bound, whereas the errors at 250 cells exceed this bound
([Sec. 3.3](#sec-r4-bound)): the interval inherits the Gaussian fourth
moments of the likelihood. The sandwich variance of that section would
widen the interval.

The intervals of RNA-Sieve keep the same width at the three sizes,
because its variance adds the noise of the estimated signatures. This
noise depends on the number of reference cells and not on n. Here the
signatures are exact, so the intervals are too wide at 4,000 cells: they
contain 99.9% of the true proportions, and are 5.0 times wider than
those of DeCovarT.

The intervals of MEAD contain 28 to 89% of the true proportions. MEAD
averages the profiles of the patients, its estimates are biased in this
design ([Table 10](#tbl-r4-floor)), and no interval centred on them
corrects a bias.

Those of BayesPrism contain 12 to 18% of the true proportions. Its
likelihood is a multinomial on the reads. The width of its credible
intervals is 0.72 to 0.97 times the width that this law gives with exact
signatures: the interval measures the sampling of the reads. The bulk
samples differ by the cells drawn, which adds much more variance: the
variance of a gene is 4 to 5 times its multinomial variance at the
median, and up to 6,900 times.

### Patients absent from the reference

The nested cross-validation gives 40 splits, 20 at each resolution. Each
test sample sums 1,000 cells of patients that the reference lacks.

| Method | 8 types, exact | 8 types, new patients | 16 types, exact | 16 types, new patients |
|:---|---:|---:|---:|---:|
| DeCovarT, \lambda from the calibration patients | 0.006 | 0.020 | 0.006 | 0.024 |
| BayesPrism | 0.009 | 0.026 | 0.011 | 0.029 |
| DeCovarT, \lambda from the bulk samples | 0.006 | 0.047 | 0.006 | 0.034 |
| RNA-Sieve | 0.007 | 0.020 | 0.007 | 0.084 |
| MEAD | 0.027 | 0.033 | 0.027 | 0.072 |

Table 12: RMSE with the exact reference of the main design, and on the
test patients of the nested cross-validation.

DeCovarT loses its rank with new patients. Its RMSE is multiplied by 7.5
with eight types and 5.5 with 16, against 2.9 and 2.8 for BayesPrism.
The tumour cells carry most of the loss: the RMSE of their proportion is
0.114 and 0.110, those of the other types lie between 0.011 and 0.050.

The bulk likelihood does not correct this loss: it selects \lambda
between 0.01 and 0.375, whereas the calibration patients choose 1 in 21
of the 40 splits, and at least 0.5 in the others. With their choice the
RMSE falls to 0.020 and 0.024: level with RNA-Sieve with eight types,
and the lowest with 16.

#### Means or covariances?

The same test samples are fitted again with the means, the covariances
or both taken from the cells of the test patients themselves
([Table 13](#tbl-r4-swap)).

| Means from | Covariances from | 8 types, \lambda=0.01 | 8 types, \lambda=1 | 16 types, \lambda=0.01 | 16 types, \lambda=1 |
|:---|:---|---:|---:|---:|---:|
| training patients | training patients | 0.050 | 0.019 | 0.040 | 0.025 |
| training patients | test patients | 0.046 | 0.023 | 0.034 | 0.031 |
| test patients | training patients | 0.008 | 0.007 | 0.008 | 0.008 |
| test patients | test patients | 0.006 | 0.007 | 0.006 | 0.007 |

Table 13: RMSE of DeCovarT when the means and the covariances come from
the training or from the test patients.

The means cause the loss. With those of the test patients the RMSE
returns to 0.006–0.008, whatever the covariances; with those of the
training patients the right covariances do not restore it. A small
\lambda amplifies the shift of the means, because the inverse covariance
then gives a high weight to the combinations of genes that vary little
in the reference.

The fit signals this mismatch without the true composition. The
effective number of cells \hat c_i^2/\hat\phi_i of a bulk sample of
1,000 cells has a median of 1,047 (8 types) and 1,059 (16 types) with
the moments of the test patients, and 161 and 120 with those of the
training patients, at \lambda=0.01.

#### Intervals

| Method | 8 types, before | Factor | 8 types, after | 16 types, before | Factor | 16 types, after |
|:---|---:|---:|---:|---:|---:|---:|
| DeCovarT, \lambda from the bulk samples | 0.51, 0.038 | 7.6 (4.1–18.2) | 0.93, 0.244 | 0.64, 0.038 | 4.9 (2.2–10.0) | 0.94, 0.149 |
| DeCovarT, \lambda from the calibration patients | 0.55, 0.028 | 3.1 (2.3–4.9) | 0.93, 0.087 | 0.67, 0.037 | 2.5 (1.7–3.8) | 0.94, 0.084 |
| RNA-Sieve | 0.81, 0.054 | 1.9 (0.9–3.4) | 0.95, 0.105 | 0.63, 0.071 | 21.5 (1.8–63.3) | 0.95, 0.528 |
| MEAD | 0.53, 0.259 | 7.2 (3.0–14.5) | 0.93, 0.371 | 0.80, 0.321 | 2.6 (0.9–5.1) | 0.95, 0.426 |
| BayesPrism | 0.07, 0.003 | 57.2 (26.6–113.7) | 0.96, 0.160 | 0.06, 0.004 | 55.0 (32.0–107.0) | 0.95, 0.152 |

Table 14: Coverage and mean width of the 95% intervals on the test
patients, before and after stretching, with the factor learnt on the
calibration patients (median and range over the splits).

Every interval conditions on the reference, so none includes the shift
between patients: the nominal 95% intervals contain 6 to 81% of the true
proportions. One factor per method, learnt on the calibration patients,
brings the mean coverage to 93–96%, with 69 to 100% in a single split.
The stretched intervals of DeCovarT at the calibrated \lambda are the
narrowest at both resolutions.

### Another cohort

The signatures of the 23 patients are applied to bulk samples made of
the cells of six patients of a second cohort, GSE144735
([Table 15](#tbl-r4-external)).

| Method | 8 types, balanced | tumour 0.70 | CD4 T 0.70 | 16 types, balanced | tumour 0.70 | CD4⁺ T 0.70 |
|:---|---:|---:|---:|---:|---:|---:|
| DWLS | 48.9 | 76.7 | **20.3** | 44.7 | 48.5 | 21.5 |
| DeMixSC | 56.6 | 82.2 | 24.4 | 44.5 | 57.0 | **20.1** |
| GLS | 39.8 | 74.5 | 27.3 | **44.0** | 55.2 | 29.7 |
| MEAD | **38.8** | 47.3 | 22.2 | 58.2 | 67.1 | 68.2 |
| Diagonal likelihood | 53.4 | 75.7 | 32.8 | 54.9 | 46.1 | 34.4 |
| DeCovarT | 53.9 | **26.9** | 80.3 | 50.8 | **36.9** | 55.1 |
| ReDeconv | 49.9 | 82.4 | 30.3 | 50.0 | 58.5 | 56.6 |
| WLS | 52.9 | 76.2 | 35.4 | 52.8 | 52.0 | 60.5 |
| RNA-Sieve | 54.4 | 80.9 | 43.6 | 57.4 | 61.5 | 88.3 |
| BayesPrism | 61.2 | 87.9 | 38.7 | 68.9 | 53.8 | 77.8 |
| MuSiC | 65.0 | 89.4 | 39.1 | 82.0 | 61.4 | 73.2 |
| RLM | 99.4 | 101.9 | 51.0 | 64.5 | 69.0 | 67.6 |
| CIBERSORT | 47.9 | 88.4 | 151.0 | 47.0 | 61.5 | 145.7 |
| SCDC | 70.3 | 57.6 | 149.0 | 82.3 | 38.2 | 157.4 |
| DICEPro | 72.6 | 85.1 | 156.8 | 47.6 | 71.7 | 142.9 |
| NNLS | 155.3 | 170.6 | 176.6 | 129.1 | 103.3 | 134.1 |
| `lsei`, DECALS | 139.8 | 163.1 | 245.5 | 113.0 | 104.6 | 154.2 |

Table 15: RMSE × 1,000 on bulk samples of the second cohort, n=1000, 50
per column. Methods ordered by their geometric mean; bold, lowest of the
column.

The lowest error of a column is 0.020 to 0.044, against 0.005 to 0.007
with the exact reference, and no method is the best throughout. DeCovarT
has the lowest error with tumour cells at 0.70. With CD4 T cells at 0.70
it is 12th of the 17 rows with eight types, and fifth with 16.

No single \lambda repairs this. The bulk likelihood selects 0.01 in the
six scenarios. At \lambda=1 the error is lower when CD4 T cells dominate
(0.033 and 0.034) and higher when tumour cells do (0.076 and 0.046).

The intervals of DeCovarT contain 15 to 56% of the true proportions,
those of RNA-Sieve 35 to 61%, of MEAD 51 to 96% and of BayesPrism 2 to
6%. The effective number of cells falls again: its median lies between
16 and 61, for bulk samples of 1,000 cells.

### A reference without the cell sizes

| Scenario (n=1000) | Raw counts | Normalised cells | Normalised, then rescaled |
|:---|---:|---:|---:|
| 8 broad types, balanced | 0.0068 | 0.0912 | 0.0078 |
| 8 broad types, tumour cells at 0.70 | 0.0054 | 0.0651 | 0.0063 |
| 8 broad types, CD4 T cells at 0.70 | 0.0063 | 0.1274 | 0.0066 |
| 16 fine types, balanced | 0.0071 | 0.0449 | 0.0085 |
| 16 fine types, tumour cells at 0.70 | 0.0051 | 0.0449 | 0.0059 |
| 16 fine types, CD4⁺ T cells at 0.70 | 0.0061 | 0.0733 | 0.0070 |

Table 16: RMSE of the proportions of DeCovarT for three versions of the
same reference.

Signatures of cells normalised to one library size multiply the error of
DeCovarT by 6 to 20 ([Table 16](#tbl-r4-size)). The target of the fit
has changed: the estimates are the shares of the RNA, with an RMSE of
0.003 to 0.011 to these shares. With eight balanced types, tumour cells
get 0.29 and CD4 T cells 0.04, instead of 0.125 each.

Multiplying the normalised signatures by the mean library size of each
cell type
([`rescale_single_cell_moments()`](https://bastienchassagnol.github.io/DeCovarT/reference/rescale_single_cell_moments.md))
brings the error back to 1.05 to 1.21 times that of the raw counts. A
small loss remains, because the library size of a cell and its profile
are correlated: the mean of the normalised cells times the mean library
size is not the mean of the raw counts.

### Absent cell types

The boundary test
([inference](https://bastienchassagnol.github.io/DeCovarT/articles/02-2-single-cell-inference.md))
asks whether a cell type of the reference is absent from the bulk
sample. We test CD8 T and NK cells, then also endothelial cells, at the
broad resolution; regulatory T cells, then also conventional dendritic
cells (cDC), at the fine one.

| True proportion     |   8 broad types |   16 fine types |
|:--------------------|----------------:|----------------:|
| 0, one type tested  |  6.8% (4.7–9.6) |  5.2% (3.5–7.9) |
| 0, two types tested | 8.3% (5.9–11.4) | 7.5% (5.3–10.5) |
| 0.5%                |     49% (39–59) |     35% (26–45) |
| 1%                  |     90% (83–94) |     58% (48–67) |
| 2%                  |   100% (96–100) |    99% (95–100) |
| 5%                  |   100% (96–100) |   100% (96–100) |

Table 17: Share of the bulk samples in which the test rejects absence at
the 5% level, with its Wilson score interval; 400 bulk samples at zero,
100 at the other proportions, one type tested.

With one absent type the test keeps its level; with two it rejects
slightly too often ([Table 17](#tbl-r4-absent)). A type at 1%, ten cells
out of 1,000, is detected in 90% of the bulk samples with 8 types and in
58% with 16.

### Scale factors profiled out

The profile likelihood-ratio intervals that estimate both scale factors
are compared with those that receive the true values, on 50 bulk samples
per row (8 broad types, CD4 T cells at 0.70). To add dispersion, a bulk
sample repeats four times the sum of n/4 cells, so that c_i=n and
\phi_i=4n.

| n | \phi_i/n | Width, factors estimated | Width, factors known | Coverage, estimated | Coverage, known |
|---:|---:|---:|---:|---:|---:|
| 250 | 1 | 0.034 | 0.033 | 0.80 | 0.78 |
| 1,000 | 1 | 0.019 | 0.019 | 0.89 | 0.89 |
| 4,000 | 1 | 0.010 | 0.010 | 0.94 | 0.94 |
| 250 | 4 | 0.053 | 0.050 | 0.64 | 0.58 |
| 1,000 | 4 | 0.034 | 0.034 | 0.79 | 0.77 |
| 4,000 | 4 | 0.019 | 0.019 | 0.88 | 0.88 |

Table 18: Mean width and coverage of the 95% intervals of DeCovarT with
estimated and with known scale factors.

Estimating the scale factors widens the intervals by at most 6%, and
knowing them does not raise the coverage ([Table 18](#tbl-r4-scales)).
The width follows the effective number of cells c_i^2/\phi_i, which is
n/4 when \phi_i=4n: the rows of 1,000 and 4,000 cells with added
dispersion repeat those of 250 and 1,000 cells without it.

## Discussion

### Where the covariance helps, and by how much

With an exact reference, three choices separate an RMSE of 0.05 from an
RMSE of 0.006. Weighting the genes by their variance brings a factor of
6.4 over the 18 scenarios, the covariance in the weights 1.08, and a
covariance that follows the composition 1.06. Both gains of the
covariance are small on this atlas. The second is larger in
[R3](https://bastienchassagnol.github.io/DeCovarT/articles/R3-advanced-simulation.md),
where the sister types differ by their covariances alone, and in the
gastruloids of the article at 96 h (RMSE of 0.040 for DeCovarT, 0.120
for WLS and 0.195 for GLS). The covariance costs nothing here: with an
exact reference, DeCovarT has no scenario with a higher error than the
diagonal likelihood at \|z\|\>2.

The balance reverses with new patients. With signatures from 12 patients
and bulk samples from five or six others, the RMSE of DeCovarT is 7.5
times (8 types) and 5.4 times (16 types) that of the exact reference,
and a diagonal covariance (\lambda=1) does as well as the intensity
chosen on the calibration patients. The inverse of a full covariance
gives its largest weights to the combinations of genes with the smallest
variance, and an error of the means along such a combination is
amplified ([Sec. 3.8.1](#sec-r4-swap)).

### What the design favours

- The reference is exact for the methods that pool the cells, and only
  for them. MuSiC and MEAD weight every patient equally. They would gain
  from bulk samples that each come from one patient.
- The genes are chosen on the cells that make the bulk samples, and
  every method receives this panel. On the gastruloid data of the
  article, the error depends on the panel as well as on the method
  (Appendix E of the supplement).
- No gap separates the platforms: the bulk samples keep the 3' bias, the
  capture and the PCR of the single-cell library. The [alignment of the
  platforms](https://bastienchassagnol.github.io/DeCovarT/articles/02-1-single-cell-generative-optimisation.html#sec-alignment)
  has nothing to correct.
- One tissue and one protocol. The ranking of the methods with close
  errors (ReDeconv, GLS, diagonal likelihood, RNA-Sieve) may change in
  another atlas.

### Using DeCovarT on such data

1.  Keep the raw counts in the reference, or rescale normalised
    signatures by the mean library size of each cell type.
2.  With several patients in the reference, choose \lambda on held-out
    patients and not by the likelihood of the bulk samples. On the test
    patients this choice divides the RMSE by 2.3 with eight types and by
    1.4 with 16 ([Table 12](#tbl-r4-nested)).
3.  Read the intervals as conditional on the reference. With new
    patients, stretch them by a factor learnt on held-out patients: 1.9
    to 4.9 here ([Table 14](#tbl-r4-stretch)).
4.  Sum or sequence more than 1,000 cells: at 250 cells the RMSE is 1.19
    to 1.41 times the Cramér–Rao bound, and the 95% intervals contain
    83% of the true proportions ([Sec. 3.3](#sec-r4-bound),
    [Table 11](#tbl-r4-coverage)).

## Caveats

- One mean and one covariance per cell type ignore the variability
  between patients. A between-patient covariance added to
  \boldsymbol\Sigma\_{W,j} is the first extension to test
  ([roadmap](https://bastienchassagnol.github.io/DeCovarT/articles/05-3-extensions-roadmap.html#sec-sim-perspectives)).
- The bulk samples are sums of single-cell counts. A benchmark on bulk
  RNA-seq with a composition measured by flow cytometry would add the
  gap between platforms.
- The omnibus test ranks the genes within one cohort; the split of the
  patients covers this step, the main design does not.
- The log-likelihood is not concave, and each fit starts from one
  composition. On the test patients, three other starts reach a higher
  maximum in 12 of 1,200 fits, and change the RMSE by at most 0.0001.
- The bulk samples resample a finite set of cells. A count simulator
  fitted to the atlas, such as `scDesign2` ([Sun et al.
  2021](#ref-sunScDesign2TransparentSimulator2021)), would draw new
  cells, with a controlled departure from the Gaussian law. We have not
  run this simulation yet.

### See also

- The model and its fit: [generative model and
  optimisation](https://bastienchassagnol.github.io/DeCovarT/articles/02-1-single-cell-generative-optimisation.md)
- Intervals and boundary test:
  [inference](https://bastienchassagnol.github.io/DeCovarT/articles/02-2-single-cell-inference.md)
- Sister types that differ by their covariance: [advanced
  simulation](https://bastienchassagnol.github.io/DeCovarT/articles/R3-advanced-simulation.md)
- Shares of the RNA and proportions of the cells:
  [2.1](https://bastienchassagnol.github.io/DeCovarT/articles/02-1-single-cell-generative-optimisation.html#sec-uncoupling)

### References

Cai, Biao, Emma Jingfei Zhang, Hongyu Li, Chang Su, and Hongyu Zhao.
2024. ‘Statistical Inference of Cell-Type Proportions Estimated from
Bulk Expression Data’. *Journal of the American Statistical Association*
119 (548): 2521–32. <https://doi.org/10.1080/01621459.2024.2382435>.

Chu, Tinyi, Zhong Wang, Dana Pe’er, and Charles G. Danko. 2022. ‘Cell
Type and Gene Expression Deconvolution with BayesPrism Enables Bayesian
Integrative Analysis Across Bulk and Single-Cell RNA Sequencing in
Oncology’. *Nature Cancer* 3 (4): 505–17.
<https://doi.org/10.1038/s43018-022-00356-3>.

Erdmann-Pham, Dan D., Jonathan Fischer, Justin Hong, and Yun S. Song.
2021. ‘Likelihood-Based Deconvolution of Bulk Gene Expression Data Using
Single-Cell References’. *Genome Research* 31 (10): 1794–806.
<https://doi.org/10.1101/gr.272344.120>.

Lee, Hae-Ock, Yong B. Cho, and Woong-Yang Park. 2020. *Single Cell 3’
RNA Sequencing of 23 Korean Colorectal Cancer Patients*. \[Dataset\]
Gene Expression Omnibus, accession GSE132465,
<https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE132465>.
<https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE132465>.

Lee, Hae-Ock, Yourae Hong, Hakki Emre Etlioglu, et al. 2020.
‘Lineage-Dependent Gene Expression Programs Influence the Immune
Landscape of Colorectal Cancer’. *Nature Genetics* 52 (6): 594–603.
<https://doi.org/10.1038/s41588-020-0636-z>.

Sun, Tianyi, Dongyuan Song, Wei Vivian Li, and Jingyi Jessica Li. 2021.
‘scDesign2: A Transparent Simulator That Generates High-Fidelity
Single-Cell Gene Expression Count Data with Gene Correlations Captured’.
*Genome Biology* 22 (1): 163.
<https://doi.org/10.1186/s13059-021-02367-2>.

Wang, Xuran, Jihwan Park, Katalin Susztak, Nancy R. Zhang, and Mingyao
Li. 2019. ‘Bulk Tissue Cell Type Deconvolution with Multi-Subject
Single-Cell Expression Reference’. *Nature Communications* 10.
<https://doi.org/10.1038/s41467-018-08023-x>.

Xie, Dongyue, Lin Gui, and Jingshu Wang. 2026. ‘Statistical Inference
for Cell Type Deconvolution’. *Journal of the Royal Statistical Society
Series B: Statistical Methodology* 88 (4): 1449–68.
<https://doi.org/10.1093/jrsssb/qkag054>.
