# Appendix S7: single-cell scenario with gene networks and technical factors (perspective)

Show the code

``` r

library(DeCovarT)
```

> **Status of this appendix**
>
> This page was the §2.5 simulation scenario until November 2026. Its
> script, outputs and figure books have been removed; the design and the
> numbers of the run of 29 October 2026 are kept below as an archived
> description, and none of its code chunks can be rerun. Three reasons:
>
> - it crossed so many factors (four types in two lineages, gene
>   networks, cell counts drawn from a multinomial law and scored
>   against the realised fractions, free technical scales, cell sizes,
>   platform scale, G=20 or 200) that it could not say what the
>   covariance adds, nor whether the single-cell law reproduces the
>   population experiment;
> - its bulks were mean-information dominated: with 10^3 to 10^5 cells
>   the mean part of the information grows with n_i and the covariance
>   part does not
>   ([2.3](https://bastienchassagnol.github.io/DeCovarT/articles/02-3-population-single-cell-bridge.html#sec-bridge-fisher));
> - the package no longer draws cell counts:
>   [`simulate_bulk_from_cells()`](https://bastienchassagnol.github.io/DeCovarT/reference/simulate_bulk_from_cells.md)
>   now sets m\_{ji}=n_ip\_{ji} by the largest-remainder rule
>   ([`fixed_cell_counts()`](https://bastienchassagnol.github.io/DeCovarT/reference/fixed_cell_counts.md)).
>
> The questions it asked are now split. The advanced simulation
> ([R3-advanced-simulation](https://bastienchassagnol.github.io/DeCovarT/articles/R3-advanced-simulation.md))
> measures, at fixed composition, known scales and a designed covariance
> share of the information, what each estimator gains from the
> covariance; the technical factors become the stress test planned in
> [Sec. 5](#sec-s7-stress), on top of the core.

The bivariate toy uses a population reference: every cell type is one
purified Gaussian profile, and the bulk is their convolution. This
scenario uses a **single-cell** reference: the bulk is the sum of n_i
cells, each drawn from the law of its type, and DeCovarT fits the
single-cell model with its two scales profiled out ([single-cell
model](https://bastienchassagnol.github.io/DeCovarT/articles/02-1-single-cell-generative-optimisation.html#sec-profile-newton)).
The J=4 cell types form two lineages, types 1–2 and types 3–4, so every
type has a close sibling and a distant cousin. The archived run used
seed `20261024`; its script is no longer in the repository.

![Five design factors, composition, sibling overlap, cells per bulk,
cell sizes and number of genes, each with two levels, combine with the
platform scale 1 or 5 into 64 scenarios, each analysed by eight
methods.](figures/tikz/fig-single-cell-design.svg)

Figure 1: Single-cell factorial. Six crossed factors with two levels
each give 64 scenarios: five design factors, crossed with the platform
scale a = 1 or 5, which tests the scale assumption of RNA-Sieve. Every
scenario is analysed by eight methods.

![A tree from the number of genes G (20, 200) to the cells per bulk
(1e3, 1e5), the composition (balanced, unbalanced) and the sibling
overlap (low, high), ending in a 2 by 2 panel with platform scale a = 1
or 5 in rows and equal or 1:1:5:5 cell sizes in
columns.](figures/tikz/fig-single-cell-hierarchy.svg)

Figure 2: Order of the plot books. Pages nest the number of genes, the
number of cells per bulk, the composition and the sibling overlap;
inside each page, a 2-by-2 panel crosses the platform scale (rows) with
the cell sizes (columns). Every cell of the grid is simulated.

## Generative model

The generator is the single-cell model itself ([cell size in the
covariance](https://bastienchassagnol.github.io/DeCovarT/articles/02-1-single-cell-generative-optimisation.html#sec-cell-size-covariance)).
For bulk i,

\boldsymbol m\_{\cdot i}\sim\operatorname{Multinomial}(n_i,\boldsymbol
p), \qquad \boldsymbol T\_{ji}\sim\mathcal
N_G\bigl(m\_{ji}S_j\boldsymbol\theta\_{\cdot j},\\
m\_{ji}S_j^{2}\boldsymbol\Sigma^{\theta}\_j\bigr), \qquad \boldsymbol
y\_{\cdot i}=a\sum_j\boldsymbol T\_{ji}, \tag{1}

where \boldsymbol\theta\_{\cdot j} is the expression profile of a cell
of unit size, S_j the cell size of type j and a the platform scale. The
estimand is the **realised** cell fraction \boldsymbol m\_{\cdot i}/n_i,
not \boldsymbol p
([`simulate_bulk_from_cells()`](https://bastienchassagnol.github.io/DeCovarT/reference/simulate_bulk_from_cells.md)
returns it as `p_realised`).

A cell S_j times larger is S_j times larger in every gene, so the size
multiplies the mean by S_j and the covariance by S_j^{2}
([`rescale_single_cell_moments()`](https://bastienchassagnol.github.io/DeCovarT/reference/rescale_single_cell_moments.md)).
Two consequences:

- the overlap between two types of equal size does not depend on that
  size, so cell size only moves the lineages apart and reweights the
  bulk;
- in transcript units the covariance of a cell is
  S_j\boldsymbol\Sigma^{\theta}\_j, which is the form of the
  `transcript_raw` reference.

DeCovarT is fitted with the `cellular_raw` reference: cell fractions,
known cell sizes and raw covariances.

### Mean signature

One mean signature per gene count G\in\\20,200\\ is built by
`generate_mean_signature_matrix(target_gram = R, nonnegative = TRUE)`
([mean signature
construction](https://bastienchassagnol.github.io/DeCovarT/articles/04-1-synthetic-scenarios.html#sec-lr-block-mu)),
with mean scale 10 and the target Gram

R= \begin{pmatrix} 1 & 0.8 & 0.3 & 0.3\\ 0.8 & 1 & 0.3 & 0.3\\ 0.3 & 0.3
& 1 & 0.8\\ 0.3 & 0.3 & 0.8 & 1 \end{pmatrix}. \tag{2}

The cosine between lineages is 0.3, not 0.1. With non-negative means,
the expression of a gene in the other lineage is then about 13\\ of its
main level; at a cosine of 0.1 it would be about 4\\, close to disjoint
marker blocks, and the scenario would reduce to marker-gene
deconvolution. Every gene is expressed in all four types.

### Lineage networks

Each lineage has one skeleton, shared exactly by its two siblings:

| Type       | Lineage | Skeleton                                           |
|:-----------|:--------|:---------------------------------------------------|
| celltype_1 | 1       | stochastic block model, three blocks of equal size |
| celltype_2 | 1       | the same skeleton as celltype_1                    |
| celltype_3 | 2       | scale-free (Barabási–Albert, `power = 1`)          |
| celltype_4 | 2       | the same skeleton as celltype_3                    |

Table 1: Graph of each cell type.

The blocks are contiguous in gene order (`block_sizes` of
[`generate_random_network_skeleton()`](https://bastienchassagnol.github.io/DeCovarT/reference/generate_random_network_skeleton.md)),
with p\_{\mathrm{within}}=0.25 and p\_{\mathrm{between}}=0.01. Signed
weights are drawn once per lineage by
[`assign_iid_signed_weights()`](https://bastienchassagnol.github.io/DeCovarT/reference/assign_iid_signed_weights.md)
(half inhibitory, magnitude 0.3); each sibling then flips the sign of a
random 5\\ of the edges, so the two siblings differ only by their edge
weights. With independent signs the sibling covariances differ so much
at G=200 that a sibling overlap of 0.08 cannot be reached (at most
0.013; 0.030 with 20\\ flips). Precisions are completed by
[`build_normalised_precision()`](https://bastienchassagnol.github.io/DeCovarT/reference/build_normalised_precision.md)
with a fixed spectral shift of 0.2 ([GGM
networks](https://bastienchassagnol.github.io/DeCovarT/articles/04-4-network-overlap.html#sec-ggm-networks)).

### Sibling overlap

One global covariance scale per gene count and overlap target is chosen
by `scale_covariances_to_overlap(pairs = rbind(c(1, 2), c(3, 4)))`, so
that the **mean overlap of the two sibling pairs** is 0.01 or 0.08 at
the balanced composition. Calibrating on all six pairs would let the
four nearly separated between-lineage pairs dilute the target. The scale
is calibrated once on equal cell sizes and reused for unequal sizes,
since the sibling overlap does not depend on a common size. In the dry
run the realised mean of the two sibling pairs is 0.009 to 0.081. The
two pairs differ (from 0.0005 to 0.149), because the block model and the
scale-free graph give the two lineages different covariances. The
overlaps are identical for equal and unequal sizes, and between-lineage
overlaps stay at or below 0.001 (Monte Carlo estimates, 10^4 draws per
type).

### Factorial design

| Factor | Levels |
|:---|:---|
| Composition \boldsymbol p | balanced (1/4,1/4,1/4,1/4); unbalanced within each lineage (0.4,0.1,0.4,0.1) |
| Sibling overlap | 0.01; 0.08 |
| Cells per bulk n_i | 10^{3}; 10^{5} |
| Cell sizes \boldsymbol S | (1,1,1,1); (1,1,5,5) |
| Genes G | 20; 200 |
| Platform scale a | 1; 5 |
| **Crossed scenarios** | 2^{6}=\mathbf{64} |

Table 2: Single-cell factorial (64 scenarios).

- **Cells per bulk.** With n_i\ge10^{3} the rarest type counts about 100
  cells, so the multinomial draw does not leave a type empty.
- **Genes.** The maximum-likelihood variance scale \hat\phi is biased
  down by about (G-J)/G, that is 0.8 at G=20 and 0.98 at G=200; the REML
  calibration corrects it
  ([REML](https://bastienchassagnol.github.io/DeCovarT/articles/02-2-single-cell-inference.html#sec-sc-reml)).
- **Platform scale.** Rescaling the bulk by a rescales \hat c by a and
  \hat\phi by a^{2}, leaves \hat{\boldsymbol p} unchanged, and shifts
  the profile log-likelihood by -G\log a ([scale
  equivariance](https://bastienchassagnol.github.io/DeCovarT/articles/02-2-single-cell-inference.html#sec-sc-setting)),
  so the estimates of \boldsymbol p should agree between a=1 and a=5,
  which the crossed a=1 half checks numerically. It also tests
  RNA-Sieve, whose mean and variance share one scale.

Scenario identifiers read
`S{row}_{Ba|Un}_{O1|O8}_n{1e3|1e5}_{Se|Sl}_G{20|200}_a{1|5}`, for
example `S1_Ba_O1_n1e3_Se_G20_a1`.

Show the code

``` r

# The design takes about a minute (overlap calibration by Sobol Monte
# Carlo for each gene count and target).
benchmark <- readRDS("output/fig06/fig06_benchmark.rds")
benchmark$config |>
  dplyr::select(
    ID, proportions, overlap_target, sibling_overlap, n_cells,
    cell_size_label, n_genes, platform_scale
  )
```

## Inference

Every method is scored on the same simulated bulks, with all genes (no
feature selection).

| Method | Function or code | Input | Intervals |
|:---|:---|:---|:---|
| `lsei` | [`deconvolute_ratios_deconrnaseq()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_ratios_Marquardt_Levenberg.md) | true means | none |
| NNLS | [`deconvolute_ratios_nnls()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_ratios_Marquardt_Levenberg.md) | true means | none |
| RLM | [`deconvolute_ratios_rlm()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_ratios_Marquardt_Levenberg.md) | true means | none |
| CIBERSORT | [`deconvolute_ratios_cibersort()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_ratios_Marquardt_Levenberg.md) | true means | none |
| Newton–Raphson | `deconvolute_single_cell(optimiser = "newton")` | true moments, known sizes | Wald, ILR, ILR-REML, profile, profile-REML, oracle |
| L-BFGS-B | `deconvolute_single_cell(optimiser = "lbfgsb")` | true moments, known sizes | Wald, ILR, ILR-REML |
| Firth | [`fit_firth_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/fit_firth_single_cell.md) | true moments, known sizes | Wald, Wald-REML, ILR, ILR-REML |
| MEAD | [`MEAD::MEAD()`](https://rdrr.io/pkg/MEAD/man/MEAD.html) (GitHub, commit `d66fa10`) | reference panel, cohort of N bulks | native sandwich interval |
| RNA-Sieve | `rnasieve` 0.1.4 (Python) | reference panel, cohort of N bulks | released, Fisher and Godambe |
| ReDeconv | `redeconv` 1.2.1 (Python) | true means and standard deviations | none |

Table 3: Methods of the single-cell benchmark.

- **`lsei` and NNLS.** The scale c=a\\n_i of a single-cell bulk is
  unknown, so `lsei`, which fixes it at one, is misspecified here. NNLS
  followed by renormalisation is the same least squares with a free
  scale (\boldsymbol\beta=c\boldsymbol p); it is also the starting point
  of DeCovarT and RNA-Sieve. RLM is the robust linear model of Monaco et
  al., renormalised.
- **DeCovarT.** Newton–Raphson and L-BFGS-B maximise the same profile
  log-likelihood; L-BFGS-B works in closure coordinates \boldsymbol
  p=\boldsymbol w/\mathbf1^{\top}\boldsymbol w, \boldsymbol w\ge0
  ([L-BFGS-B](https://bastienchassagnol.github.io/DeCovarT/articles/02-1-single-cell-generative-optimisation.html#sec-profile-lbfgsb)).
  Bootstraps refit with the optimiser of the estimate. A boundary
  estimate (one, two or up to J-1 zero proportions: a face, an edge or a
  vertex) has no Wald or ILR interval, for the fractions or the scales,
  so their coverage for L-BFGS-B is over interior estimates;
  `n_boundary` gives the count. Profile intervals refit from the bulk
  and are reported under Newton–Raphson only.
- **Second-generation methods** run from their authors’ code through
  [`run_competitor_batch()`](https://bastienchassagnol.github.io/DeCovarT/reference/run_competitor_batch.md),
  with gene selection and preprocessing filters off and the other
  defaults kept; the Python methods run in the `uv` project of
  `inst/python/` and exchange CSV files with R. MEAD and RNA-Sieve read
  a reference panel of R individuals and 20 cells per type and
  individual, drawn by
  [`simulate_reference_replicates()`](https://bastienchassagnol.github.io/DeCovarT/reference/simulate_reference_replicates.md)
  with its own seed, independent of the bulks.
  - MEAD rescales every reference cell to a unit total, so its
    proportions are transcript fractions q_j=p_jS_j/\sum_kp_kS_k; with
    \boldsymbol S=(1,1,5,5) they differ from the cell fractions. Its
    intervals are scored against both.
  - RNA-Sieve’s released interval code returns \[0,1\] when its averaged
    Hessian is ill-conditioned (version 0.1.4, `stats.py`, lines 224 and
    234). The runner also returns the two intervals of the paper,
    recomputed on all genes: Fisher, \boldsymbol B^{-1}/G, and Godambe,
    \boldsymbol H^{-1}\boldsymbol B\boldsymbol H^{-\top}/G, with
    \alpha_K=1-\sum\_{k\<K}\alpha_k. In the dry run (N=5), averaged over
    the 132 scenario and cell-type pairs, the released interval has mean
    width 0.91 (coverage 1), the Godambe interval 0.36 (coverage 0.97)
    and the Fisher interval 0.002 (coverage 0.02). The per-gene scores
    vary far more than the Hessian predicts, since RNA-Sieve’s model is
    not the generator here, so only the sandwich is calibrated.
  - DECALS has no public implementation and is not run.

### Interval constructions

The menu is that of the [single-cell inference
article](https://bastienchassagnol.github.io/DeCovarT/articles/02-2-single-cell-inference.html#sec-sc-intervals):

| Interval | Construction |
|:---|:---|
| `wald` | delta method on \boldsymbol p from the Schur-complement information |
| `ilr` | Wald in ILR coordinates mapped back to the simplex |
| `profile` | likelihood-ratio inversion with c and \phi profiled out |
| `*_reml` | REML calibration with \nu=G-J: Student quantiles and \hat\phi rescaled by G/\nu |
| `oracle` | \hat p_j plus or minus the Wald half-width at the true composition |

Table 4: Single-cell interval menu.

Wald and ILR intervals also cover the two scales, c=a\\n_i and
\phi=a^{2}n_i (rows `mean_scale` and `variance_scale` of the interval
table), and the platform scale a=\phi/c and the cell count n=c^{2}/\phi
(rows `platform_scale_a` and `cell_count_n`), against their true values.
The intervals of a and n are formed on the log scale, so both bounds are
positive; \hat n is a number of cells here only because a is known to
the generator. Coverage is reported with a Wilson Monte Carlo interval
([Morris et al. 2019](#ref-morrisUsingSimulationStudies2019)).

### Run size

| Constant | Meaning | Value |
|----|----|----|
| `N_REPLICATES` | Monte Carlo bulks per scenario, N | 200 |
| `N_REFERENCE` | individuals of the reference panel, R (MEAD and RNA-Sieve) | 200 |
| `CORES` | workers for the N bulks of a scenario; the three figure scripts run at the same time | a third of half the cores (14 of 88) |
| `POSTPROCESS_ONLY` | `TRUE` redraws the figures from the saved benchmark | `FALSE` |

Table 5: Run-size constants of the archived four-type run.

The parametric bootstrap is not run: the moments of a scenario are
fixed, so coverage is measured over its N bulks. Parallel workers load
the **installed** DeCovarT, so run `devtools::install()` before a
parallel run.

Show the code

``` r

benchmark <- readRDS("output/fig06/fig06_benchmark.rds")
# Coverage of the composition and of the two scales.
dplyr::select(
  benchmark$intervals,
  ID, algorithm, ci_method, parameter, coverage, coverage_lower,
  coverage_upper, mean_width
)
```

## Results

### Results description

The run saved its settings, design, true moments and metric tables in
`output/fig06/fig06_benchmark.rds`, and the data of each figure in
`output/fig06/fig06_plot_data.rds`. Both have been removed with the
script; the chunk below documents how they were read.

Show the code

``` r

source("scripts/visualisation/load_visualisation.R")
plot_data <- readRDS("output/fig06/fig06_plot_data.rds")
names(plot_data)
render_figure_from_data("ci_width_forest", plot_data, "output/fig06")
```

The books follow those of the [bivariate
toy](https://bastienchassagnol.github.io/DeCovarT/articles/R2-bivariate-population.html#sec-bivariate-viz),
with these changes:

- five density books describe the reference instead of the two-gene
  densities: the signature heatmap (`mean_signature.pdf`), the graph
  skeletons (`network_topologies.pdf`), the scenario descriptors
  (`scenario_metrics.pdf`, and as numbers in
  `scenario_metrics_table.pdf`), the principal components and the
  supervised `MclustDR` plane of the purified profiles
  (`latent_projections.pdf`), and the pairwise distances between the
  purified laws (`pairwise_network_aware_distances.pdf`);
- pages follow [Fig. 2](#fig-single-cell-hierarchy): G, then n_i, the
  composition and the sibling overlap; each page is a 2\times2 panel
  with the platform scale in rows and the cell sizes in columns;
- log-likelihood surfaces are drawn on the two **within-lineage**
  balances, 1\mid2 and 3\mid4, with the between-lineage balance held at
  its true value, each panel zoomed on its own peak;
- CIBERSORT is left out of the RMSE and Aitchison heatmaps and of the
  RMSE dot book, where its large error squeezed the shared colour scale;
- the scenario descriptors add n_i, G and the cell-size ratio;
- the forests add the REML-calibrated ILR and profile intervals, and
  `performance_visualisations/ci_width_forest_nuisance.pdf` gives the
  intervals of c, \phi, a and n on \log\_{10} axes;
- `performance_visualisations/nuisance_scale_ratio.pdf` shows \hat c/c
  and \hat\phi/\phi against the number of genes and of cells, with the
  REML-rescaled \hat\phi\\G/(G-J).

The numbers below come from the run of 29 October 2026 (commit
`f92538c`, N=200 bulks per scenario), before the RNA-Sieve fix described
in the discussion. Errors are medians over bulks of the per-bulk RMSE of
\hat{\boldsymbol p}; coverages are averaged over scenarios and cell
types.

| Method         | G=20, n_i=10^3 | G=20, n_i=10^5 | G=200, n_i=10^3 | G=200, n_i=10^5 |
|----------------|---------------:|---------------:|----------------:|----------------:|
| Newton–Raphson |         0.0093 |        0.00093 |          0.0136 |         0.00138 |
| L-BFGS-B       |         0.0093 |        0.00093 |          0.0136 |         0.00138 |
| Firth          |         0.0092 |        0.00093 |          0.0134 |         0.00138 |
| NNLS           |         0.0099 |        0.00097 |          0.0145 |         0.00146 |
| RLM            |         0.0102 |        0.00103 |          0.0147 |         0.00151 |
| ReDeconv       |         0.0098 |        0.00097 |          0.0144 |         0.00145 |
| RNA-Sieve      |         0.0105 |         0.0025 |          0.0149 |          0.0048 |
| MEAD           |          0.090 |          0.088 |           0.156 |           0.156 |
| CIBERSORT      |           0.27 |           0.27 |            0.26 |            0.25 |
| `lsei`         |           0.39 |           0.37 |            0.39 |            0.37 |

Table 6: Median per-bulk RMSE of the composition.

- The three DeCovarT fits agree to three digits and are the most
  accurate, 6% below NNLS. Their error falls tenfold from 10^3 to 10^5
  cells, the 1/\sqrt{n_i} rate. At a fixed sibling overlap, G=200 genes
  give a larger error than G=20, because the covariance scale that
  reaches the same overlap is larger with more genes. `lsei` fixes the
  bulk scale at 1 and CIBERSORT clips its coefficients, so both are far
  off; MEAD estimates transcript fractions, which differ from the cell
  fractions when sizes are (1,1,5,5). No DeCovarT fit failed; RLM and
  CIBERSORT failed on 0.27% and 0.16% of the bulks.
- At G=20 the Wald, ILR and profile intervals of Newton–Raphson cover
  0.90 to 0.92; with the REML calibration they cover 0.95, at a width of
  0.017 instead of 0.014. At G=200 every construction covers 0.945 to
  0.952 and the calibration hardly matters. L-BFGS-B and Firth match
  Newton–Raphson. RNA-Sieve’s Fisher interval covers 0.20 (width
  0.0017), its Godambe interval 0.997 to 1 (width 0.31) and the released
  one is \[0,1\]. MEAD covers 0.46 (G=20) and 0.71 (G=200) of the cell
  fractions, 0.74 and 0.85 of the transcript fractions.

### Discussion and interpretation of relative deconvolution performance

- With 20 or 200 genes the mean part of the Fisher information
  dominates, so the covariance-aware fits beat NNLS by a few per cent
  only (the bivariate toy,
  [R1-bivariate-single-cell](https://bastienchassagnol.github.io/DeCovarT/articles/R1-bivariate-single-cell.md),
  isolates the regime where the covariance part matters). The value of
  the likelihood here is the interval: a variance scale estimated from
  G=20 genes is biased by (G-J)/G=0.8, and only the REML-calibrated
  intervals reach nominal coverage
  ([REML](https://bastienchassagnol.github.io/DeCovarT/articles/02-2-single-cell-inference.html#sec-sc-reml)).
- Newton–Raphson, L-BFGS-B and Firth reach the same interior maximum, so
  the choice of optimiser does not matter here: the profile
  log-likelihood is close to quadratic with 10^3 cells or more.
- `lsei` is wrong by construction when the bulk scale c=a\\n_i is not 1;
  NNLS, with a free scale, is the fair mean-only baseline. MEAD is not
  wrong but answers another question (transcript fractions).
- RNA-Sieve must be rerun. The released `_minimize_alpha` passes its
  simplex constraints to `cp.Minimize()`; under the pinned cvxpy 1.6
  this raises an error that the package catches, so the proportions
  never leave their starting values. The RNA-Sieve rows above therefore
  score its start, not its estimate. The runner now installs the
  corrected update (`inst/python/run_rnasieve.py`); its rows will change
  once the competitor stage is rerun.

## Caveats

- **Gaussian cells.** A sum of Gaussian cells is exactly Gaussian at any
  n_i, so the central-limit argument behind the bulk model is not itself
  tested; a count layer would be needed for that.
- **Negative values.** Between 21\\ and 29\\ of the simulated
  single-cell values are negative. The reference panels of MEAD and
  RNA-Sieve receive them as such.
- **Per-cell overlap and bulk precision.** The sibling overlap describes
  the reference; the precision of a bulk also grows with n_i, which the
  expected Wald standard error reported with each scenario captures.

## Technical stress test on top of the advanced simulation (perspective)

Not run. The stress test reuses the design of the advanced simulation
([R3-advanced-simulation](https://bastienchassagnol.github.io/DeCovarT/articles/R3-advanced-simulation.md)):
its genes, types, mean profiles, compositions and covariances, bulks at
fixed composition, and common random numbers between arms. It switches
the technical factors back on one at a time, so that each loss can be
read against the core.

| Factor | Core | Stress levels |
|----|----|----|
| Cells per bulk n_i | one anchor value | 10^2, 10^3, 10^4 |
| Variance scale \phi_i | a_i^2n_i, known | extra overdispersion of the within-cell layer: 1\times, 2\times, 5\times |
| Scales c_i, \phi_i | known plug-ins | estimated with \boldsymbol p (profile likelihood) |
| Cell sizes S_j | 1 | (1,1,5), transcript against cell fractions |
| Platform scale a_i | 1 | 1 and 5 (equivariance check) |
| Diagonal bulk residual \boldsymbol D_i | \boldsymbol 0 | one non-zero level (TODO) |

Table 7: Technical factors of the stress test, varied one at a time.

Three points from the theory decide what to look for
([2.3](https://bastienchassagnol.github.io/DeCovarT/articles/02-3-population-single-cell-bridge.html#sec-bridge-fisher)).

- The mean part of the information grows as n_i and the covariance part
  does not, so the covariance share falls as 1/n_i at fixed per-cell
  covariances. The stress test reports the share reached at each n_i
  next to the error.
- If \phi_i multiplies the whole covariance at a fixed c_i, the mean
  information falls as 1/\phi_i and the covariance information does not
  move. With a second layer (\boldsymbol D_i, or a between-replicate
  layer) the cancellation is lost, and no direction of change can be
  stated in advance.
- When the scales are estimated, the information left for \boldsymbol p
  is the Schur complement I\_{pp}-I\_{p\eta}I\_{\eta\eta}^{-1}I\_{\eta
  p}
  ([inference](https://bastienchassagnol.github.io/DeCovarT/articles/02-2-single-cell-inference.html#sec-sc-information)),
  with \eta=(c,\phi). The stress test reports the efficient information
  (`expected_fisher_single_cell(nuisance = "free")`) beside the
  fixed-scale one, and the interval coverage after the REML calibration.

Cell counts are not drawn: a multinomial count adds a variability of the
composition that the estimand does not carry. A stress level on counts,
if wanted, would draw \boldsymbol m_i as a separate, labelled factor and
score against both \boldsymbol p and \boldsymbol m_i/n_i.

The other extensions planned in the reply to the reviewer are placed
elsewhere: the between-replicate layer \boldsymbol\Sigma\_{B,j} in the
hierarchical bridge
([S9](https://bastienchassagnol.github.io/DeCovarT/articles/S9-hierarchical-bridge-scenario.md));
a gene-wise platform bias, a count layer and semi-synthetic pseudo-bulks
with disjoint donors in the misspecification appendix
([S5](https://bastienchassagnol.github.io/DeCovarT/articles/S5-misspecification.html#sec-s5-fixed-profiles));
and the construction that moves only the covariance part of the
information in
[4.3](https://bastienchassagnol.github.io/DeCovarT/articles/04-3-covariance-structures.html#sec-cs-fcov).

### See also

- [Advanced simulation
  experiment](https://bastienchassagnol.github.io/DeCovarT/articles/R3-advanced-simulation.md)
- [Bivariate toy on the single-cell
  model](https://bastienchassagnol.github.io/DeCovarT/articles/R1-bivariate-single-cell.md)
- Single-cell model and its fit: [generative model and
  optimisation](https://bastienchassagnol.github.io/DeCovarT/articles/02-1-single-cell-generative-optimisation.md)
- Single-cell intervals and tests:
  [inference](https://bastienchassagnol.github.io/DeCovarT/articles/02-2-single-cell-inference.md)
- Moment generator: [How to build synthetic
  scenarios](https://bastienchassagnol.github.io/DeCovarT/articles/04-1-synthetic-scenarios.md)

### References

Morris, Tim P., Ian R. White, and Michael J. Crowther. 2019. ‘Using
Simulation Studies to Evaluate Statistical Methods’. *Statistics in
Medicine* 38 (11): 2074–102. <https://doi.org/10.1002/sim.8086>.
