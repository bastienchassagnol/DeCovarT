# R3-advanced-simulation

Show the code

``` r

library(DeCovarT)
```

Under the single-cell law the information in the means grows with the
number of cells n and the information in the covariances does not
([2.3](https://bastienchassagnol.github.io/DeCovarT/articles/02-3-population-single-cell-bridge.html#sec-bridge-fisher)).
A covariance-aware fit can therefore gain over least squares only along
the contrasts where the covariance still carries a large share of the
information at the n of the bulk. This experiment builds such a contrast
on purpose, next to one where the means dominate and one the covariance
does not touch, and fits the same bulks with a ladder of estimators that
use more and more of the covariance:

| Estimator | Covariance used |
|----|----|
| `lsei` (least squares on the simplex) | none |
| WLS | the variances of single genes, frozen |
| GLS | the full bulk covariance, frozen |
| DeCovarT | the full covariance and its derivative in \boldsymbol p, through the likelihood |

The question is the size of each step of the ladder, globally and per
contrast, against the Cramér–Rao prediction. The competitors are a side
panel. Construction, benchmark, intervals, design figures and the
numbers quoted below live in `scripts/C_advanced_simulation.R` (seed
`20261208`).

> **Status**
>
> Version 4 of the design, which replaces the G=20, J=3 core with two
> laws, flat modes and random orientations (version 3, run on 1 December
> 2026; its benchmark is kept as `output/old_fig07_benchmark.rds`,
> tracked with DVC). The population law is no longer fitted here; it
> stays in the bivariate figures. Full run: 8 to 10 December 2026,
> commit `f500920`, 38 workers; 10.4 h for the 144 × 1000 fits, 20.1 h
> for the contrast intervals and the bootstrap, 1.7 h for the
> competitors. Every number below comes from
> `logs/fig07_summary_numbers_2026-12-08.log`.

## Generative model

Bulk i sums n_i=n cells, a share p^\star_j of type j, each drawn from
\mathcal N_G(\tilde{\boldsymbol\mu}\_{\cdot j}+c\mathbf
1,\boldsymbol\Sigma\_{W,j}). With m_j=np^\star_j cells of each type,

\boldsymbol y\_{\cdot i}\sim\mathcal
N_G\bigl(n(\tilde{\boldsymbol\mu}\boldsymbol p^\star+c\mathbf 1),\\
n\\\boldsymbol S_W(\boldsymbol p^\star)\bigr), \qquad \boldsymbol
S_W(\boldsymbol p)=\sum_j p_j\boldsymbol\Sigma\_{W,j}. \tag{1}

The technical factors of
[notation](https://bastienchassagnol.github.io/DeCovarT/articles/notation.md)
are all one, so the mean scale and the variance scale are c_i=\phi_i=n.
The four types form two pairs, \\1,2\\ and \\3,4\\, and the tangent
basis is made of the three A contrast of the isometric log-ratio
geometry built from a sequential binary partition of the cell types: the
balance of {1, 2 \| 3, 4} is (1, 1, -1, -1)/2. A full set of balances is
an orthonormal basis of the contrasts (columns sum to zero).balances
\boldsymbol b_1=(1,-1,0,0)/\sqrt2, \boldsymbol b_2=(0,0,1,-1)/\sqrt2 and
\boldsymbol b_3=(1,1,-1,-1)/2: the contrast within the first pair,
within the second pair, and between the parents. The construction is in
[4.3](https://bastienchassagnol.github.io/DeCovarT/articles/04-3-covariance-structures.html#sec-cs-hierarchical)
([`hierarchical_eev_design()`](https://bastienchassagnol.github.io/DeCovarT/reference/hierarchical_eev_design.md));
in short:

- **Covariances.** Two
  A symmetric matrix H with H H = I. Here it is a permutation that pairs
  the genes without fixed point. Its eigenvalues are +1 and -1, each G/2
  times, so the covariances I + delta H and I - delta H share one
  spectrum; its zero trace leaves the bulk covariance at the barycentre
  unchanged; and tr(H H) = G sets the covariance information to G
  delta^2.involutions
  of the genes, \mathbf H_1 and \mathbf H_2, give
  \boldsymbol\Sigma\_{W,1\|2}=\kappa\boldsymbol S_0^{1/2}(\mathbf
  I\pm\delta\mathbf H_1)\boldsymbol S_0^{1/2} and
  \boldsymbol\Sigma\_{W,3\|4}=\kappa\boldsymbol S_0^{1/2}(\mathbf
  I\pm\delta\mathbf H_2)\boldsymbol S_0^{1/2}, with \delta=0.85 and
  \kappa=1. The four matrices share one spectrum (EEV). The base
  variance \boldsymbol S_0 is diagonal, constant on the
  A set of genes that two commuting involutions permute among
  themselves, here {2m - 1, 2m, 2m - 1 + G/2, 2m + G/2}. A diagonal
  variance that is constant on every orbit commutes with both
  involutions, so it can make the genes heteroscedastic without changing
  the spectra of the covariance family.orbits
  of the two involutions and log-spaced on \[1,10\], so the genes are
  heteroscedastic. The covariance information is G\delta^2 along
  \boldsymbol b_1 and \boldsymbol b_2 and zero along \boldsymbol b_3.
- **Means.** The two child profiles of a pair differ by \boldsymbol d_q,
  scaled so that at n_0=1000 cells and \boldsymbol p_0=\mathbf 1/4 the
  The covariance share of the information along one contrast d: f_cov(d)
  = d’ I_cov d / d’ I d, a Rayleigh quotient of the tangent information.
  It answers how much of what is known about this contrast comes from
  the covariance. Unlike the ratio of traces, it does not depend on the
  choice of basis away from the barycentre.covariance share
  is f\_{\mathrm{cov}}(\boldsymbol b_1)=0.65 and
  f\_{\mathrm{cov}}(\boldsymbol b_2)=0.15. The parent profiles set the
  Pearson correlation \varrho of the two children of a pair.
- **Positivity.** One constant c (21.1 to 21.7 over the scenarios) is
  added to every mean, so that a cell is negative with probability below
  10^{-6} over a 500-cell reference panel. It changes neither the
  covariances, nor the information, nor \varrho; no value is rounded,
  truncated or clipped.
- **Matched EEE.** Every type gets the covariance \boldsymbol
  S_W^{\mathrm{EEV}}(\boldsymbol p^\star). The bulks are identical to
  those of EEV (same draws, same law at the truth), the covariance
  information is zero, and the full likelihood equals GLS at \boldsymbol
  p^\star wherever the solution is interior.

The parent balance decouples from the two child balances at every
composition, so \varrho does not move the Cramér–Rao bounds of p_1-p_2
and p_3-p_4, nor the estimators that solve a linear or likelihood
equation in the interior (ledger V55e). It moves the parent contrast and
the methods that clip or regularise.

![Two rows, one per child correlation. Each row has a dendrogram joining
CT1 with CT2 and CT3 with CT4 near zero height and the two pairs at
height about two, and a four-by-four heatmap whose lower triangle shows
Pearson correlations of 0.99 or 0.90 within pairs and about minus 0.95
to minus 0.99 between pairs, and whose upper triangle shows uncentred
cosines all between 0.997 and
1.](figures/C_advanced_simulation/C_advanced_simulation_a_mean_hierarchy.svg)

Figure 1: Mean hierarchy, G=80, EEV. Left: average-linkage dendrogram of
the four mean profiles on 1-Pearson correlation; right: Pearson
correlation (lower triangle) and uncentred cosine (upper triangle). Top:
\varrho=0.99; bottom: \varrho=0.90.

![Six three-by-three heatmaps. At the barycentre the matrices are
diagonal: Mahalanobis term 31.1, 328 and 113,783, covariance-derivative
term 57.8, 57.8 and 0. At the unbalanced composition the first two
balances are coupled and the third stays
separate.](figures/C_advanced_simulation/C_advanced_simulation_b_information_blocks.svg)

Figure 2: Tangent information on the balances at n=1000, G=80, EEV,
\varrho=0.99: Mahalanobis term, covariance-derivative term and total.
Top: \boldsymbol p^\star=\mathbf 1/4; bottom: \boldsymbol
p^\star=(0.55,0.05,0.30,0.10). Colour: sign times \log\_{10}(1+\|I\|);
entries below 10^{-6} are printed as 0.

![Top: two falling sigmoid curves of the covariance share against n on a
log scale, the CT1 minus CT2 curve above the CT3 minus CT4 curve.
Bottom: widths falling with n on log-log axes, lower for larger
G.](figures/C_advanced_simulation/C_advanced_simulation_c_share_and_width.svg)

Figure 3: Covariance share of the information along \boldsymbol b_1 and
\boldsymbol b_2 (top, G=80) and 95% Cramér–Rao width of p_1-p_2 and
p_3-p_4 (bottom, line type: G), as functions of n, at the barycentre and
at the most unbalanced composition; EEV, \varrho=0.99. Dashed verticals:
the simulated n.

## Factorial design

| Factor | Levels |
|----|----|
| Composition \boldsymbol p^\star | C1 (.25,.25,.25,.25), C2 (.35,.15,.30,.20), C3 (.45,.10,.35,.10), C4 (.55,.05,.30,.10) |
| Covariance family | EEV, matched EEE |
| Genes G | 40, 80, 160 |
| Cells per bulk n | 250, 1000, 4000 |
| Child correlation \varrho | 0.99, 0.90 |

Table 1: Factors of the advanced simulation: 144 scenarios of N=1000
bulks.

The normalised entropies of C1 to C4 are 1, 0.96, 0.86 and 0.77; the
condition numbers of \boldsymbol S_W(\boldsymbol p^\star) in the metric
of \boldsymbol S_0 are 1, 1.68, 3.08 and 3.94 (10 to 39.4 in raw units,
the base variance spanning a factor ten). The covariance share and the
Cramér–Rao widths depend on G only through the widths, which shrink as
1/\sqrt G at a fixed share
([4.3](https://bastienchassagnol.github.io/DeCovarT/articles/04-3-covariance-structures.html#tbl-cs-hier)).
The bulks use common random numbers: one set of standard-normal draws
per (G,\boldsymbol p^\star), reused across n, family and \varrho. Paired
differences between methods, families or values of \varrho are therefore
free of the between-bulk noise.

**Pre-specified criteria (CP0), checked on the 144 scenarios before any
fit.** f\_{\mathrm{cov}}(\boldsymbol b_1)\in\[0.6,0.75\] and
f\_{\mathrm{cov}}(\boldsymbol b_2)\in\[0.1,0.2\] at n_0 and \boldsymbol
p_0; f\_{\mathrm{cov}}(\boldsymbol b_3)=0; condition number of each
\boldsymbol\Sigma\_{W,j} below 15 and of \boldsymbol S_W(\boldsymbol
p^\star) below 5, both in the metric of \boldsymbol S_0 (raw values 123
and 39.4: the heteroscedastic base alone contributes a factor ten);
positivity margin at least zero;
[`fisher_split()`](https://bastienchassagnol.github.io/DeCovarT/reference/fisher_split.md)
equal to the closed form of
[4.3](https://bastienchassagnol.github.io/DeCovarT/articles/04-3-covariance-structures.html#eq-cs-hier-info)
to 10^{-10}; the target \varrho reached to 10^{-10}. All passed
(`logs/fig07_design_2026-12-08.log`).

## Methods

Every method is fitted on the same N=1000 bulks of every scenario.

**Ladder**, on the bulk per cell \tilde{\boldsymbol y}\_{\cdot
i}=\boldsymbol y\_{\cdot i}/n with the true moments:

- Barycentre: the constant \mathbf 1/4, a negative control.
- OLS + renormalisation: unconstrained least squares, negative
  coefficients set to zero, then divided by their sum
  ([`deconvolute_ratios_ols()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_ratios_Marquardt_Levenberg.md));
  the usual naive practice.
- `lsei`: least squares on the simplex
  ([`deconvolute_ratios_deconrnaseq()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_ratios_Marquardt_Levenberg.md)).
- WLS and GLS
  ([`deconvolute_ratios_wls()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_ratios_gls.md),
  [`deconvolute_ratios_gls()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_ratios_gls.md)):
  least squares on the simplex weighted by the diagonal, or by the
  whole, of \boldsymbol S_W frozen at the true composition (oracle) or
  at the `lsei` estimate (feasible).
- Diagonal likelihood: the single-cell likelihood with every
  \boldsymbol\Sigma\_{W,j} replaced by its diagonal. Here the diagonal
  of \boldsymbol S_W(\boldsymbol p) is \kappa\boldsymbol S_0 at every
  \boldsymbol p, so this fit carries no covariance information and
  coincides with WLS in the interior.
- DeCovarT: the single-cell likelihood on the raw bulk with known scales
  c=\phi=n
  (`deconvolute_single_cell(mean_scale = n, variance_scale = n, optimiser = "lbfgsb")`),
  L-BFGS-B, `itmax = 1000`, `epsilon = 1e-14`. Fitting \boldsymbol y at
  (c,\phi)=(n,n) or \tilde{\boldsymbol y} at (1,1/n) gives
  log-likelihoods that differ by the constant G\log n, hence the same
  estimate and the same likelihood-ratio intervals (ledger V55i).

**Competitors**, aligned with the reproducibility pipeline: NNLS, RLM
(Huber M-estimation, negative coefficients set to zero and the rest
rescaled), CIBERSORT (standardised ν-SVR), DECALS, DWLS and DeMixSC
(wNNLS) and ReDeconv on \tilde{\boldsymbol y} and the true moments; SCDC
and RNA-Sieve on the raw bulk and a reference panel of 500 cells per
type whose sample mean and covariance equal the truth exactly. Remaining
error is then the method’s own, not that of a finite reference. Not run:
MuSiC and MEAD, which weight the genes by their variance between donors
and need several of them (they are run on real donors in
[R4](https://bastienchassagnol.github.io/DeCovarT/articles/R4-simbu-pseudobulk.md));
BayesPrism (about 36 s per bulk, and its low error in round 3 came from
a prior centred on the truth); DeMixSC in its aligned mode (it needs
pseudo-bulks from other conditions); and the population-law solvers.

**Intervals of DeCovarT.** Wald (observed information at the estimate,
delta method), likelihood-ratio inversion
([`confint_profile_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/confint_profile_single_cell.md)),
oracle (the estimate plus or minus the Cramér–Rao half-width, from the
expected information at the true composition, see below) on every bulk,
and a percentile parametric bootstrap
(`bootstrap_single_cell(optimiser = "lbfgsb")`, B=999) on the first 200
bulks of every scenario, so that the coverage of the bootstrap has a
Monte Carlo standard error of about 1.5 points. Wald intervals exist
only away from the faces of the simplex. The intervals cover the four
proportions and the three contrasts p_1-p_2, p_3-p_4 and
(p_1+p_2-p_3-p_4)/2.

The oracle interval is \hat{\boldsymbol p}\pm z\_{0.975}\\\mathrm{se},
with covariance \mathbf V(\mathbf V^{\top}\mathcal I(\boldsymbol
p^\star)\mathbf V)^{-1}\mathbf V^{\top}. Here \mathcal I is the expected
information returned by
[`expected_fisher_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/expected_fisher_single_cell.md)
with n\_{\text{cells}}=c^2/\varphi and \mathbf V is the Helmert basis.
We use the expected information because the observed information at the
truth was not positive definite on most bulks, which left the oracle
interval undefined. For contrasts the half-width is the Cramér–Rao one.
The same oracle serves the bivariate figure (`R/04_00_likelihoods.R`,
which calls the function defined in `R/03_06_fisher_information.R`).

**Metrics.** Root mean squared error over the bulks of a scenario, per
contrast and over the four proportions; Monte Carlo standard errors by
the delta method; paired differences to oracle GLS, with the standard
error of the paired difference.

### Smoke run (CP1)

Ten bulks per scenario, bootstrap B=19 on two bulks:

- At `epsilon = 1e-6` (the relative-reduction test of L-BFGS-B at
  4.5\times10^{9} machine epsilons), DeCovarT stopped up to 0.09 from
  the GLS solution on interior matched-EEE bulks. At `1e-14` the largest
  gap is 3.9\times10^{-6} and the log-likelihoods differ by at most
  1.8\times10^{-10} nats (558 bulks); the gap left lies along flat
  directions. The agreement criterion was relaxed from 10^{-6} to
  10^{-4} for this reason.
- With the spherical base (\boldsymbol S_0=\mathbf I, every type
  \kappa\mathbf I) DeCovarT and GLS agree to 4.7\times10^{-11}.
- Raising `itmax` to 5000 and lowering `epsilon` to 10^{-15} moves the
  estimates by at most 3\times10^{-8} at G=160.
- No negative value in any bulk or reference panel; every competitor
  accepts non-integer input.
- Between \varrho=0.99 and 0.90, the interior estimates of p_1-p_2 and
  p_3-p_4 change by at most 2\times10^{-13} for `lsei`, WLS and GLS and
  7\times10^{-6} for DeCovarT, as predicted.
- RLM, as packaged, stops on a negative coefficient (362 of 1440 bulks);
  the clipped version above has no failure. CIBERSORT without its
  standardisation set CT1 to 0 on every bulk; the package now
  standardises. With the standardisation, the released CIBERSORT core
  still returns (0,0,0.5,0.5) on the noise-free bulk at \boldsymbol p_0:
  the parents cancel in the centred mixture, the bulk barely varies
  across genes, and the penalty of the SVR moves the weight to one pair.
  This is the method’s behaviour on this design.

Show the code

``` r

# Smoke run (144 scenarios, 10 bulks, output/C_advanced_simulation_smoke/):
#   C_SMOKE=1 C_CORES=32 Rscript scripts/C_advanced_simulation.R
# Full run (38 workers; install the package first):
#   bash scripts/run_figure_benchmarks.sh C_advanced_simulation
# Design figures (a to d):
#   C_PART=mosaic Rscript scripts/C_advanced_simulation.R
# Numbers quoted in the Results, figures e and f:
#   C_PART=summary Rscript scripts/C_advanced_simulation.R
```

## Results

Every method returned an estimate on all 1000 bulks of all 144
scenarios. No bulk and no reference panel held a negative value. Medians
below are taken over the scenarios of a family and an n (24 scenarios
each).

### The ladder, per contrast

| n    | Method                | p_1-p_2 | p_3-p_4 | parents | global |
|------|-----------------------|---------|---------|---------|--------|
| 250  | Barycentre            | 0.275   | 0.150   | 0.050   | 0.117  |
|      | OLS + renormalisation | 0.410   | 0.165   | 0.102   | 0.158  |
|      | `lsei`                | 0.386   | 0.174   | 0.027   | 0.149  |
|      | WLS (oracle)          | 0.344   | 0.146   | 0.021   | 0.132  |
|      | GLS (oracle)          | 0.344   | 0.143   | 0.020   | 0.132  |
|      | DeCovarT, EEV         | 0.148   | 0.110   | 0.021   | 0.067  |
| 1000 | WLS (oracle)          | 0.209   | 0.075   | 0.011   | 0.078  |
|      | GLS (oracle)          | 0.209   | 0.073   | 0.010   | 0.078  |
|      | DeCovarT, EEV         | 0.126   | 0.066   | 0.010   | 0.051  |
| 4000 | GLS (oracle)          | 0.116   | 0.037   | 0.005   | 0.043  |
|      | DeCovarT, EEV         | 0.095   | 0.035   | 0.005   | 0.036  |

Table 2: Median RMSE over the 24 scenarios of each n. The ladder methods
give the same values under EEV and matched EEE to the third decimal;
DeCovarT under EEE equals GLS (oracle).

Three findings stand out ([Fig. 4](#fig-mc-ladder),
[Table 2](#tbl-mc-ladder)):

- Clipping costs most on the parent contrast. OLS + renormalisation has
  five times the parent RMSE of WLS at n=250 (0.102 against 0.021) and
  still 2.5 times at n=4000 (0.0133 against 0.0053). `lsei`, which fits
  on the simplex, loses less: 0.027 at n=250.
- Weights add little beyond the variances. WLS, the diagonal likelihood
  and GLS agree to three decimals along p_1-p_2; GLS gains 2% over WLS
  along p_3-p_4 and 4% along the parents. Feasible and oracle weights
  give nearly the same medians. As designed, the diagonal of \boldsymbol
  S_W(\boldsymbol p) carries no composition information, so the diagonal
  likelihood equals WLS.

The agreement of WLS and GLS is structural (ledger V62a to V62d).
Whitened by \mathbf D^{-1/2}, the error covariance is \kappa(\mathbf
I+\delta(a\mathbf H_1+b\mathbf H_2)), and the two child columns of the
design span a subspace that this matrix maps into itself. By the
Zyskind–Kruskal condition, oracle WLS and GLS then return the same
estimate of p_1-p_2 and p_3-p_4 for every bulk whose solution is
interior; on such bulks the benchmark fits agree to 10^{-13}. The parent
column leaves that subspace off \boldsymbol p_0, so GLS is less variable
there: predicted SD ratios 1.009, 1.022 and 1.051 at C2, C3 and C4,
against 1.010, 1.03 and 1.07 observed on interior bulks. The 2% gap
along p_3-p_4 in [Table 2](#tbl-mc-ladder) comes from the bulks on a
face of the simplex, where the two constrained fits differ. Both
estimators are unbiased; the difference lies in the variance each one
reports. A WLS routine that treats the genes as independent reports an
SD 4.5% to 13% larger than its true spread on the child contrasts,
whereas the GLS SD is the true one. Ignoring the gene–gene covariance
therefore makes the WLS interval conservative; GLS intervals are not
wider. This is the 1-\rho direction of the sandwich ratio of
[5.1](https://bastienchassagnol.github.io/DeCovarT/articles/05-1-review-distribution-aware.html#sec-univariate-direction):
on the child contrasts the markers of the two children move in opposite
directions, so the independent-gene interval is too wide. Co-moving
markers would give the opposite direction, 1+\rho, and intervals that
are too narrow. - The covariance derivative carries p_1-p_2. Under EEV,
DeCovarT divides the RMSE of p_1-p_2 by 2.3 at n=250, 1.7 at n=1000 and
1.2 at n=4000. Under matched EEE it returns the oracle GLS estimate
([Sec. 4.2](#sec-mc-gain)).

At n=250, the constant \mathbf 1/4 has a smaller RMSE on p_1-p_2 (0.275)
than every estimator that reads only the means (0.344 and above): the
Mahalanobis term along \boldsymbol b_1 is too small for any of them to
beat the centre of the simplex. Only DeCovarT under EEV (0.148) does.
The constant barycentre is a negative control, not a competitive method;
this size is the regime where the covariance is the only usable source
of information on this contrast.

![Dot plot with eight rows of panels and four columns. In every panel
WLS, GLS and the diagonal likelihood sit on the line at one. OLS with
renormalisation and lsei sit slightly to the right, and far to the right
in the parents column. DeCovarT sits on the line under EEE and to the
left, down to about 0.3, on CT1 minus CT2 under EEV, closer to one as n
grows.](figures/C_advanced_simulation/C_advanced_simulation_f_ladder.svg)

Figure 4: RMSE of each ladder method relative to oracle GLS, per
contrast (columns) and per family and composition (rows), G=80,
\varrho=0.99; colour: n. Log scale; 1000 bulks per point.

### What the covariance derivative adds

NNLS and `lsei` stay consistent estimators of the mean model when the
errors are heteroscedastic or correlated. They lose efficiency and the
validity of their naive standard errors, not consistency. Oracle GLS,
with the covariance frozen at \boldsymbol p^\star, uses only \mathbf
I^{\mathrm{Mah}}. The difference DeCovarT minus oracle GLS therefore
isolates the contribution of the covariance derivative, which the
difference DeCovarT minus `lsei` does not.

The paired difference RMSE(DeCovarT) − RMSE(GLS, oracle) over the same
1000 bulks is negative in all 36 EEV cells at \varrho=0.99 along
p_1-p_2, from −0.011 to −0.271 (Monte Carlo standard error at most
0.013). It is largest at n=250 and at the most unbalanced composition,
and it shrinks with n as the covariance share falls
([Fig. 3](#fig-mc-share)). Along p_3-p_4 the difference runs from −0.040
to +0.0001; along the parents it stays between 0 and +0.0002
([Fig. 5](#fig-mc-paired)). Under matched EEE the largest absolute
difference over all scenarios is 3.5\times10^{-8} on p_1-p_2, of the
order of its Monte Carlo standard error (2.7\times10^{-8}), well inside
the tolerance of 10^{-4}.

The ratio of the GLS RMSE to the DeCovarT RMSE follows the Cramér–Rao
gain in rank (Spearman correlation 0.979 over the two child contrasts of
the 72 EEV scenarios) but stays below it at small n: at G=40,
\boldsymbol p_0 and n=250 the observed ratio on p_1-p_2 is 1.44 against
a predicted 2.90. The gap closes with n (1.12 against 1.21 at n=4000)
and with G at fixed n (1.86 at G=80, 2.40 at G=160). The prediction is
asymptotic. At n=250 the Cramér–Rao width of p_1 under GLS is 0.97,
wider than the simplex, so the GLS error is bounded by the faces and the
ratio is compressed.

![Grid of six rows and four columns. The three EEE rows scatter around
zero on scales of 1e-8 to 1e-10. Under EEV, the CT1 minus CT2 row is
negative everywhere, from about minus 0.27 at n equal 250 to about minus
0.02 at n equal 4000; the CT3 minus CT4 row is negative and smaller,
down to minus 0.04; the parents row is slightly positive, at most
2e-4.](figures/C_advanced_simulation/C_advanced_simulation_e_paired_rmse.svg)

Figure 5: Paired RMSE difference, DeCovarT minus oracle GLS, per
contrast (rows within each family) and composition (columns), against n;
colour: G. Point: difference over the same 1000 bulks; thick and thin
bars: 50% and 95% Monte Carlo intervals (delta method). \varrho=0.99;
free vertical scales.

### Covariance share, interactively

Along a contrast that decouples from the others (every contrast at the
barycentre \boldsymbol p_0), the information has a Mahalanobis term that
grows with n and a covariance-derivative term that does not:
I_T(n)=nM+C. The share is therefore f(n)=f_0/\\f_0+(n/n_0)(1-f_0)\\, and
the Cramér–Rao gain over GLS is 1/\sqrt{1-f} (ledger V62e). With
f_0=0.65 at n_0=1000, the share falls to 31.7% at n=4000, a predicted SD
gain of 1.21 (SD reduced by 17.4%). In this design both M and
C=G\delta^2 grow in proportion to G, so G narrows the intervals without
changing the share. The widget uses the constants of
`output/C_advanced_simulation/C_advanced_simulation_design.csv` at G=80,
n=1000, \boldsymbol p_0; the parent information scales with
(1+\varrho\_{12})/(1-\varrho\_{12}) and, by up to 5% over the simulated
G, not exactly with G (interpolated). It is exact at \boldsymbol p_0
only.

Show the code

``` js
viewof mc = Inputs.form({
  logn: Inputs.range([2, 5], {value: 3, step: 0.05, label: "log10 cells per bulk n"}),
  G: Inputs.range([20, 640], {value: 80, step: 20, label: "Genes G"}),
  rho: Inputs.range([0.8, 0.999], {value: 0.9, step: 0.001, label: "Child correlation ϱ12"}),
  f1: Inputs.range([0.05, 0.95], {value: 0.65, step: 0.01, label: "Share on CT1 − CT2 at n0 = 1000"}),
  f2: Inputs.range([0.01, 0.95], {value: 0.15, step: 0.01, label: "Share on CT3 − CT4 at n0 = 1000"})
})
```

Show the code

``` js
mcOut = {
  const delta = 0.85, n0 = 1000, z = 1.959964, n = 10 ** mc.logn;
  // parent mean information per gene at n0, rho = 0.90 (C_advanced_simulation_design.csv, C1)
  const pg = [[40, 5691.168 / 40], [80, 10863.728 / 80], [160, 21259.618 / 160]];
  const lg = Math.log(mc.G);
  const per = lg <= Math.log(40) ? pg[0][1] : lg >= Math.log(160) ? pg[2][1]
    : (lg <= Math.log(80)
      ? pg[0][1] + (pg[1][1] - pg[0][1]) * (lg - Math.log(40)) / Math.log(2)
      : pg[1][1] + (pg[2][1] - pg[1][1]) * (lg - Math.log(80)) / Math.log(2));
  const odds = r => (1 + r) / (1 - r);
  const info = (G, n) => {
    const C = G * delta ** 2;
    const M1 = C * (1 - mc.f1) / (mc.f1 * n0), M2 = C * (1 - mc.f2) / (mc.f2 * n0);
    const M3 = G * per * odds(mc.rho) / odds(0.9) / n0;
    return [
      {contrast: "CT1 − CT2", mean: n * M1, cov: C, scale: 2},
      {contrast: "CT3 − CT4", mean: n * M2, cov: C, scale: 2},
      {contrast: "parents", mean: n * M3, cov: 0, scale: 4}
    ];
  };
  const rows = info(mc.G, n).map(r => {
    const f = r.cov / (r.mean + r.cov);
    return {...r, f, gain: 1 / Math.sqrt(1 - f),
      wFull: 2 * z * Math.sqrt(r.scale / (r.mean + r.cov)),
      wMean: 2 * z * Math.sqrt(r.scale / r.mean)};
  });
  const shareCurve = d3.range(2, 5.01, 0.05).flatMap(l => info(mc.G, 10 ** l).slice(0, 2)
    .map(r => ({n: 10 ** l, share: r.cov / (r.mean + r.cov), contrast: r.contrast})));
  const widthCurve = d3.range(20, 641, 10).flatMap(G => info(G, n)
    .map(r => ({G, width: 2 * z * Math.sqrt(r.scale / (r.mean + r.cov)), contrast: r.contrast})));
  return {n, rows, shareCurve, widthCurve};
}
```

Show the code

``` js
html`<table style="font-size:0.9em">
<tr><th>contrast</th><th>covariance share</th><th>predicted SD gain over GLS</th><th>95% CR width, full</th><th>95% CR width, means only</th></tr>
${mcOut.rows.map(r => html`<tr><td>${r.contrast}</td><td>${(100 * r.f).toFixed(1)}%</td><td>${r.gain.toFixed(2)}×</td><td>${r.wFull.toFixed(3)}</td><td>${r.wMean.toFixed(3)}</td></tr>`)}
</table><p>n = ${Math.round(mcOut.n)}, G = ${mc.G}, ϱ12 = ${mc.rho}.</p>`
```

Show the code

``` js
{
  const colours = {domain: ["CT1 − CT2", "CT3 − CT4", "parents"], range: ["#C62828", "#E3A008", "#3E8E41"], legend: true};
  const left = Plot.plot({
    width: 330, height: 280, grid: true, color: colours,
    x: {type: "log", label: "Cells per bulk n"},
    y: {domain: [0, 1], label: "Covariance share", tickFormat: "%"},
    marks: [Plot.line(mcOut.shareCurve, {x: "n", y: "share", stroke: "contrast", strokeWidth: 2}),
            Plot.ruleX([mcOut.n], {stroke: "#555", strokeDasharray: "4,3"})]
  });
  const right = Plot.plot({
    width: 330, height: 280, grid: true, color: colours,
    x: {type: "log", label: "Genes G"},
    y: {type: "log", label: "95% Cramér–Rao width, full likelihood"},
    marks: [Plot.line(mcOut.widthCurve, {x: "G", y: "width", stroke: "contrast", strokeWidth: 2}),
            Plot.ruleX([mc.G], {stroke: "#555", strokeDasharray: "4,3"})]
  });
  return html`<div style="display:flex;flex-wrap:wrap;gap:12px">${left}${right}</div>`;
}
```

### Child correlation

Between \varrho=0.99 and 0.90, on bulks where both fits are interior,
the estimates of p_1-p_2 and p_3-p_4 change by at most 2.5\times10^{-12}
for `lsei`, WLS and GLS and by at most 2.5\times10^{-5} for DeCovarT and
the diagonal likelihood, the optimiser tolerance. The largest change of
the parent contrast is 0.068 to 0.094, depending on the method: the
parent spread is the factor. On all bulks, faces included, the child
contrasts move by up to 0.05 to 0.11: a fit on a face couples the
contrasts. The child correlation therefore changes the estimators only
through the constraint, as predicted (ledger V55e).

### Intervals

Marginal intervals of the four proportions from the DeCovarT fit:

| Family | n | Likelihood ratio: coverage, width | Wald: coverage, width | Bulks with a Wald interval |
|----|----|----|----|----|
| EEE | 250 | 0.964, 0.368 | 0.975, 0.636 | 619 |
| EEE | 1000 | 0.956, 0.244 | 0.962, 0.318 | 823 |
| EEE | 4000 | 0.952, 0.143 | 0.956, 0.159 | 938 |
| EEV | 250 | 0.944, 0.237 | 0.951, 0.272 | 867 |
| EEV | 1000 | 0.947, 0.182 | 0.952, 0.204 | 906 |
| EEV | 4000 | 0.947, 0.124 | 0.951, 0.133 | 952 |

Table 3: Coverage and mean width of the nominal 95% intervals of the
proportions, averaged over the 24 scenarios of each row; Wald intervals
exist only on bulks whose estimate is off the faces (count per 1000).

The likelihood-ratio interval exists on every bulk, covers at 0.944 to
0.964 and is the narrower of the two. The Wald interval is missing on up
to 381 bulks in 1000 (EEE, n=250), where the estimate sits on a face.

For the contrasts, the oracle interval has the Cramér–Rao width by
construction. Under EEV it covers at 0.936 to 0.951; the Wald interval
is up to 5% wider and covers at 0.942 to 0.958; the percentile bootstrap
(B=999, 200 bulks per scenario) is up to 12% narrower and covers at
0.935 to 0.948. The Monte Carlo error of a coverage is about 1.5 points
per scenario (200 bulks) and about 0.5 points once the 24 scenarios of a
row are pooled. A deficit of 1.5 points exceeds it, so the percentile
bootstrap under-covers slightly. Under EEE at n=250 and 1000 the
Cramér–Rao width of p_1 (0.97 and 0.49) approaches the width of the
simplex. The oracle and Wald intervals of p_1 and p_1-p_2 then
over-cover (0.97 to 0.99). The bootstrap interval, which cannot leave
the simplex, is about half as wide at n=250 (0.50 against 0.97 for p_1)
at a coverage of 0.985. Along the parents every method covers at 0.935
to 0.950 with the Cramér–Rao width.

### Competitors

RMSE relative to oracle GLS, median over scenarios, all proportions
together: ReDeconv 1.02 to 1.04, RNA-Sieve 1.06 to 1.10, NNLS, DECALS,
DWLS and DeMixSC (wNNLS) 1.12 to 1.19, RLM 1.17 to 1.18, SCDC 1.81 to
3.33 and CIBERSORT 2.14 to 5.74. The ratios of SCDC and CIBERSORT grow
with n: their error does not shrink as fast as the GLS error. Because
the reference is exact, this growth with n points to a bias specific to
their model. The ratios are nearly the same under EEV and matched EEE,
because no competitor uses the covariance as a function of the
composition. Under EEV, DeCovarT reaches 0.50, 0.65 and 0.84 times the
global GLS RMSE at the three values of n ([Table 2](#tbl-mc-ladder)), so
every competitor trails it. NNLS, DECALS, DWLS and DeMixSC (wNNLS) have
the same ratios in every row: the common shift makes the mean-based gene
weights uniform ([Sec. 5](#sec-mc-caveats)). CIBERSORT is worst on the
parent contrast (42 to 189 times the GLS RMSE), consistent with its
answer (0,0,0.5,0.5) on the noise-free bulk of the smoke run.

Per bulk, DeCovarT takes 0.009, 0.028 and 0.090 s at G=40, 80 and 160,
the diagonal likelihood slightly less, RNA-Sieve 0.38 to 0.52 s and DWLS
0.05 s; the other methods take under 0.01 s. The bootstrap costs 12.7,
29.3 and 88.2 s per bulk for B=999.

![Grid of five rows by three columns of profile curves. Along CT1 minus
CT2 the full likelihood drops about seven nats over the range, the
log-determinant term is U-shaped with its minimum at the truth, and the
GLS and diagonal curves drop about two nats. Along the parent balance
all rows except the log-determinant one are the same narrow
parabola.](figures/C_advanced_simulation/C_advanced_simulation_d_contrast_profiles.svg)

Figure 6: Profile log-likelihood along each balance (columns), the two
other balances profiled out, G=80, n=1000, EEV, \varrho=0.99,
\boldsymbol p^\star=\mathbf 1/4. Rows: full single-cell likelihood, its
log-determinant term and its quadratic term along the full profile path,
GLS with the covariance frozen at \boldsymbol p^\star, and the diagonal
likelihood. Solid: first bulk; dashed: expected log-likelihood under
\boldsymbol p^\star. Red: true value. Each curve is shifted to a maximum
of zero.

## Caveats

- Every ladder method and DeCovarT read the true moments and the true
  scales.
- The involution covariances are a device: they put the covariance
  information on chosen contrasts and nowhere else.
- The diagonal of \boldsymbol S_W(\boldsymbol p) does not depend on
  \boldsymbol p in this design, so the step from WLS to a diagonal
  likelihood is empty here; it is not empty in general.
- The common shift makes every mean about 21 and nearly constant across
  genes. Methods that weight genes by their mean (DWLS, DeMixSC) or
  standardise the bulk across genes (CIBERSORT) are affected by this
  choice, not by the covariance.
- A sum of Gaussian cells is Gaussian at any n; the experiment does not
  test the law itself.

### See also

- Construction of the covariances and the information:
  [4.3](https://bastienchassagnol.github.io/DeCovarT/articles/04-3-covariance-structures.html#sec-cs-hierarchical)
- The two laws and their information:
  [2.3](https://bastienchassagnol.github.io/DeCovarT/articles/02-3-population-single-cell-bridge.html#sec-fisher-bridge)
- Two genes, two types, single-cell law:
  [R1-bivariate-single-cell](https://bastienchassagnol.github.io/DeCovarT/articles/R1-bivariate-single-cell.md)

### References
