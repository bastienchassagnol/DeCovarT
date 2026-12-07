# §2.4 Matched core: single-cell and population laws (G = 20, J = 3)

Show the code

``` r

library(DeCovarT)
```

The [bivariate single-cell
toy](https://bastienchassagnol.github.io/DeCovarT/articles/R3-bivariate-single-cell.md)
showed, with two genes, that the single-cell covariance law carries less
information about the composition than the population law. This
experiment asks the same question at the size of
[§2.3](https://bastienchassagnol.github.io/DeCovarT/articles/R2-covariance-driven.md),
twenty genes and three types, and adds the factor that separates the two
laws on real bulks: the number of cells n. Under the single-cell law the
information in the means grows with n and the information in the
covariances does not
([2.3](https://bastienchassagnol.github.io/DeCovarT/articles/02-3-population-single-cell-bridge.html#sec-bridge-fisher)).
The covariance share of the information, and with it any advantage of a
covariance-aware fit, should therefore fall as n grows. The population
law has no n, and its share stays where the design puts it.

The design holds everything else fixed. The covariances are built to
answer one mechanistic question, without biological structure: an
isotropic base and two flat-spectrum modes give three types with the
same spectrum and different orientations
([4.3](https://bastienchassagnol.github.io/DeCovarT/articles/04-3-covariance-structures.html#sec-cs-eev-flat)).
Their scale is calibrated analytically so that the covariance share
f\_{\mathrm{cov}} of the Fisher information hits a target at n_0=1000
cells and the barycentre. The same covariances are then reused at n=10^2
and 10^4. A second covariance family, VII, keeps the same calibration
and lets only the volumes differ between types
([Sec. 1.5](#sec-mc-volume)). Covariances with latent factors, and their
estimation from reference cells, are the subject of the
[reference-estimation
experiment](https://bastienchassagnol.github.io/DeCovarT/articles/R4-reference-estimation.md).
Both laws are fitted on bulks built from the same standard-normal draws.
Construction, benchmark and figures live in one script,
`scripts/fig07_matched_core.R` (seed `20261130`).

> **Status**
>
> Version 3 of the design: version 2 (anchor n_0=1000, flat modes,
> largest target 0.10) plus the VII volume arm, the floored `lsei`
> default start and three start diagnostics. A first version calibrated
> f^\star=0.5 at n_0=100; it needed a per-cell variance about 4,200
> times the mean signal and left the composition almost unidentified at
> n_0, so it was replaced before any full run. Version 3 was run in full
> on 1 December 2026 (480 scenarios, 7 h 27 min on 38 workers). In that
> run the DeMixSC-start and multistart diagnostics returned no estimate:
> their helper was not exported to the parallel workers. Both were rerun
> alone on the same bulks (`scripts/fig07_patch_starts.R`, which checks
> that the bulks are identical) and merged into
> `output/fig07/fig07_benchmark.rds`. Numbers below come from
> `scripts/fig07_summary_numbers.R`
> (`logs/fig07_summary_numbers_patched_2026-12-01.log`).

## Generative model

### Single-cell arm

Bulk i aggregates n cells, a share p_j^\star of type j, each drawn from
\mathcal N_G(\tilde{\boldsymbol\mu}\_{\cdot
j},\boldsymbol\Sigma\_{W,j}), so

\boldsymbol y_i\sim\mathcal N_G\bigl(n\tilde{\boldsymbol\mu}\boldsymbol
p^\star,\\ n\\\boldsymbol S_W(\boldsymbol p^\star)\bigr), \qquad
\boldsymbol S_W(\boldsymbol p)=\sum_jp_j\boldsymbol\Sigma\_{W,j},
\tag{1}

with known scales c=\phi=n (no platform scale, a=1). The bulk per cell
\boldsymbol z_i=\boldsymbol y_i/n has covariance \boldsymbol
S_W(\boldsymbol p^\star)/n. The bulk is drawn from this Gaussian law
directly, so n is an effective aggregation size: np_j^\star need not be
a whole number, which keeps the balanced composition at the exact
barycentre. No multinomial draw is made, and the target of every bulk is
the design composition.

### Population arm

The purified-profile covariances are anchored to the per-cell ones at
n_0 and the barycentre \boldsymbol p_0=\mathbf 1/J:

\boldsymbol\Sigma\_{B,j}=\frac{\boldsymbol\Sigma\_{W,j}}{n_0\\p\_{0j}},
\qquad \boldsymbol y_i\sim\mathcal
N_G\bigl(\tilde{\boldsymbol\mu}\boldsymbol p^\star,\\ \boldsymbol
S_B(\boldsymbol p^\star)\bigr), \qquad \boldsymbol S_B(\boldsymbol
p)=\sum_jp_j^2\boldsymbol\Sigma\_{B,j}. \tag{2}

At \boldsymbol p_0 the two laws give the same bulk covariance,
\boldsymbol S_B(\boldsymbol p_0)=\boldsymbol S_W(\boldsymbol p_0)/n_0,
and their derivatives in \boldsymbol p differ by a factor 2 (ledger
V52a). The population arm does not depend on n: it is one experiment per
covariance and composition, drawn on the same standard-normal matrices
as the single-cell arm at every n.

### Means and compositions

- Means: the mean signature of
  [§2.3](https://bastienchassagnol.github.io/DeCovarT/articles/R2-covariance-driven.md)
  generator (G=20, J=3, mean scale 10, non-negative, seed `20260807`),
  with the cosine between types 1 and 2 lowered from 0.9 to 0.8 (0.1
  with type 3). At 0.9 the contrast p_1-p_2 held 7.9% of the mean
  information and its Cramér–Rao standard deviation was 0.31 at n_0; at
  0.8 it holds 15% and the standard deviation is 0.22, while the
  covariance still carries 27% of its information at the largest target
  (ledger V53g).
- Compositions: the three Shannon entropies of §2.3, exactly: the
  barycentre (1/3,1/3,1/3), moderately unbalanced (0.841,0.080,0.080)
  and highly unbalanced (0.980,0.010,0.010).

### Covariances with a target information share

The per-cell covariances are the flat-mode EEV family of
[4.3](https://bastienchassagnol.github.io/DeCovarT/articles/04-3-covariance-structures.html#eq-cs-eev-flat):

\boldsymbol\Sigma\_{W,j}(t)=\kappa\\\mathbf U_r\Bigl(\mathbf
I\_{20}+t\sum\_{q=1}^{2}a\_{jq}\mathbf H_q\Bigr)\mathbf U_r^{\top},
\qquad \boldsymbol p_0^{\top}\boldsymbol a_q=0 , \tag{3}

with one random rotation \mathbf U_r per covariance realisation
(r=1,\ldots,5, `fcov_modes(spectrum = "flat")`).

- The three types share the spectrum \kappa(1\pm t\sqrt{2/(3G)}) and
  differ in orientation; t\_{\max}=\sqrt{3G/2}=5.48 (ledger V53b).
- At the barycentre, \boldsymbol S_W(\boldsymbol p_0)=\kappa\mathbf I
  for every t: the mean information does not depend on the target, and
  the covariance information is \tfrac{t^2}{2}\mathbf I_2, the same in
  every direction (ledger V53c).
- \kappa places the largest target f\_{\max}=0.10 at t=0.7\\t\_{\max},
  where every covariance has condition number 5.67 ([4.3, Eq.
  kappa](https://bastienchassagnol.github.io/DeCovarT/articles/04-3-covariance-structures.html#eq-cs-eev-kappa)):
  M_1=\lVert\tilde{\boldsymbol\mu}\mathbf A\rVert_F^2=133.3 and
  \kappa=1008. Each target f\in\\0,0.025,0.05,0.10\\ then has its own
  t(f), with the same \kappa for every target and realisation. The
  script checks every closed form against
  [`perturb_covariances_fcov()`](https://bastienchassagnol.github.io/DeCovarT/reference/perturb_covariances_fcov.md)
  and
  [`fisher_split()`](https://bastienchassagnol.github.io/DeCovarT/reference/fisher_split.md)
  before it simulates.
- At the calibration point the total information is t_l^2/f\_{\max}=147,
  whatever the means (ledger V53d). Targets of 0.25 or 0.5 would divide
  it by 2.5 or 5; they are not used.

The calibration is done once, at n_0. At n cells the same covariances
give, at \boldsymbol p_0,

f\_{\mathrm{cov}}^{\mathrm{sc}}(n)=\frac{f^\star}{f^\star+(1-f^\star)\\n/n_0},
\qquad f\_{\mathrm{cov}}^{\mathrm{pop}}=\frac{4f^\star}{1+3f^\star}
\tag{4}

(ledger V52f, V53e). A target of 0.10 gives 52.6% at n=100, 10% at 10^3
and 1.1% at 10^4 under the single-cell law, and 30.8% at every n under
the population law. The experiment measures this fall with n. Away from
\boldsymbol p_0 the population law also carries a concentration signal
that exists even with equal covariances
([2.3](https://bastienchassagnol.github.io/DeCovarT/articles/02-3-population-single-cell-bridge.html#nte-bridge-concentration));
the realised shares and the eigenvalues of the information are reported
per scenario.

### A second mechanism: volumes only

The EEV family isolates orientation: equal volumes and shapes, so the
covariance information comes only from the rotation of each type’s
ellipsoid. Celeux and Govaert ([1995,
792](#ref-celeuxGaussianParsimoniousClustering1995)) recommend the
opposite simplification for parsimonious models: let the volumes
\lambda_j=\lvert\boldsymbol\Sigma_j\rvert^{1/G} vary. The second arm is
the simplest such family, VII:

\boldsymbol\Sigma\_{W,j}(t)=\kappa\\(1+t\\a_j)\\\mathbf I\_{20}, \qquad
\boldsymbol a=\mathbf A\boldsymbol w_r,\quad \boldsymbol
w_r=(\cos\phi_r,\sin\phi_r),\quad \phi_r=2\pi(r-1)/5 , \tag{5}

with \mathbf A the orthonormal tangent basis, so that \sum_ja_j=0 and
\boldsymbol S_W(\boldsymbol p_0)=\kappa\mathbf I, as in the EEV arm,
with the same \kappa.

- The bulk variance depends on \boldsymbol p only through the scalar
  \sum_jp_j\lambda_j, so the covariance information is of rank one,
  \tfrac G2t^2\boldsymbol w_r\boldsymbol w_r^{\top}, along the direction
  in which the volumes change (ledger V54g). The EEV information,
  \tfrac{t^2}{2}\mathbf I_2, is spread over both directions.
- t(f)=\sqrt{2fn_0M_1/((1-f)\kappa G)} gives the same targets at n_0;
  [Eq. 4](#eq-mc-share-n) holds unchanged (V54g). At f^\star=0.10,
  t=1.21, and the volumes range from 0.03\kappa to 1.99\kappa across the
  five directions: a rank-one signal needs larger covariance differences
  than the EEV arm for the same share.
- The five realisations turn the volume direction around the tangent
  plane, so that one of them aligns it with the hard contrast p_1-p_2.

### Common random numbers

One G\times N standard-normal matrix \boldsymbol\varepsilon is drawn per
(realisation, composition) and mapped through the Cholesky factor of
every law, n and f^\star: \boldsymbol
z=\tilde{\boldsymbol\mu}\boldsymbol p^\star+ \boldsymbol
L\boldsymbol\varepsilon. Differences between arms, cell counts and
targets are then paired, and their Monte Carlo error is small. At n=n_0
and \boldsymbol p^\star=\boldsymbol p_0 the two arms see the same bulks.
The reference panels of the competitors have their own seeds.

## Factorial design

| Factor | Levels |
|----|----|
| Target share f^\star (at n_0=1000, \boldsymbol p_0) | 0, 0.025, 0.05, 0.10 |
| Cells per bulk n (single cell) | 10^2, 10^3, 10^4 |
| Composition | balanced, moderately, highly unbalanced |
| Covariance family | EEV (orientation only), VII (volume only) |
| Covariance realisation | 5 rotations of the modes (EEV) or volume directions (VII) |
| Scenarios | per family: single cell 4\times3\times3\times5=180, population 4\times3\times5=60; 480 in all |
| Bulks per scenario | N=1000 |

Table 1: Factorial design of the matched core.

Recorded per scenario: the realised share f\_{\mathrm{cov}} (tangent
trace at \boldsymbol p^\star, under the arm’s law and n), the share
along the hard contrast p_1-p_2, the trace and the eigenvalues of the
tangent information, and the `MixSim` average overlap of the component
laws at the bulk scale, \mathcal N(\tilde{\boldsymbol\mu}\_{\cdot
j},\boldsymbol\Sigma\_{W,j}/n) or \mathcal
N(\tilde{\boldsymbol\mu}\_{\cdot j},\boldsymbol\Sigma\_{B,j}). The
overlap is a secondary descriptor
([4.3](https://bastienchassagnol.github.io/DeCovarT/articles/04-3-covariance-structures.html#sec-cs-fcov)).

![Four design factors, two covariance families EEV and VII, four target
shares, three compositions and five realisations, combine into 120
covariance-composition cells; a dashed arrow brings the fixed settings:
20 genes, 3 cell types, cosines 0.8 and 0.1, covariances calibrated at
1,000 cells and the barycentre. The cells feed a single-cell arm with
three cell counts, 360 scenarios, and a population arm, 120 scenarios.
Both arms draw 1,000 bulks per scenario, analysed by nested methods from
mean-only to DeCovarT, with competitors on realisation 1; read-outs are
the covariance share, the RMSE gain over GLS at the true composition,
and coverage.](figures/tikz/fig-matched-core-design.svg)

Figure 1: Matched-core design: two covariance families, four target
shares, three compositions and five realisations give 120
covariance–composition cells. The single-cell arm crosses them with
three cell counts (360 scenarios), the population arm does not depend on
the cell count (120 scenarios). Every method fits the same 1,000 bulks
of a scenario.

## Methods

Every method of an arm fits the same bulks, with the true means and
covariances. The estimators are nested
([2.3](https://bastienchassagnol.github.io/DeCovarT/articles/02-3-population-single-cell-bridge.html#sec-bridge-baselines)):
a gap between two adjacent rows of [Table 2](#tbl-mc-methods) measures
one piece of information.

| Method | Covariance used | What it adds |
|----|----|----|
| Barycentre (constant) | none | negative control: returns \boldsymbol p_0 |
| `lsei`, NNLS, RLM, CIBERSORT | none | mean only |
| WLS (barycentre, oracle) | \operatorname{diag}\boldsymbol V(\boldsymbol p_f), frozen | gene weights |
| GLS (barycentre, oracle) | \boldsymbol V(\boldsymbol p_f), frozen | gene correlations |
| Diagonal likelihood | \operatorname{diag}\boldsymbol\Sigma_j, varying with \boldsymbol p | variance derivative |
| DeCovarT (Newton–Raphson, L-BFGS-B, Firth) | \boldsymbol V(\boldsymbol p) | full covariance derivative |
| Newton–Raphson from the barycentre, from DeMixSC, and multistart | \boldsymbol V(\boldsymbol p) | start-point diagnostics |
| DECALS, DWLS, DeMixSC, ReDeconv | true moments, own weighting | competitors, bulk per cell |
| MEAD, RNA-Sieve, SCDC, MuSiC | reference panel of 200 cells per type | competitors, counts |

Table 2: Methods of the matched core. \boldsymbol V is the arm’s law,
frozen at \boldsymbol p_f, the barycentre or the true composition
(oracle).

- `lsei`, WLS and GLS read the bulk per cell \boldsymbol y/c; NNLS, RLM
  and CIBERSORT renormalise and need no scale.
- DeCovarT starts, under both laws, at the `lsei` estimate floored at
  10^{-3} and renormalised, the package default. The earlier defaults
  were the barycentre (population) and the free-scale NNLS estimate
  (single cell); NNLS puts exact zeros in the start, an infinite ILR
  coordinate, where Newton–Raphson stalls on a flat face. Three
  diagnostics refit Newton–Raphson from the barycentre, from the DeMixSC
  estimate (floored the same way), and from DeMixSC plus five
  Dirichlet(1) starts keeping the highest likelihood
  ([`multistart_population()`](https://bastienchassagnol.github.io/DeCovarT/reference/multistart_population.md)).
- The difference DeCovarT minus GLS (oracle) isolates the information in
  \partial\boldsymbol V/\partial p_j: both use the same covariance at
  the true composition, and only DeCovarT lets it vary.
- Competitors run on realisation 1 and the first 200 bulks of each
  scenario. The reference-based methods need non-negative counts: every
  gene is shifted by s_g=\max_j\lceil4\sigma\_{gj}-\mu\_{gj}\rceil (zero
  if negative) and rounded, cells \boldsymbol x+\boldsymbol s and bulks
  \boldsymbol y+c\\\boldsymbol s. With \sum_jp_j=1 the shifted means
  \tilde{\boldsymbol\mu}+\boldsymbol s\mathbf 1^{\top} keep the bulk
  model exact; the rounding and the residual truncation at zero change
  the law, and the shift dilutes the relative differences that count
  models use. MuSiC and MEAD receive four pseudo-individuals per type
  ([`pseudo_individuals()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_mead.md)).
  BayesPrism is not run: in the first smoke run it took about 6 minutes
  per scenario for 10 bulks, and its low error came from a balanced
  truth close to the centre of its prior.

### Inference

- Wald, ILR, likelihood-ratio (profile) and oracle intervals for
  Newton–Raphson; Wald and ILR for L-BFGS-B and Firth
  ([2.2](https://bastienchassagnol.github.io/DeCovarT/articles/02-2-single-cell-inference.md)).
- Parametric bootstrap at fixed parameters, B=999, Newton–Raphson,
  single-cell arm, realisation 1, f^\star\in\\0,0.10\\, every n, the
  balanced and highly unbalanced compositions (12 scenarios)
  ([2.2](https://bastienchassagnol.github.io/DeCovarT/articles/02-2-single-cell-inference.html#sec-sc-fixed-parameter-bootstrap)).
- Boundary tests of absent types (p_3=0; p_2=p_3=0) are checked by the
  unit tests of the package, not simulated here.

### Pre-specified expectations

Written before the full run:

1.  Under the single-cell law, the realised share at \boldsymbol p_0
    follows [Eq. 4](#eq-mc-share-n); at the other compositions it also
    falls with n. Under the population law it does not depend on n; at
    f^\star=0 it is zero at the barycentre and positive at the
    unbalanced compositions (concentration signal, rank one).
2.  At f^\star=0 the single-cell covariances are equal: DeCovarT and GLS
    (oracle) have the same expected information, and their RMSE
    difference is zero up to Monte Carlo error.
3.  The RMSE difference DeCovarT minus GLS (oracle) becomes negative as
    the realised share grows, and shrinks towards zero with n at a fixed
    target.
4.  At equal overlap, the RMSE of DeCovarT decreases with the realised
    share.
5.  The constant barycentre has zero error at the balanced composition
    and the largest error elsewhere; a method that beats it only at the
    balanced composition is shrinking to the centre. Newton–Raphson from
    the `lsei` estimate and from the barycentre agree where the
    likelihood is informative.

Added in round 3, before the VII results:

6.  VII follows [Eq. 4](#eq-mc-share-n) at the barycentre, like EEV. Its
    gain concentrates on the contrast along \boldsymbol w_r; on the hard
    contrast p_1-p_2 it is largest for the realisation whose direction
    is aligned with it.
7.  With the default `lsei` start, Newton–Raphson and GLS (oracle) agree
    at f^\star=0 at every n; the multistart changes the estimate only
    where the likelihood has several local maxima, expected near a face.

Pre-specified rule, read on realisation 1 of the full run: if GLS at the
true composition puts more than 25% of its estimates on a face of the
simplex at n=n_0, the run is repeated with the largest target lowered to
0.05. No setting is tuned on the RMSE of any method.

### Run size

Show the code

``` r

# Smoke run (12 scenarios, 10 bulks, one worker, output/fig07_smoke/):
#   FIG07_SMOKE=1 Rscript scripts/fig07_matched_core.R
# Full run (44 workers; install the package first):
#   bash scripts/run_figure_benchmarks.sh fig07
# Figures only, from output/fig07/fig07_benchmark.rds:
#   FIG07_POSTPROCESS_ONLY=1 Rscript scripts/fig07_matched_core.R
# Rerun of the DeMixSC-start and multistart diagnostics only, merged into
# the benchmark file (used once, after the 1 December 2026 run):
#   Rscript scripts/fig07_patch_starts.R
# Population law away from the barycentre, equal covariances:
#   Rscript scripts/fig07_barycentre_check.R
# Numbers quoted in the Results:
#   Rscript scripts/fig07_summary_numbers.R
```

## Results

Figures are drawn by `render_matched_core_figures()` and
`scripts/fig07_information_mosaic.R` from
`output/fig07/fig07_benchmark.rds`. RMSE values are medians over the
five covariance realisations; brackets give the median Monte Carlo
standard error. Each family has its own figures: EEV in
[Fig. 2](#fig-mc-information) to [Fig. 5](#fig-mc-mosaic), VII in
[Fig. 6](#fig-mc-information-vii) to [Fig. 9](#fig-mc-mosaic-vii).

### The pre-specified face rule

On realisation 1 at n=n_0, GLS at the true composition put an entry
below 10^{-6} in 4.3% of its estimates for the balanced composition, in
35% to 50% for the moderately unbalanced one and in 69% to 75% for the
highly unbalanced one (both families); under the population law, in 42%
to 60% and 71% to 77%. The rule is therefore triggered by the two
unbalanced compositions. The face frequency comes from the composition,
not from the covariance: at f^\star=0, where the covariances are equal,
it is already 74% (highly unbalanced) and 42% (moderately unbalanced) at
n_0, and it moves by about 10 points at most as f^\star grows. In the
highly unbalanced composition p_2^\star=p_3^\star=0.0098, within one
standard deviation (about 0.1 at n_0) of the face. Lowering f\_{\max} to
0.05 cannot reduce these frequencies, so the run was kept at
f\_{\max}=0.10. This departs from the rule as written; the unbalanced
results below are estimates near a face. Newton–Raphson works in ILR
coordinates and stops before an entry reaches 10^{-6}, so its frequency
at that threshold (0% to 11% at n_0) cannot be compared with that of
GLS.

### Covariance share

Under the single-cell law the realised share at the barycentre follows
[Eq. 4](#eq-mc-share-n) in both families: at f^\star=0.10 it is 0.526,
0.100 and 0.011 at n=10^2,10^3,10^4, the predicted values. At the
unbalanced compositions it falls with n at the same rate, from a higher
level for EEV (0.651, 0.157, 0.018, highly unbalanced) and a lower one
for VII (0.461, 0.079, 0.008). Under the population law the share at the
barycentre is 0.093, 0.174 and 0.308 at f^\star=0.025,0.05,0.10 in both
families, equal to 4f^\star/(1+3f^\star). At f^\star=0 it is zero at the
barycentre and 0.33 and 0.37 at the two unbalanced compositions: the
concentration signal (expectations 1 and 6,
[Fig. 2](#fig-mc-information)). Away from the barycentre the population
share is not monotone in f^\star for EEV (0.33 at f^\star=0, 0.16 at
0.10, moderately unbalanced), and it grows for VII (0.33 to 0.41). Over
the same targets the trace of the tangent information grows from 91 to
150 for EEV and falls from 91 to 80 for VII (medians over realisations,
[Fig. 5](#fig-mc-mosaic), [Fig. 9](#fig-mc-mosaic-vii)).

### What the covariance derivative adds under the single-cell law

| Family | Composition           | n=10^2 | 10^3    | 10^4    |
|--------|-----------------------|--------|---------|---------|
| EEV    | balanced              | -0.045 | -0.0040 | -0.0000 |
| EEV    | moderately unbalanced | -0.107 | -0.014  | -0.0005 |
| EEV    | highly unbalanced     | -0.134 | -0.023  | -0.0022 |
| VII    | balanced              | -0.060 | -0.014  | -0.0003 |
| VII    | moderately unbalanced | -0.087 | -0.0054 | -0.0002 |
| VII    | highly unbalanced     | -0.099 | -0.011  | -0.0002 |

Table 3: RMSE of DeCovarT (Newton–Raphson from the default start) minus
RMSE of GLS at the true composition, single-cell law, f^\star=0.10,
median over five realisations. At f^\star=0 every entry is below 10^{-4}
in absolute value.

- With equal covariances (f^\star=0) the two estimators coincide at
  every n, in both families (expectations 2 and 7). In version 2 of the
  design, Newton–Raphson was worse than GLS at n=10^2 even at f^\star=0
  (+0.015 \[0.002\], balanced). That fit started at the free-scale NNLS
  estimate, whose exact zeros left Newton–Raphson on a face where the
  ILR chart is flat; the floored `lsei` start removes the gap.
- The gain grows with f^\star and shrinks by a factor of 4 or more per
  decade of n (expectation 3, [Table 3](#tbl-mc-gain),
  [Fig. 3](#fig-mc-delta), [Fig. 7](#fig-mc-delta-vii)). Its Spearman
  correlation with f\_{\mathrm{cov}} is -0.89, -0.82, -0.67 for EEV and
  -0.78, -0.79, -0.58 for VII at n=10^2,10^3,10^4.
- Expectation 4 is not supported. The RMSE rises with the overlap of the
  component laws in every panel of [Fig. 4](#fig-mc-overlap), but at a
  given overlap the scenarios with the largest shares (single-cell law,
  n=10^2) do not lie below the others.
- VII concentrates the gain on its volume direction \boldsymbol w_r
  (expectation 6). At the balanced composition and n=10^2 the RMSE along
  \boldsymbol w_r falls by 0.086 to 0.167, and the RMSE along the
  orthogonal tangent direction by 0.0006 to 0.018. On the hard contrast
  p_1-p_2 the gain is largest for realisation 4, whose direction lies
  within 6° of the contrast (\lvert\cos\rvert=0.995; -0.166 at n=10^2,
  -0.046 at 10^3), and smallest for realisation 5
  (\lvert\cos\rvert=0.21; -0.025 and -0.004).

### Start points

| Law, n | Composition | default (`lsei`) | barycentre | DeMixSC | multistart |
|----|----|----|----|----|----|
| single cell, 10^2 | balanced | -0.045 | -0.045 | -0.044 | -0.045 |
| single cell, 10^2 | highly unbalanced | -0.134 | -0.131 | -0.134 | -0.134 |
| population | balanced | -0.033 | -0.036 | -0.033 | -0.034 |
| population | moderately unbalanced | -0.014 | -0.019 | -0.012 | -0.021 |
| population | highly unbalanced | -0.018 | -0.024 | -0.013 | -0.022 |

Table 4: RMSE of Newton–Raphson from four starts minus RMSE of GLS at
the true composition, EEV, f^\star=0.10, median over five realisations.
Median Monte Carlo standard errors: 0.004 to 0.009 (single cell,
n=10^2), 0.002 to 0.007 (population).

- With equal covariances (f^\star=0) every start agrees with GLS within
  0.0006 under the single-cell law, at every n and in both families.
  Under the population law the multistart equals the default start, and
  the DeMixSC start differs by up to 0.008 (highly unbalanced, Monte
  Carlo standard error 0.006).
- At f^\star=0.10 the four starts agree within 0.003 under the
  single-cell law ([Table 4](#tbl-mc-starts); VII gives the same
  picture). Under the population law they differ by up to 0.009 at the
  unbalanced compositions, one to two standard errors, with no start
  best everywhere.
- The multistart finds a higher log-likelihood than the default start
  (by more than 10^{-4}) in at most 0.7% of the bulks under the
  population law and at n=10^2. It does so in 2.4% of the bulks at
  n=10^3 and in 7.2% (EEV) and 7.5% (VII) at n=10^4, at the highly
  unbalanced composition. The barycentre start beats the default in at
  most 0.6% of the bulks; the default beats the multistart in at most
  0.015%.
- Expectation 7 holds. With the default start Newton–Raphson equals GLS
  at f^\star=0, and the likelihood has several local maxima only near a
  face, where the narrow peaks of large n leave room for them. The
  higher maxima do not change the RMSE at the precision reported: at
  n=10^4, highly unbalanced, every start gives -0.0022 (EEV).
- Under the population law, at the unbalanced compositions, the
  multistart raises the log-likelihood by more than 10^{-4} in fewer
  than 0.8% of the bulks, yet the RMSE differs by up to 0.009 between
  starts. A likelihood that is flat near its maximum would let the start
  decide where the fit stops (interpretation, not tested).

### What the covariance derivative adds under the population law

| Family | Composition           | f^\star=0 | 0.025   | 0.05   | 0.10    |
|--------|-----------------------|-----------|---------|--------|---------|
| EEV    | balanced              | -0.028    | -0.029  | -0.030 | -0.033  |
| EEV    | moderately unbalanced | +0.0001   | -0.008  | -0.012 | -0.014  |
| EEV    | highly unbalanced     | -0.007    | -0.011  | -0.019 | -0.018  |
| VII    | balanced              | -0.028    | -0.023  | -0.023 | -0.030  |
| VII    | moderately unbalanced | +0.0001   | +0.0010 | -0.006 | -0.013  |
| VII    | highly unbalanced     | -0.007    | -0.0003 | +0.003 | +0.0008 |

Table 5: RMSE of DeCovarT minus RMSE of GLS at the true composition,
population law, median over five realisations. Median Monte Carlo
standard errors: 0.002 (balanced), 0.004 (moderately unbalanced), 0.005
to 0.007 (highly unbalanced).

- At the balanced composition DeCovarT beats GLS by 0.023 to 0.033 at
  every target, including f^\star=0, where the covariance carries no
  information at the truth ([Sec. 4.5.1](#sec-mc-barycentre)).
- At the unbalanced compositions the gain at f^\star=0.10 is 0.013 to
  0.018, except for VII at the highly unbalanced composition, where it
  is zero (+0.0008 \[0.005\]) although the covariance share there is
  0.44, the largest population share of the design
  ([Sec. 4.5.2](#sec-mc-share-gain)).
- The Spearman correlation of the gain with f\_{\mathrm{cov}} is +0.57
  (EEV) and -0.07 (VII): expectation 3 does not hold under the
  population law.

#### The gain at the barycentre is a pull towards it

With equal covariances \boldsymbol\Sigma\_{B,j}=\boldsymbol\Sigma_B
(f^\star=0), the population variance is \lVert\boldsymbol
p\rVert^2\boldsymbol\Sigma_B, and \lVert\boldsymbol
p\rVert^2=1/J+\lVert\boldsymbol p-\boldsymbol p_0\rVert^2 is smallest at
the barycentre. The Fisher information is a second-order, local
quantity: at \boldsymbol p_0 the variance has a minimum, its first
derivative is zero, and so is the covariance information. The likelihood
is not flat there. Along \boldsymbol p_0+\epsilon\boldsymbol d the
variance term of the expected log-likelihood has no \epsilon^2 term and
a negative \epsilon^4 term, -G\epsilon^4\lVert\boldsymbol
d\rVert^4/(4s_0^2); away from \boldsymbol p_0 it has an \epsilon^2 term,
which is the concentration information (ledger V54d). Under the
single-cell law the variance \sum_jp_j\kappa\mathbf I=\kappa\mathbf I
does not depend on \boldsymbol p, so none of this exists.

`scripts/fig07_barycentre_check.R` tests this reading. The covariances
are equal and isotropic, and the truth moves from \boldsymbol p_0 along
the tangent direction (2,-1,-1)/\sqrt6 by a distance \delta; 0.621 and
0.792 are the moderately and highly unbalanced compositions. Each point
has N=1000 bulks.

| \delta | 0 | 0.1 | 0.2 | 0.3 | 0.4 | 0.5 | 0.621 | 0.7 | 0.792 |
|----|----|----|----|----|----|----|----|----|----|
| gain, population | -0.030 | -0.028 | -0.023 | -0.014 | -0.007 | +0.002 | +0.007 | +0.006 | -0.002 |
| Monte Carlo SE | 0.002 | 0.002 | 0.002 | 0.002 | 0.002 | 0.003 | 0.004 | 0.004 | 0.005 |
| DeCovarT closer to \boldsymbol p_0 than GLS | 0.80 | 0.79 | 0.78 | 0.74 | 0.69 | 0.65 | 0.56 | 0.51 | 0.48 |
| f\_{\mathrm{cov}} at the truth | 0 | 0.026 | 0.089 | 0.16 | 0.23 | 0.28 | 0.33 | 0.35 | 0.37 |

Table 6: Population law, equal covariances: RMSE of DeCovarT minus RMSE
of GLS at the true composition, share of bulks where DeCovarT lies
closer to the barycentre than GLS, and the covariance share at the
truth. Under the single-cell law the gain is below 2\times10^{-5} at
every \delta.

What this means:

- The 0.03 gain at the barycentre is not covariance information. The
  likelihood prefers compositions near \boldsymbol p_0, because every
  other composition predicts a larger bulk variance; DeCovarT is pulled
  towards \boldsymbol p_0 in 80% of the bulks. When the truth is
  \boldsymbol p_0, this pull works like shrinkage towards the truth.
- As the truth moves away, the pull aims at the wrong point. The gain
  falls to zero near \delta=0.5 and turns into a loss of about 0.007
  (two standard errors) at the moderately unbalanced composition.
- Over the same path f\_{\mathrm{cov}} rises from 0 to 0.37: the
  concentration signal becomes Fisher information as the truth leaves
  \boldsymbol p_0, while the shrinkage benefit disappears. Across
  scenarios, a larger share therefore goes with a smaller gain, which is
  the positive correlation of the main run.

#### Why the gain does not follow the covariance share

f\_{\mathrm{cov}} is a share of the trace of the information. The RMSE
depends on the trace of its inverse, and a term added to the information
lowers that trace according to its direction. For a rank-one term
c\boldsymbol v\boldsymbol v^\top, \operatorname{tr}\mathbf
I^{-1}-\operatorname{tr}(\mathbf I+c\boldsymbol v\boldsymbol
v^\top)^{-1}=c\\\boldsymbol v^\top\mathbf I^{-2}\boldsymbol
v/(1+c\\\boldsymbol v^\top\mathbf I^{-1}\boldsymbol v). With a one-third
share of the trace, the Cramér–Rao trace falls by 0.3% when \boldsymbol
v points along a direction the means already identify, and by 97% when
it points along a poorly identified one (ledger V54e). The concentration
signal and the VII volumes are rank-one terms of this kind.

[Fig. 10](#fig-mc-predicted) compares the observed gain with the
Cramér–Rao prediction \sqrt{\operatorname{tr}\mathbf
I\_{\mathrm{full}}^{-1}/J}-\sqrt{\operatorname{tr}\mathbf
I\_{\mathrm{mean}}^{-1}/J}.

- Under the single-cell law the two are ranked alike (Spearman 0.88 to
  0.98 at n=10^2), and the observed gain is 13% to 69% of the prediction
  at n=10^2 and 18% to 75% at n=10^3 (median ratios per family and
  composition).
- Under the population law the ranking breaks down at the unbalanced
  compositions (Spearman -0.36 to 0.63), and the gain is about 20% of
  the prediction for EEV and -5\\ for VII at the highly unbalanced
  composition. There 71% to 77% of the GLS estimates lie on a face,
  where the Cramér–Rao bound for an interior point does not apply.

### Controls and competitors

- The constant barycentre has an RMSE of 0, 0.359 and 0.458 at the three
  compositions. Firth has the lowest RMSE at the balanced composition
  (0.098 at n=10^3, EEV, against 0.137 for `lsei`) and a higher one at
  the highly unbalanced composition (0.152 against 0.107), the signature
  of shrinkage to the centre (expectation 5).
- With \boldsymbol S=\mathbf I, \boldsymbol S_W(\boldsymbol
  p_0)=\kappa\mathbf I: WLS and GLS at the barycentre reduce to `lsei`
  and give the same estimates.
- Coverage of the 95% intervals of Newton–Raphson (median over the
  scenarios of both families): Wald 0.68, 0.83, 0.93 at n=10^2,10^3,10^4
  and 0.95 under the population law; profile likelihood 0.98, 0.96, 0.96
  and 0.96; ILR 1.00, 0.97, 0.96 and 0.96; parametric bootstrap (EEV, 12
  scenarios) 0.98, 0.95, 0.95.
- Competitors (realisation 1, 200 bulks, EEV): DECALS, DWLS, DeMixSC and
  ReDeconv, which read the true moments, are within 0.03 of `lsei` (0.11
  to 0.13 at n=10^3, single cell). SCDC, MuSiC and RNA-Sieve, which read
  shifted and rounded counts, reach 0.27 to 0.71 at the unbalanced
  compositions at n=10^3, and MEAD 0.12 to 0.48. DWLS failed on 3 VII
  scenarios at n=10^2 (“Argument NA / NaN”); RLM returned no estimate
  for up to 80% of the bulks of a scenario, CIBERSORT for up to 11%.

### Diagnostic books

The fig03 books are drawn for realisation 1, one page per family and
composition, with f^\star in columns and the law and n in rows
(`figure_plot_data(benchmark, figure = "fig07")`). They are multi-page
PDFs, not embedded here:

- `output/fig07/density_visualisations/`: `mean_signature.pdf`,
  `latent_projections.pdf`, `pairwise_network_aware_distances.pdf` (here
  pairwise distances between the component laws), `scenario_metrics.pdf`
  and `scenario_metrics_table.{pdf,html}`, `loglik_surface_p.pdf`,
  `loglik_expected_surface_p.pdf` and `loglik_rgl.pdf`.
- `output/fig07/performance_visualisations/`: `heatmap_rmse.pdf`,
  `heatmap_aitchison.pdf`, `rmse_colour_aitchison_size_dots.pdf`,
  `p_hat_monte_carlo_raincloud.pdf`,
  `p_hat_monte_carlo_quantile_dots.pdf`, `ci_width_forest.pdf`,
  `wald_normality_qq.pdf`, `wald_mahalanobis_chi2_qq.pdf`,
  `estimate_agreement_hellinger_ward.pdf`, `kkt_residual_raincloud.pdf`,
  `convergence_theoretical_vs_numerical_failures.pdf`, `runtime.pdf` and
  `memory.pdf`.
- `network_topologies.pdf` is not drawn: the matched core has no gene
  network.

![Grid of 100 percent stacked bars. For the single-cell law the orange
covariance share shrinks from the n = 100 column to the n = 10,000
column at every target; the population column keeps a covariance share,
positive even at target
zero.](figures/fig07/fig07a_information_share.svg)

Figure 2: Share of the Fisher information of the contrast p_1-p_2
carried by the covariance (orange) and by the means (blue), realisation
1, at the true composition. Columns: single-cell law at
n=10^2,10^3,10^4, and the population law; rows: composition; x axis:
calibration target f^\star at n_0=1000 and the barycentre.

![Points with error bars of the RMSE difference against the covariance
share, one grey line per covariance realisation, in a grid of law and
cell count by composition, with a horizontal reference line at
zero.](figures/fig07/fig07b_delta_rmse.svg)

Figure 3: RMSE of DeCovarT (Newton–Raphson) minus RMSE of GLS frozen at
the true composition, against the realised covariance share, with \pm2
Monte Carlo standard errors (paired delta method). Grey lines join the
four targets of one covariance realisation. Columns: law and n; rows:
composition; both axes are free per panel.

![Scatter of RMSE against overlap on log scales in three panels by
composition, points coloured by covariance share on a viridis scale,
circles for the single-cell law and triangles for the population
law.](figures/fig07/fig07c_rmse_overlap.svg)

Figure 4: RMSE of DeCovarT (Newton–Raphson) against the `MixSim` overlap
of the component laws at the bulk scale, both on log scales, coloured by
the realised covariance share; filled circles: single-cell law, open
triangles: population law. One panel per composition.

![Mosaic plots: in each panel three bars of varying widths, one per cell
type, each split into a blue mean part and an orange covariance part;
the orange parts shrink from n = 100 to n = 10,000 under the single-cell
law.](figures/fig07/fig07d_information_mosaic.svg)

Figure 5: Absolute and relative information per cell type, at the true
composition. In each panel, one bar per cell type j: its width is the
information along \boldsymbol e_j-\mathbf 1/J (type j against the
others), its height splits that information into the mean part (blue)
and the covariance part (orange). Columns: law and n; rows: composition;
one page per target, here f^\star=0.10, realisation 1.

![Grid of 100 percent stacked bars for the VII arm, by law and cell
count in columns and composition in rows; the orange covariance share
shrinks with n under the single-cell
law.](figures/fig07/fig07a_information_share_vii.svg)

Figure 6: VII arm: share of the Fisher information of the contrast
p_1-p_2 carried by the covariance (orange) and by the means (blue),
realisation 1, at the true composition; layout as
[Fig. 2](#fig-mc-information).

![Points with error bars of the RMSE difference against the covariance
share for the VII arm, one grey line per realisation, by law and cell
count and by composition.](figures/fig07/fig07b_delta_rmse_vii.svg)

Figure 7: VII arm: RMSE of DeCovarT minus RMSE of GLS at the true
composition against the realised covariance share, with \pm2 Monte Carlo
standard errors; layout as [Fig. 3](#fig-mc-delta).

![Scatter of RMSE against overlap on log scales for the VII arm, three
panels by composition, coloured by covariance
share.](figures/fig07/fig07c_rmse_overlap_vii.svg)

Figure 8: VII arm: RMSE of DeCovarT against the `MixSim` overlap,
coloured by the realised covariance share; layout as
[Fig. 4](#fig-mc-overlap).

![Mosaic plots for the VII arm: three bars per panel, one per cell type,
split into mean and covariance
parts.](figures/fig07/fig07d_information_mosaic_vii.svg)

Figure 9: VII arm: information per cell type at the true composition,
f^\star=0.10, realisation 1; layout as [Fig. 5](#fig-mc-mosaic).

![Grid of scatter plots of observed against predicted RMSE difference
with a dashed identity line, EEV in blue and VII in orange, by law and
cell count and by composition.](figures/fig07/fig07e_predicted_gain.svg)

Figure 10: Observed RMSE difference (DeCovarT minus GLS at the true
composition) against the Cramér–Rao prediction
\sqrt{\operatorname{tr}\mathbf
I\_{\mathrm{full}}^{-1}/J}-\sqrt{\operatorname{tr}\mathbf
I\_{\mathrm{mean}}^{-1}/J}, one point per scenario; blue: EEV, orange:
VII; dashed line: identity. Columns: law and n; rows: composition; free
scales.

## Caveats

- A sum of Gaussian cells is Gaussian at any n; the count conversion
  used for the reference-based competitors is the only departure from
  that law.
- The per-cell variance is \kappa=1008 for means of norm 10: one cell
  says little, and the information comes from aggregation. At n=10^2 the
  hard contrast has a Cramér–Rao standard deviation of 0.33 with the
  covariance and 0.71 without it (ledger V53g); these scenarios are a
  stress regime and are not used alone to claim a gain.
- The isotropic base and flat modes are a mechanistic device.
  Covariances with a few strong directions, as in real cells, are
  studied in the [reference-estimation
  experiment](https://bastienchassagnol.github.io/DeCovarT/articles/R4-reference-estimation.md).
- Every fit reads the true moments and the true scales. Estimated
  references are the subject of the [reference-estimation
  experiment](https://bastienchassagnol.github.io/DeCovarT/articles/R4-reference-estimation.md);
  unknown scales and technical factors are a perspective of [Appendix
  S7](https://bastienchassagnol.github.io/DeCovarT/articles/S7-single-cell-network-driven.html#sec-s7-stress).

### See also

- Population scenario with gene networks:
  [§2.3](https://bastienchassagnol.github.io/DeCovarT/articles/R2-covariance-driven.md)
- Two genes, two types, single-cell law: [§2.2, single-cell
  law](https://bastienchassagnol.github.io/DeCovarT/articles/R3-bivariate-single-cell.md)
- The two laws and their information:
  [2.3](https://bastienchassagnol.github.io/DeCovarT/articles/02-3-population-single-cell-bridge.html#sec-fisher-bridge)
- Covariance structures and the target-share construction:
  [4.3](https://bastienchassagnol.github.io/DeCovarT/articles/04-3-covariance-structures.md)
- Hierarchical bridge between the laws (perspective): [Appendix
  S9](https://bastienchassagnol.github.io/DeCovarT/articles/S9-hierarchical-bridge-scenario.md)

### References

Celeux, Gilles, and Gérard Govaert. 1995. ‘Gaussian Parsimonious
Clustering Models’. *Pattern Recognition* 28 (5): 781–93.
<https://doi.org/10.1016/0031-3203(94)00125-6>.
