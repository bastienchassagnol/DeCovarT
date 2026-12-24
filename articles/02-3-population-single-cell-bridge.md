# 2.3 Population and single-cell DeCovarT: one model class, two generative mechanisms

> **Scope**
>
> DeCovarT has two bulk laws. The purified-profile (population) law of
> the [population
> vignettes](https://bastienchassagnol.github.io/DeCovarT/articles/01-1-population-generative-optimisation.md)
> has covariance \sum_jp_j^2\boldsymbol\Sigma\_{B,j}. The single-cell
> law of
> [2.1](https://bastienchassagnol.github.io/DeCovarT/articles/02-1-single-cell-generative-optimisation.md)
> and
> [2.2](https://bastienchassagnol.github.io/DeCovarT/articles/02-2-single-cell-inference.md)
> has covariance \phi\sum_jp_j\boldsymbol\Sigma\_{W,j}. This vignette
> compares them.
>
> 1.  [Sec. 1](#sec-bridge-taxonomy) names the statistical class the two
>     laws share, and the classes they do not belong to.
> 2.  [Sec. 2](#sec-bridge-mechanisms) derives each covariance from its
>     generative mechanism and asks when a random composition is worth
>     modelling.
> 3.  [Sec. 3](#sec-fisher-bridge) compares the two covariances and the
>     information they carry about the composition.

> **Notation used in this vignette**
>
> A symbol absent from these groups is defined in this vignette, with
> one meaning. The full table is the [notation
> article](https://bastienchassagnol.github.io/DeCovarT/articles/notation.md).
>
> | Symbol | Meaning |
> |----|----|
> | **Indices** |  |
> | g = 1, \ldots, G | Gene. |
> | j = 1, \ldots, J; \ell | Cell type, and a second cell type. |
> | i = 1, \ldots, N | Bulk sample. The index is dropped inside a derivation and restored in the model statements. |
> | r = 1, \ldots, R | Reference donor (replicate). |
> | c; C_j | Cell, and the number of reference cells of type j. |
>
> Indices. The scalar R is the number of reference donors. {.table
> .caption-top}
>
> | Symbol | Meaning |
> |----|----|
> | **Cell fractions** |  |
> | m\_{ji}, n_i = \sum_j m\_{ji} | Cells of type j in bulk sample i, and their total. |
> | \boldsymbol{p}\_{\cdot i} \in \Delta^{J-1} | Cell fractions, p\_{ji} = m\_{ji} / n_i. |
> | \boldsymbol{\rho}\_i \in \mathbb{R}^{J-1}^(a) | Isometric log-ratio coordinates of \boldsymbol{p}\_{\cdot i}, \boldsymbol{p}\_{\cdot i} = \operatorname{softmax}(\mathbf{V}\boldsymbol{\rho}\_i) with a Helmert basis \mathbf{V}. |
> | **Transcript content** |  |
> | \boldsymbol{q}\_{\cdot i}^(b) | Transcript fractions, q\_{ji} = p\_{ji} S_j / \sum\_\ell p\_{\ell i} S\_\ell. |
> | ^(a) An isometric log-ratio coordinate of the cell fractions. Not a correlation. |  |
> | ^(b) Content weight used when a method normalises by transcriptome size. Not the cell-fraction estimand, which remains \boldsymbol{p}. Dividing counts by library size is not an observation model: genes that share a divisor become correlated. |  |
>
> Cell fractions and transcript fractions. {.table .caption-top}
>
> | Symbol | Meaning |
> |----|----|
> | **Reference means** |  |
> | \boldsymbol{x}\_{\cdot j,i} | Purified profile of type j in sample i. |
> | x\_{gc}, \boldsymbol{x}\_{\cdot c} | Raw UMI count of gene g in reference cell c, and that cell’s count vector. |
> | \tilde{\boldsymbol{\mu}}\_{\cdot j} = C_j^{-1} \sum\_{c \in j} \boldsymbol{x}\_{\cdot c}^(a) | Per-cell mean of the raw UMI counts of the C_j reference cells of type j. |
> | S_j = \mathbf{1}^{\top} \tilde{\boldsymbol{\mu}}\_{\cdot j}^(b) | Mean transcriptome size of a type-j cell. |
> | ^(a) A tilde marks a quantity rescaled to a reference unit: per cell, or relative to the reference protocol. This mean is a mean of raw counts. It is not a library-size proportion. |  |
> | ^(b)S_j summarises the raw-count mean. It is not a divisor applied to the counts. \boldsymbol{\theta} is not used for this split. |  |
>
> Purified profiles and per-cell means of raw counts. {.table
> .caption-top}
>
> | Symbol | Meaning |
> |----|----|
> | **Within one reference** |  |
> | \boldsymbol{\mu}\_{\cdot j}, \boldsymbol{\Sigma}\_j^(a) | Mean and G \times G gene–gene covariance of a type-j profile. |
> | \boldsymbol{\Omega}\_j = \boldsymbol{\Sigma}\_j^{-1} | Precision matrix of type j. |
> | \boldsymbol{\Sigma}\_{W,j} | Within-donor cell-to-cell covariance of type j (one single-cell sample). |
> | \boldsymbol{V}\_j | Empirical covariance of type j, from its reference profiles or cells. |
> | \boldsymbol{R}\_j | Empirical correlation matrix of type j. Bold: the scalar R is the number of donors. |
> | \boldsymbol{\Delta}\_j = \operatorname{diag}(\boldsymbol{V}\_j) | Diagonal matrix of the empirical variances of type j. |
> | \lambda^(b) | Penalty of a regularised covariance or precision estimator. |
> | **Across donors or types** |  |
> | \boldsymbol{\Sigma}\_{B,j} | Between-donor covariance of type j (needs R \ge 2 donors). |
> | \boldsymbol{\Gamma}\_g^(c) | J \times J covariance across cell types for gene g. |
> | \boldsymbol{S}\_W(\boldsymbol{v}) = \sum_j v_j \boldsymbol{\Sigma}\_{W,j} | Linear covariance mixture with weights \boldsymbol{v}. |
> | \boldsymbol{S}\_B(\boldsymbol{v}) = \sum_j v_j^2 \boldsymbol{\Sigma}\_{B,j} | Quadratic covariance mixture with weights \boldsymbol{v}. |
> | ^(a)\boldsymbol{\Sigma}\_j couples genes within one cell type. |  |
> | ^(b) A penalty. The size-free expression of a cell is \boldsymbol{\lambda}\_{\cdot c}, in the technical-scale table. |  |
> | ^(c)\boldsymbol{\Gamma}\_g couples cell types within one gene. The opposite orientation from \boldsymbol{\Sigma}\_j. |  |
>
> Gene–gene covariance within a type, and variation across donors or
> types. {.table .caption-top}
>
> | Symbol | Meaning |
> |----|----|
> | **Observation** |  |
> | y\_{gi}, \boldsymbol{y}\_{\cdot i} | Bulk expression on a linear scale. |
> | \tilde{\boldsymbol{y}}\_{\cdot i} = \boldsymbol{y}\_{\cdot i} / n_i^(a) | Bulk expression per cell. |
> | \boldsymbol{T}\_{ji} = \sum\_{c=1}^{m\_{ji}} \boldsymbol{X}\_{jic} | Total expression contributed by type j to sample i. |
> | **Single-cell signatures** |  |
> | \sum_j m_j \boldsymbol{\Sigma}\_j^(b) | Covariance when counts are fixed and cells of a type are independent. |
> | **Purified profiles** |  |
> | \sum_j p_j^2 \boldsymbol{\Sigma}\_j^(c) | Covariance when each type contributes one population profile, as in a FACS or cytometry reference. |
> | ^(a) Per cell, by the number of cells. Not a division of each gene by the library total: that division induces a spurious correlation between genes. |  |
> | ^(b) Single-cell signature paradigm: the reference is the cells. |  |
> | ^(c) Purified-profile paradigm: one profile per type. The likelihood in the package fits this covariance. It is not a preferred reference over the single-cell signatures. |  |
>
> The bulk profile and the two reference paradigms. Neither is a
> gold-standard reference. {.table .caption-top}

## One model class, two members

Both laws are Gaussian, with a mean linear in the composition and a
G\times G covariance that depends on the same composition:

\boldsymbol y\mid\boldsymbol p\sim\mathcal
N_G\bigl(c\\\tilde{\boldsymbol\mu}\boldsymbol p,\\\boldsymbol
V(\boldsymbol p)\bigr), \qquad \boldsymbol V(\boldsymbol p)=
\begin{cases} \boldsymbol S_B(\boldsymbol
p)=\sum_jp_j^2\boldsymbol\Sigma\_{B,j} & \text{population},\\\[2pt\]
\phi\\\boldsymbol S_W(\boldsymbol
p)=\phi\sum_jp_j\boldsymbol\Sigma\_{W,j} & \text{single cell},
\end{cases} \tag{1}

with c=1 and the purified means \boldsymbol\mu in place of
\tilde{\boldsymbol\mu} for the population law, whose reference and bulk
share one scale. The class is a **heteroscedastic multivariate Gaussian
regression with composition-dependent mean and covariance**.[^1] The
covariance is a map from compositions to positive-definite matrices,
homogeneous of degree two in \boldsymbol p for the population law and of
degree one for the single-cell law. “Quadratic” and “linear” describe
that map. In ILR coordinates both covariances are smooth nonlinear
functions of \boldsymbol\rho.

| Model | Short name | Description |
|:---|:---|:---|
| Population | random-profile model; quadratic composition-dependent Gaussian covariance model | mean linear in \boldsymbol p; covariance \sum_jp_j^2\boldsymbol\Sigma\_{B,j}, homogeneous of degree two |
| Single cell | fixed-composition aggregation model; linear composition-dependent Gaussian covariance model | mean linear in \boldsymbol p; covariance \phi\sum_jp_j\boldsymbol\Sigma\_{W,j}, homogeneous of degree one, from sums of independent cells with fixed counts |
| Either, in ILR coordinates | ILR-parametrised composition-dependent Gaussian model | the same laws, smooth and nonlinear in \boldsymbol\rho |
| Either, geometrically | curved Gaussian exponential subfamily | [Sec. 1.1](#sec-bridge-curved) |

Table 1: Names of the two DeCovarT laws.

Write “quadratic-in-composition covariance”, not “quadratic variance
function”. The second phrase names a scalar variance that is a quadratic
function of a scalar mean, a property of some natural exponential
families, which is another object.

> **Warning 1: Distributional regression is usually scalar**
>
> GAMLSS and joint mean–dispersion models are written for a univariate
> response. Each parameter of the law (location, scale, shape) is one
> scalar with its own predictor ([Rigby and Stasinopoulos
> 2005](#ref-rigbyGeneralizedAdditiveModels2005); [Smyth
> 1989](#ref-smythGeneralizedLinearModels1989)). In DeCovarT one
> composition vector \boldsymbol p drives a G-vector mean and a full
> G\times G covariance at once, and no parameter belongs to one moment
> only. The analogy is about what varies with \boldsymbol p; the
> estimation machinery of GAMLSS does not carry over.

### A curved Gaussian family, not a generalised linear model

The G-variate normal family with free mean \boldsymbol m and covariance
\boldsymbol V is a regular exponential family. Up to the normalising
constant its log-density is (\boldsymbol V^{-1}\boldsymbol
m)^{\top}\boldsymbol y-\tfrac12\operatorname{tr}(\boldsymbol
V^{-1}\boldsymbol y\boldsymbol y^{\top}): the canonical statistic is
(\boldsymbol y,\boldsymbol y\boldsymbol y^{\top}) and the natural
parameters are (\boldsymbol V^{-1}\boldsymbol m,-\tfrac12\boldsymbol
V^{-1}). In both DeCovarT laws these natural parameters are functions of
one composition, of dimension J-1, plus the scales c and \phi for the
single-cell law. Efron calls a one-parameter subfamily of an exponential
family *curved* when the image of its natural parameter is not a
straight line, and measures the departure by a statistical curvature
\gamma\_\theta, identically zero for exponential families and only for
them ([Efron 1975,
1192–94](#ref-efronDefiningCurvatureStatistical1975)). Along a
one-parameter slice \boldsymbol p=(u,1-u) of either law, the velocity
and the acceleration of (\boldsymbol V^{-1}\boldsymbol
m,-\tfrac12\boldsymbol V^{-1}) are linearly independent, so \gamma\neq0.
With \boldsymbol V constant the acceleration vanishes and the slice is
flat (ledger V55d).

Curvature belongs to the family, not to the transformation. Writing
\boldsymbol p=\boldsymbol\psi(\boldsymbol\rho) changes the coordinates
of the curve, not the curve, so the statement holds in \boldsymbol p and
in ILR coordinates alike (V55d checks one reparametrisation).
Generically, both laws are therefore curved Gaussian exponential
subfamilies; a special set of covariances, a constant one for instance,
makes the restriction flat. Efron ties curvature to efficiency: in a
curved family the maximum-likelihood estimate loses information relative
to the full sample, of order i\_\theta\gamma\_\theta^2 in his heuristic
limit (Eq. 9.1, p. 1204; Remark 2, p. 1207, restricts the exact
statement). The curvature of DeCovarT scenarios has not been computed
here; the statement is qualitative.

**Not a generalised linear model.** A generalised linear model draws the
response from an exponential dispersion family and links its mean to a
linear predictor ([Agresti 2015, ch.
4](#ref-agrestiFoundationsLinearGeneralized2015)). Jørgensen’s
exponential dispersion model f(\boldsymbol
y;\lambda,\boldsymbol\theta)=a(\lambda,\boldsymbol
y)\exp\[\lambda\\\boldsymbol
y^{\top}\boldsymbol\theta-\kappa(\boldsymbol\theta)\\\], with dispersion
\sigma^2=1/\lambda, has covariance \sigma^2V(\boldsymbol\mu) and, at
fixed dispersion, a log-density linear in \boldsymbol y ([Jørgensen
1987](#ref-jorgensenExponentialDispersionModels1987), Eq. 1.1, p. 127,
and p. 130). In both DeCovarT laws the coefficient -\tfrac12\boldsymbol
V(\boldsymbol p)^{-1} of \boldsymbol y\boldsymbol y^{\top} changes with
\boldsymbol p (ledger V55g), so neither law is an exponential dispersion
model and the Gaussian maximum-likelihood fit is not a generalised
linear model. Plugging in \hat{\boldsymbol\Sigma}\_{W,j} or a shrinkage
level does not change this: the covariance of \boldsymbol y still moves
with \boldsymbol p. Two weaker statements are correct ([GLM
view](https://bastienchassagnol.github.io/DeCovarT/articles/01-2-population-inference.html#sec-glm)).
The mean uses an inverse link on the parameter, not a transformed
response. The moment-based quasi-score with working covariance
\phi\boldsymbol S_W(\boldsymbol p) is a multivariate quasi-likelihood
with a matrix-valued variance function. Jørgensen’s small-dispersion
asymptotics are stated for exponential dispersion models; DeCovarT
borrows them by analogy ([small
dispersion](https://bastienchassagnol.github.io/DeCovarT/articles/02-2-single-cell-inference.html#sec-sc-small-dispersion)).

![Diagram. A top box names the class: heteroscedastic multivariate
Gaussian regression with composition-dependent mean and covariance, y
given p normal with mean c mu tilde p and covariance V of p. Two arrows
labelled member lead to a left box, the random-profile population model,
y equals the sum of p_j Z_j with covariance the sum of p_j squared
Sigma_B j, degree two, and a right box, the fixed-composition
aggregation single-cell model, y equals a times the sum of n p_j cells
per type with covariance phi times the sum of p_j Sigma_W j, degree one.
A dashed arrow labelled labels drawn leads from the right box to a
dashed box, mixture of cells with random labels as in RNA-Sieve, which
adds n times the sum of p_j delta_j delta_j transposed. Arrows labelled
generically lead from both middle boxes to a bottom box: curved Gaussian
exponential subfamily in any parametrisation, p or ILR; both natural
parameters move with p; not a GLM.](figures/tikz/fig-model-taxonomy.svg)

Figure 1: The two DeCovarT laws as members of one class. Solid arrows
read “is a member of” (down from the top box) and “is generically a”
(down to the bottom box). The dashed box is the cell-level alternative
in which each cell draws its type: it keeps the single-cell mean but
adds the spread of the type means,
\boldsymbol\delta_j=\tilde{\boldsymbol\mu}\_{\cdot
j}-\tilde{\boldsymbol\mu}\boldsymbol p
([Sec. 2.1](#sec-bridge-random-composition)).

## Random profiles and fixed-composition aggregation

Each power of p_j comes from a generative mechanism.

**Random profiles.** Let \boldsymbol Z_j\sim\mathcal
N_G(\boldsymbol\mu\_{\cdot j},\boldsymbol\Sigma\_{B,j}), independent
across types, be one population profile per type, and \boldsymbol
y=\sum_jp_j\boldsymbol Z_j. Then \mathbb E\boldsymbol
y=\boldsymbol\mu\boldsymbol p and \operatorname{Cov}\boldsymbol
y=\sum_jp_j^2\boldsymbol\Sigma\_{B,j}: multiplying a random vector by
p_j multiplies its covariance by p_j^2.

**Fixed-composition aggregation.** Let the bulk hold m_j=np_j cells of
type j, with cells \boldsymbol X\_{jc} independent, of mean
\tilde{\boldsymbol\mu}\_{\cdot j} and covariance
\boldsymbol\Sigma\_{W,j}, and let \boldsymbol y=a\sum_j\sum\_{c\le
m_j}\boldsymbol X\_{jc}. Then \mathbb E\boldsymbol
y=an\\\tilde{\boldsymbol\mu}\boldsymbol
p=c\\\tilde{\boldsymbol\mu}\boldsymbol p and
\operatorname{Cov}\boldsymbol
y=a^2\sum_jm_j\boldsymbol\Sigma\_{W,j}=\phi\boldsymbol S_W(\boldsymbol
p): independent cells add their covariances once each.

\text{random profiles weighted by }p_j\\ \Rightarrow\\
p_j^{2}\boldsymbol\Sigma\_{B,j}, \qquad \text{a fixed number }np_j\text{
of independent cells added}\\ \Rightarrow\\
np_j\boldsymbol\Sigma\_{W,j}. \tag{2}

Both rows are special cases of one identity for a sum of dependent
summands ([master
identity](https://bastienchassagnol.github.io/DeCovarT/articles/02-1-single-cell-generative-optimisation.html#sec-master-identity));
the four generative stories, from a mixture of cells to population
profiles, are drawn in
[2.1](https://bastienchassagnol.github.io/DeCovarT/articles/02-1-single-cell-generative-optimisation.html#sec-mixture-convolution).
Published precedents follow the same split. The cross-subject variance
of `MuSiC` ([Wang et al. 2019](#ref-wangBulkTissueCell2019)), the
subject-level profiles of `DECALS` ([Cai et al.
2024](#ref-caiStatisticalInferenceCelltype2024), Eq. 5) and of `MEAD`
([Xie et al. 2026](#ref-xieStatisticalInferenceCell2026), Eq. 4, p. 6)
are random profiles, quadratic in \boldsymbol p. `ReDeconv` sums fixed
numbers of cells and is linear ([Lu et al.
2025](#ref-luTranscriptomeSizeMatters2025))
([review](https://bastienchassagnol.github.io/DeCovarT/articles/05-1-review-distribution-aware.html#sec-redeconv)).
Two extensions of the population law, cross-type dependence and a random
composition across samples, are in the [population
appendix](https://bastienchassagnol.github.io/DeCovarT/articles/01-1-population-generative-optimisation.html#sec-pop-improve).

### Fixed or random composition: what random labels buy

Fixed counts are a modelling choice. Two different random compositions
could replace them.

1.  **Labels within one bulk.** Each of the n cells draws its type from
    \boldsymbol p, so the counts are \boldsymbol
    m\sim\operatorname{Multinomial}(n,\boldsymbol p). This is the
    `RNA-Sieve` model, whose cell follows the mixture
    \rho_g=\sum_k\alpha_k\nu\_{g,k} ([Erdmann-Pham et al.
    2021](#ref-erdmann-phamLikelihoodbasedDeconvolutionBulk2021), Eq.
    2).
2.  **Composition across bulks.** The composition of bulk i is itself
    drawn, \boldsymbol p\_{\cdot i}\sim Dirichlet or logistic-normal.
    This is the level of `MEAD`’s composition regression ([Xie et al.
    2026, sect. 5](#ref-xieStatisticalInferenceCell2026)) and of the
    two-arm model of
    [2.2](https://bastienchassagnol.github.io/DeCovarT/articles/02-2-single-cell-inference.html#sec-sc-groups).

**The estimand.** With fixed counts the target is the realised fraction
m_j/n of the bulk at hand, the biological quantity of that sample. With
random labels it is the probability p_j that generated the labels. The
two differ by \operatorname{Var}(m_j/n)=p_j(1-p_j)/n (ledger V55i): a
standard deviation of 0.003 for p_j=0.1 and n=10^4 cells, below every
deconvolution error reported in these vignettes. A Dirichlet-multinomial
composition inflates the count variance by (n+\alpha_0)/(1+\alpha_0),
about n/(1+\alpha_0) for large n: the spread of the fractions then stays
of order 1/\sqrt{1+\alpha_0} whatever the number of cells. That is
variation between bulks (level 2), not within one.

**What random labels add to the likelihood.** By the law of total
covariance, n cells with random labels have covariance
n\bigl\\\boldsymbol S_W(\boldsymbol
p)+\sum_jp_j\boldsymbol\delta_j\boldsymbol\delta_j^{\top}\bigr\\, with
\boldsymbol\delta_j=\tilde{\boldsymbol\mu}\_{\cdot
j}-\tilde{\boldsymbol\mu}\boldsymbol p, and its diagonal is
`RNA-Sieve`’s variance (Eq. 7) (ledger V55a). The spread term depends on
\boldsymbol p, so it carries information about the composition, but only
as long as the label model is right. Add it when the draw of the cells
is itself random at the scale of the data: bulks of a few cells,
subsampled pseudo-bulks, or spatial spots. For a bulk of thousands of
cells, conditioning on \boldsymbol m costs nothing and keeps the
estimand per sample. Level 2 is a different matter: a random composition
across bulks models biological variation between individuals, and
belongs to the group analysis, not to the likelihood of one bulk.

**Why mixture-model theory does not transfer.** In a finite mixture
model, the n observations are seen one by one, their number is known and
fixed, and the likelihood factorises over them. The whole sample is then
the sufficient statistic, and the usual results rely on it:
identifiability of the mixture, the EM algorithm with the labels as
missing data, the asymptotics in n. A bulk observes only the sum of its
cells, and n is unknown, absorbed into c and \phi. Its law is the n-fold
convolution of the cell mixture, not the mixture. The “mixture” of
`RNA-Sieve` is a statement about one cell, not about the observation,
and the results that need the individual cells do not apply.

## Population and single-cell variance: the bridge

The purified-profile (population) model and the single-cell model are
two stochastic objects, not one model under two notations. This section
compares them on the per-cell scale, \tilde{\boldsymbol y}=\boldsymbol
y/c, with the composition fixed: m_j=np_j cells of type j, no draw of
the counts. It then gives the expected information of the composition
under each law, the part of it carried by the covariance, and the
estimators that separate that part from the mean.

### Two laws, one anchor, one limit

A population reference supplies one profile per type, mixed with weights
p_j; a single-cell reference supplies n independent cells, averaged. On
the per-cell scale,

\boldsymbol V\_{\mathrm{pop}}(\boldsymbol p)=\boldsymbol S_B(\boldsymbol
p)=\sum_jp_j^2\boldsymbol\Sigma\_{B,j}, \qquad \boldsymbol
V\_{\mathrm{sc}}(\boldsymbol p)=\frac1n\boldsymbol S_W(\boldsymbol
p)=\frac1n\sum_jp_j\boldsymbol\Sigma\_{W,j}, \tag{3}

with derivatives \partial\boldsymbol V\_{\mathrm{pop}}/\partial
p_j=2p_j\boldsymbol\Sigma\_{B,j} and \partial\boldsymbol
V\_{\mathrm{sc}}/\partial p_j=\boldsymbol\Sigma\_{W,j}/n. The first is
quadratic in \boldsymbol p, the second linear: replacing p_j^2 by p_j
changes the stochastic object, so the two simulations need not agree.

**Anchor.** The two covariances can be made equal at one declared
composition \boldsymbol p_0 by
\boldsymbol\Sigma\_{W,j}=np\_{0j}\boldsymbol\Sigma\_{B,j}: \boldsymbol
V\_{\mathrm{sc}}(\boldsymbol
p_0)=\sum_jp\_{0j}^2\boldsymbol\Sigma\_{B,j}=\boldsymbol
V\_{\mathrm{pop}}(\boldsymbol p_0). Their derivatives at \boldsymbol p_0
are then p\_{0j}\boldsymbol\Sigma\_{B,j} and
2p\_{0j}\boldsymbol\Sigma\_{B,j}: the anchor matches the noise level,
not the covariance information, which is four times larger under the
population law at \boldsymbol p_0 (ledger V52a). In every tangent
direction, the population derivative is twice the single-cell derivative
at \boldsymbol p_0, so the covariance information, quadratic in that
derivative, is four times larger. Matching the derivatives instead
(\boldsymbol\Sigma\_{W,j}=2np\_{0j}\boldsymbol\Sigma\_{B,j}) doubles the
covariance. No fixed \boldsymbol\Sigma\_{W,j} turns a linear function of
\boldsymbol p into a quadratic one on the whole simplex. The
impossibility reflects what the two references measure, one profile per
type against many cells per type; neither model is at fault.

With f^{\star} the single-cell covariance share at the anchor, the
population share is f\_{\mathrm{pop}}=4f^{\star}/(1+3f^{\star}) (ledger
V47b). The checked values are f\_{\mathrm{pop}}=0.093, 0.174 and 0.308
for f^{\star}=0.025, 0.05 and 0.10 (ledger V57l).

**Limit.** With R\ge2 biological replicates both layers are present
([2.1](https://bastienchassagnol.github.io/DeCovarT/articles/02-1-single-cell-generative-optimisation.html#eq-av-four-layer)).
On the per-cell scale, without the bulk residual,

\boldsymbol V\_{\mathrm{hier}}(\boldsymbol p;n)=\boldsymbol
S_B(\boldsymbol p)+\frac1n\boldsymbol S_W(\boldsymbol p)
\longrightarrow\boldsymbol V\_{\mathrm{pop}}(\boldsymbol
p)\qquad(n\to\infty) \tag{4}

at every composition, not only at an anchor (ledger V52b). The
population model is the large-n limit of the hierarchical one, and the
single-cell model is its \boldsymbol\Sigma\_{B,j}=\boldsymbol 0 case.
The advanced simulation experiment
([R3-advanced-simulation](https://bastienchassagnol.github.io/DeCovarT/articles/R3-advanced-simulation.md))
fits the single-cell law only; the hierarchical bridge is a perspective
([S9](https://bastienchassagnol.github.io/DeCovarT/articles/S9-hierarchical-bridge-scenario.md)).

![Diagram. A top box, the hierarchical law with covariance S_B of p plus
S_W of p over n, leads by solid arrows to two boxes: the population law,
sum of p_j squared Sigma_B j, with derivative 2 p_j Sigma_B j, reached
as n tends to infinity; and the single-cell law, sum of p_j Sigma_W j
over n, with derivative Sigma_W j over n, reached when Sigma_B is zero.
Dashed arrows from both lead to a bottom box: the anchor Sigma_W j
equals n p0 j Sigma_B j gives equal covariances at p0 with derivatives
in the ratio one to two.](figures/tikz/fig-variance-bridge.svg)

Figure 2: Bridge between the population and single-cell covariances, per
cell. Solid arrows: special cases of the hierarchical law (a limit in
the number of cells n, and no between-replicate layer). Dashed arrows:
the anchor that equates the two covariances at one composition
\boldsymbol p_0 without equating their derivatives.

### Expected information under the two laws

For a Gaussian model \boldsymbol y\sim\mathcal N\\\boldsymbol
m(\boldsymbol\theta),\boldsymbol V(\boldsymbol\theta)\\, the expected
information splits into a Mahalanobis term and a covariance-derivative
term ([Sec. 3.5](#sec-bridge-mahalanobis)),

I\_{ab}=\boldsymbol m_a^{\top}\boldsymbol V^{-1}\boldsymbol m_b
+\tfrac12\operatorname{tr}\bigl(\boldsymbol V^{-1}\boldsymbol
V_a\boldsymbol V^{-1}\boldsymbol V_b\bigr). \tag{5}

Under the population law, with \boldsymbol\Omega=\boldsymbol
S_B(\boldsymbol p)^{-1},
I^{\mathrm{pop}}\_{jk}=\tilde{\boldsymbol\mu}\_{\cdot
j}^{\top}\boldsymbol\Omega\tilde{\boldsymbol\mu}\_{\cdot k}
+2p_jp_k\operatorname{tr}(\boldsymbol\Omega\boldsymbol\Sigma\_{B,j}\boldsymbol\Omega\boldsymbol\Sigma\_{B,k})
([population
inference](https://bastienchassagnol.github.io/DeCovarT/articles/01-2-population-inference.md)).
Under the single-cell law on the bulk scale, \boldsymbol y\sim\mathcal
N(c\tilde{\boldsymbol\mu}\boldsymbol p,\phi\boldsymbol S_W(\boldsymbol
p)), with the scales known,

I^{\mathrm{sc}}\_{jk}=\frac{c^2}{\phi}\\\tilde{\boldsymbol\mu}\_{\cdot
j}^{\top}\boldsymbol S_W^{-1}\tilde{\boldsymbol\mu}\_{\cdot k}
+\frac12\operatorname{tr}\bigl(\boldsymbol
S_W^{-1}\boldsymbol\Sigma\_{W,j}\boldsymbol
S_W^{-1}\boldsymbol\Sigma\_{W,k}\bigr), \qquad
\frac{c^2}{\phi}=\frac{(an)^2}{a^2n}=n \tag{6}

(ledger V52c). Along a contrast \boldsymbol d (\mathbf
1^{\top}\boldsymbol d=0),

I\_{\mathrm{Mah}}(\boldsymbol d)=n\\(\tilde{\boldsymbol\mu}\boldsymbol
d)^{\top}\boldsymbol S_W^{-1}(\tilde{\boldsymbol\mu}\boldsymbol d),
\qquad I\_{\mathrm{cov}}(\boldsymbol d)=\frac12\Bigl\lVert\boldsymbol
S_W^{-1/2}\Bigl(\sum_jd_j\boldsymbol\Sigma\_{W,j}\Bigr)\boldsymbol
S_W^{-1/2}\Bigr\rVert_F^2 . \tag{7}

The Mahalanobis term grows with the number of cells; the
covariance-derivative term does not depend on it, so the ratio
I\_{\mathrm{cov}}/I\_{\mathrm{Mah}} is O(1/n). More cells make the means
more precise; they do not strengthen the covariance-specific
information. A bulk of thousands of cells is therefore dominated by the
Mahalanobis term unless the per-cell covariances are large compared with
the gaps between the mean profiles
([4.3](https://bastienchassagnol.github.io/DeCovarT/articles/04-3-covariance-structures.html#sec-cs-fcov)).
[`fisher_split()`](https://bastienchassagnol.github.io/DeCovarT/reference/fisher_split.md)
and
[`expected_fisher_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/expected_fisher_single_cell.md)
return both parts under either law.

**The variance scale is subtler than more noise.** If \phi multiplies
the whole covariance at a fixed c, \boldsymbol V=\phi\boldsymbol
S_W(\boldsymbol p), then I\_{\mathrm{Mah}}\propto1/\phi while \phi
cancels from I\_{\mathrm{cov}}. With a second layer, \boldsymbol
V=\phi\boldsymbol S_W(\boldsymbol p)+\boldsymbol D or c^2\boldsymbol
S_B(\boldsymbol p)+\phi\boldsymbol S_W(\boldsymbol p)+\boldsymbol D, the
cancellation is lost: \boldsymbol V^{-1} and \partial\boldsymbol
V/\partial p_j both change with \phi, and no monotone statement holds
for the covariance part. A diagonal bulk residual \boldsymbol D can be
confounded with \phi unless it is constrained. TODO: a simulation arm
with a non-zero diagonal residual \boldsymbol D; the advanced simulation
sets \boldsymbol D=\boldsymbol 0.

**Estimated scales.** When c and \phi are estimated with \boldsymbol p,
the information left for the composition is the Schur complement
I\_{\mathrm{eff}}=I\_{pp}-I\_{p\eta}I\_{\eta\eta}^{-1}I\_{\eta p}, with
the cross terms I\_{p_jc}=c\\\tilde{\boldsymbol\mu}\_{\cdot
j}^{\top}\boldsymbol S_W^{-1}\tilde{\boldsymbol\mu}\boldsymbol p/\phi
and I\_{p_j\phi}=\operatorname{tr}(\boldsymbol
S_W^{-1}\boldsymbol\Sigma\_{W,j})/(2\phi)
([inference](https://bastienchassagnol.github.io/DeCovarT/articles/02-2-single-cell-inference.html#sec-sc-information)).
The efficient information does not depend on the capture ratio (ledger
V52d); `expected_fisher_single_cell(nuisance = "free")` returns it.
Simulations that compare the two laws use known plug-in scales first, so
that this loss does not hide the comparison, and report the efficient
information beside.

**Congruence under a change of coordinates.** Let \boldsymbol
p=\boldsymbol h(\boldsymbol\rho)=\operatorname{softmax}(\mathbf
V\boldsymbol\rho) be the ILR transformation, with Jacobian \mathbf
J_h=(\operatorname{diag}\boldsymbol p-\boldsymbol p\boldsymbol
p^{\top})\mathbf V. Both parts of [Eq. 5](#eq-bridge-gaussian-fisher)
transform by congruence,

\mathbf I\_{\rho}^{\mathrm{Mah}}=\mathbf J_h^{\top}\mathbf
I_p^{\mathrm{Mah}}\mathbf J_h, \qquad \mathbf
I\_{\rho}^{\mathrm{cov}}=\mathbf J_h^{\top}\mathbf
I_p^{\mathrm{cov}}\mathbf J_h . \tag{8}

The curvature of the softmax does not break the split: the
second-derivative term of \boldsymbol h in the observed Hessian vanishes
in expectation, because the score has mean zero. The ledger check V57e
computes the information directly from the derivatives in
\boldsymbol\rho and recovers [Eq. 8](#eq-congruence) to 10^{-30} with 40
digits.
[`fisher_split()`](https://bastienchassagnol.github.io/DeCovarT/reference/fisher_split.md)
returns the two parts in the \boldsymbol p coordinates (V47a, V51b).
Congruence is a change of coordinates of the Fisher information. Traces
and trace ratios are invariant only when \mathbf J_h is orthogonal up to
scale, so a covariance share computed in \boldsymbol\rho differs in
general from the one in \boldsymbol p.

### Two sources of covariance information

The covariance-derivative term of [Eq. 5](#eq-bridge-gaussian-fisher)
has a different origin under each law. Take equal type covariances,
\boldsymbol\Sigma\_{B,j}=\boldsymbol\Sigma\_{W,j}=\sigma^2\mathbf I_G.
The single-cell covariance \boldsymbol S_W(\boldsymbol
p)/n=\sigma^2\mathbf I/n does not move with \boldsymbol p, and its
covariance information is zero. The population covariance \boldsymbol
S_B(\boldsymbol p)=\lVert\boldsymbol p\rVert^2\sigma^2\mathbf I still
depends on the composition through its concentration \lVert\boldsymbol
p\rVert^2=\sum_jp_j^2, and in the tangent coordinates \boldsymbol
p=\boldsymbol p_0+\mathbf B\boldsymbol\eta,

\mathbf I_T^{\mathrm{cov,pop}}=\frac{2G}{\lVert\boldsymbol
p\rVert^4}\\(\mathbf B^{\top}\boldsymbol p)(\mathbf B^{\top}\boldsymbol
p)^{\top}, \tag{9}

a matrix of rank one, zero at the barycentre, and independent of
\sigma^2 (ledger V53f).

> **Note 1: Single cell needs different covariances; the population law
> does not**
>
> - Under the single-cell law, \partial\boldsymbol S_W/\partial
>   p_j=\boldsymbol\Sigma\_{W,j}: the covariance carries information
>   about the composition only through the differences between the type
>   covariances. Types with the same covariance are separated by their
>   means alone.
> - Under the population law, \partial\boldsymbol S_B/\partial
>   p_j=2p_j\boldsymbol\Sigma\_{B,j}: the quadratic weights give a
>   concentration signal even when every type has the same covariance
>   ([Eq. 9](#eq-bridge-concentration)). This signal is one direction of
>   the simplex, the one that changes \lVert\boldsymbol p\rVert^2, and
>   vanishes at the barycentre.
> - A large covariance share f\_{\mathrm{cov}} under the population law
>   can therefore come from that single direction. The advanced
>   simulation reports the share along each contrast, not the trace: a
>   large share does not mean that every contrast is identified.

For J=3, the flat-mode EEV covariance is isotropic at the barycentre but
the Mahalanobis term is not, because types 1 and 2 are close (cosine
0.8). The contrast p_1-p_2 carries 15% of the Mahalanobis term, and 27%
of its information comes from the covariance (ledger V53g).

At an anchor \boldsymbol p_0=\mathbf 1/J and
\boldsymbol\Sigma\_{B,j}=\boldsymbol\Sigma\_{W,j}/(n_0p\_{0j}), both
laws give the same bulk distribution at n=n_0, the same Mahalanobis
term, and the population law four times the covariance information. A
single-cell share f at n_0 is then a population share 4f/(1+3f), and a
single-cell share f/\\f+(1-f)n/n_0\\ at n cells (ledger V53e, V52f).

### Absolute and relative information, interactively

The two widgets below use the closed forms of the flat-mode EEV family
([4.3](https://bastienchassagnol.github.io/DeCovarT/articles/04-3-covariance-structures.html#sec-cs-eev-flat)):
isotropic base, two flat modes, G=20, three types, mean Gram with
cosines c\_{12} and 0.1. The first gives the calibration and the
Cramér–Rao standard deviation of the hard contrast (p_1-p_2)/\sqrt2 at
the barycentre (ledger V53c, V53d, V53g); the bounds are local and
asymptotic, not predictions of a constrained finite-sample error.

Show the code

``` js
viewof calib = Inputs.form({
  fmax: Inputs.range([0.01, 0.5], {value: 0.10, step: 0.01, label: "Largest target f*"}),
  pos: Inputs.range([0.3, 0.95], {value: 0.7, step: 0.05, label: "t / t_max"}),
  n0: Inputs.select([100, 1000, 10000], {value: 1000, label: "Calibration n0"}),
  logn: Inputs.range([1, 5], {value: 3, step: 0.1, label: "log10 bulk size n"}),
  c12: Inputs.range([0.5, 0.95], {value: 0.8, step: 0.05, label: "Cosine of types 1 and 2"})
})
```

Show the code

``` js
calibOut = {
  const G = 20, f = calib.fmax, n = 10 ** calib.logn;
  const T = 3 - (3 + 2 * (calib.c12 + 0.2)) / 3;   // tangent trace of the Gram
  const hard = 1 - calib.c12;                       // Gram along (1, -1, 0)/sqrt(2)
  const tl2 = (calib.pos * Math.sqrt(3 * G / 2)) ** 2;
  const kappa = calib.n0 * 100 * T * f / ((1 - f) * tl2);  // ||mu_j||^2 = 100
  const meanTrace = (n / calib.n0) * (1 - f) * tl2 / f;
  const meanHard = meanTrace * hard / T;
  const sd = x => 1 / Math.sqrt(x);
  const curve = d3.range(1, 5.01, 0.05).map(l => {
    const m = (10 ** l / calib.n0) * (1 - f) * tl2 * hard / (f * T);
    return [{n: 10 ** l, sd: sd(m), info: "means only"}, {n: 10 ** l, sd: sd(m + tl2 / 2), info: "means and covariances"}];
  }).flat();
  return {kappa, cond: (1 + calib.pos) / (1 - calib.pos), meanTrace, covTrace: tl2,
          sdMean: sd(meanHard), sdFull: sd(meanHard + tl2 / 2), share: (tl2 / 2) / (meanHard + tl2 / 2), n, curve};
}
```

Show the code

``` js
html`<p>Per-cell inflation κ = <b>${calibOut.kappa.toFixed(0)}</b>; condition number of every Σ<sub>W,j</sub> = <b>${calibOut.cond.toFixed(2)}</b>;
at n = ${Math.round(calibOut.n)}: mean trace ${calibOut.meanTrace.toFixed(1)}, covariance trace ${calibOut.covTrace.toFixed(1)} (at the largest target);
hard contrast: covariance share ${(100 * calibOut.share).toFixed(1)}%, Cramér–Rao SD ${calibOut.sdMean.toFixed(3)} (means only) and ${calibOut.sdFull.toFixed(3)} (full).</p>`
```

Show the code

``` js
Plot.plot({
  width: 640, height: 300, grid: true,
  x: {type: "log", label: "Cells per bulk n"},
  y: {type: "log", label: "Cramér–Rao SD of (p1 − p2)/√2"},
  color: {domain: ["means only", "means and covariances"], range: ["#1D4E89", "#D55E00"], legend: true},
  marks: [
    Plot.line(calibOut.curve, {x: "n", y: "sd", stroke: "info", strokeWidth: 2}),
    Plot.ruleX([calibOut.n], {stroke: "#555", strokeDasharray: "4,3"})
  ]
})
```

The second widget sets one target f^\star at n_0 and follows the
covariance share under each law as n changes (left). The right panel
adds the reference: with C_j cells per type, the discrepancy between a
bulk per cell and its plug-in mean has variance
\sum_jp_j\sigma^2/n+\sum_jp_j^2\sigma^2/C_j
([3.1](https://bastienchassagnol.github.io/DeCovarT/articles/03-1-feature-selection.html#eq-fs-var-d),
ledger V31a). The reference term dominates once n\>\sum_j
p_j\big/\sum_jp_j^2/C_j: a deep bulk is no more precise than its
reference.

Show the code

``` js
viewof share = Inputs.form({
  f: Inputs.range([0, 0.5], {value: 0.10, step: 0.005, label: "Target f* at n0"}),
  n0: Inputs.select([100, 1000, 10000], {value: 1000, label: "Calibration n0"}),
  comp: Inputs.select(new Map([["balanced", [1/3, 1/3, 1/3]], ["moderately unbalanced", [0.8405, 0.0797, 0.0797]], ["highly unbalanced", [0.9804, 0.0098, 0.0098]]]), {label: "Composition"}),
  logC: Inputs.range([1, 3.5], {value: 2, step: 0.1, label: "log10 reference cells per type C_j"})
})
```

Show the code

``` js
{
  const ns = d3.range(1, 5.01, 0.05).map(l => 10 ** l);
  const f = share.f, fpop = 4 * f / (1 + 3 * f);
  const shares = ns.flatMap(n => [
    {n, value: f / (f + (1 - f) * n / share.n0), law: "single cell"},
    {n, value: fpop, law: "population"}
  ]);
  const C = 10 ** share.logC, p = share.comp;
  const refTerm = d3.sum(p, q => q * q / C);
  const terms = ns.flatMap(n => [
    {n, value: 1 / n, term: "bulk, Σ p_j / n"},
    {n, value: refTerm, term: "reference, Σ p_j² / C_j"}
  ]);
  const left = Plot.plot({
    width: 330, height: 280, grid: true,
    x: {type: "log", label: "Cells per bulk n"},
    y: {domain: [0, 1], label: "Covariance share f_cov", tickFormat: "%"},
    color: {domain: ["single cell", "population"], range: ["#1D4E89", "#D55E00"], legend: true},
    marks: [Plot.line(shares, {x: "n", y: "value", stroke: "law", strokeWidth: 2}),
            Plot.ruleX([share.n0], {stroke: "#555", strokeDasharray: "4,3"})]
  });
  const right = Plot.plot({
    width: 330, height: 280, grid: true,
    x: {type: "log", label: "Cells per bulk n"},
    y: {type: "log", label: "Variance per gene (σ² = 1)"},
    color: {domain: ["bulk, Σ p_j / n", "reference, Σ p_j² / C_j"], range: ["#1D4E89", "#7A7A7A"], legend: true},
    marks: [Plot.line(terms, {x: "n", y: "value", stroke: "term", strokeWidth: 2}),
            Plot.ruleX([1 / refTerm], {stroke: "#555", strokeDasharray: "4,3"})]
  });
  return html`<div style="display:flex;flex-wrap:wrap;gap:12px">${left}${right}</div>
  <p>Population share ${(100 * fpop).toFixed(1)}% at every n; the reference term equals the bulk term at n = ${Math.round(1 / refTerm)}.</p>`;
}
```

### The likelihood as a Mahalanobis distance plus a log-determinant

The log-likelihood of the single-cell law is a log-determinant plus a
squared Mahalanobis distance. With \boldsymbol r_i=\boldsymbol y\_{\cdot
i}-\boldsymbol m_i and \boldsymbol W_i=\boldsymbol\Sigma_i^{-1},

\ell_i=-\frac
G2\log2\pi-\frac12\log\det\boldsymbol\Sigma_i-\frac12\\D_M^2, \qquad
D_M^2=\boldsymbol r_i^{\top}\boldsymbol W_i\boldsymbol r_i . \tag{10}

Differentiating splits the score in two,

\frac{\partial\ell_i}{\partial p\_{ji}}=
\underbrace{\partial_j\boldsymbol m_i^{\top}\boldsymbol W_i\boldsymbol
r_i}\_{\text{GLS quasi-score}} +\underbrace{\tfrac12\bigl\\\boldsymbol
r_i^{\top}\boldsymbol W_i\partial_j\boldsymbol\Sigma_i\boldsymbol
W_i\boldsymbol r_i -\operatorname{tr}(\boldsymbol
W_i\partial_j\boldsymbol\Sigma_i)\bigr\\}\_{\text{covariance score}} .
\tag{11}

The first term comes from D_M^2 at fixed weights. The second comes from
the determinant and from the dependence of \boldsymbol W_i on
\boldsymbol p. The two terms are uncorrelated and the second has mean
zero, so the expected information splits into the Mahalanobis term and
the covariance-derivative term of [Eq. 5](#eq-bridge-gaussian-fisher)
(ledger V47a, V23a).

Along a contrast \boldsymbol d, the derivatives are
\partial\_{\boldsymbol d}\boldsymbol
m_i=c_i\tilde{\boldsymbol\mu}\boldsymbol d and \partial\_{\boldsymbol
d}\boldsymbol\Sigma_i=\phi_i\boldsymbol S_W(\boldsymbol d), and the
weight is \boldsymbol W_i=\boldsymbol S_W(\boldsymbol p)^{-1}/\phi_i.
Hence

I^{\mathrm{Mah}}\_{\boldsymbol
d}=\frac{c_i^2}{\phi_i}(\tilde{\boldsymbol\mu}\boldsymbol
d)^{\top}\boldsymbol S_W^{-1}(\tilde{\boldsymbol\mu}\boldsymbol
d)=n_i\\\Delta_M^2(\boldsymbol d), \qquad I^{\mathrm{cov}}\_{\boldsymbol
d}=\tfrac12\operatorname{tr}\bigl\[\\\boldsymbol S_W(\boldsymbol
p)^{-1}\boldsymbol S_W(\boldsymbol d)\\^2\bigr\], \tag{12}

where \Delta_M^2(\boldsymbol d)=(\tilde{\boldsymbol\mu}\boldsymbol
d)^{\top}\boldsymbol S_W(\boldsymbol
p)^{-1}(\tilde{\boldsymbol\mu}\boldsymbol d) is the Mahalanobis
separation of the contrast. For J=2 and \boldsymbol d=(1,-1) it is the
separation between the two mean profiles. The scale \phi_i cancels from
I^{\mathrm{cov}}\_{\boldsymbol d}, so that term does not depend on n_i,
and

\frac{I^{\mathrm{cov}}\_{\boldsymbol d}}{I^{\mathrm{Mah}}\_{\boldsymbol
d}} =\frac{\operatorname{tr}\bigl\[\\\boldsymbol S_W^{-1}\boldsymbol
S_W(\boldsymbol d)\\^2\bigr\]}{2n_i\\\Delta_M^2(\boldsymbol d)}=O(1/n_i)
\tag{13}

(ledger V47b).

Iterated generalised least squares (IRLS, weights recomputed at the
current \boldsymbol p\_{\cdot i}) uses only the quasi-score. Its
asymptotic variance is (I^{\mathrm{Mah}})^{-1}, against
(I^{\mathrm{Mah}}+I^{\mathrm{cov}})^{-1} for the maximum likelihood
estimate. As n_i\to\infty, DeCovarT and a GLS with the full covariance,
re-evaluated at each iteration, therefore agree to first order
([small-dispersion
theorem](https://bastienchassagnol.github.io/DeCovarT/articles/02-2-single-cell-inference.html#thm-sc-small-dispersion)).
The link with robust regression follows: the same IRLS solves the same
problem once the Mahalanobis distance dominates the determinant. At a
small n_i the covariance-derivative term is not negligible, as the
boundary example of the [population inference
vignette](https://bastienchassagnol.github.io/DeCovarT/articles/01-2-population-inference.html#nte-nonconcave-boundary)
shows.

`MuSiC` is rung 2 of the ladder: weighted least squares with diagonal
weights recomputed after a first fit
([`MuSiC`](https://bastienchassagnol.github.io/DeCovarT/articles/05-1-review-distribution-aware.html#sec-music)).
Its full-covariance version is the GLS of the [extensions
roadmap](https://bastienchassagnol.github.io/DeCovarT/articles/05-3-extensions-roadmap.html#sec-robust-gls).
The nearest theoretical neighbours of the single-cell DeCovarT are
`RNA-Sieve` ([Erdmann-Pham et al.
2021](#ref-erdmann-phamLikelihoodbasedDeconvolutionBulk2021)) and
`ReDeconv` ([Lu et al. 2025](#ref-luTranscriptomeSizeMatters2025)). Both
sum independent cells, so the variance is linear in p\_{ji}, but they
work gene by gene
([`ReDeconv`](https://bastienchassagnol.github.io/DeCovarT/articles/05-1-review-distribution-aware.html#sec-redeconv)).
Relative to `MuSiC`, DeCovarT adds two things:

- a likelihood function, hence intervals and tests (likelihood-ratio and
  boundary tests; [single-cell
  inference](https://bastienchassagnol.github.io/DeCovarT/articles/02-2-single-cell-inference.html#sec-sc-tests));
- a multivariate version, which changes the width of the intervals more
  than the point estimates.

### Information, overlap, and nested estimators

The average overlap of the cell-type laws predicts how hard a scenario
is for every method; it does not say why a covariance-aware fit should
beat a mean-only one. Two scenarios with the same overlap can differ in
how \boldsymbol V(\boldsymbol p) changes along the simplex, which is
what I\_{\mathrm{cov}} measures. The simulations therefore design the
share f\_{\mathrm{cov}}=\operatorname{tr}\mathbf
I_T^{\mathrm{cov}}/\operatorname{tr}\mathbf I_T and record the overlap
as a secondary descriptor
([4.3](https://bastienchassagnol.github.io/DeCovarT/articles/04-3-covariance-structures.html#sec-cs-fcov)).

A dense-covariance fit gains over a mean-only fit for two reasons: it
whitens correlated genes, and it reads \partial\boldsymbol V/\partial
p_j. Five nested estimators on the same bulk separate the two.

| Estimator | Off-diagonal whitening | \boldsymbol V depends on \boldsymbol p | Function |
|----|:--:|:--:|----|
| Constrained least squares (`lsei`), NNLS | no | no | [`deconvolute_ratios_deconrnaseq()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_ratios_Marquardt_Levenberg.md), [`deconvolute_ratios_nnls()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_ratios_Marquardt_Levenberg.md) |
| Diagonal frozen weights (WLS) | no | no | [`deconvolute_ratios_wls()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_ratios_gls.md) |
| Dense frozen covariance (GLS) | yes | no | [`deconvolute_ratios_gls()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_ratios_gls.md) |
| Diagonal likelihood | no | yes | DeCovarT solvers with \operatorname{diag}\boldsymbol\Sigma\_{W,j} |
| Dense likelihood (DeCovarT) | yes | yes | [`deconvolute_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_single_cell.md), [`deconvolute_ratios_Newton_Raphson()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_ratios_Marquardt_Levenberg.md) |

Table 2: Nested estimators of the composition.

Nested estimators 2 to 4 (diagonal GLS, full-covariance GLS, the
likelihood) isolate two effects. The step from the diagonal to the
full-covariance GLS isolates the multivariate weighting. The step from
the full-covariance GLS to the likelihood isolates the covariance score,
which is what separates DeCovarT from a GLS regression that assumes no
distribution. The two coincide when f\_{\mathrm{cov}}\approx0 and
diverge only when the covariance-derivative term is not negligible.

The frozen covariance of WLS and GLS is \boldsymbol V(\boldsymbol
p^\ast) at a fixed composition: the barycentre, a practical choice, or
the true composition, an oracle used to decompose the gain and not an
estimator. The gap from GLS to the dense likelihood, at the same frozen
covariance, is the part of the gain carried by the covariance
derivative. The expected information gives local identifiability, not a
finite-sample ranking: with one bulk of twenty genes the likelihood can
still be flat, multimodal or pushed to a face of the simplex, and the
simulations report what happens.

### An absent type

At a face of the simplex, p_j=0, the two covariances respond differently
to the first cells of type j:

\frac{\partial\boldsymbol S_B}{\partial
p_j}\Big\|\_{p_j=0}=2p_j\boldsymbol\Sigma\_{B,j}\Big\|\_{p_j=0}=\boldsymbol
0, \qquad \frac{\partial\boldsymbol S_W}{\partial
p_j}\Big\|\_{p_j=0}=\boldsymbol\Sigma\_{W,j} \tag{14}

(ledger V55c). Under the population law the covariance carries no
first-order information about a type that is absent: the covariance
terms of the score and of the information in the direction of p_j vanish
on that face, and what remains comes from the mean. Under the
single-cell law the covariance still moves with p_j. The boundary tests
of the
[population](https://bastienchassagnol.github.io/DeCovarT/articles/01-2-population-inference.html#sec-boundary)
and
[single-cell](https://bastienchassagnol.github.io/DeCovarT/articles/02-2-single-cell-inference.html#sec-sc-tests)
inference vignettes inherit this difference.

### Side by side

|  | Population (random profiles) | Single cell (fixed-composition aggregation) |
|:---|:---|:---|
| Random object | one profile per type | each of the n cells |
| Covariance | \boldsymbol S_B(\boldsymbol p)=\sum_jp_j^2\boldsymbol\Sigma\_{B,j} | \phi\boldsymbol S_W(\boldsymbol p)=\phi\sum_jp_j\boldsymbol\Sigma\_{W,j} |
| Homogeneity in \boldsymbol p | degree two | degree one |
| \partial\boldsymbol V/\partial p_j | 2p_j\boldsymbol\Sigma\_{B,j}, zero at p_j=0 | \phi\boldsymbol\Sigma\_{W,j}, also at p_j=0 |
| Equal type covariances | covariance information from \lVert\boldsymbol p\rVert^2, rank one | none |
| Scales, if freed | (t\boldsymbol p,c/t,\phi/t^2) give one law | (t\boldsymbol p,c/t,\phi/t) give one law |
| I\_{p_j\phi} | p_j\operatorname{tr}(\boldsymbol W\boldsymbol\Sigma\_{B,j})/\phi | \operatorname{tr}(\boldsymbol W\boldsymbol\Sigma\_{W,j})/(2\phi) |
| Valid covariance for | any signed \boldsymbol p\neq\boldsymbol 0 | non-negative \boldsymbol p |
| Reference needed | one profile per type and specimen, R\ge2 for \boldsymbol\Sigma\_{B,j} | the cells of one donor |
| Closest published models | `MuSiC` (cross-subject layer), `DECALS`, `MEAD` | `ReDeconv`; `RNA-Sieve` with random labels |

Table 3: The two DeCovarT laws compared. The scale rows use the scaled
population analogue of the [population
appendix](https://bastienchassagnol.github.io/DeCovarT/articles/01-1-population-generative-optimisation.html#sec-pop-improve);
\boldsymbol W=\boldsymbol V(\boldsymbol p)^{-1} up to the scale (ledgers
V55b, V55c).

The identifiability consequences of the scale rows, and the role of the
unit sum, are in the [single-cell inference
vignette](https://bastienchassagnol.github.io/DeCovarT/articles/02-2-single-cell-inference.html#sec-sc-identifiability).

## References

Agresti, Alan. 2015. *Foundations of Linear and Generalized Linear
Models*. Wiley.

Cai, Biao, Emma Jingfei Zhang, Hongyu Li, Chang Su, and Hongyu Zhao.
2024. ‘Statistical Inference of Cell-Type Proportions Estimated from
Bulk Expression Data’. *Journal of the American Statistical Association*
119 (548): 2521–32. <https://doi.org/10.1080/01621459.2024.2382435>.

Efron, Bradley. 1975. ‘Defining the Curvature of a Statistical Problem
(with Applications to Second Order Efficiency)’. *The Annals of
Statistics* 3 (6): 1189–242. <https://doi.org/10.1214/aos/1176343282>.

Erdmann-Pham, Dan D., Jonathan Fischer, Justin Hong, and Yun S. Song.
2021. ‘Likelihood-Based Deconvolution of Bulk Gene Expression Data Using
Single-Cell References’. *Genome Research* 31 (10): 1794–806.
<https://doi.org/10.1101/gr.272344.120>.

Hoff, Peter D., and Xiaoyue Niu. 2012. ‘A Covariance Regression Model’.
*Statistica Sinica* 22 (2): 729–53.
<https://doi.org/10.5705/ss.2010.051>.

Jørgensen, Bent. 1987. ‘Exponential Dispersion Models’. *Journal of the
Royal Statistical Society Series B: Statistical Methodology* 49 (2):
127–45. <https://doi.org/10.1111/j.2517-6161.1987.tb01685.x>.

Lu, Songjian, Jiyuan Yang, Lei Yan, et al. 2025. ‘Transcriptome Size
Matters for Single-Cell RNA-seq Normalization and Bulk Deconvolution’.
*Nature Communications* 16 (1).
<https://doi.org/10.1038/s41467-025-56623-1>.

Rigby, R. A., and D. M. Stasinopoulos. 2005. ‘Generalized Additive
Models for Location, Scale and Shape’. *Journal of the Royal Statistical
Society Series C: Applied Statistics* 54 (3): 507–54.
<https://doi.org/10.1111/j.1467-9876.2005.00510.x>.

Smyth, Gordon K. 1989. ‘Generalized Linear Models with Varying
Dispersion’. *Journal of the Royal Statistical Society Series B:
Statistical Methodology* 51 (1): 47–60.
<https://doi.org/10.1111/j.2517-6161.1989.tb01747.x>.

Wang, Xuran, Jihwan Park, Katalin Susztak, Nancy R. Zhang, and Mingyao
Li. 2019. ‘Bulk Tissue Cell Type Deconvolution with Multi-Subject
Single-Cell Expression Reference’. *Nature Communications* 10.
<https://doi.org/10.1038/s41467-018-08023-x>.

Xie, Dongyue, Lin Gui, and Jingshu Wang. 2026. ‘Statistical Inference
for Cell Type Deconvolution’. *Journal of the Royal Statistical Society
Series B: Statistical Methodology* 88 (4): 1449–68.
<https://doi.org/10.1093/jrsssb/qkag054>.

[^1]: Hoff and Niu call a multivariate model whose covariance changes
    with explanatory variables a *covariance regression*. Their model is
    \boldsymbol\Sigma\_{\boldsymbol x}=\boldsymbol\Psi+\mathbf
    B\boldsymbol x\boldsymbol x^{\top}\mathbf B^{\top}, quadratic in
    \boldsymbol x, with the random-effects form \boldsymbol
    y=\boldsymbol\mu\_{\boldsymbol x}+\gamma\\\mathbf B\boldsymbol
    x+\boldsymbol\varepsilon ([Hoff and Niu
    2012](#ref-hoffCovarianceRegressionModel2012), Eqs 2.1 and 2.4,
    pp. 731 and 734). DeCovarT is a covariance regression in that broad
    sense, not the Hoff–Niu model: its covariance combines J fixed
    matrices with weights p_j or p_j^2, and the same \boldsymbol p
    drives the mean. *Distributional regression*, in which covariates
    drive parameters beyond the mean, is a second analogy: generalised
    linear models with varying dispersion ([Smyth
    1989](#ref-smythGeneralizedLinearModels1989)) and generalised
    additive models for location, scale and shape (GAMLSS) ([Rigby and
    Stasinopoulos 2005](#ref-rigbyGeneralizedAdditiveModels2005)).
