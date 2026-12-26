# 3.3 Measurement and expression models of single-cell counts

> **Scope**
>
> A single-cell reference returns moments of counts, not of expression.
> This vignette separates the measurement model of the protocol from the
> expression model of the biology, and says which part of the reference
> covariance \boldsymbol{\Sigma}\_{W,j} belongs in the bulk law. It was
> part of the [review of distribution-aware
> methods](https://bastienchassagnol.github.io/DeCovarT/articles/05-1-review-distribution-aware.md),
> which keeps the observation laws of each method ([bulk observation
> laws](https://bastienchassagnol.github.io/DeCovarT/articles/05-1-review-distribution-aware.html#sec-observation-laws)).
> The estimation of \boldsymbol{\Sigma}\_{W,j} itself is in
> [3.2](https://bastienchassagnol.github.io/DeCovarT/articles/03-2-covariance-network-estimation.md),
> and the covariance generators of the simulations in
> [4.3](https://bastienchassagnol.github.io/DeCovarT/articles/04-3-covariance-structures.md).

The variance of a count between cells has two parts, by the law of total
variance: a technical part added by capture, amplification and
sequencing, and a biological part that comes from cell types and states,
bursty transcription, the cell cycle and cell size ([Kolodziejczyk et
al. 2015](#ref-kolodziejczykTechnologyBiologySingleCell2015); [Fang and
Pachter 2025](#ref-fangExtrinsicBiologicalStochasticity2025)).
[Figure 1](#fig-variability-sources) draws both; the rest of this
vignette separates them with explicit models.

![Panel a shows three kinds of heterogeneous samples: discrete cell
types, a spatial gradient of cells and a continuum of cell states. Panel
b splits the variance of a measured count between cells into a technical
part, drawn as a coefficient of variation falling with the mean count,
and a biological part with four sources: cell types and states,
transcription kinetics, the cell cycle and a cell size shared by all
genes.](figures/variability-sources.svg)

Figure 1: Sources of variability of single-cell RNA expression. (a)
Three kinds of heterogeneous samples: discrete cell types, a spatial
gradient and a continuum of cell states. (b) The law of total variance
splits the variance of the measured count Y of one gene into a technical
part, drawn as a stylised squared coefficient of variation against the
mean UMI count (no data), and a biological part with four sources. Our
schematic; concepts after Kolodziejczyk et al.
([2015](#ref-kolodziejczykTechnologyBiologySingleCell2015)) and Fang and
Pachter ([2025](#ref-fangExtrinsicBiologicalStochasticity2025)).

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
> | **Technical scales** |  |
> | s_c | Size factor of reference cell c. |
> | \boldsymbol{\lambda}\_{\cdot c} | Size-free expression of cell c. |
> | \boldsymbol{z}\_{\cdot c} | Latent log-expression of cell c in the Poisson log-normal model. |
> | a_i | Sample-wide scale between the reference and the bulk library. |
> | c_i = a_i n_i, \phi_i = a_i^2 n_i | Mean scale and variance scale of the single-cell model. |
> | b_g | Capture efficiency of gene g in one protocol. |
> | \tilde{b}\_g = b_g^{\mathrm{bulk}} / b_g^{\mathrm{ref}}^(a) | Gene-wise platform ratio. \tilde{\boldsymbol{B}} = \operatorname{diag}(\tilde{\boldsymbol{b}}). |
> | \boldsymbol{D}\_i^(b) | Diagonal, heteroscedastic bulk measurement noise. |
> | ^(a) A tilde: relative to the reference protocol, not per cell. |  |
> | ^(b) Measurement noise. Not the deviance \mathcal{D}\_g of a count model. |  |
>
> Size factors, capture efficiencies, and measurement noise. {.table
> .caption-top}

## Measurement and expression

A reference profile is a moment of a latent biological quantity, but it
is estimated from counts produced by a sampling protocol. Sarkar and
Stephens separate the two: a **measurement model**
p(\boldsymbol{x}\mid\boldsymbol{\lambda}) describes the protocol given
the true expression, an **expression model** p(\boldsymbol{\lambda})
describes the biology, and the observation model p(\boldsymbol{x}) is
their composition ([Sarkar and Stephens
2021](#ref-sarkarSeparatingMeasurementExpression2021)). Fang and Pachter
add that the cell-level scale factor is itself a product of a biological
and a technical term ([Fang and Pachter
2025](#ref-fangExtrinsicBiologicalStochasticity2025)). Both papers index
genes by j and cells by i; below, gene is g and cell is c, so that j
remains the cell type.

![Plate diagram. Inside a plate over cell types j, fixed mu_j and Sigma
lambda_j generate the latent expression lambda_c. Inside a nested plate
over cells, the latent biological size factor s bio multiplies lambda_c
to give the deterministic molecule content m_c, and the latent technical
size factor s tech together with the fixed gene capture vector b outside
the plates generate the observed counts x_c through a Poisson
law.](figures/tikz/fig-dag-measurement.svg)

Figure 2: Measurement and expression model of a single-cell reference,
in the notation of this vignette. Inside cell type j, the size-free
expression \boldsymbol{\lambda}\_{\cdot c} follows an expression model
F_j with mean \tilde{\boldsymbol{\mu}}\_{\cdot j} and covariance
\boldsymbol{\Sigma}^{\lambda}\_j; the biological size factor turns it
into a molecule content; the technical size factor and the gene capture
efficiency \boldsymbol{b} act through a Poisson measurement.

### Poisson measurement of UMI counts

If each molecule of cell c is captured independently with a small
probability, the multivariate hypergeometric sampling of molecules is
close to a multinomial and each gene count is Poisson given the true
content (Supplementary Note 1 of ([Sarkar and Stephens
2021](#ref-sarkarSeparatingMeasurementExpression2021))):

x\_{gc}\mid s^{\mathrm{tech}}\_c,m\_{gc}
\sim\mathrm{Poisson}\bigl(s^{\mathrm{tech}}\_c\\b_g\\m\_{gc}\bigr),
\qquad \boldsymbol{m}\_{\cdot
c}=s^{\mathrm{bio}}\_c\\\boldsymbol{\lambda}\_{\cdot c}. \tag{1}

Fang and Pachter write the same law as binomial thinning with capture
rate b_gs^{\mathrm{tech}}\_c, of which the Poisson is the low-capture
limit, and normalise
\mathbb{E}\[s^{\mathrm{bio}}\]=\mathbb{E}\[s^{\mathrm{tech}}\]=1 (their
equations 1–2). Sarkar and Stephens instead take the observed library
size x\_{+c} as the size factor and a relative expression
\lambda\_{gc}=m\_{gc}/m\_{+c}; in that convention s^{\mathrm{bio}}\_c
cancels by construction, which is the removal of biological extrinsic
noise that Fang and Pachter warn about. The two conventions are the two
directions of the same rank-one Poisson fit: the point-mass MLE
\hat\mu_g=\sum_cx\_{gc}/\sum_cx\_{+c} and the size-factor MLE of
[Eq. 3](#eq-poisson-size-factor) below.

Three remarks connect the protocol to deconvolution.

- **UMIs remove most gene-specific distortion.** Unique molecular
  identifiers collapse PCR duplicates, which “substantially reduce
  unwanted variation, including differences in gene lengths and PCR
  amplification efficiencies” ([Sarkar and Stephens
  2021](#ref-sarkarSeparatingMeasurementExpression2021)). What remains
  is a capture efficiency b_g that is constant across cells of one
  protocol. It is not identified separately from \boldsymbol{\lambda},
  and it cancels from every within-protocol contrast, so it is absorbed
  into \tilde{\boldsymbol{\mu}}\_{\cdot j} and
  \boldsymbol{\Sigma}\_{W,j}. It does **not** cancel between a
  single-cell reference and a bulk library: the ratio \tilde
  b_g=b_g^{\mathrm{bulk}}/b_g^{\mathrm{ref}} is the gene-wise platform
  factor of [plug-in scales (Strategy
  4)](https://bastienchassagnol.github.io/DeCovarT/articles/02-1-single-cell-generative-optimisation.html#sec-strategy-plugin).
  Read-count protocols without UMIs and hybridisation microarrays carry
  larger gene- and probe-specific factors (amplification, length,
  affinity), which is why earlier deconvolution methods had to model
  gene-wise scales explicitly; with UMI references, the gene-wise factor
  reduces to one cross-platform ratio per gene.
- **Random capture biases make the measurement overdispersed; constant
  ones do not.** If b\_{gc} varied from cell to cell, the measurement
  model would be negative binomial rather than Poisson (Box 1 and
  Supplementary Note 1.2 of Sarkar and Stephens). On spike-in controls
  the measurement dispersion was below 5\times10^{-3}, which adds about
  5% to the variance of a gene with ten observed molecules.
  Overdispersion seen in single-cell data is therefore an **expression**
  property, \boldsymbol{\Sigma}^{\lambda}\_j, plus extrinsic noise, not
  a protocol property.
- **Zero inflation belongs to the expression model, if anywhere.**
  Spike-in controls show no zero-generating measurement component, and a
  point-Gamma expression model beats a Gamma model for only 0.6–8.6% of
  genes across the datasets tested ([Sarkar and Stephens
  2021](#ref-sarkarSeparatingMeasurementExpression2021)). Zeros are
  imperfect measurements of small \lambda\_{gc} at low depth, “with no
  need for special terminology or special treatment”. For DeCovarT,
  which uses only the first two moments of the reference, a
  zero-inflated observation model is unnecessary: the moments of the
  counts already contain the zeros. The argument is made for UMI data;
  the authors note that it may not hold for read counts amplified by PCR
  without UMIs.

### Expression models and the observation models they induce

Integrating the expression model against
[Eq. 1](#eq-poisson-measurement) gives the observation model gene by
gene (Table 1 of ([Sarkar and Stephens
2021](#ref-sarkarSeparatingMeasurementExpression2021))).

| Expression model for \lambda\_{gc} | Observation model for x\_{gc} | Examples |
|----|----|----|
| Point mass \lambda\_{gc}=\mu_g | Poisson | analytic |
| Gamma, mean \mu_g, variance \mu_g^{2}\phi_g | Negative binomial | `edgeR`, `DESeq2`, `SAVER` |
| Point-Gamma | Zero-inflated negative binomial | `ZINB-WaVE` (multigene) |
| Unimodal or fully nonparametric | Flexible | `ashr`, `DESCEND` |
| Low rank, \lambda\_{gc}=\mu\_{gc}u\_{gc}, \mu=h^{-1}(\boldsymbol{L}\boldsymbol{F}^{\top}) | Flexible | GLM-PCA, `scVI` |

Table 1: Expression and observation models for UMI counts, after Sarkar
and Stephens (Tables 1–2). The measurement model is Poisson throughout.

A gene whose expression model is a point mass inside a homogeneous
population is a **Poisson gene**: its count has no variability beyond
sampling and the extrinsic size factor. Overdispersion relative to a
Poisson, the hallmark of the negative binomial, then measures either
biological variability of \lambda\_{gc} or variability of s_c.

### Extrinsic noise, size factors and Poisson genes

Fang and Pachter show that a cell-wide factor explains the baseline
overdispersion of single-cell counts. Under
[Eq. 1](#eq-poisson-measurement) with
s_c=s^{\mathrm{bio}}\_cs^{\mathrm{tech}}\_c independent of
\boldsymbol{\lambda}\_{\cdot c}, \mathbb{E}\[s_c\]=1 and
\nu=\operatorname{CV}^{2}(s_c), their equation (3) reads, in our
notation and inside one cell type,

\frac{\operatorname{Cov}(x\_{gc},x\_{hc})}{\mathbb{E}\[x\_{gc}\]\mathbb{E}\[x\_{hc}\]}
=\nu+(1+\nu)\frac{\Sigma^{\lambda}\_{j,gh}}{\tilde\mu\_{gj}\tilde\mu\_{hj}}
+\frac{\delta\_{gh}}{\mathbb{E}\[x\_{gc}\]}, \qquad
1+\nu=(1+\nu^{\mathrm{bio}})(1+\nu^{\mathrm{tech}}). \tag{2}

For two genes that are intrinsically uncorrelated, or for one gene that
is intrinsically Poisson, the normalised covariance equals \nu (their
equation 5). That identity gives an estimator of \nu (the mode of the
normalised covariances over gene pairs) and a selection rule for Poisson
genes (those whose normalised variance minus the Poisson term has a
bootstrap interval containing \hat\nu). On those genes \mathcal{P}, the
size factor has the closed-form MLE

\hat
s_c=\frac{\sum\_{g\in\mathcal{P}}x\_{gc}}{\sum\_{g\in\mathcal{P}}\tilde\mu\_{gj}}.
\tag{3}

The two-gene covariance shows where that term comes from. Write X_g=sY_g
and X_h=sY_h, with a scalar capture factor s independent of
\boldsymbol{Y} and \mu_g=\mathbb{E}(Y_g). Then
\operatorname{Cov}(X_g,X_h)=\mathbb{E}(s^{2})\\\mathbb{E}(Y_gY_h)-\mathbb{E}(s)^{2}\mu_g\mu_h.
Replacing \mathbb{E}(Y_gY_h) by \operatorname{Cov}(Y_g,Y_h)+\mu_g\mu_h
gives

\operatorname{Cov}(X_g,X_h)=\mathbb{E}(s^{2})\operatorname{Cov}(Y_g,Y_h)
+\operatorname{Var}(s)\\\mu_g\mu_h . \tag{4}

The second term has rank one over genes. It can create a dominant
direction of the spectrum between genes that are not co-regulated ([what
the raw covariance
contains](https://bastienchassagnol.github.io/DeCovarT/articles/03-2-covariance-network-estimation.html#sec-cov-raw-decomposition)).
Bulk RNA-seq has no cell-by-cell capture step, so this term transfers to
the bulk only if it is biological. The shrinkage covariance estimator
cannot separate biological from technical correlation: it attenuates
both by the same factor 1-\lambda.

Two findings matter here. Normalising each cell by its total removes
s^{\mathrm{bio}}\_c together with s^{\mathrm{tech}}\_c, and with it the
biological extrinsic variability, including cell size ([Fang and Pachter
2025](#ref-fangExtrinsicBiologicalStochasticity2025)). In peripheral
blood, sums over Poisson genes no longer track total UMI counts and
differ between cell types, so the choice of size factor changes
downstream comparisons. Separating s^{\mathrm{tech}}\_c from
s^{\mathrm{bio}}\_c needs external controls (spike-ins, ambient RNA,
pooled RNA); the nascent-mRNA counts did not fit the binomial sampling
model in their pooled-RNA experiment.

#### How Fang and Pachter estimate the extrinsic noise

The procedure has three steps ([Fang and Pachter 2025, sects
4.2–4.3](#ref-fangExtrinsicBiologicalStochasticity2025)).

1.  **Extrinsic noise.** \hat\nu is the mode of the normalised
    covariances of gene pairs whose mean exceeds 0.1, read from a
    histogram with bins of 0.01. The mode is used rather than the mean
    because positively correlated pairs pull the mean upward: in
    peripheral blood the distribution of the normalised covariances is
    right-skewed, and the gap between mode and mean is read as gene–gene
    correlation.
2.  **Poisson genes.** A gene is kept when the 95% bootstrap interval
    (1,000 resamples) of its normalised excess variance contains
    \hat\nu. \hat\nu is then re-estimated on the kept genes until it
    changes by less than 10%; one iteration was usually enough.
3.  **Size factor.** [Eq. 3](#eq-poisson-size-factor) on the Poisson
    genes.

The biological and technical shares of \nu are separated only where a
control exists: ERCC spike-ins, or ambient RNA from another species in a
species-mixing experiment, where the authors report a total extrinsic
noise of 0.24 for human cells, of which 0.15 technical. On K562 cells
the mode of the normalised covariances is 0.23 (10x Flex) and 0.24
(STORM-seq), with no dependence on gene abundance. The authors call a
single cell-wide factor “a coarse approximation” and expect the
technical model to vary across technologies.

For this package the procedure has two consequences.

- The extrinsic term \nu\\\tilde{\boldsymbol\mu}\_{\cdot j}
  \tilde{\boldsymbol\mu}\_{\cdot j}^{\top} of
  [Eq. 5](#eq-count-covariance) below is a rank-one direction along the
  mean profile of the type. The covariance generators of the simulations
  carry the same size-like direction \boldsymbol
  u_j=\tilde{\boldsymbol\mu}\_{\cdot j}/\lVert
  \tilde{\boldsymbol\mu}\_{\cdot j}\rVert ([4.3, factor
  covariances](https://bastienchassagnol.github.io/DeCovarT/articles/04-3-covariance-structures.html#sec-cs-factor)).
- A covariance estimated from library-size-normalised cells has lost
  both shares of \nu; one estimated from raw counts keeps both. Only the
  technical share should be removed
  ([Sec. 1.4](#sec-measurement-implications)).

### What the measurement model implies for the reference covariance

Write the same identity in matrix form (a direct consequence of
[Eq. 1](#eq-poisson-measurement) and the law of total covariance; the
derivation is ours). With
\boldsymbol{\mathcal{B}}=\operatorname{diag}(\boldsymbol{b}),

\operatorname{Cov}(\boldsymbol{x}\_{\cdot c}\mid c\in j)
=\underbrace{\operatorname{diag}\bigl(\boldsymbol{\mathcal{B}}\tilde{\boldsymbol{\mu}}\_{\cdot
j}\bigr)}\_{\text{Poisson measurement}} +\boldsymbol{\mathcal{B}}\Bigl\[
\underbrace{(1+\nu)\boldsymbol{\Sigma}^{\lambda}\_j}\_{\text{biology}}
+\underbrace{\nu\\\tilde{\boldsymbol{\mu}}\_{\cdot
j}\tilde{\boldsymbol{\mu}}\_{\cdot j}^{\top}}\_{\text{size factor}}
\Bigr\]\boldsymbol{\mathcal{B}}. \tag{5}

The sample covariance of raw UMI counts, which is what a single-cell
reference returns as \hat{\boldsymbol{\Sigma}}\_{W,j}, mixes three
objects. Only part of it belongs in the bulk law.

1.  **The Poisson diagonal is single-cell measurement noise.** It is
    produced at single-cell depth and is not part of the tissue. A bulk
    library has its own sampling noise, on its own depth, which a
    diagonal bulk term would carry. Plugging raw-count covariances into
    \boldsymbol{S}\_W imports the reference sampling noise into the bulk
    covariance; subtracting \operatorname{diag}(\bar{\boldsymbol{x}}\_j)
    first removes it.
2.  **The technical size-factor term is not biology either.** The
    rank-one term \nu^{\mathrm{tech}}\tilde{\boldsymbol{\mu}}\_{\cdot
    j}\tilde{\boldsymbol{\mu}}\_{\cdot j}^{\top} induces a positive
    correlation between all genes. It inflates the apparent network and
    is a protocol artefact.
3.  **The biological size factor is part of the bulk.** Cells of one
    type differ in volume and cycle phase; a tissue sums those cells as
    they are. The term
    \nu^{\mathrm{bio}}\tilde{\boldsymbol{\mu}}\_{\cdot
    j}\tilde{\boldsymbol{\mu}}\_{\cdot j}^{\top} belongs in
    \boldsymbol{\Sigma}\_{W,j}, and library-size normalisation that
    removes it understates the within-type variance that the bulk
    accumulates.

The corresponding moment estimator, with \hat\nu^{\mathrm{tech}} from
spike-ins and
\hat\kappa=\hat\nu^{\mathrm{tech}}/(1+\hat\nu^{\mathrm{tech}}), is

\hat{\boldsymbol{\Sigma}}\_{W,j}
=\boldsymbol{V}\_j-\operatorname{diag}(\bar{\boldsymbol{x}}\_j)
-\hat\kappa\\
\Bigl\[\boldsymbol{V}\_j-\operatorname{diag}(\bar{\boldsymbol{x}}\_j)+\bar{\boldsymbol{x}}\_j\bar{\boldsymbol{x}}\_j^{\top}-\frac{\boldsymbol{V}\_j}{C_j}\Bigr\],
\tag{6}

where \boldsymbol{V}\_j is the unbiased sample covariance of the C_j
type-j cells and \bar{\boldsymbol{x}}\_j their mean. It estimates the
s^{\mathrm{tech}}-free covariance of
\boldsymbol{\mathcal{B}}\boldsymbol{m}\_{\cdot c},
\boldsymbol{\mathcal{B}}\[(1+\nu^{\mathrm{bio}})\boldsymbol{\Sigma}^{\lambda}\_j+\nu^{\mathrm{bio}}\tilde{\boldsymbol{\mu}}\_{\cdot
j}\tilde{\boldsymbol{\mu}}\_{\cdot j}^{\top}\]\boldsymbol{\mathcal{B}},
obtained by solving [Eq. 5](#eq-count-covariance) with
1+\nu=(1+\nu^{\mathrm{bio}})(1+\nu^{\mathrm{tech}}) (our derivation).
Given \nu^{\mathrm{tech}} it is unbiased. The term
-\boldsymbol{V}\_j/C_j is needed because
\bar{\boldsymbol{x}}\_j\bar{\boldsymbol{x}}\_j^{\top} overestimates the
outer product of the means by \operatorname{Cov}(\boldsymbol{x})/C_j;
without it the estimator is biased by
-\kappa\operatorname{Cov}(\boldsymbol{x})/C_j, which a simulation with
C_j=10 cells detects. The error of an estimated \hat\nu^{\mathrm{tech}}
is not covered by this statement. Plugging in the total extrinsic noise
\nu, which a size factor fitted on Poisson genes estimates
([Sec. 1.3](#sec-extrinsic-noise)), returns
\boldsymbol{\mathcal{B}}\boldsymbol{\Sigma}^{\lambda}\_j\boldsymbol{\mathcal{B}}:
it removes the biological share
\nu^{\mathrm{bio}}\boldsymbol{\mathcal{B}}(\boldsymbol{\Sigma}^{\lambda}\_j+\tilde{\boldsymbol{\mu}}\_{\cdot
j}\tilde{\boldsymbol{\mu}}\_{\cdot j}^{\top})\boldsymbol{\mathcal{B}}
with the technical one. Whether this denoised covariance enters the bulk
alone or with the bulk’s own sampling term depends on the bulk depth per
cell ([raw or
denoised](https://bastienchassagnol.github.io/DeCovarT/articles/03-2-covariance-network-estimation.html#sec-raw-vs-denoised)).
Estimating \nu^{\mathrm{tech}} before the deconvolution is the first
plug-in of Strategy 4 ([plug-in scales (Strategy
4)](https://bastienchassagnol.github.io/DeCovarT/articles/02-1-single-cell-generative-optimisation.html#sec-strategy-plugin)).

#### ComBat, scVI and scANVI: what they remove

Three families of correction are often proposed for the same job. Each
removes a different quantity, on a different unit.

- **ComBat** corrects “both additive and multiplicative batch effects”
  in an empirical-Bayes framework (Johnson, Li and Rabinovic 2007, as
  summarised by Zhang 2025, p. 1): a location and a scale per gene and
  batch, shrunk across genes. ([Johnson et al.
  2007](#ref-johnsonAdjustingBatchEffects2007); [Zhang et al.
  2020](#ref-zhangCombatSeqBatch2020); [Zhang
  2025](#ref-zhangHighlyEffectiveBatch2025)) Its count version,
  ComBat-ref, fits
  \log\mu\_{gij}=\alpha_g+\gamma\_{gi}+\beta\_{g,\mathrm{cond}(j)}+\log
  N_j for gene g, batch i and sample j with a pooled negative binomial
  dispersion per batch, keeps the batch of smallest dispersion as
  reference, sets
  \log\tilde\mu\_{gij}=\log\mu\_{gij}+\gamma\_{g1}-\gamma\_{gi}, and
  maps each count by matching negative binomial distribution functions,
  zeros to zeros (Zhang 2025, p. 2). The unit is a bulk sample inside a
  batch; the biological condition is a term of the model, and
  single-cell data are left to future work (p. 6).
- **scVI** draws, for cell n, a latent
  \boldsymbol{z}\_n\sim\mathcal{N}(\boldsymbol{0},\mathbf{I}), a library
  factor \ell_n\sim\mathrm{LogNormal} whose prior is the empirical mean
  and variance of the log library size of its batch, frequencies
  \boldsymbol{\rho}\_n=f_w(\boldsymbol{z}\_n,s_n) that sum to one over
  genes, and counts \mathrm{Poisson}(\ell_nw\_{ng}) with
  w\_{ng}\sim\mathrm{Gamma}(\rho\_{gn},\theta_g), plus zero inflation
  (Lopez et al. 2018, author manuscript pp. 8–9). \ell_n “represents
  nuisance variation due to differences in capture efficiency and
  sequencing depth”, and the batch s_n enters the decoder, so \rho\_{ng}
  is “a batch-corrected, normalized estimate of the percentage of
  transcripts” (p. 3). Genes are independent given
  (\boldsymbol{z}\_n,\ell_n) (p. 8), so gene–gene covariance passes
  through the 10-dimensional \boldsymbol{z}\_n only (p. 3). No reference
  is used. ([Lopez et al. 2018](#ref-lopezDeepGenerativeModeling2018))
- **scANVI** adds a cell-type label c_n with a uniform prior, a
  within-type latent \boldsymbol{u}\_n and
  \boldsymbol{z}\_n\sim\mathcal{N}(f\_\mu(\boldsymbol{u}\_n,c_n),f\_\sigma(\boldsymbol{u}\_n,c_n)),
  with the scVI library factor and count model unchanged (Xu et al.
  2021, equations 1–8, p. 15). Labels of an annotated reference are
  transferred to the cells of other datasets (pp. 2–3). ([Xu et al.
  2021](#ref-xuProbabilisticHarmonizationAnnotation2021))

Our setting differs on three points (our reading).

1.  **One reference specimen.** There is no second batch for
    \gamma\_{gi} or for the batch covariate s_n. With one specimen only
    the cell-wide factor (s_c, or scVI’s \ell_n) can be estimated.
2.  **The target is the bulk, at its own depth.** The question is which
    part of the reference second moments a deeper bulk inherits, not how
    to map one dataset onto another. [Eq. 6](#eq-denoised-within)
    removes the Poisson and technical size-factor shares from the
    covariance; it changes no count and aligns no batch.
3.  **The biological size factor must stay.** scVI’s frequencies sum to
    one, so \ell_n absorbs the whole cell-wide factor, cell size
    included: the moment analogue is the total-\nu plug-in above, which
    drops \nu^{\mathrm{bio}}. Its gene–gene covariance is also of rank
    at most the latent dimension, whereas \boldsymbol{S}\_W needs a
    full-rank \boldsymbol{\Sigma}\_{W,j}.

What carries over is the empirical-Bayes pooling. \nu^{\mathrm{tech}} is
a property of the protocol, shared by genes and cell types, so per-pair
estimates from normalised covariances can be shrunk towards one common
value instead of taking their mode; with several specimens, ComBat’s
gene-wise location shrinkage is the model for a pooled platform ratio
\tilde b_g. What does not carry over is the mapping of counts: a
quantile map of each count, like a logarithm, is non-linear and breaks
the additive mixture of the bulk ([normalisation that preserves the
linear
mixture](https://bastienchassagnol.github.io/DeCovarT/articles/02-1-single-cell-generative-optimisation.html#sec-norm-linear)).

### Before single cells: measurement models for sorted population profiles

Before droplet single-cell sequencing, a reference column was a bulk
measurement of a physically sorted population: FACS or magnetic sorting,
then a microarray or a bulk RNA-seq library. The measurement model was
the one of the platform, applied to a pool of many cells.

- **Microarrays.** A probe intensity is a background plus a
  probe-specific affinity times the abundance, with errors that are
  roughly additive at low intensity and multiplicative at high
  intensity. Analyses of differential expression worked on \log_2
  intensities, where the multiplicative error becomes additive.
  Deconvolution could not: mixing is additive in the abundance, so the
  first reference-based methods fitted linear models on **unlogged**
  intensities ([Abbas et al.
  2009](#ref-abbasDeconvolutionBloodMicroarray2009); [Shen-Orr et al.
  2010](#ref-shen-orrCellTypeSpecific2010); [Lähdesmäki et al.
  2005](#ref-lahdesmakiSilicoMicrodissectionMicroarray2005)). The probe
  affinity is a gene-wise factor of the platform. It cancels within one
  platform and does not cancel between platforms, which is the origin of
  the gene-wise platform ratio \tilde{\boldsymbol{b}} of later methods.
- **Bulk RNA-seq of sorted populations.** Reads are counts with a
  library size and a gene-length factor (for full-length protocols).
  Replicate libraries of one sorted population vary by a negative
  binomial dispersion that mixes biological and technical variation.
  Normalised counts on a linear scale (CPM, TPM) became the default
  input, with the same warning against logarithms.
- **What the reference variance meant.** With a handful of sorted
  replicates per population, the only second-order quantity available
  was a between-replicate variance of the population mean. That is the
  quadratic layer \sum_jp_j^{2}\boldsymbol{\Sigma}\_{B,j} of the
  [single-cell generative
  vignette](https://bastienchassagnol.github.io/DeCovarT/articles/02-1-single-cell-generative-optimisation.html#sec-facs),
  and the covariance of the purified-profile paradigm. A within-type,
  cell-to-cell covariance did not exist in that design.

Two biases of sorted references have no single-cell analogue: sorting
selects cells on a few surface markers, so a “pure” population can
contain contaminating types; and the sorting itself can change
expression before lysis. Single-cell references remove the first by
labelling cells after the fact, and replace the platform model by the
Poisson measurement of [Sec. 1.1](#sec-poisson-measurement).

## References

Abbas, Alexander R., Kristen Wolslegel, Dhaya Seshasayee, Zora Modrusan,
and Hilary F. Clark. 2009. ‘Deconvolution of Blood Microarray Data
Identifies Cellular Activation Patterns in Systemic Lupus
Erythematosus’. *PloS One* 4.
<https://doi.org/10.1371/journal.pone.0006098>.

Fang, Meichen, and Lior Pachter. 2025. *Extrinsic Biological
Stochasticity and Technical Noise Normalization of Single-Cell RNA
Sequencing Data*. bioRxiv preprint; bioRxiv.
<https://doi.org/10.1101/2025.05.11.653373>.

Johnson, W. Evan, Cheng Li, and Ariel Rabinovic. 2007. ‘Adjusting Batch
Effects in Microarray Expression Data Using Empirical Bayes Methods’.
*Biostatistics* 8 (1): 118–27.
<https://doi.org/10.1093/biostatistics/kxj037>.

Kolodziejczyk, Aleksandra A., Jong Kyoung Kim, Valentine Svensson, John
C. Marioni, and Sarah A. Teichmann. 2015. ‘The Technology and Biology of
Single-Cell RNA Sequencing’. *Molecular Cell* 58 (4): 610–20.
<https://doi.org/10.1016/j.molcel.2015.04.005>.

Lähdesmäki, Harri, llya Shmulevich, Valerie Dunmire, Olli Yli-Harja, and
Wei Zhang. 2005. ‘In Silico Microdissection of Microarray Data from
Heterogeneous Cell Populations’. *BMC Bioinformatics* 6.
<https://doi.org/10.1186/1471-2105-6-54>.

Lopez, Romain, Jeffrey Regier, Michael B. Cole, Michael I. Jordan, and
Nir Yosef. 2018. ‘Deep Generative Modeling for Single-Cell
Transcriptomics’. *Nature Methods* 15 (12): 1053–58.
<https://doi.org/10.1038/s41592-018-0229-2>.

Sarkar, Abhishek, and Matthew Stephens. 2021. ‘Separating Measurement
and Expression Models Clarifies Confusion in Single-Cell RNA Sequencing
Analysis’. *Nature Genetics* 53 (6): 770–77.
<https://doi.org/10.1038/s41588-021-00873-4>.

Shen-Orr, Shai S., Robert Tibshirani, Purvesh Khatri, et al. 2010. ‘Cell
Type–Specific Gene Expression Differences in Complex Tissues’. *Nature
Methods* 7. <https://doi.org/10.1038/nmeth.1439>.

Xu, Chenling, Romain Lopez, Edouard Mehlman, Jeffrey Regier, Michael I
Jordan, and Nir Yosef. 2021. ‘Probabilistic Harmonization and Annotation
of Single‐cell Transcriptomics Data with Deep Generative Models’.
*Molecular Systems Biology* 17 (1).
<https://doi.org/10.15252/msb.20209620>.

Zhang, Xiaoyu. 2025. ‘Highly Effective Batch Effect Correction Method
for RNA-Seq Count Data’. *Computational and Structural Biotechnology
Journal* 27: 58–64. <https://doi.org/10.1016/j.csbj.2024.12.010>.

Zhang, Yuqing, Giovanni Parmigiani, and W Evan Johnson. 2020.
‘ComBat-Seq: Batch Effect Adjustment for RNA-Seq Count Data’. *NAR
Genomics and Bioinformatics* 2 (3): lqaa078.
<https://doi.org/10.1093/nargab/lqaa078>.
