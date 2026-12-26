# 3.2 Cell-type covariance for the DeCovarT plug-in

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

> Local symbols, defined once here. \omega\_{gg'} is an entry of
> \boldsymbol{\Omega}\_j; u indexes a gene removed from or added to the
> panel. s^{\mathrm{bio}}\_c and s^{\mathrm{tech}}\_c are the biological
> and technical parts of s_c; \nu, \nu^{\mathrm{bio}},
> \nu^{\mathrm{tech}} their squared coefficients of variation;
> \kappa=\nu^{\mathrm{tech}}/(1+\nu^{\mathrm{tech}}) the share removed
> by the denoised estimator. \boldsymbol{m}\_{\cdot c} is the molecule
> content of cell c, \boldsymbol{\Sigma}^{\lambda}\_j the covariance of
> \boldsymbol{\lambda}\_{\cdot c} and
> \boldsymbol{\Sigma}^{\mathrm{bio}}\_j the denoised within-type
> covariance;
> \boldsymbol{S}^{\mathrm{bio}}(\boldsymbol{p})=\sum_jp_j\boldsymbol{\Sigma}^{\mathrm{bio}}\_j.
> x\_{+c}=\mathbf{1}^{\top}\boldsymbol{x}\_{\cdot c} and
> y\_{+i}=\mathbf{1}^{\top}\boldsymbol{y}\_{\cdot i} are library sizes.
> \boldsymbol{X}\_c is the centred C_j\times G matrix of the type-j
> cells. \operatorname{cl}, \operatorname{tw} and \operatorname{mlt} are
> the clique number, treewidth and maximum-likelihood threshold of a
> graph \mathcal{G} with edge set E; d is its maximum degree. K is the
> number of cross-validation folds; \gamma the EBIC parameter. \circ is
> the elementwise product and e^{\boldsymbol{A}} an elementwise
> exponential. In the factor model, H_j is the number of factors of type
> j (H when shared), \boldsymbol{B}\_j the G\times H_j loadings (not the
> platform ratio \tilde{\boldsymbol{B}}), \boldsymbol{B}(\boldsymbol{p})
> their mixture, \boldsymbol{\Psi}\_j the diagonal uniquenesses (not the
> dispersion \psi_g nor the loss \Psi of [Theorem 1](#thm-uacv)),
> \boldsymbol{f}\_c the factor scores of cell c, \boldsymbol{e}\_c a
> standardised cell,
> \boldsymbol{M}\_j=\mathbf{I}+\boldsymbol{B}\_j^{\top}\boldsymbol{\Psi}\_j^{-1}\boldsymbol{B}\_j
> and \boldsymbol{O} an orthogonal matrix. \boldsymbol{E}\_j,
> \boldsymbol{E}(\boldsymbol{p}) and \zeta are defined in
> [Eq. 18](#eq-cov-size-axis). \bar{\boldsymbol{R}} is the pooled
> within-type correlation of one time and \beta its weight; \mathcal{I}
> the bulk replicates of one time × condition; \ell^{\mathrm{bulk}}\_i
> the profile log-likelihood of bulk i. \boldsymbol{Y} and
> \boldsymbol{P} stack the bulks and their compositions.

## Introduction

This vignette states which covariance DeCovarT needs from a single-cell
reference, and how it is estimated. The target is the within-type
covariance \boldsymbol{\Sigma}\_{W,j} that enters the likelihood, not a
biologically interpretable gene regulatory network. Three families of
estimator are used: linear shrinkage towards a scaled identity or
towards the sample variances, and Gaussian factor analysis
([Sec. 2](#sec-cov-estimators)). The plug-in is the linear shrinkage of
the empirical covariance ([Sec. 2.1](#sec-cov-shrinkage)). Five
alternatives are kept as **sensitivity analyses** of that choice: a
denoised version of the shrinkage ([Sec. 1.1](#sec-raw-vs-denoised)), a
two-parameter shrinkage towards the pooled within-type correlation
([Sec. 4.1.1](#sec-cov-bulk-selection)), Gaussian factor analysis per
type or with shared loadings ([Sec. 2.2](#sec-cov-factor)) and one
sparse-precision estimator, `PLNnetwork` ([Sec. 3](#sec-cov-sparse)).
All six are scored by the same nested cross-validation
([Sec. 4.1](#sec-cov-cv)), and their effect on the proportions is
measured in the misspecification sweep of the reproducibility book. The
application to the Suppinger gastruloid reference (gene panel, cell
counts, solver settings, outputs) is in the [covariance chapter of the
reproducibility
book](https://github.com/bastienchassagnol/DeCovarT_reproducibility/blob/main/docs/03-covariance-estimation.qmd).

> **Note 1: Why a regularised covariance rather than a sparse
> precision**
>
> DeCovarT evaluates a Gaussian likelihood whose covariance is a sum of
> cell-type covariances. With one single-cell specimen, the identified
> object is the within-type cell-to-cell covariance
> \boldsymbol{\Sigma}\_{W,j}, which enters linearly in p\_{ji}
> ([one-replicate
> regime](https://bastienchassagnol.github.io/DeCovarT/articles/02-1-single-cell-generative-optimisation.html#sec-one-replicate)).
> With purified population profiles, \boldsymbol{\Sigma}\_j enters
> through \sum_jp\_{ji}^{2}\boldsymbol{\Sigma}\_j
> ([convolution](https://bastienchassagnol.github.io/DeCovarT/articles/05-1-review-distribution-aware.html#eq-gaussian-convolution)).
> Three arguments favour the covariance as the estimated object. They do
> not carry the same weight.
>
> - **Marginalisation (exact).** If the cells of type j have covariance
>   \boldsymbol{\Sigma}\_j over all genes, the covariance of a panel
>   \mathcal{P} is the sub-matrix
>   (\boldsymbol{\Sigma}\_j)\_{\mathcal{P}\mathcal{P}}, whatever other
>   genes are measured. The precision of the panel is
>   \\(\boldsymbol{\Sigma}\_j)\_{\mathcal{P}\mathcal{P}}\\^{-1}, a Schur
>   complement of \boldsymbol{\Omega}\_j, not the sub-matrix
>   (\boldsymbol{\Omega}\_j)\_{\mathcal{P}\mathcal{P}}. Removing one
>   gene u from the panel changes the remaining entries to
>
>   \omega'\_{gg'}=\omega\_{gg'}-\frac{\omega\_{gu}\\\omega\_{g'u}}{\omega\_{uu}}
>   , \tag{1}
>
>   so a precision entry, and the conditional variance 1/\omega\_{gg},
>   change exactly when both genes are neighbours of u; the covariance
>   entries do not change. A covariance entry is a property of a gene
>   pair; a precision entry is a property of the panel. The consequence
>   for the prior: regulators outside the panel, including genes removed
>   by the feature selection, fill in the panel precision. A few such
>   latent variables make the marginal precision sparse plus low rank
>   rather than sparse ([Chandrasekaran et al.
>   2012](#ref-chandrasekaranLatentVariableGraphical2012)), so a sparse
>   \boldsymbol{\Omega}\_j on a selected panel is a weak assumption.
>
> - **The mixture discards the zeros (generic).** Sums such as
>   \sum_jp\_{ji}\boldsymbol{\Sigma}\_{W,j} or
>   \sum_jp\_{ji}^{2}\boldsymbol{\Sigma}\_j have dense inverses even
>   when every \boldsymbol{\Omega}\_j is sparse, outside special cases
>   such as diagonal \boldsymbol{\Sigma}\_j. The likelihood uses each
>   \boldsymbol{\Sigma}\_j only through the sum, which it then inverts.
>
> - **Variance against bias (depends on the truth).** A sparse
>   \boldsymbol{\Omega}\_j has \|E_j\|+G free parameters instead of
>   G(G+1)/2. That lowers the variance when the truth is sparse in
>   \boldsymbol{\Omega}\_j and adds bias when it is not. The inverse
>   matters for DeCovarT: Stein’s loss
>   ([Proposition 1](#prp-gaussian-logscore)) weighs
>   \boldsymbol{\Sigma}^{-1} as well as \boldsymbol{\Sigma}. The
>   question is which object carries the structural assumption, not
>   whether the inverse is used.
>
> The same choice is standard for Gaussian plug-in classifiers, whose
> discriminant is a likelihood with an estimated covariance. Regularised
> discriminant analysis shrinks each class covariance towards a pooled
> or diagonal target ([Friedman
> 1989](#ref-friedmanRegularizedDiscriminantAnalysis1989)). In high
> dimension, the diagonal plug-in (“naive Bayes”) can beat the
> sample-covariance plug-in of Fisher’s linear discriminant ([Bickel and
> Levina 2004](#ref-bickelTheoryFishersLinear2004)). Warton tunes a
> ridge-regularised correlation matrix by cross-validated normal
> likelihood, the criterion of [Sec. 4.1](#sec-cov-cv). These results
> support a regularised covariance for prediction. None shows that it
> beats a sparse precision when the truth is sparse in
> \boldsymbol{\Omega}\_j; that is why a sparse-precision estimator stays
> as a sensitivity analysis. The zeros of \boldsymbol{\Omega}\_j and
> their recovery ([Sec. 1.2](#sec-cov-regimes), layer 3) matter for a
> network, not for the deconvolution. When the proportions are known,
> `CSNet` estimates type-level co-expression from the same convolution
> ([CSNet](https://bastienchassagnol.github.io/DeCovarT/articles/05-1-review-distribution-aware.html#sec-csnet))
> ([Su et al. 2024](#ref-suEstimatingCellTypeSpecificGene2024)).
>
> A diagonal precision matrix from the standard graphical lasso is a
> detection threshold, not an absence of dependence. On the correlation
> scale, the graphical lasso returns a diagonal precision as soon as
> every correlation lies below the penalty. The largest correlation
> among truly null pairs is about \sqrt{4\log G/C_j}, which is 0.35 for
> G=500 and C_j=200. A precision estimated with fewer cells than this
> threshold requires is therefore diagonal by construction.

| Estimator | Role | Data it sees | Tuning parameter | Object exported to DeCovarT | Graph |
|----|----|----|----|----|----|
| Linear shrinkage, diagonal or isotropic target ([Sec. 2.1](#sec-cov-shrinkage)) | plug-in | raw per-cell counts | shrinkage intensity \lambda\in\[0,1\], grid, bulk likelihood (default) or held-out log-score | dense \widehat{\boldsymbol{\Sigma}}\_j; variances kept with the diagonal target | none |
| Denoised shrinkage ([Sec. 1.1](#sec-raw-vs-denoised)) | sensitivity | raw counts, moment-corrected | \lambda, grid; \kappa bracketed, not tuned | dense \widehat{\boldsymbol{\Sigma}}^{\mathrm{bio}}\_j | none |
| Two-parameter shrinkage ([Sec. 4.1.1](#sec-cov-bulk-selection)) | sensitivity | correlation \boldsymbol{R}\_j of the raw counts and the pooled within-type correlation \bar{\boldsymbol{R}} of the time | pooling weight \beta and shrinkage intensity \lambda | dense \boldsymbol{\Delta}\_j^{1/2}\bigl\[(1-\lambda)\\(1-\beta)\boldsymbol{R}\_j+\beta\bar{\boldsymbol{R}}\\+\lambda\mathbf{I}\bigr\]\boldsymbol{\Delta}\_j^{1/2} | none |
| Gaussian factor analysis, per type ([Sec. 2.2](#sec-cov-factor)) | sensitivity | correlation \boldsymbol{R}\_j of the raw counts | rank H_j | \boldsymbol{\Delta}\_j^{1/2}(\boldsymbol{B}\_j\boldsymbol{B}\_j^{\top}+\boldsymbol{\Psi}\_j)\boldsymbol{\Delta}\_j^{1/2} ([Eq. 14](#eq-cov-fa-model)) | none |
| Gaussian factor analysis, shared loadings ([Sec. 2.2](#sec-cov-factor)) | sensitivity | correlations \boldsymbol{R}\_1,\dots,\boldsymbol{R}\_J of one time | rank H, one per time | \boldsymbol{\Delta}\_j^{1/2}(\boldsymbol{B}\boldsymbol{B}^{\top}+\boldsymbol{\Psi}\_j)\boldsymbol{\Delta}\_j^{1/2} | none |
| `PLNnetwork` ([Sec. 3.1](#sec-cov-pln)) | sensitivity | raw UMIs, offset \log s_c | \lambda, grid | linear moments of the latent (\boldsymbol{\mu}\_z,\boldsymbol{\Sigma}\_z) ([Eq. 22](#eq-pln-linear)) | support of the latent precision |

Table 1: Six estimators of the within-type covariance. The sparse
estimator (`PLNnetwork`) targets *direct* interactions (non-zero partial
correlations of the latent layer); the three shrinkage estimators keep
direct and indirect associations; the two factor models keep a few
shared directions of correlation and set the rest to zero. The
two-parameter shrinkage has two tuned parameters, every other estimator
one, chosen on held-out cells ([Sec. 4.1](#sec-cov-cv)) or by the bulk
likelihood ([Sec. 4.1.1](#sec-cov-bulk-selection)).

### Which covariance: raw or denoised

The empirical covariance of raw UMI counts mixes biological covariation
with two measurement terms. This section separates them, states which of
them the bulk inherits, and gives one preprocessing step for every
estimator of [Table 1](#tbl-cov-estimators).

#### Measurement model and unknown terms

A reference cell c of type j is counted as ([Poisson
measurement](https://bastienchassagnol.github.io/DeCovarT/articles/03-3-measurement-expression-models.html#eq-poisson-measurement))

x\_{gc}\mid s^{\mathrm{tech}}\_c,\boldsymbol{m}\_{\cdot c}
\sim\mathrm{Poisson}\bigl(s^{\mathrm{tech}}\_c\\b_g\\m\_{gc}\bigr),
\qquad \boldsymbol{m}\_{\cdot
c}=s^{\mathrm{bio}}\_c\\\boldsymbol{\lambda}\_{\cdot c}, \tag{2}

with s^{\mathrm{bio}}\_c, s^{\mathrm{tech}}\_c and
\boldsymbol{\lambda}\_{\cdot c} independent. The unknown terms are:

- s_c=s^{\mathrm{bio}}\_cs^{\mathrm{tech}}\_c, the size factor of cell
  c: a dimensionless, cell-wide factor. s^{\mathrm{bio}}\_c is
  biological (cell volume, cycle phase), s^{\mathrm{tech}}\_c technical
  (capture efficiency, sequencing depth of the droplet).

- \nu=\operatorname{CV}^{2}(s_c), the extrinsic noise, and its two parts
  \nu^{\mathrm{bio}} and \nu^{\mathrm{tech}}.

- \boldsymbol{\lambda}\_{\cdot c}, the size-free expression, with
  covariance \boldsymbol{\Sigma}^{\lambda}\_j within type j. It is the
  mean of the Poisson measurement once s_c and b_g are factored out,
  proportional to the molecule content \boldsymbol{m}\_{\cdot c}
  ([Sarkar and Stephens
  2021](#ref-sarkarSeparatingMeasurementExpression2021); [Fang and
  Pachter 2025](#ref-fangExtrinsicBiologicalStochasticity2025)). It is
  not a transcription rate in the sense of kinetic models of bursting,
  in which the molecule count is itself random given the rates ([Gorin
  et al. 2025](#ref-gorinMonodModelBased2025)).

- b_g, the capture efficiency of gene g, with
  \boldsymbol{\mathcal{B}}=\operatorname{diag}(\boldsymbol{b}).

- \tilde{\boldsymbol{\mu}}\_{\cdot j}=\mathbb{E}\[\boldsymbol{x}\_{\cdot
  c}\mid j\] and S_j=\mathbf{1}^{\top}\tilde{\boldsymbol{\mu}}\_{\cdot
  j}, the mean and the mean transcriptome size of a type-j cell, in
  counts.

- \boldsymbol{\Sigma}^{\mathrm{bio}}\_j, the covariance of the captured
  content at unit technical factor, and its mixture
  \boldsymbol{S}^{\mathrm{bio}}(\boldsymbol{p}):

  \boldsymbol{\Sigma}^{\mathrm{bio}}\_j
  =\operatorname{Cov}\bigl(s^{\mathrm{bio}}\_c\boldsymbol{\mathcal{B}}\boldsymbol{\lambda}\_{\cdot
  c}\mid j\bigr)
  =(1+\nu^{\mathrm{bio}})\\\boldsymbol{\mathcal{B}}\boldsymbol{\Sigma}^{\lambda}\_j\boldsymbol{\mathcal{B}}
  +\nu^{\mathrm{bio}}\\\tilde{\boldsymbol{\mu}}\_{\cdot
  j}\tilde{\boldsymbol{\mu}}\_{\cdot j}^{\top}, \qquad
  \boldsymbol{S}^{\mathrm{bio}}(\boldsymbol{p})=\sum_jp_j\boldsymbol{\Sigma}^{\mathrm{bio}}\_j
  . \tag{3}

  It keeps the biological size; it is what the [denoised within-type
  covariance](https://bastienchassagnol.github.io/DeCovarT/articles/03-3-measurement-expression-models.html#eq-denoised-within)
  estimates.

- a_i, c_i=a_in_i and \phi_i=a_i^{2}n_i, the bulk scales: a_i is the
  bulk depth per cell relative to the reference, n_i the number of cells
  behind bulk sample i.

#### Size factors: what they are and how they relate

**Why \mathbb{E}\[s_c\mid j\]=1.** [Eq. 2](#eq-cov-measurement) depends
on the cell factors only through the product
s_c\boldsymbol{\lambda}\_{\cdot c}: for any k\>0, the pair
(ks_c,\boldsymbol{\lambda}\_{\cdot c}/k) gives the same law. The scale
of s_c is not identified, and one constraint per type fixes it, as in
Fang and Pachter (their equations 1–2):
\mathbb{E}\[s^{\mathrm{bio}}\_c\mid
j\]=\mathbb{E}\[s^{\mathrm{tech}}\_c\mid j\]=1. By independence,

\mathbb{E}\[s_c\mid
j\]=\mathbb{E}\[s^{\mathrm{bio}}\_c\]\\\mathbb{E}\[s^{\mathrm{tech}}\_c\]=1,
\qquad \tilde{\boldsymbol{\mu}}\_{\cdot
j}=\boldsymbol{\mathcal{B}}\\\mathbb{E}\[\boldsymbol{\lambda}\_{\cdot
c}\mid j\], \qquad \mathbb{E}\[x\_{+c}\mid s_c,j\]=s_c\\S_j , \tag{4}

so the type-level size goes into the mean, and the size factor is the
library rescaled by it. Its plug-in estimate \hat
s_c=x\_{+c}\big/\bigl(C_j^{-1}\sum\_{c'\in j}x\_{+c'}\bigr) has mean
exactly one over the cells of type j.

**Why 1+\nu=(1+\nu^{\mathrm{bio}})(1+\nu^{\mathrm{tech}}).** With
\mathbb{E}\[s_c\]=1,
\nu=\operatorname{Var}(s_c)/\mathbb{E}\[s_c\]^{2}=\mathbb{E}\[s_c^{2}\]-1,
and the same holds for each factor. Independence of the two factors
gives

1+\nu=\mathbb{E}\bigl\[(s^{\mathrm{bio}}\_c)^{2}\bigr\]\\\mathbb{E}\bigl\[(s^{\mathrm{tech}}\_c)^{2}\bigr\]
=(1+\nu^{\mathrm{bio}})(1+\nu^{\mathrm{tech}}), \qquad
\nu=\nu^{\mathrm{bio}}+\nu^{\mathrm{tech}}+\nu^{\mathrm{bio}}\nu^{\mathrm{tech}}
. \tag{5}

The identity needs s^{\mathrm{bio}}\_c independent of
s^{\mathrm{tech}}\_c. A capture efficiency that grows with cell volume
would break it.

**S_j against s_c.** The two are different objects. S_j is a type-level
mean transcriptome size, in counts; s_c is a within-type, dimensionless
fluctuation around it, and \hat s_c is the library rescaled by \hat S_j.
Both split into a technical and a biological part:

- **Technical level.** If one capture protocol, one chemistry and one
  sequencing run serve every type, the mean technical level
  S^{\mathrm{tech}} is shared, enters c_i, and drops out of the
  proportions. That sharing is an assumption: a type-specific capture
  (lysis, RNA content near saturation) would be confounded with biology.
- **Biological level.** S^{\mathrm{bio}}\_j is not shared: transcriptome
  size depends on the type and on its state ([Lu et al.
  2025](#ref-luTranscriptomeSizeMatters2025); [Fang and Pachter
  2025](#ref-fangExtrinsicBiologicalStochasticity2025)). It is what
  turns cell fractions into transcript fractions ([cell
  size](https://bastienchassagnol.github.io/DeCovarT/articles/02-1-single-cell-generative-optimisation.html#sec-cell-size-covariance),
  [RNA versus cell
  fraction](https://bastienchassagnol.github.io/DeCovarT/articles/02-1-single-cell-generative-optimisation.html#sec-uncoupling)).
- **Without spike-ins**, neither s^{\mathrm{tech}}\_c nor a
  type-specific capture can be separated from the biological size. The
  data identify only the product s_c, and only up to the constraint of
  [Eq. 4](#eq-size-factor-mean).

#### What the raw covariance contains

The law of total covariance applied to [Eq. 2](#eq-cov-measurement)
gives

\boldsymbol{\Sigma}^{\mathrm{raw}}\_j
=\operatorname{Cov}(\boldsymbol{x}\_{\cdot c}\mid j)
=\underbrace{\operatorname{diag}(\tilde{\boldsymbol{\mu}}\_{\cdot
j})}\_{\text{Poisson sampling}}
+\underbrace{(1+\nu^{\mathrm{tech}})\\\boldsymbol{\Sigma}^{\mathrm{bio}}\_j}\_{\text{biology}}
+\underbrace{\nu^{\mathrm{tech}}\\\tilde{\boldsymbol{\mu}}\_{\cdot
j}\tilde{\boldsymbol{\mu}}\_{\cdot j}^{\top}}\_{\text{technical size}} .
\tag{6}

It is the matrix form of [the count
covariance](https://bastienchassagnol.github.io/DeCovarT/articles/03-3-measurement-expression-models.html#eq-count-covariance),
grouped by what the bulk inherits. Solving for
\boldsymbol{\Sigma}^{\mathrm{bio}}\_j with
\kappa=\nu^{\mathrm{tech}}/(1+\nu^{\mathrm{tech}}) gives
\boldsymbol{\Sigma}^{\mathrm{bio}}\_j=\boldsymbol{\Sigma}^{\mathrm{raw}}\_j-\operatorname{diag}(\tilde{\boldsymbol{\mu}}\_{\cdot
j})-\kappa\\\boldsymbol{\Sigma}^{\mathrm{raw}}\_j-\operatorname{diag}(\tilde{\boldsymbol{\mu}}\_{\cdot
j})+\tilde{\boldsymbol{\mu}}\_{\cdot j}\tilde{\boldsymbol{\mu}}\_{\cdot
j}^{\top}\\, whose sample version, with a finite-sample correction, is
[the denoised within-type
covariance](https://bastienchassagnol.github.io/DeCovarT/articles/03-3-measurement-expression-models.html#eq-denoised-within).
The Poisson diagonal also attenuates every correlation of the raw
counts, most for lowly expressed genes
([Sec. 5.1](#sec-grn-attenuation)). The rank-one technical size term is
the extrinsic variance of a capture factor ([two-gene
derivation](https://bastienchassagnol.github.io/DeCovarT/articles/03-3-measurement-expression-models.html#eq-extrinsic-two-gene)).
It transfers to the bulk only if it is biological, because bulk RNA-seq
has no cell-by-cell capture step, and the shrinkage covariance estimator
attenuates the biological and the technical parts alike.

#### Which matrix enters the bulk

The bulk is counted once, at its own depth, from the pooled molecules.
On the reference capture scale, with n_i cells drawn with proportions
\boldsymbol{p}\_{\cdot i},

\boldsymbol{y}\_{\cdot i}\mid\\\boldsymbol{m}\_{\cdot c}\\
\sim\mathrm{Poisson}\Bigl(a_i\sum\_{c}\boldsymbol{\mathcal{B}}\boldsymbol{m}\_{\cdot
c}\Bigr) \quad\Longrightarrow\quad
\operatorname{Cov}\boldsymbol{y}\_{\cdot i}
=\phi_i\boldsymbol{S}^{\mathrm{bio}}(\boldsymbol{p}\_{\cdot
i})+c_i\operatorname{diag}(\tilde{\boldsymbol{\mu}}\boldsymbol{p}\_{\cdot
i}). \tag{7}

Keeping each reference-counted molecule with probability a_i\le1
(binomial thinning) gives the same law. A model that counts every cell
at the reference depth and then multiplies the counts by a_i would scale
the Poisson diagonal by \phi_i instead of c_i; no library preparation
does that, and it is not used. Two consequences follow. The sampling
noise of the reference does not enter the bulk; the bulk has its own,
once. And the technical size factor of the reference cells does not
enter either: the bulk has no droplets. In units of \phi_i,

\operatorname{Cov}\boldsymbol{y}\_{\cdot i}
=\phi_i\bigl\\\boldsymbol{S}^{\mathrm{bio}}(\boldsymbol{p}\_{\cdot i})
+a_i^{-1}\operatorname{diag}(\tilde{\boldsymbol{\mu}}\boldsymbol{p}\_{\cdot
i})\bigr\\, \qquad a_i=\phi_i/c_i, \tag{8}

so, with \nu^{\mathrm{tech}}=0, the right plug-in depends on the bulk
depth per cell a_i:

- a_i=1, the bulk counted at the per-cell depth of the reference: the
  raw covariance is exact;
- a_i\>1: the raw covariance over-weights the sampling diagonal by the
  factor a_i; the denoised covariance alone is the limit a_i\to\infty;
- a_i\<1: the raw covariance under-weights the diagonal by the factor
  a_i, and the denoised one drops it;
- in every case the off-diagonal entries are those of
  \phi_i\boldsymbol{S}^{\mathrm{bio}}; the choice moves the gene weights
  and the correlations, not the network. Gene g is dominated by sampling
  noise when
  \tilde\mu_g(\boldsymbol{p})\>a_iS^{\mathrm{bio}}\_{gg}(\boldsymbol{p}).

The plug-in that holds at every depth is the denoised covariance plus
the bulk sampling term
c_i\operatorname{diag}(\tilde{\boldsymbol{\mu}}\boldsymbol{p}\_{\cdot
i}). For UMI-like bulk counts it adds no parameter, since c_i and \phi_i
are already estimated; read counts need a dispersion \omega_i\ge1 in
front of the term, which one sample identifies weakly. The covariance is
then no longer proportional to \phi_i, so the closed form \hat\phi=Q/G
of the [closed-form
scales](https://bastienchassagnol.github.io/DeCovarT/articles/02-1-single-cell-generative-optimisation.html#eq-sc-closed-scales)
is lost and \phi_i is profiled numerically, in one dimension.

**Status.** This variant is not implemented:
[`deconvolute_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_single_cell.md)
uses one matrix, and with a raw \boldsymbol{\Sigma}\_{W,j} it assumes
a_i=1 and \nu^{\mathrm{tech}}=0. The raw plug-in stays the default; the
denoised covariance is the target and enters as a sensitivity arm
([Table 1](#tbl-cov-estimators)).

**Which regime to expect.** Taking expectations of the library sizes in
[Eq. 7](#eq-bulk-sampling),

a_i\approx\frac{y\_{+i}}{n_i\sum_jp\_{ji}S_j}, \tag{9}

the bulk counts per cell over the reference counts per cell. A bulk
library is deeper in total than one droplet, but it spreads that depth
over every cell of the sample, so a_i\<1 is the usual case. For
illustration (our numbers, not a measurement), a bulk library of
2\times10^{7} counts from 10^{5} cells against a reference with
5\times10^{3} UMIs per cell gives a_i=0.04; if those counts behave as
UMIs, a gene is then dominated by bulk sampling noise unless its
biological Fano factor S^{\mathrm{bio}}\_{gg}/\tilde\mu_g exceeds 25.
Bulk counts are reads, not molecules: amplification makes them
overdispersed (\omega_i\ge1), which lowers the effective depth to
a_i/\omega_i. The Suppinger value needs n_i, the number of cells per
bulk sample; it is computed in the [reproducibility
book](https://github.com/bastienchassagnol/DeCovarT_reproducibility/blob/main/docs/03-covariance-estimation.qmd).
The identities of this subsection are checked in the SymPy ledger of the
CardamomOT comparison note (`answer-cardamomOT/verification/`).

#### Library normalisation without spike-ins

The Suppinger reference has no spike-ins. Two treatments of the size
factor are possible:

| Option | Exported mean \widehat{\boldsymbol{\mu}}\_{\cdot j} | Exported covariance \widehat{\boldsymbol{\Sigma}}\_{j} |
|----|----|----|
| \(a\) Raw per-cell counts, at most one global constant | unbiased for \tilde{\boldsymbol{\mu}}\_{\cdot j} ([Eq. 4](#eq-size-factor-mean)); keeps S_j, so \boldsymbol{p}\_{\cdot i} stays a cell proportion | keeps the biological size (wanted); keeps the Poisson diagonal and the technical rank-one term of [Eq. 6](#eq-raw-decomposition) (unwanted; the latter inflates every correlation) |
| \(b\) Each cell divided by its total library | removes S_j: signatures become transcript fractions, and the fit returns q\_{ji}\propto p\_{ji}S_j | removes the technical size (wanted) and the biological size (unwanted); a panel total adds closure correlations, a full-library total a smaller amount |

Table 2: Raw counts against per-cell library normalisation, without
spike-ins.

**Decision.** No per-cell normalisation for the exported moments. The
mean is computed on raw per-cell counts, the default signature of
[normalisation that preserves the linear
mixture](https://bastienchassagnol.github.io/DeCovarT/articles/02-1-single-cell-generative-optimisation.html#sec-norm-linear).
The covariance is computed on the same counts, then corrected by the
moment estimator with the share \kappa bracketed:

- \kappa=0 treats all size variation as biological and removes only the
  Poisson diagonal;
- \kappa=\hat\nu/(1+\hat\nu), with \hat\nu the total extrinsic noise
  ([Fang–Pachter
  estimate](https://bastienchassagnol.github.io/DeCovarT/articles/03-3-measurement-expression-models.html#sec-extrinsic-noise),
  the mode of the normalised covariances over gene pairs), treats it all
  as technical. It returns
  \boldsymbol{\mathcal{B}}\boldsymbol{\Sigma}^{\lambda}\_j\boldsymbol{\mathcal{B}},
  approximately the covariance that option (b) estimates.

Spike-ins would reduce the bracket to one value. Ambient RNA from empty
droplets is the only possible proxy here TODO: check whether GSE229513
provides raw droplet matrices. Size factors remain the right tool inside
the gene-wise tests of the feature selection, where they are offsets for
a nuisance ([feature
selection](https://bastienchassagnol.github.io/DeCovarT/articles/03-1-feature-selection.md));
that use is different.

#### One preprocessing step for every estimator

The denoising is a moment correction of \boldsymbol{V}\_j, applied
before any regularisation:

1.  Compute \boldsymbol{V}\_j and \bar{\boldsymbol{x}}\_j on the raw
    per-cell counts of the C_j cells.
2.  Apply [the denoised within-type
    covariance](https://bastienchassagnol.github.io/DeCovarT/articles/03-3-measurement-expression-models.html#eq-denoised-within)
    at the two ends of the bracket, \kappa=0 and
    \kappa=\hat\nu/(1+\hat\nu).
3.  Project on the positive semi-definite cone. The corrected matrix is
    indefinite in general: subtracting
    \operatorname{diag}(\bar{\boldsymbol{x}}\_j) gives negative
    variances to genes whose variance is close to their mean, and with
    C_j\le G the null directions of \boldsymbol{V}\_j become negative
    eigenvalues. Clipping the eigenvalues at zero is the nearest
    positive semi-definite matrix in Frobenius norm. The corrected
    covariances of errors-in-variables regression meet the same problem:
    CoCoLasso projects on the cone, Loh and Wainwright regularise the
    indefinite matrix directly ([Datta and Zou
    2017](#ref-dattaCocolassoHighDimensional2017); [Loh and Wainwright
    2012](#ref-lohHighDimensionalRegression2012)).
4.  Regularise as in [Table 1](#tbl-cov-estimators):
    - shrinkage: the diagonal target on the denoised variances;
    - `PLNnetwork`: no correction (below).

A gene whose denoised variance is zero contributes only through the bulk
sampling term. \boldsymbol{\Sigma}^{\mathrm{bio}}\_j needs to be
positive semi-definite, not definite, once that term is in the bulk
covariance; until it is implemented, a small eigenvalue floor keeps the
plug-in invertible. The held-out score of [Sec. 4.1](#sec-cov-cv)
compares a denoised fit with the others only after the measurement terms
of [Eq. 6](#eq-raw-decomposition) are added back, because the held-out
cells are raw counts.

**`PLNnetwork` needs no moment correction, but needs a choice at
export.** Its latent covariance \boldsymbol{\Sigma}\_z excludes the
Poisson noise by construction. Its offset, the full library s_c, removes
all cell-level size variation, biological size included, as scVI’s
library factor does
([scVI](https://bastienchassagnol.github.io/DeCovarT/articles/03-3-measurement-expression-models.html#sec-batch-methods)).
The linear-moment map decides what is put back.
[Eq. 23](#eq-pln-linear-avg) without its Poisson term \bar
s\operatorname{diag}(\boldsymbol{m}) is the \kappa=0 end; holding s_c at
\bar s is the other end. The correspondence is approximate, because the
offset is the observed library, which carries Poisson noise and the
variation of \mathbf{1}^{\top}\boldsymbol{\lambda}\_{\cdot c}.

### Sample-size regimes

Three requirements are often conflated. They are ordered here by the
number of cells they need; the mean is estimated throughout, and
\boldsymbol{X}\_c is the centred C_j\times G matrix of the type-j cells.

#### Layer 1: a regularised estimate exists (C_j\ge2)

DeCovarT’s plug-in needs an estimate that is finite, positive definite
and unique. It does not need the zeros of \boldsymbol{\Omega}\_j. The
penalty, the constraint or the structure, not the data, makes such an
estimate exist when C_j\le G ([Table 3](#tbl-cov-existence)).

| Estimator | Formula | Unique positive-definite estimate when |
|----|----|----|
| Empirical covariance (maximum likelihood; not used) | \boldsymbol{V}\_j=\boldsymbol{X}\_c^{\top}\boldsymbol{X}\_c/C_j | C_j\ge G+1 and \operatorname{rank}\boldsymbol{X}\_c=G |
| Linear shrinkage | (1-\lambda)\boldsymbol{V}\_j+\lambda\boldsymbol{T}, \lambda\in(0,1\]; Ledoit–Wolf \boldsymbol{T}=(\operatorname{tr}\boldsymbol{V}\_j/G)\mathbf{I}, Schäfer–Strimmer \boldsymbol{T}=\boldsymbol{\Delta}\_j | C_j\ge2, \boldsymbol{T}\succ0 and \lambda\>0 |
| Condition-number constraint | maximum likelihood subject to \operatorname{cond}(\boldsymbol{\Sigma})\le a bound; the eigenvalues of \boldsymbol{V}\_j are clipped to an interval with that ratio | C_j\ge2, \boldsymbol{V}\_j\neq\boldsymbol{0} (our reading for an estimated mean) |
| Structured \boldsymbol{\Sigma} | factor plus diagonal, banded, or linear in known matrices | \operatorname{rank}\boldsymbol{V}\_j=G in the result we read; below that, per structure |

Table 3: When each covariance estimator of type j is well defined.

- **Shrinkage** ([Schäfer and Strimmer
  2005](#ref-sch%C3%A4ferShrinkageApproachLargescale2005)) ([Ledoit and
  Wolf 2004](#ref-ledoitWellconditionedEstimatorLargedimensional2004)):
  the smallest eigenvalue of
  (1-\lambda)\boldsymbol{V}\_j+\lambda\boldsymbol{T} is at least \lambda
  times that of \boldsymbol{T}, whatever the rank of \boldsymbol{V}\_j.
  The diagonal target needs every V\_{gg}\>0, hence the presence gate
  ([presence](https://bastienchassagnol.github.io/DeCovarT/articles/03-1-feature-selection.html#sec-fs-presence));
  the scaled identity needs only \boldsymbol{V}\_j\neq\boldsymbol{0}.
- **Condition number**: Won and co-authors keep the eigenvectors of
  \boldsymbol{V}\_j, clip its eigenvalues in closed form, and choose the
  bound by predictive likelihood; the estimate is well conditioned “even
  when n\<p” (p. 5). Their model has a known zero mean. ([Won et al.
  2013](#ref-wonConditionnumberregularizedCovarianceEstimation2013))
- **Structure on \boldsymbol{\Sigma}**: for linear covariance models the
  likelihood is strictly concave on
  \\\boldsymbol{0}\prec\boldsymbol{\Sigma}\prec2\boldsymbol{V}\_j\\, but
  existence is shown for a full-rank \boldsymbol{V}\_j, so it does not
  relax C_j\ge G+1; a factor model can have an unbounded likelihood when
  a specific variance tends to zero (our reading). ([Zwiernik et al.
  2017](#ref-zwiernikMaximumLikelihoodEstimation2017))

None of these estimators needs a sparse truth. Layer 1 is all the
plug-in needs.

#### Layer 2: the unconstrained maximum-likelihood estimate exists (C_j\ge G+1)

The rank of \boldsymbol{V}\_j is that of \boldsymbol{X}\_c, at most
\min(C_j-1,G), with equality almost surely for Gaussian cells, since
C_j\boldsymbol{V}\_j\sim W_G(C_j-1,\boldsymbol{\Sigma}\_{W,j})
([Muirhead 1982, ch.
3](#ref-muirheadAspectsMultivariateStatistical1982)). \boldsymbol{V}\_j
is positive definite if and only if
\operatorname{rank}\boldsymbol{X}\_c=G: this needs C_j\ge G+1 and no
exact linear relation between genes. With C_j\le G the centred profiles
always satisfy one; a gene constant within the type is the simplest,
which the presence gate removes, but the gate is necessary, not
sufficient. When \boldsymbol{V}\_j is singular, the Gaussian
log-likelihood is unbounded above along its null directions and the
maximum-likelihood estimate does not exist.

**The precision has the same existence threshold, and a worse
accuracy.** \widehat{\boldsymbol{\Omega}}\_j=\boldsymbol{V}\_j^{-1}
exists exactly when \boldsymbol{V}\_j does. Its mean, from the inverse
Wishart law, is

\mathbb{E}\bigl\[\boldsymbol{V}\_j^{-1}\bigr\]
=\frac{C_j}{C_j-G-2}\\\boldsymbol{\Omega}\_j, \qquad C_j\ge G+3,
\tag{10}

so with C_j=2G the precision is inflated by a factor close to two. The
spectrum explains why: when \boldsymbol{\Sigma}\_{W,j}=\mathbf{I} and
G/C_j\to\eta\<1, the eigenvalues of \boldsymbol{V}\_j spread over
\[(1-\sqrt{\eta})^{2},(1+\sqrt{\eta})^{2}\] (Marchenko–Pastur), and the
smallest ones drive \boldsymbol{V}\_j^{-1}. ([Marčenko and Pastur
1967](#ref-marcenkoDistributionEigenvaluesSets1967)) A consistent
estimate of a dense \boldsymbol{\Omega}\_j in operator norm needs
G/C_j\to0, that is C_j\gg G, not only C_j\>G.

**Between layers 1 and 2: the MLE on a fixed graph.** Dempster’s refit
under the zeros of a graph \mathcal{G} with edge set E,

\widehat{\boldsymbol{\Omega}}\_{E}
=\arg\max\_{\boldsymbol{\Omega}\succ0}
\log\det\boldsymbol{\Omega}-\operatorname{tr}(\boldsymbol{V}\_j\boldsymbol{\Omega})
\quad\text{s.t.}\quad \omega\_{gg'}=0\\ \\ \forall\\(g,g')\notin E,
\tag{11}

exists for almost every sample once
C_j-1\ge\operatorname{mlt}(\mathcal{G}), the maximum-likelihood
threshold of the graph (with an estimated mean; the published statements
assume a known zero mean). On that graph:

- a *clique* is a set of genes pairwise joined by edges, and
  \operatorname{cl}(\mathcal{G}) the size of the largest;
- a graph is *chordal* if every cycle through four or more genes has a
  chord; \operatorname{tw}(\mathcal{G})+1 is the smallest clique number
  of a chordal graph containing \mathcal{G};
- \operatorname{cl}(\mathcal{G})\le\operatorname{mlt}(\mathcal{G})\le\operatorname{tw}(\mathcal{G})+1\le
  G, with equality on the left for chordal graphs, and the smallest k
  with an empty k-core also bounds \operatorname{mlt} from above, so
  sparse graphs have small thresholds ([Uhler
  2012](#ref-uhlerGeometryMaximumLikelihood2012); [Gross and Sullivant
  2018](#ref-grossMaximumLikelihoodThreshold2018); [Bernstein and Outlaw
  2023](#ref-bernsteinMaximumLikelihoodThresholds2023)).

The refit applies to the support of any sparse arm, here that of
`PLNnetwork`, and needs this intermediate threshold.

TODO (reply to Elias, 2026-11-20): overlay the per-type threshold
C_j=G+1 on the regularisation-path and panel-size figures, so that rare
types reaching it first are visible.

#### Layer 3: the support is recovered

Support recovery by an \ell_1-penalised Gaussian likelihood (the
graphical lasso, the closest reference for the penalty of `PLNnetwork`;
the results are stated for Gaussian data, not for a latent layer) needs
C_j\gtrsim d^{2}\log G, an irrepresentability condition, bounded
eigenvalues and a minimum \|\omega\_{gg'}\| ([Ravikumar et al.
2011](#ref-ravikumarHighdimensionalCovarianceEstimation2011)).
Neighbourhood selection needs d\log G ([Chiquet 2015,
41](#ref-chiquetContributionsSparseMethods2015)), under its own
neighbourhood stability condition ([Meinshausen and Bühlmann
2006](#ref-meinshausenHighdimensionalGraphsVariable2006)). These are
orders without constants. With G=1{,}417 and d=10, d^{2}\log G\approx726
and d\log G\approx73 (natural logarithm); hubs raise d. For a sparse
graph, d^{2}\log G\<G and the threshold lies between layers 1 and 2: far
above two cells, below the G+1 that the unconstrained estimate needs.
For a dense graph, d is of order G and the threshold exceeds layer 2. On
models derived from gene expression the irrepresentability conditions
never held ([Heinävaara et al.
2016](#ref-hein%C3%A4vaaraInconsistency%E2%84%931penalisedSparse2016)),
and they involve the unknown \boldsymbol{\Sigma}\_j: “we can never
verify them on real data” ([Chiquet 2015,
77](#ref-chiquetContributionsSparseMethods2015)).

**Consequence for DeCovarT.** The plug-in needs layer 1 only. A refit
under a selected support needs the intermediate threshold of layer 2.
Any biological reading of the zeros needs layer 3, which is out of scope
here; it can be probed by simulating precisions at the observed C_j with
[`simulate_hierarchical_grn_moments()`](https://bastienchassagnol.github.io/DeCovarT/reference/simulate_hierarchical_grn_moments.md)
and measuring recovery. The reproducibility book tabulates the three
thresholds for the eleven Suppinger units.

**Recall is the wrong measure for a shrinkage estimator.** The shrinkage
covariance estimator sets no correlation to zero, so the estimate has no
edge to count as present or absent ([reproducibility
book](https://github.com/bastienchassagnol/DeCovarT_reproducibility/blob/main/docs/03-covariance-estimation.qmd)).
A covariance entry also aggregates every dependency, direct or relayed
by other genes, so it does not read as an edge. The support threshold
d^{2}\log G is unverifiable in practice, since the maximum degree d is
unknown and the irrepresentability condition cannot be tested on real
data. The shrinkage intensity grows as the number of cells falls; the
book reports it by cell type and cell number.

## Covariance estimators

DeCovarT estimates \boldsymbol{\Sigma}\_{W,j} from the C_j cells of type
j with three regularised estimators. With \boldsymbol{V}\_j the sample
covariance,
\boldsymbol{\Delta}\_j=\operatorname{diag}(\boldsymbol{V}\_j) and
\lambda\in\[0,1\]:

\begin{aligned} \text{isotropic ridge:}&\quad
(1-\lambda)\boldsymbol{V}\_j+\lambda\\\frac{\operatorname{tr}\boldsymbol{V}\_j}{G}\\\mathbf{I},\\
\text{diagonal-target shrinkage:}&\quad
(1-\lambda)\boldsymbol{V}\_j+\lambda\boldsymbol{\Delta}\_j,\\
\text{Gaussian factor analysis:}&\quad
\boldsymbol{B}\_j\boldsymbol{B}\_j^{\top}+\boldsymbol{\Psi}\_j,
\quad\boldsymbol{\Psi}\_j\text{ diagonal.} \end{aligned} \tag{12}

Probabilistic PCA is the special case
\boldsymbol{\Psi}\_j=\sigma^{2}\mathbf{I} of the factor model, not a
separate estimator. The unregularised empirical covariance
\boldsymbol{V}\_j is not used: it is singular when C_j\le G
([Sec. 1.2](#sec-cov-regimes), layer 2).

The shrinkage intensity \lambda is chosen on a grid. The default is the
bulk-likelihood selection of [Sec. 4.1.1](#sec-cov-bulk-selection),
which reads the bulk counts of one condition but never their true
compositions. The alternative is the K-fold held-out Gaussian log-score
over the reference cells of the type ([Sec. 4.1](#sec-cov-cv)). The
Schäfer–Strimmer closed-form \hat\lambda^{\ast} is not used. It
minimises a Frobenius risk, not the Gaussian likelihood that DeCovarT
evaluates, and in the first pass of the reproducibility book it ranged
from 0.006 to 0.031 for the six units with at least 3,000 cells and from
0.47 to 0.74 for the six units with fewer than 100 cells
([reproducibility book,
estimators](https://github.com/bastienchassagnol/DeCovarT_reproducibility/blob/main/docs/03-covariance-estimation.qmd)).

The package functions are
`estimate_covariance_shrinkage(x, target = c("diagonal", "isotropic"), lambda_grid, n_folds, seed)`,
`estimate_covariance_factor(x, n_factors, structure = c("unrestricted", "isotropic", "fixed_loadings"))`
and
[`heldout_gaussian_logscore()`](https://bastienchassagnol.github.io/DeCovarT/reference/heldout_gaussian_logscore.md),
the score of [Eq. 24](#eq-heldout-loglik).
[`covariance_error()`](https://bastienchassagnol.github.io/DeCovarT/reference/covariance_error.md)
compares an estimate with a known truth \boldsymbol{\Sigma} by the
relative Frobenius error, the log-determinant error, the condition
number and the principal-angle error of the leading d-dimensional
subspace. It does not report Stein’s loss, which needs a non-singular
\widehat{\boldsymbol{\Sigma}}: estimates from fewer cells than genes are
singular, and the Frobenius error stays defined for them.
[`max_latent_dimension()`](https://bastienchassagnol.github.io/DeCovarT/reference/max_latent_dimension.md)
gives the largest identifiable number of factors (the Ledermann bound
(G-d)^2\ge G+d for a diagonal residual, d\le G-1 for an isotropic one;
ledger V54a), and
[`family_minimum_cells()`](https://bastienchassagnol.github.io/DeCovarT/reference/family_minimum_cells.md)
the free parameters and the minimum number of cells of each
Celeux–Govaert family fitted with known labels (V54b, V54c).

### Linear shrinkage towards a scaled identity or the sample variances

Schäfer and Strimmer shrink the sample covariance towards a target
\boldsymbol{T},
\widehat{\boldsymbol{\Sigma}}=\lambda\boldsymbol{T}+(1-\lambda)\boldsymbol{V}\_j
([Schäfer and Strimmer
2005](#ref-sch%C3%A4ferShrinkageApproachLargescale2005), eq. 3). Their
target D (“diagonal, unequal variance”) keeps the variances and shrinks
the correlations towards zero (Table 1, eq. 10); it is the diagonal
target of [Eq. 12](#eq-cov-estimators). The isotropic ridge uses
\boldsymbol{T}=(\operatorname{tr}\boldsymbol{V}\_j/G)\mathbf{I}. Target
D reads

\hat\Sigma\_{gg}=V\_{gg}, \qquad
\hat\Sigma\_{gg'}=(1-\lambda)\\R\_{j,gg'}\sqrt{V\_{gg}V\_{g'g'}}, \qquad
\hat\lambda^{\ast} =\frac{\sum\_{g\neq
g'}\widehat{\operatorname{Var}}(R\_{j,gg'})} {\sum\_{g\neq
g'}R\_{j,gg'}^{2}}, \tag{13}

with \hat\lambda^{\ast}, truncated to \[0,1\], given for reference only
([Sec. 2](#sec-cov-estimators)). Either estimate is positive definite
for any C_j and G once the target is, that is once every V\_{gg}\>0 for
the diagonal target, and the diagonal target is invariant to the scale
of each gene. The precision is dense; partial correlations and a
local-FDR graph can be read from it if wanted (Schäfer and Strimmer,
eqs. 11–15).

The two targets act differently on the directions of the data. Shrinkage
towards c\mathbf{I} preserves the eigenvectors of \boldsymbol{V}\_j,
whereas shrinkage towards \boldsymbol{\Delta}\_j generally rotates them,
because \boldsymbol{V}\_j and \boldsymbol{\Delta}\_j need not commute.
Diagonal-target shrinkage can therefore rotate estimated biological
directions while improving the conditioning.

In
[`corpcor::cov.shrink()`](https://rdrr.io/pkg/corpcor/man/cov.shrink.html),
`lambda.var = 0` reproduces target D; the default also shrinks the
variances towards their median. The plug-in uses raw per-cell counts
([Sec. 1.1.5](#sec-cov-normalisation)); the denoised arm applies the
same target to the projected denoised matrix
([Sec. 1.1.6](#sec-cov-preprocessing)).

### Gaussian factor analysis

Target D multiplies every correlation by the same 1-\lambda. A factor
model keeps a few directions of shared variation and sets the rest of
the correlation to zero. It is fitted on the correlation scale, so it
keeps the sample variances, as target D does. The runs, grids and
results are in the [reproducibility book, covariance
estimation](https://github.com/bastienchassagnol/DeCovarT_reproducibility/blob/main/docs/03-covariance-estimation.qmd).

#### Model and marginal covariance

Standardise cell c of type j by the sample mean and variances,
\boldsymbol{e}\_c=\boldsymbol{\Delta}\_j^{-1/2}(\boldsymbol{x}\_{\cdot
c}-\tilde{\boldsymbol{\mu}}\_{\cdot j}). With H_j factors,

\boldsymbol{f}\_c\sim\mathcal{N}\_{H_j}(\mathbf{0},\mathbf{I}), \qquad
\boldsymbol{e}\_c\mid\boldsymbol{f}\_c\sim\mathcal{N}\_G(\boldsymbol{B}\_j\boldsymbol{f}\_c,\boldsymbol{\Psi}\_j)
\quad\Longrightarrow\quad \widehat{\boldsymbol{\Sigma}}\_j
=\boldsymbol{\Delta}\_j^{1/2}\bigl(\boldsymbol{B}\_j\boldsymbol{B}\_j^{\top}+\boldsymbol{\Psi}\_j\bigr)\boldsymbol{\Delta}\_j^{1/2},
\tag{14}

with \boldsymbol{B}\_j the G\times H_j loadings and \boldsymbol{\Psi}\_j
the diagonal matrix of uniquenesses. The loadings are identified only up
to an orthogonal rotation; only
\boldsymbol{B}\_j\boldsymbol{B}\_j^{\top}+\boldsymbol{\Psi}\_j is used
downstream
([4.3](https://bastienchassagnol.github.io/DeCovarT/articles/04-3-covariance-structures.html#sec-cs-identifiability)).
The factor scores \boldsymbol{f}\_c are integrated out: DeCovarT uses
only the marginal covariance. H_j=0 gives the diagonal model
\boldsymbol{\Delta}\_j; isotropic uniquenesses,
\boldsymbol{\Psi}\_j=\sigma^{2}\mathbf{I}, give probabilistic PCA, a
special case and not a separate estimator ([Murphy 2012, ch.
12](#ref-murphyMachineLearningProbabilistic2012), sec. 12.1, eqs.
12.1–12.4, p. 381).

#### Fit by EM

Write
\boldsymbol{M}\_j=\mathbf{I}\_{H_j}+\boldsymbol{B}\_j^{\top}\boldsymbol{\Psi}\_j^{-1}\boldsymbol{B}\_j.
The E step gives the posterior of each score,
\boldsymbol{f}\_c\mid\boldsymbol{e}\_c\sim\mathcal{N}\_{H_j}(\hat{\boldsymbol{f}}\_c,\boldsymbol{M}\_j^{-1})
with
\hat{\boldsymbol{f}}\_c=\boldsymbol{M}\_j^{-1}\boldsymbol{B}\_j^{\top}\boldsymbol{\Psi}\_j^{-1}\boldsymbol{e}\_c.
The M step is

\boldsymbol{B}\_j\leftarrow
\Bigl(\sum\_{c}\boldsymbol{e}\_c\hat{\boldsymbol{f}}\_c^{\top}\Bigr)
\Bigl\\(C_j-1)\boldsymbol{M}\_j^{-1}+\sum\_{c}\hat{\boldsymbol{f}}\_c\hat{\boldsymbol{f}}\_c^{\top}\Bigr\\^{-1},
\qquad \boldsymbol{\Psi}\_j\leftarrow
\frac{1}{C_j-1}\operatorname{diag}\Bigl\\\sum\_{c}\bigl(\boldsymbol{e}\_c-\boldsymbol{B}\_j\hat{\boldsymbol{f}}\_c\bigr)\boldsymbol{e}\_c^{\top}\Bigr\\,
\tag{15}

the second with the updated \boldsymbol{B}\_j; the sums run over the C_j
cells. Since
\sum_c\boldsymbol{e}\_c\boldsymbol{e}\_c^{\top}=(C_j-1)\boldsymbol{R}\_j,
these are the EM updates of a single factor analyser fitted to
\boldsymbol{R}\_j, with the mean held at the sample mean ([Murphy 2012,
ch. 12](#ref-murphyMachineLearningProbabilistic2012), sec. 12.1.5, eqs.
12.19–12.20, p. 386, and eqs. 12.23–12.24, p. 387). Only C_j\times H_j
and G\times H_j products enter, so the G\times G correlation is never
formed.

At a fixed point with no uniqueness at its floor, the braced matrix
equals (C_j-1)\mathbf{I} and
\boldsymbol{\Psi}\_j=\operatorname{diag}(\boldsymbol{R}\_j-\boldsymbol{B}\_j\boldsymbol{B}\_j^{\top}):
multiply the first update on the left by
\boldsymbol{M}\_j^{-1}\boldsymbol{B}\_j^{\top}\boldsymbol{\Psi}\_j^{-1}
and use
\boldsymbol{M}\_j^{-1}\boldsymbol{B}\_j^{\top}\boldsymbol{\Psi}\_j^{-1}\boldsymbol{B}\_j=\mathbf{I}-\boldsymbol{M}\_j^{-1}.
The diagonal of
\boldsymbol{B}\_j\boldsymbol{B}\_j^{\top}+\boldsymbol{\Psi}\_j is then
one, and \widehat{\boldsymbol{\Sigma}}\_j keeps the sample variances. In
the reproducibility runs EM starts from the probabilistic PCA solution,
stops after 200 steps, and floors the uniquenesses at 0.01.

#### Held-out score through the Woodbury identity

The Woodbury identity and the matrix determinant lemma,

(\boldsymbol{B}\_j\boldsymbol{B}\_j^{\top}+\boldsymbol{\Psi}\_j)^{-1}
=\boldsymbol{\Psi}\_j^{-1}-\boldsymbol{\Psi}\_j^{-1}\boldsymbol{B}\_j\boldsymbol{M}\_j^{-1}\boldsymbol{B}\_j^{\top}\boldsymbol{\Psi}\_j^{-1},
\qquad
\det(\boldsymbol{B}\_j\boldsymbol{B}\_j^{\top}+\boldsymbol{\Psi}\_j)=\det\boldsymbol{\Psi}\_j\\\det\boldsymbol{M}\_j,
\tag{16}

give the log-density of a cell without a G\times G matrix. For a
held-out cell, standardised with the training means and variances,

\log\phi_G\bigl(\boldsymbol{x}\_{\cdot
c};\tilde{\boldsymbol{\mu}}\_{\cdot
j},\widehat{\boldsymbol{\Sigma}}\_j\bigr)
=-\frac12\Bigl\[G\log2\pi+\log\det\boldsymbol{\Delta}\_j+\log\det\boldsymbol{\Psi}\_j+\log\det\boldsymbol{M}\_j
+\boldsymbol{e}\_c^{\top}\boldsymbol{\Psi}\_j^{-1}\boldsymbol{e}\_c
-\hat{\boldsymbol{f}}\_c^{\top}\boldsymbol{M}\_j\hat{\boldsymbol{f}}\_c\Bigr\],
\tag{17}

the term of [Eq. 24](#eq-heldout-loglik). A fit costs O(GH_j^2+H_j^3)
operations and each held-out cell O(GH_j).

#### Number of parameters

A factor model on G genes has G+H_jG-H_j(H_j-1)/2 free covariance
parameters: the G uniquenesses, equivalently the variances, and the
loadings up to rotation, since \boldsymbol{B}\_j\boldsymbol{O} gives the
same covariance for every orthogonal \boldsymbol{O} ([Murphy 2012, ch.
12](#ref-murphyMachineLearningProbabilistic2012), sec. 12.1.3, eqs.
12.10–12.12, pp. 383–384). The count must not exceed the G(G+1)/2
entries of a covariance. In the runs a rank is fitted only if it meets
that bound, H_j\le C_j-2, and H_j is at most the rank of the training
correlation. The grid is H_j\in\\0,1,2,3,5,8,12,20,30\\.

#### Choosing the rank by the quantile universal threshold

The runs take H_j from a grid and keep, per time, panel and condition,
the rank that maximises the profile log-likelihood summed over the bulk
replicates, as for \lambda. The quantile universal threshold (QUT) is
another rule, calibrated under a null hypothesis rather than on the
prediction of the bulk ([Giacobino et al.
2017](#ref-giacobinoQuantileUniversalThreshold2017)) . It is not
implemented.

*Principle.* A thresholding estimator sets everything to zero beyond a
penalty level. Under a null model without signal that level is random,
and QUT takes its 1-\alpha quantile. For the rank:

1.  simulate standardised residuals \boldsymbol{Z}\_j^{(0)} under
    independent negative binomial margins, with the fitted means and
    dispersions of each type;
2.  compute \Lambda\_{\mathrm{spec}}=\max_j
    s_1\bigl(\boldsymbol{Z}\_j^{(0)}\bigr), the largest first singular
    value over the types;
3.  keep a factor while the largest observed singular value exceeds the
    1-\alpha quantile of \Lambda\_{\mathrm{spec}}, then remove that
    factor (deflation) and repeat.

Under the global null the probability of keeping at least one factor is
\alpha. This is a family-wise error rate control, but under the global
null only. After a deflation the next test must be recalibrated by
simulation. The null model must keep the cell size factor, otherwise the
first factor is always retained.

*What QUT does not do.* It cannot choose the continuous \lambda. The
matrix (1-\lambda)\boldsymbol{R}\_j+\lambda\mathbf{I} sets no
correlation to zero before \lambda=1, so there is no threshold level to
calibrate. QUT answers a detection question, how many factors exceed the
noise. The bulk likelihood answers a prediction question, which setting
deconvolves best. The two may prefer different values.

*Comparison with CardamomOT.* According to its documentation, CardamomOT
uses QUT to calibrate an \ell_1 penalty on the interaction coefficients
of a mechanistic regulatory network. Under the null the target is
permuted and the model is fitted without interaction. The retained
penalty is a high quantile of the maximal score, that is, by the KKT
conditions, the level at which no regulator enters. After the support is
selected, a relaxed refit removes the penalty and keeps the support,
which reduces the shrinkage bias TODO-cite: CardamomOT documentation,
version and page to check. DeCovarT does not search for a support. Its
covariance is a dense plug-in that only has to be invertible and well
conditioned. The parallel with CardamomOT therefore concerns the rank of
the factors, not the entries of the covariance.

| Aspect | Advantages | Limits |
|----|----|----|
| Calibration | family-wise error control: under the global null, a false factor with probability \alpha | no guarantee under partial alternatives or after a deflation |
| Choice of the level | statistical: a quantile of a simulated null law, with its Monte Carlo error | depends on the null model (negative binomial margins, size factor) |
| Theory | established for the lasso and low-rank matrices | to be developed for count covariances and sequential deflation |
| Implementation | simple, parallelisable simulation | the CRAN package `qut` covers only the lasso of generalised linear models, not covariances: code to write |
| Scope | rank of the factors, per type or shared | does not choose the continuous \lambda |

Table 4: Quantile universal threshold for the factor rank: advantages
and limits.

#### Per-type or shared loadings

The per-type model fits [Eq. 14](#eq-cov-fa-model) to each type. The
shared model fits
\boldsymbol{R}\_j\approx\boldsymbol{B}\boldsymbol{B}^{\top}+\boldsymbol{\Psi}\_j:
the J types of one time share the loadings and keep their own
uniquenesses, with JG+HG-H(H-1)/2 free parameters. Its M step is solved
gene by gene: row g of \boldsymbol{B} is a least-squares fit pooled over
the types, each weighted by 1/(\boldsymbol{\Psi}\_j)\_{gg}; the runs
stop after 100 steps. The loadings are shared on the correlation scale
only. On counts they are \boldsymbol{\Delta}\_j^{1/2}\boldsymbol{B}, so
the types still differ through their variances. Shared loadings lend the
axes of abundant types to rare ones, as the pooled correlation
\bar{\boldsymbol{R}} does for the two-parameter shrinkage
([Sec. 4.1.1](#sec-cov-bulk-selection)). Their rank is one per time,
H\in\\0,1,2,3,5,8,12,20\\.

#### The first factor on raw counts is the cell-size axis

On raw counts the leading factor need not be a programme of co-regulated
genes. [Eq. 6](#eq-raw-decomposition) carries the technical size term
\nu^{\mathrm{tech}}\tilde{\boldsymbol{\mu}}\_{\cdot
j}\tilde{\boldsymbol{\mu}}\_{\cdot j}^{\top}, and a biological cell size
adds a term in the same direction. On the correlation scale this term
has rank one, along the standardised mean
\boldsymbol{\Delta}\_j^{-1/2}\tilde{\boldsymbol{\mu}}\_{\cdot j}. When
it dominates the shared variation, a rank-1 fit puts its loading there.
In the gastruloid atlas, on raw counts, the leading loading of the 48 h
epiblast has a cosine of 0.99 with its standardised mean profile
([reproducibility book, factor
arm](https://github.com/bastienchassagnol/DeCovarT_reproducibility/blob/main/docs/04-deconvolution-pipeline.qmd)).

That direction is the one that informs the bulk mean scale c_i. Suppose
every type has
\boldsymbol{\Sigma}\_{W,j}=\boldsymbol{E}\_j+\nu\\\tilde{\boldsymbol{\mu}}\_{\cdot
j}\tilde{\boldsymbol{\mu}}\_{\cdot j}^{\top}, with \boldsymbol{E}\_j
positive definite and \nu, the squared coefficient of variation of the
size factor, common to the types. At a composition \boldsymbol{p} the
mixture keeps the rank-one term, and the Sherman–Morrison identity gives
its weight:

\begin{aligned} \boldsymbol{S}\_W(\boldsymbol{p})
&=\boldsymbol{E}(\boldsymbol{p})+\nu\\(\tilde{\boldsymbol{\mu}}\boldsymbol{p})(\tilde{\boldsymbol{\mu}}\boldsymbol{p})^{\top},
\qquad
\boldsymbol{E}(\boldsymbol{p})=\sum_jp_j\bigl\\\boldsymbol{E}\_j+\nu(\tilde{\boldsymbol{\mu}}\_{\cdot
j}-\tilde{\boldsymbol{\mu}}\boldsymbol{p})(\tilde{\boldsymbol{\mu}}\_{\cdot
j}-\tilde{\boldsymbol{\mu}}\boldsymbol{p})^{\top}\bigr\\,\\
(\tilde{\boldsymbol{\mu}}\boldsymbol{p})^{\top}\boldsymbol{S}\_W(\boldsymbol{p})^{-1}\tilde{\boldsymbol{\mu}}\boldsymbol{p}
&=\frac{\zeta}{1+\nu\zeta}, \qquad
\zeta=(\tilde{\boldsymbol{\mu}}\boldsymbol{p})^{\top}\boldsymbol{E}(\boldsymbol{p})^{-1}\tilde{\boldsymbol{\mu}}\boldsymbol{p}.
\end{aligned} \tag{18}

At a fixed composition, the generalised least-squares scale \hat c_i of
the [closed-form
scales](https://bastienchassagnol.github.io/DeCovarT/articles/02-1-single-cell-generative-optimisation.html#eq-sc-closed-scales)
has variance \phi_i(1+\nu\zeta)/\zeta=\phi_i(\nu+1/\zeta) under the
model. More genes raise \zeta, but the variance never falls below
\phi_i\nu. The covariance declares the overall amplitude of expression a
direction of large variance, so the likelihood almost ignores the bulk
along it. The sign of \hat c_i is then set by the part of the bulk
residual orthogonal to that direction. In the slot examined in the
reproducibility run, the squared whitened norm of the mixture mean falls
from 1,735 with the variances alone to 36 with the factor covariance. A
per-type rank-5 model gives the lowest error of any method at 48 h (RMSE
0.014) and 72 h (0.010) on the Welch panel, but 0.15 to 0.18 at every
rank at 96 h, and 29 of 1,044 fits stop with a negative mean scale, all
in the factor arm (same link). These figures diagnose one slot; the
other failed slots were not examined.

Shrinkage multiplies the off-diagonal part of the size term by
1-\lambda; a factor model of rank one or more keeps it whole. Its
technical part does not reach the bulk, which has no droplets
([Sec. 1.1.4](#sec-cov-bulk-inherits)).

#### A three-term covariance

Instead of a uniform shrinkage, one could separate the size axis, the
biological programmes and a residual:

\boldsymbol{\Sigma}\_{W,j}=\nu_j\\\tilde{\boldsymbol{\mu}}\_{\cdot
j}\tilde{\boldsymbol{\mu}}\_{\cdot j}^{\top}
+\boldsymbol{B}\_j\boldsymbol{B}\_j^{\top}+\boldsymbol{\Psi}\_j, \qquad
\boldsymbol{B}\_j^{\top}\boldsymbol{\Delta}\_j^{-1/2}\tilde{\boldsymbol{\mu}}\_{\cdot
j}=\mathbf{0}, \tag{19}

where the first term is the size term (rank one, its direction fixed by
the mean profile), \boldsymbol{B}\_j carries H_j biological factors and
\boldsymbol{\Psi}\_j is a positive diagonal residual. The orthogonality
constraint makes the decomposition identifiable. Without it, the part of
\tilde{\boldsymbol{\mu}}\_{\cdot j} contained in the factors would be
confounded with \nu_j.

The estimation can be sequential with the existing code. We first
estimate a size per cell, \hat
s_c=\tilde{\boldsymbol{\mu}}^{\top}\boldsymbol{W}\boldsymbol{x}\_c/\tilde{\boldsymbol{\mu}}^{\top}\boldsymbol{W}\tilde{\boldsymbol{\mu}},
with \boldsymbol{W} a diagonal weight matrix, and take \hat\nu_j as its
variance. We then fit the factor model of [Sec. 2.2](#sec-cov-factor) by
EM to \boldsymbol{x}\_c-\hat s_c\tilde{\boldsymbol{\mu}}\_{\cdot j}, and
choose H_j by cross-validation.

On the bulk side, one scalar \theta\in\[0,1\] doses the size term:

\boldsymbol{S}\_W(\boldsymbol{p})=\sum_jp_j\bigl(\theta\\\nu_j\tilde{\boldsymbol{\mu}}\_{\cdot
j}\tilde{\boldsymbol{\mu}}\_{\cdot j}^{\top}
+\boldsymbol{B}\_j\boldsymbol{B}\_j^{\top}+\boldsymbol{\Psi}\_j\bigr).
\tag{20}

We would choose \theta by the bulk likelihood, as for \lambda. The value
\theta=1 gives the raw covariance and \theta=0 the size-normalised one,
so the two variants already tested are special cases. Two limits apply.
The single-cell data alone do not separate technical from biological
size, so \theta, estimated on the bulk, decides. The choice of the rank
also failed in the current benchmark. This estimator is not implemented.

## Sparse precision sensitivity analysis: Poisson–lognormal network

The estimator below tests the plug-in against the assumption that
\boldsymbol{\Omega}\_j is sparse. It exports a covariance on the linear
scale, so it is scored by the same criterion as the others
([Sec. 4.1](#sec-cov-cv)).

### Poisson–lognormal network

`PLNnetwork` separates the Poisson sampling layer from the latent
covariance ([Chiquet et al.
2018](#ref-chiquetVariationalInferenceSparse2018),
[2021](#ref-chiquetPoissonLognormalModelVersatile2021))
([Figure 1](#fig-grn-pln)):

\boldsymbol{z}\_{\cdot
c}\sim\mathcal{N}\_G(\boldsymbol{\mu}\_z,\boldsymbol{\Sigma}\_z), \qquad
x\_{gc}\mid\boldsymbol{z}\_{\cdot
c}\sim\mathcal{P}\bigl(s_c\\e^{z\_{gc}}\bigr), \tag{21}

with an \ell_1 penalty on the off-diagonal entries of
\boldsymbol{\Omega}\_z=\boldsymbol{\Sigma}\_z^{-1} (diagonal
unpenalised). The offset \log s_c is the library size of cell c over all
genes. A sum over the panel would depend on the panel genes and absorb
part of the type signal. The offset fixes the coefficient of \log s_c at
one, so \boldsymbol{z}\_{\cdot c} describes expression per unit of
sequencing exposure. One model is fitted per type (and time); a single
model with type dummies would share one \boldsymbol{\Sigma}\_z across
types.

The likelihood integrates \boldsymbol{z}\_{\cdot c} and has no closed
form. Variational EM maximises the evidence lower bound, \log
p(\boldsymbol{x})-\operatorname{KL}\\q\\\\\\p(\boldsymbol{z}\mid\boldsymbol{x})\\,
over a Gaussian family q; the KL gap is zero only if q is the true
posterior. The closed-form updates of q replace a Monte Carlo E-step,
which is what makes the fit practical at single-cell sizes ([Chiquet et
al. 2018](#ref-chiquetVariationalInferenceSparse2018)).

**Comparison on the linear scale.** The latent covariance is not
\boldsymbol{\Sigma}\_{W,j}. With
\boldsymbol{m}=\exp\\\boldsymbol{\mu}\_z+\tfrac12\operatorname{diag}(\boldsymbol{\Sigma}\_z)\\
(elementwise), the log-normal and Poisson moments give, for one cell,

\mathbb{E}(\boldsymbol{x}\_{\cdot c}\mid s_c)=s_c\boldsymbol{m}, \qquad
\operatorname{Cov}(\boldsymbol{x}\_{\cdot c}\mid s_c)
=s_c\operatorname{diag}(\boldsymbol{m})
+s_c^{2}\\(\boldsymbol{m}\boldsymbol{m}^{\top})\circ\bigl(e^{\boldsymbol{\Sigma}\_z}-\mathbf{1}\mathbf{1}^{\top}\bigr),
\tag{22}

and, averaged over the size factors of the scored cells, with \bar s and
\overline{s^{2}} their first two moments,

\mathbb{E}\boldsymbol{x}=\bar s\\\boldsymbol{m}, \qquad
\operatorname{Cov}\boldsymbol{x} =\bar
s\operatorname{diag}(\boldsymbol{m})
+(\boldsymbol{m}\boldsymbol{m}^{\top})\circ\bigl(\overline{s^{2}}\\e^{\boldsymbol{\Sigma}\_z}-\bar
s^{2}\\\mathbf{1}\mathbf{1}^{\top}\bigr). \tag{23}

The variance of s_c adds the rank-one term
\operatorname{Var}(s)\\\boldsymbol{m}\boldsymbol{m}^{\top}: depth
variation correlates every pair of genes. Which part of it, and whether
the Poisson term, is exported is the bracket of
[Sec. 1.1.6](#sec-cov-preprocessing). These moments are what the PLN arm
exports and what [Sec. 4.1](#sec-cov-cv) scores; the scale must match
the one used for the mean signature.

![Directed acyclic graph. Fixed parameters mu z and Sigma z point to the
latent log-expression z c, which points to the observed counts x c. A
fixed size factor s c also points to x c. Notes give z c as Gaussian
with mean mu z and covariance Sigma z, and x g c as Poisson with mean s
c times exp z g c. Cells c sit in an inner plate inside an outer plate
over cell types j.](figures/tikz/fig-cov-pln.svg)

Figure 1: Poisson–lognormal model for one cell type. The latent
log-expression \boldsymbol{z}\_{\cdot c} carries the covariance
\boldsymbol{\Sigma}\_{z} and its precision; the counts add independent
Poisson noise given \boldsymbol{z}\_{\cdot c} and the size factor s_c.
Covariances between genes come only from \boldsymbol{z}\_{\cdot c} (and
from the spread of s_c); the Poisson term adds to the diagonal only.

## Hyper-parameter tuning

### Cross-validation of the Gaussian log-score

Each estimator of [Table 1](#tbl-cov-estimators) has one tuned
parameter, except the two-parameter shrinkage: \lambda for the shrinkage
and the denoised shrinkage, the pair (\beta,\lambda) for the
two-parameter shrinkage, the rank H_j for per-type factor analysis and H
for shared loadings, and \lambda for `PLNnetwork`. All six are tuned by
the same score.

**Score.** Split the C_j cells of type j into K folds. Fit
(\widehat{\boldsymbol{\mu}}^{(-k)},\widehat{\boldsymbol{\Sigma}}^{(-k)})
on the other folds, exported on the linear scale, and score the C\_{j,k}
held-out cells by their mean Gaussian log-density,

\ell^{(k)} =-\frac12\Bigl\[\log\det\widehat{\boldsymbol{\Sigma}}^{(-k)}
+\operatorname{tr}\bigl\\(\widehat{\boldsymbol{\Sigma}}^{(-k)})^{-1}\boldsymbol{V}\_{j,k}\bigr\\
+G\log2\pi\Bigr\], \tag{24}

with \boldsymbol{V}\_{j,k}=C\_{j,k}^{-1}\sum\_{c\in
k}(\boldsymbol{x}\_{\cdot
c}-\widehat{\boldsymbol{\mu}}^{(-k)})(\boldsymbol{x}\_{\cdot
c}-\widehat{\boldsymbol{\mu}}^{(-k)})^{\top}. The tuning value maximises
K^{-1}\sum_k\ell^{(k)} (or the one standard-error rule). Minus the
cross-validated score estimates the Kullback–Leibler risk of the fitted
law up to a constant ([Commenges and Jacqmin-Gadda 2015, sect.
2.4.2](#ref-commengesDynamicalBiostatisticalModels2015)). It applies to
maximum-likelihood, penalised and shrinkage fits alike, whereas AIC and
BIC are justified for the maximum-likelihood estimate. The folds split
cells of one specimen. The score therefore measures prediction of new
cells of that specimen, which is the population of
\boldsymbol{\Sigma}\_{W,j}, and says nothing about new specimens
([Zimmerman et al.
2021](#ref-zimmermanPracticalSolutionPseudoreplication2021)).

**Scoring a denoised fit.** The held-out cells are raw counts, so a
denoised fit is scored after the measurement terms of
[Eq. 6](#eq-raw-decomposition) are added back:
\widehat{\boldsymbol{\Sigma}}^{\mathrm{bio}}\_j+\operatorname{diag}(\widehat{\boldsymbol{\mu}}\_{\cdot
j})+\frac{\kappa}{1-\kappa}\bigl(\widehat{\boldsymbol{\Sigma}}^{\mathrm{bio}}\_j+\widehat{\boldsymbol{\mu}}\_{\cdot
j}\widehat{\boldsymbol{\mu}}\_{\cdot j}^{\top}\bigr). The comparison
then measures only how the biological part is regularised.
Cross-validation cannot choose \kappa, because every \kappa reconstructs
the same raw moments up to regularisation; \kappa stays a bracket.

> **Proposition 1 (The Gaussian log-score is proper for the mean and the
> covariance)**
>
> For a test cell with mean \boldsymbol{\mu}^{\ast} and covariance
> \boldsymbol{\Sigma}^{\ast}, whatever its law,
>
> \mathbb{E}\bigl\\-\log\phi_G(\boldsymbol{x};\boldsymbol{\mu},\boldsymbol{\Sigma})\bigr\\
> =\tfrac12\bigl\\\log\det\boldsymbol{\Sigma}
> +\operatorname{tr}(\boldsymbol{\Sigma}^{-1}\boldsymbol{\Sigma}^{\ast})
> +(\boldsymbol{\mu}-\boldsymbol{\mu}^{\ast})^{\top}\boldsymbol{\Sigma}^{-1}(\boldsymbol{\mu}-\boldsymbol{\mu}^{\ast})
> +G\log2\pi\bigr\\. \tag{25}
>
> It is minimised over (\boldsymbol{\mu},\boldsymbol{\Sigma}), uniquely,
> at (\boldsymbol{\mu}^{\ast},\boldsymbol{\Sigma}^{\ast}).

*Proof*. Only the first two moments of \boldsymbol{x} enter, because the
log-density is quadratic in \boldsymbol{x}. At
\boldsymbol{\mu}=\boldsymbol{\mu}^{\ast} the excess over the value at
\boldsymbol{\Sigma}^{\ast} is half of Stein’s loss,
\operatorname{tr}(\boldsymbol{\Sigma}^{-1}\boldsymbol{\Sigma}^{\ast})-\log\det(\boldsymbol{\Sigma}^{-1}\boldsymbol{\Sigma}^{\ast})-G=\sum_k(\ell_k-\log\ell_k-1)\ge0,
with \ell_k the eigenvalues of
\boldsymbol{\Sigma}^{-1}\boldsymbol{\Sigma}^{\ast}; it is zero only when
every \ell_k=1, that is \boldsymbol{\Sigma}=\boldsymbol{\Sigma}^{\ast}.
The mean term is a non-negative quadratic form, zero only at
\boldsymbol{\mu}=\boldsymbol{\mu}^{\ast}.

[Proposition 1](#prp-gaussian-logscore) is what DeCovarT’s bulk
likelihood needs: the bulk law is Gaussian by the central limit theorem
over many cells, not because single cells are Gaussian, and it uses only
the mean and the covariance.

**Comparing estimators: nested cross-validation.** Tuning needs one
loop. Comparing the tuned estimators needs two: an inner loop that
chooses each tuning parameter on the training part of an outer fold, and
an outer loop that scores the tuned estimators on cells the tuning never
saw. Reporting the inner-loop maximum as the estimator’s performance is
optimistic, because it is the maximum over a grid. Compare estimators by
their paired outer-fold differences, with the diagonal covariance
\boldsymbol{\Delta}\_j as the baseline.

> **Theorem 1 (Universal approximate cross-validation)**
>
> Let \hat{\boldsymbol{\theta}} solve an estimating equation with mean
> estimating function \Phi, and let \Psi be a mean assessment loss (here
> minus the log-score of [Eq. 24](#eq-heldout-loglik)). Then the
> leave-one-out loss is approximated from the single fit by
>
> \mathrm{UACV}=\Psi(\hat{\boldsymbol{\theta}})+\operatorname{tr}\bigl(\boldsymbol{H}\_{\Phi}^{-1}\boldsymbol{U}\bigr),
> \tag{26}
>
> where \boldsymbol{H}\_{\Phi} is the Hessian of the estimating function
> and \boldsymbol{U} (their \boldsymbol{K}) the mean cross-product of
> the per-cell assessment and estimating scores; the error is
> O_p(C_j^{-2}). For a maximum-likelihood fit assessed by its own
> log-likelihood, UACV is the Takeuchi information criterion divided by
> 2C_j, and a smooth penalty enters \boldsymbol{H}\_{\Phi} and lowers
> the correction (Commenges et al. 2012, eqs. 6–7, pp. 7–8). ([Commenges
> et al. 2012](#ref-commengesUniversalApproximateCrossvalidation2012))

An \ell_1 penalty is not differentiable at zero. For `PLNnetwork` we
apply [Eq. 26](#eq-uacv) on the active set, with the support held fixed;
that restriction is our reading, not the paper’s.

#### Bulk likelihood or held-out cells

The reproducibility runs compare two selectors of the tuning parameter.
Neither reads the true composition. Below, \lambda stands for the
shrinkage intensity, and for the tuning parameter of any other arm: the
pair (\beta,\lambda) or the rank H_j.

**Held-out cells.** The score of [Eq. 24](#eq-heldout-loglik) on the
cells of one type, with leave-one-out under 100 cells and 5 folds
otherwise; nested cross-validation compares the arms. The bulks are
never read.

**Bulk likelihood.** For one time, one condition and one gene panel, the
value of \lambda that maximises DeCovarT’s profile log-likelihood summed
over the three bulk replicates \mathcal{I} of that time × condition,

\hat\lambda=\arg\max\_{\lambda}\sum\_{i\in\mathcal{I}}\max\_{\boldsymbol{p}\_{\cdot
i}} \ell^{\mathrm{bulk}}\_i(\boldsymbol{p}\_{\cdot i};\lambda), \qquad
\ell^{\mathrm{bulk}}\_i
=-\frac{G}{2}\log\hat\phi_i(\boldsymbol{p}\_{\cdot i})
-\frac12\log\det\boldsymbol{S}\_W(\boldsymbol{p}\_{\cdot i}), \tag{27}

up to a constant, with \boldsymbol{S}\_W built from the shrinkage
estimates at intensity \lambda and \hat c_i, \hat\phi_i profiled in
closed form ([closed-form
scales](https://bastienchassagnol.github.io/DeCovarT/articles/02-1-single-cell-generative-optimisation.html#eq-sc-closed-scales)).
We call this selector the bulk-likelihood selection of \lambda. It is
the default for the deconvolution. The bulks never enter the cell
moments \tilde{\boldsymbol{\mu}}\_{\cdot j}, \boldsymbol{\Delta}\_j and
\boldsymbol{R}\_j, so [Eq. 27](#eq-cov-bulk-selection) scores each
\widehat{\boldsymbol{\Sigma}}\_j out of sample: on other specimens,
another library preparation, and through the convolution that DeCovarT
evaluates. It is not out of sample for \lambda itself: one or two
scalars per time × condition × panel are chosen on the three bulks that
are then deconvolved, and that selection is not corrected for
([Sec. 4.1.2](#sec-cov-leakage)).

[Table 5](#tbl-cov-selectors) compares the two selectors.

|  | Single-cell cross-validation | Bulk likelihood |
|----|----|----|
| Object optimised | distribution of new cells | distribution of the bulk profiles |
| Uses the bulk | no | yes |
| Uses the true compositions | no | no |
| Adaptation to the change of platform | indirect | direct |
| Objective | single-cell moments | deconvolution model |

Table 5: Two selectors of the shrinkage intensity \lambda.

A covariance that describes isolated cells well is not necessarily the
best one for an aggregate of thousands of cells measured on another
platform.

**Why the two disagree.** Held-out cells measure the prediction of new
cells of the reference specimen ([Sec. 4.1](#sec-cov-cv)). The bulk
likelihood measures the convolution at the bulk’s own depth, which
inherits neither the reference sampling noise nor the technical size
term ([Sec. 1.1.4](#sec-cov-bulk-inherits)). In the gastruloid run,
held-out cells choose shrinkage intensities of 0.84 to 0.97 for every
type but the 48 h epiblast (0.47). The bulk likelihood chooses 0.5 at 72
h and 96 h on the Welch panel; at 96 h the RMSE of the proportions is
0.034 there, against 0.098 with the per-type held-out levels
([reproducibility book,
selection](https://github.com/bastienchassagnol/DeCovarT_reproducibility/blob/main/docs/04-deconvolution-pipeline.qmd)).
The bulk likelihood ranks the levels of one arm, not the arms: at 96 h
the two-parameter arm has a higher bulk likelihood than the best
shrinkage intensity, and four times its error.

**A grid search.** Each selector evaluates a grid: one-dimensional for
\lambda or H_j, two-dimensional for the two-parameter arm
(1-\lambda)\\(1-\beta)\boldsymbol{R}\_j+\beta\bar{\boldsymbol{R}}\\+\lambda\mathbf{I}.
That arm first moves \boldsymbol{R}\_j towards the pooled within-type
correlation \bar{\boldsymbol{R}} of the time, then towards \mathbf{I}:
the regularised discriminant analysis family on the correlation scale
([Hastie et al. 2009, ch.
4](#ref-hastieElementsStatisticalLearning2009), sec. 4.3.1, eqs.
4.13–4.14, p. 112) ([Friedman
1989](#ref-friedmanRegularizedDiscriminantAnalysis1989)) . Grid search
is reliable in spaces of one or two dimensions ([Bergstra and Bengio
2012, 283](#ref-bergstraRandomSearchHyperparameter2012)). Held-out cells
use 43 values of \lambda in \[10^{-3},1\], \beta\in\\0.25,0.5,0.75\\ and
the ranks of [Sec. 2.2](#sec-cov-factor). The bulk sweep uses eight
values of \lambda, a 3\times3 grid in (\beta,\lambda) and six ranks. For
shrinkage, the eigenvectors of
(1-\lambda)\boldsymbol{R}\_j+\lambda\mathbf{I} do not depend on \lambda,
so one eigendecomposition of the training correlation scores every
held-out value of \lambda.

RNA-Sieve is the closest probabilistic precedent of this selection
([methods that adapt the reference to the
bulk](https://bastienchassagnol.github.io/DeCovarT/articles/05-1-review-distribution-aware.html#tbl-adapt-reference)).

#### Is bulk-likelihood selection a form of leakage?

The true compositions never enter the choice of \lambda. They appear
only afterwards, to measure the error. There is therefore no target
leakage. The bulks that are deconvolved do tune \lambda, though.
Bulk-likelihood selection of \lambda is a form of unsupervised domain
adaptation: defensible in a maximum-likelihood framework, but not an
independent validation, because a higher likelihood on these bulks does
not prove generalisation. One \lambda per time, shared by the cell
types, limits the degrees of freedom and the risk of overfitting without
removing it.

#### Choosing \lambda without overfitting, and comparing models

Two questions are separate.

**Choosing \lambda at a fixed model.** The model is the same for every
\lambda and only the plug-in covariance changes. On a bulk sample, the
fit has J-1 proportions and (c_i,\phi_i) whatever the value of \lambda.
The AIC and BIC penalties are therefore identical for every \lambda and
cancel. The densities of the same \boldsymbol{y}\_{\cdot i} under
different plug-ins are comparable, provided the \log\det term of
[Eq. 27](#eq-cov-bulk-selection) is kept. The remaining problem is the
optimism described above. The standard remedy is a nested
cross-validation, where inner folds choose \lambda and outer folds
assess it. A leave-one-bulk-out scheme is infeasible with three
replicates per arm. Pseudo-bulks resampled from the cells are an
alternative, limited by the rare types and by the unverified
independence of cells. The universal approximate cross-validation of
[Theorem 1](#thm-uacv) approximates leave-one-out without refitting. A
nested cross-validation on cells never selects \lambda=1, even for a
type of 66 cells.

**Comparing models at fixed parameters.** The methods are compared on
the RMSE of known compositions. An information criterion would need
three things. First, a correct model: AIC and BIC assume the maximum
likelihood of a well-specified model, whereas the covariance is replaced
by its plug-in, and TIC and UACV correct for this. Second, a likelihood
that includes the intensity \lambda learned per type, which is tuned
upstream for computational simplicity. Third, enough replicates: with
three biological replicates the paired test of Vuong ([Vuong
1989](#ref-vuongLikelihoodRatioTests1989)) and the TIC are underpowered
or unstable. UACV is the most realistic option, with an interval
\Delta\_{\mathrm{UACV}}\pm1.96\\\hat\omega/\sqrt{N} that is valid only
asymptotically.

A likelihood compares models of one family only. `RNA-Sieve` maximises a
composite likelihood gene by gene and `MEAD` solves an estimating
equation, so neither is nested in DeCovarT or comparable by its
likelihood. Across families, a predictive score on held-out data is
needed. When a covariance parameter is fitted on the bulk, such as a
free layer \boldsymbol{\Sigma}\_{B,j} or a diagonal measurement noise
\boldsymbol{D}\_i, the models are nested and the likelihood-ratio test
applies, with the \bar\chi^2 boundary calibration for variance
components \[Self and Liang
([1987](#ref-selfAsymptoticPropertiesMaximum1987));
[2.2](https://bastienchassagnol.github.io/DeCovarT/articles/02-2-single-cell-inference.html#sec-sc-tests)\].
Whether such a layer is relevant is open: a free \boldsymbol{D}\_i can
absorb \phi_i when the reference covariance is weak.

The reproducibility book reports a pseudo-bulk selector specific to the
Suppinger data (500-cell pseudo-bulks, 80/20 split of the cells). It is
distinct from the bulk-likelihood selection of
[Sec. 4.1.1](#sec-cov-bulk-selection); it chooses \lambda=0.9 at 72 h
and 96 h, against 0.5 for the bulk likelihood.

TODO (reply to the review note): (i) transfer \lambda from the control
(Chir pulse at 48 h) to the early pulse (Chir pulse at 24 h) arm, and
compare with a re-optimisation on that arm; (ii) add a
diagonal-covariance baseline, to quantify what the gene–gene covariances
add over methods that weight gene by gene.

#### Why \lambda\mathbf{I} restores positive definiteness

**A counting argument.** The C_j centred cells of type j sum to zero, so
they span at most C_j-1 directions of the G-dimensional gene space:
\operatorname{rank}\boldsymbol{V}\_j\le C_j-1. With G\>C_j-1 genes, at
least G-C_j+1 directions carry no variance, \boldsymbol{V}\_j has a zero
eigenvalue, and it has no inverse. [Figure 2](#fig-cov-ridge-rank) shows
the smallest case: two cells in three genes span one line, and
C_j\boldsymbol{V}\_j=\boldsymbol{X}\_c^{\top}\boldsymbol{X}\_c has rank
1.

**The shift.** Adding \varepsilon\mathbf{I} adds \varepsilon to every
eigenvalue and keeps the eigenvectors, so the smallest eigenvalue
becomes \varepsilon\>0 and the condition number
(\rho\_{\max}+\varepsilon)/\varepsilon is finite. Linear shrinkage
towards the identity is this shift up to a scale:
(1-\lambda)\boldsymbol{V}\_j+\lambda\mathbf{I}=(1-\lambda)\\\boldsymbol{V}\_j+\varepsilon\mathbf{I}\\
with \varepsilon=\lambda/(1-\lambda).

**The same as adding noise.** If every cell receives independent noise
of covariance \varepsilon\mathbf{I}, the expected cross-product of a
cell \boldsymbol{x} becomes
\boldsymbol{x}\boldsymbol{x}^{\top}+\varepsilon\mathbf{I}. The ridge is
therefore the covariance of cells measured with extra isotropic noise of
variance \varepsilon in every gene: it gives the empty directions a
little variance and no correlation.

**The spectrum on the correlation scale.** Let \omega_r be the
eigenvalues of the within-type correlation matrix \boldsymbol{R}\_j.
Shrinkage gives
\boldsymbol{R}\_j(\lambda)=(1-\lambda)\boldsymbol{R}\_j+\lambda\mathbf{I},
and its eigenvalues are

\omega_r(\lambda)=(1-\lambda)\\\omega_r+\lambda . \tag{28}

Every eigenvalue is strictly positive once \lambda\>0, so the matrix is
invertible. At \lambda=0 the whole empirical structure is kept, noise
included. At \lambda=1 every correlation vanishes.

**The condition number.** For a positive-definite matrix, the condition
number is

\kappa=\frac{\omega\_{\max}}{\omega\_{\min}} . \tag{29}

In this subsection only, \kappa denotes that ratio, not the denoising
weight of [Sec. 1.1.3](#sec-cov-raw-decomposition). A large \kappa means
that some directions vary a great deal and others hardly at all.
Inverting the covariance then gives huge weights to the directions of
very low variance, and the likelihood becomes sensitive to estimation
error. The equicorrelation case below (hypothesis 2) gives the closed
form of \kappa after shrinkage.

![Left: three gene axes and two cells, at (3, 1, 4) and (1, 5, 8), with
their mean between them. A dashed line through the two cells is labelled
span of the centred cells, rank 1; a thin filled ellipse around it is
labelled V plus epsilon I, an ellipsoid of rank 3. Right: the 3 by 2
matrix of centred cells, with rows (1, -1), (-2, 2), (-2, 2), times its
2 by 3 transpose gives the rank-1 matrix S with rows (2, -4, -4), (-4,
8, 8), (-4, 8, 8) and eigenvalues 18, 0, 0. Below, S plus epsilon I adds
epsilon on the diagonal and has eigenvalues 18 plus epsilon, epsilon and
epsilon.](figures/tikz/fig-cov-ridge-rank.svg)

Figure 2: Two cells in a three-gene space. Left: once centred on their
mean \bar{\boldsymbol x}, the cells span one line (dashed), so their
covariance has rank 1; adding \varepsilon\mathbf I inflates the line
into an ellipsoid of radius \sqrt\varepsilon across it, drawn by its
outline, which has rank 3. Right: the same matrices written out, the
centred cells as the columns of \boldsymbol X_c^{\top} and the scatter
matrix \boldsymbol S=\boldsymbol X_c^{\top}\boldsymbol X_c before and
after the shift.

**Two readings of the shrinkage.** In the gastruloid data, the
correlation between the mean profiles of two types across genes is
strongly positive on raw counts and strongly negative on negative
binomial Pearson residuals (Figure 4e of the article and its
supplementary figure). Two hypotheses could link that observation to
\lambda. The figure shows a *between-type* correlation of mean profiles;
\lambda acts on the *within-type* gene-by-gene correlation
\boldsymbol{R}\_j. The symbolic checks separate the two.

- *Hypothesis 1, size offsets.* A size factor per type does not change
  the Pearson correlation or Kendall’s \tau of mean profiles , so
  type-level offsets cannot create the positive raw correlation; a gene
  abundance shared by every type does . The negative residual
  correlations are partly forced: centring every gene across types gives
  -1/(J-1) with equal weights . Within a type, the size factor s_c of
  [Sec. 1.1.1](#sec-cov-unknowns) correlates genes that are independent
  in \boldsymbol{\lambda}\_{\cdot c}, through the rank-one technical
  size term of [Eq. 6](#eq-raw-decomposition) . Shrinkage multiplies
  that size-induced term and the biological correlations by the same
  1-\lambda, so it lowers the size bias in absolute value only, never
  relative to biology . Size normalisation or a size axis in the factor
  model removes it; \lambda does not.
- *Hypothesis 2, conditioning.* For an equicorrelation matrix
  (1-c)\mathbf{I}+c\boldsymbol{1}\boldsymbol{1}^{\top} the condition
  number after shrinkage,
  \\(1-\lambda)(1+(G-1)c)+\lambda\\/\\(1-\lambda)(1-c)+\lambda\\,
  decreases in \lambda , and it is finite for every \lambda\>0 even when
  C_j\le G . Intermediate levels improve the conditioning without
  rotating the eigenvectors , whatever the size term.

Hypothesis 2 is therefore the mechanism of \lambda; hypothesis 1 fails
relative to biology for linear shrinkage. The checks are algebraic: they
do not measure how large either effect is in the data.

TODO (simulation, not run): reuse the reference-estimation design of the
reproducibility book (size axis plus two biological factors). Compare
raw shrinkage, size-normalised shrinkage and a factor model with a size
axis on (i) the off-diagonal energy attributable to size, before and
after \lambda; (ii) the condition number and Stein’s loss; (iii) the
RMSE of the deconvolved proportions. Hypothesis 1 predicts that size
normalisation beats raw shrinkage at every \lambda; hypothesis 2
predicts that the two agree once the condition number is matched.

### Other criteria and diagnostics

The cross-validated score selects. The diagnostics below describe a
selected fit; they need no true graph.

**Effective rank.** The effective rank counts how many directions carry
the variance. With \omega_r the eigenvalues of \boldsymbol{R}\_j and
\pi_r=\omega_r/\sum_s\omega_s, two definitions are in use: the
participation ratio r\_{\mathrm{PR}} and the entropic rank
r\_{\mathrm{H}},

r\_{\mathrm{PR}}=\frac{\left(\sum_r\omega_r\right)^{2}}{\sum_r\omega_r^{2}},
\qquad r\_{\mathrm{H}}=\exp\Bigl(-\sum_r\pi_r\log\pi_r\Bigr). \tag{30}

Both equal G when all eigenvalues are equal, and 1 when one eigenvalue
dominates. The participation ratio is dominated by the largest
eigenvalues. The entropic rank also counts the mass of the small ones
(see the [spectral
entropy](https://bastienchassagnol.github.io/DeCovarT/articles/03-1-feature-selection.html#sec-fs-vn-entropy)).

The reference value is not G. With C_j cells, \boldsymbol{R}\_j has at
most C_j-1 non-zero eigenvalues. For independent genes, \sum_r\omega_r=G
and \mathbb{E}\lVert\boldsymbol{R}\_j\rVert_F^{2}\approx
G+G(G-1)/(C_j-1), so the null participation ratio is

r\_{\mathrm{PR}}^{0}\approx\frac{G}{1+(G-1)/(C_j-1)} . \tag{31}

We compare an observed effective rank with this null rank, or with the
rank obtained by permuting each gene within its type, never with G. On
raw counts the first axis is the cell-size axis
([Sec. 1.1.3](#sec-cov-raw-decomposition)). A low participation ratio
then mostly reflects that one direction, not a small number of
biological programmes. The observed-to-null ratios of the gastruloid
atlas are in the [reproducibility
book](https://github.com/bastienchassagnol/DeCovarT_reproducibility/blob/main/docs/03-covariance-estimation.qmd).

> **Note 2: Diagnostics for regularised covariances and sparse
> precisions**
>
> Each diagnostic in the table is computed on the exported
> (\widehat{\boldsymbol{\mu}}\_{\cdot
> j},\widehat{\boldsymbol{\Sigma}}\_j) on the linear scale. It needs
> neither an edge set nor a count of degrees of freedom, so it applies
> to the shrinkage plug-in and to the sparse arm alike.
>
> | Diagnostic | Question it answers | Computation |
> |----|----|----|
> | Held-out log-score; TIC and UACV ([Theorem 1](#thm-uacv)) | Does the fit predict new cells of the specimen? | [Eq. 24](#eq-heldout-loglik) on outer folds; [Eq. 26](#eq-uacv) from one fit |
> | Condition number and spectrum | How far does the regulariser move the extreme eigenvalues? | eigenvalues of \widehat{\boldsymbol{\Sigma}}\_j against the Marchenko–Pastur band of \boldsymbol{V}\_j ([Eq. 10](#eq-inverse-wishart-bias)) |
> | Technical stability | Is the estimate reproducible within this specimen? | within-type cell bootstrap, labels fixed: Frobenius and Bures spread of \widehat{\boldsymbol{\Sigma}}\_j, spread of the selected tuning value |
> | Separation of types | Can DeCovarT tell two types apart? | Kullback–Leibler, Jeffreys, Hellinger and `MixSim` overlap between the exported Gaussians ([Melnykov et al. 2012](#ref-melnykovMixSimPackageSimulating2012), [2024](#ref-R-MixSim)); Bures–Wasserstein ([two-scale transport](https://bastienchassagnol.github.io/DeCovarT/articles/05-1-review-distribution-aware.html#sec-bisque-ot)) |
>
> Table 6: Diagnostics that apply to every estimator of
> [Table 1](#tbl-cov-estimators).
>
> For two non-degenerate Gaussians
> P_j=\mathcal{N}(\boldsymbol{\mu}\_{\cdot j},\boldsymbol{\Sigma}\_j),
>
> D\_{\mathrm{KL}}(P\_{j}\parallel P\_{\ell}) =\tfrac12\Bigl\[
> \operatorname{tr}(\boldsymbol{\Sigma}\_{\ell}^{-1}\boldsymbol{\Sigma}\_{j})
> +(\boldsymbol{\mu}\_{\cdot\ell}-\boldsymbol{\mu}\_{\cdot j})^{\top}
> \boldsymbol{\Sigma}\_{\ell}^{-1}
> (\boldsymbol{\mu}\_{\cdot\ell}-\boldsymbol{\mu}\_{\cdot j}) -G
> +\ln\frac{\det\boldsymbol{\Sigma}\_{\ell}}{\det\boldsymbol{\Sigma}\_{j}}
> \Bigr\], \tag{32}
>
> and Jeffreys’ divergence is its symmetrisation. The bootstrap interval
> is conditional on this atlas: a biological (multi-organoid) bootstrap
> is unavailable, and reporting a cell bootstrap as between-specimen
> uncertainty is pseudoreplication ([reproducibility book,
> pseudoreplication](https://github.com/bastienchassagnol/DeCovarT_reproducibility/blob/main/docs/02-feature-selection.qmd)).
>
> **Criteria that need a sparse support.** EBIC and BIC count \|E\|+G
> parameters, so they rank sparse maximum-likelihood fits but not
> shrinkage intensities ([Foygel and Drton
> 2010](#ref-foygelExtendedBayesianInformation2010)). StARS chooses the
> least regularised graph whose edge instability across subsamples stays
> below a threshold ([Liu et al.
> 2010](#ref-liuStabilityApproachRegularization2010)). Stability
> selection reports edge-inclusion frequencies under subsampling
> ([Meinshausen and Bühlmann
> 2010](#ref-meinshausenStabilitySelection2010)). Thresholded adaptive
> validation targets the support as well ([Laszkiewicz et al.
> 2021](#ref-laszkiewiczThresholdedAdaptiveValidation2021)). These are
> reported for the sparse arm only, beside the cross-validated choice.

## Discussion and conclusions

TODO (reply to Elias, 2026-11-20): compare the shrinkage plug-in with a
`PLNnetwork` plug-in on the same panels.

### Measurement attenuation on counts

On UMI counts the observed covariance is the latent covariance plus a
diagonal sampling term ([Eq. 6](#eq-raw-decomposition),
[Eq. 22](#eq-pln-linear)). Every correlation is attenuated, most for
lowly expressed genes ([Sarkar and Stephens
2021](#ref-sarkarSeparatingMeasurementExpression2021); [Chiquet et al.
2021](#ref-chiquetPoissonLognormalModelVersatile2021)). For two genes
with latent log-scale correlation 0.6, latent variances 1 and
e^{\mu_z}=0.5 at s_c=1, [Eq. 22](#eq-pln-linear) gives a mean count of
0.82 and a raw linear-scale correlation of about 0.28. Removing the
Poisson diagonal ([Sec. 1.1.6](#sec-cov-preprocessing), \kappa=0) raises
it to (e^{0.6}-1)/(e-1)\approx0.48, the correlation of the log-normal
expression itself; the remaining gap to 0.6 is the log-to-linear map,
not noise. The chunk below checks these values by simulation.

Show the code

``` r

set.seed(20261015)
n_cells <- 5000
latent_cor <- 0.6
z <- MASS::mvrnorm(
  n_cells,
  mu = rep(log(0.5), 2),
  Sigma = matrix(c(1, latent_cor, latent_cor, 1), 2)
)
x <- matrix(stats::rpois(length(z), exp(z)), ncol = 2)
m <- exp(log(0.5) + 0.5)
pln_cor <- m^2 * (exp(latent_cor) - 1) / (m + m^2 * (exp(1) - 1))
v <- stats::cov(x)
v_denoised <- v - diag(colMeans(x))
round(
  c(
    latent = stats::cor(z)[1, 2],
    linear_counts = stats::cor(x)[1, 2],
    pln_moment_map = pln_cor,
    denoised = v_denoised[1, 2] / sqrt(prod(diag(v_denoised))),
    denoised_theory = (exp(latent_cor) - 1) / (exp(1) - 1),
    mean_count = mean(x)
  ),
  2
)
```

> **Note 3: Self-regulation belongs to directed dynamic models**
>
> CardamomOT estimates a directed self-interaction \theta\_{ii} for each
> gene and gives it no specific penalty beyond its common \ell_1 term
> towards a prior network; a positive auto-activation with a negative
> basal term is “the most parsimonious way to produce bistability for an
> isolated gene” ([Maugé and Ventre 2026,
> 28](#ref-maugeCardamomOTMechanisticOptimal2026), citing Ferrell 2002).
> ([Ferrell 2002](#ref-ferrellSelfperpetuatingStatesSignal2002)) Such a
> parameter is linked to a precision only through the stationary
> covariance of a linearised model. For
> \mathrm{d}\boldsymbol{x}=\boldsymbol{A}(\boldsymbol{x}-\boldsymbol{\mu})\\\mathrm{d}t+\mathrm{d}\boldsymbol{w}
> with noise covariance \boldsymbol{Q}, the stationary covariance solves
> the Lyapunov equation
> \boldsymbol{A}\boldsymbol{\Sigma}+\boldsymbol{\Sigma}\boldsymbol{A}^{\top}+\boldsymbol{Q}=\boldsymbol{0}.
> For two genes with self-loops -\tau_1,-\tau_2, an edge 1\to2 of weight
> k and \boldsymbol{Q}=\operatorname{diag}(q_1,q_2), writing
> \chi=(\tau_1+\tau_2)^{2}q_2+k^{2}q_1,
>
> \omega\_{11}=\frac{2(\tau_1+\tau_2)\\\tau_1(\tau_1+\tau_2)q_2+k^{2}q_1\\}{q_1\\\chi},
> \qquad \omega\_{22}=\frac{2\tau_2(\tau_1+\tau_2)^{2}}{\chi}, \qquad
> \omega\_{12}=-\frac{2\tau_2(\tau_1+\tau_2)k}{\chi}. \tag{33}
>
> Each diagonal entry depends on both self-loops, the edge and both
> noise levels; only for k=0 does it reduce to 2\tau_g/q_g, which still
> mixes the self-loop with the noise. For a three-gene chain 1\to2\to3
> the stationary \omega\_{13} is non-zero for generic parameters
> although genes 1 and 3 share no edge. A GGM diagonal is therefore
> neither a self-loop nor its sign. Strong positive self-loops also
> produce bistable, hence bimodal, within-type laws, which a Gaussian
> \boldsymbol{\Sigma}\_{W,j} cannot represent; the DeCovarT counterpart
> is to split the type into subtypes.

## References

## Perspectives

### Other techniques to infer undirected networks

- **Copulas with GAMLSS margins.** `scDesign3` fits each gene by a
  generalised additive model for location, scale and shape (GAMLSS), for
  example a negative binomial whose mean and dispersion depend on the
  type with the library size as offset, and joins the genes by a copula
  ([Song et al. 2024](#ref-songScDesign3GeneratesRealistic2024)). A
  GAMLSS relaxes the exponential family and models every distribution
  parameter, but assumes independent observations (Stasinopoulos & Rigby
  2007, p. 2), so dependence needs the copula. ([Stasinopoulos and Rigby
  2007](#ref-stasinopoulosGeneralizedAdditiveModels2007)) By Sklar’s
  theorem F(\boldsymbol{x})=C\\F_1(x_1),\ldots,F_G(x_G)\\, with C unique
  when the margins are continuous; for counts it is unique only on the
  ranges of the margins, so `scDesign2`/`scDesign3` randomise the
  quantile,
  u\_{gc}=(1-v\_{gc})F\_{gc}(x\_{gc}-1)+v\_{gc}F\_{gc}(x\_{gc}) with
  v\_{gc}\sim\mathcal{U}(0,1) ([Sun et al.
  2021](#ref-sunScDesign2TransparentSimulator2021)). The likelihood
  splits into a marginal and a copula part, so the two can be selected
  separately. The copula correlation is not \boldsymbol{\Sigma}\_{W,j}:
  linear-scale moments of a copula model need Monte Carlo or a moment
  map like [Eq. 22](#eq-pln-linear). The empirical Gaussian copula is
  singular when C_j\<G; a sparse precision or a vine copula is then
  needed. Appendix S5 uses this model as a calibration simulator ([S5,
  simulator](https://bastienchassagnol.github.io/DeCovarT/articles/S5-misspecification.html#sec-s5-simulator)).
- **Factor and sparse-plus-low-rank models.** A few unmeasured
  programmes make the marginal precision dense. Writing
  \boldsymbol{\Omega}\_{\mathrm{marg}}=\boldsymbol{\Omega}\_{\mathrm{sparse}}-\boldsymbol{L},
  \boldsymbol{L}\succeq0 of low rank (Chandrasekaran et al. 2012),
  ([Chandrasekaran et al.
  2012](#ref-chandrasekaranLatentVariableGraphical2012)) or a
  factor-plus-diagonal covariance, gives a dense plug-in with few
  parameters. Depth variation is one such rank-one factor
  ([Eq. 23](#eq-pln-linear-avg)).
- **Other estimators of the same Gaussian graph.** Neighbourhood
  selection regresses each gene on the others,
  \theta^{g}\_{g'}=-\omega\_{gg'}/\omega\_{gg}, and combines
  neighbourhoods by an AND or an OR rule; it is parallel, needs d\log G
  cells, but gives a support, not a precision. SPACE makes the
  regressions joint and recovers hubs better ([Peng et al.
  2009](#ref-pengPartialCorrelationEstimation2009)). CLIME needs no
  irrepresentability condition ([Chiquet 2015,
  42](#ref-chiquetContributionsSparseMethods2015)). The D-trace loss
  \tfrac12\langle\boldsymbol{\Omega}^{2},\boldsymbol{V}\_j\rangle-\operatorname{tr}\boldsymbol{\Omega}
  has a weaker irrepresentability condition than the graphical lasso in
  Zhang and Zou’s AR examples ([Zhang and Zou
  2014](#ref-zhangSparsePrecisionMatrix2014)). A graphical horseshoe
  replaces the penalty path by global–local shrinkage ([Li et al.
  2019](#ref-liGraphicalHorseshoeEstimator2019)). These change the bias
  and the assumptions of the sparse estimator.
- **Matrix-variate models.** `GmGM` models dependence between genes and
  between cells through a Kronecker sum of two precisions; the sum
  cannot separate regulation inside a cell from dependence across cells
  (Andrew et al. 2026). ([Andrew et al.
  2026](#ref-andrewMakingMultiaxisGaussian2026))
- **Algorithm unrolling.** Iterative sparse-precision solvers become
  trainable layers ([Monga et
  al. 2021](https://doi.org/10.1109/MSP.2020.3016905);
  [GLAD](https://arxiv.org/abs/1906.00271)); PLN-Tree adds a tree of
  modules to the PLN ([Chaussard et
  al. 2024](https://hal.science/hal-04622671v1)).

### Structured penalties: borrowing across cell types and gene modules

This section is a perspective. DeCovarT implements none of the penalties
below: the current estimators fit each type alone
([Sec. 2](#sec-cov-estimators)). The building blocks come from the
chapter on structured penalties of Chiquet’s habilitation thesis
([Chiquet 2015, ch. 3](#ref-chiquetContributionsSparseMethods2015)).
Here \boldsymbol{\theta} is its coefficient vector, \mathcal{A}\_k a
group of indices and w a weight (written \omega there).

- Mixed norms. The group lasso penalises
  \sum_kw_k\lVert\boldsymbol{\theta}\_{\mathcal{A}\_k}\rVert_2 and keeps
  or drops each group as a block ([Yuan and Lin
  2006](#ref-yuanModelSelectionEstimation2006); [Chiquet
  2015](#ref-chiquetContributionsSparseMethods2015), eq. 3.6, p. 69).
  The cooperative lasso admits only sign-coherent groups ([Chiquet et
  al. 2012](#ref-chiquetSparsitySigncoherentGroups2012)): an edge may
  change magnitude between types but not sign, because “sign swaps are
  very unlikely” ([Chiquet 2015,
  51](#ref-chiquetContributionsSparseMethods2015)).
- Fused and graph penalties. The total-variation penalty \sum\_{(i,j)\in
  E}w\_{ij}\lvert\theta_i-\theta_j\rvert and the graph-Laplacian penalty
  \boldsymbol{\theta}^{\top}\boldsymbol{L}\boldsymbol{\theta} bring in
  prior information from a known graph with edge set E ([Chiquet
  2015](#ref-chiquetContributionsSparseMethods2015), eqs. 3.7–3.8,
  p. 70).
- Several graphs. Estimating the graphs of several conditions together,
  with a shared or coupled penalty, is the multiple-graph problem of
  1.  

Two uses are open to DeCovarT.

Borrowing strength across the J cell types. When C_j is small, the
entries of a rare type are poorly estimated, and a penalty on the same
entry across types pulls them towards those of abundant types. The fused
graphical lasso penalises \|\omega^{(j)}\_{gg'}-\omega^{(\ell)}\_{gg'}\|
([Danaher et al. 2012](#ref-danaherJointGraphicalLasso2012)), and PLNFGL
puts a Poisson–lognormal layer under it ([Zhai et al.
2026](#ref-zhaiPLNFGLJointEstimation2026)). The intertwined lasso fits
each type on \alpha\boldsymbol{V}\_j+(1-\alpha)\bar{\boldsymbol{V}},
with \bar{\boldsymbol{V}} the cell-weighted pooled covariance ([Chiquet
et al. 2011](#ref-chiquetInferringMultipleGraphical2011); [Chiquet 2015,
49–50](#ref-chiquetContributionsSparseMethods2015)). The nested
comparison of the reproducibility book finds that, for the rare types,
the best rule borrows across types, through shared loadings or the
two-parameter shrinkage ([reproducibility book, nested
comparison](https://github.com/bastienchassagnol/DeCovarT_reproducibility/blob/main/docs/03-covariance-estimation.qmd)).
Losses weighted by C_j would let an abundant type erase edges that only
rare types carry, and fusion shrinks the covariance differences by which
DeCovarT separates the types. A shared support with sign coherence keeps
the magnitudes free. Whatever the penalty, the nested score of
[Sec. 4.1](#sec-cov-cv), per type, must show that no rare type loses
held-out likelihood. Separate fits need one penalty per type: a common
\lambda suits only samples “of similar sizes” ([Chiquet 2015,
49](#ref-chiquetContributionsSparseMethods2015)). A D-trace loss on
\boldsymbol{\Omega}\_1-\boldsymbol{\Omega}\_2 estimates the rewiring
without either network ([Yuan et al.
2017](#ref-yuanDifferentialNetworkAnalysis2017); [Plaksienko et al.
2025](#ref-plaksienkoMethodsDifferentialNetwork2025)).

Known gene modules or pathways. Entries inside a known module can take a
smaller weight w_k, that is a lower penalty, than entries between
modules. A Laplacian \boldsymbol{L} built from the pathway graph is the
second route. The thesis does not report module-specific lower
penalties: this use is our proposal, built from its weighted norms.
SIMoNe is the nearest published case, with a lower penalty within
modules that a stochastic block model learns rather than takes as known
([Chiquet et al. 2009](https://doi.org/10.1093/bioinformatics/btn637);
Holland et al. ([1983](#ref-hollandStochasticBlockmodelsFirst1983))).

### From undirected to directed networks aka DAGs

Gaussian Bayesian networks orient edges under Markov and faithfulness
assumptions; interventions (Perturb-seq and related CRISPR screens)
supply the environments needed for causal claims ([Peters et
al. 2016](https://doi.org/10.1111/rssb.12167); Svinin and Glaab
([2025](#ref-svininCausalNetworkAnalysis2025))). Any of them can
generate a \boldsymbol{\Sigma}\_j for DeCovarT.

> **Note 4: Graphical independence models**
>
> Glasso returns an **undirected** graph. Growing a gene panel by
> neighbours is therefore not the same operation as blocking paths on a
> DAG.
>
> On a DAG, **d-separation** uses the direction of edges. A chain is
> blocked by conditioning on the middle node; a collider is opened by
> conditioning on the collision node (or on one of its descendants). On
> an undirected graph, **u-separation** ignores direction: a path is
> blocked when it meets the conditioning set. **?@fig-separation** draws
> both.
>
> ### ![Three panels. A is a chain A to B to C with B conditioned, so the path is blocked. B is a collider A and C both pointing at conditioned B, so the path is opened. C is an undirected graph on X: neighbours N1 and N2 form the Markov boundary, and a larger plate adds a non-neighbour E as a Markov blanket. O lies outside the blanket.](figures/tikz/fig-cov-separation.svg)
>
> ### Blanket versus boundary
>
> A **Markov blanket** of a variable X is any set S that renders X
> conditionally independent of the remaining variables ([Pearl
> 1988](#ref-pearlProbabilisticReasoningIntelligent1988)). The
> neighbours of X in *some* undirected graph that is an I-map are always
> a blanket, but that graph may contain redundant edges, so the
> neighbour set need not be minimal.
>
> A **Markov boundary** is a **minimal** Markov blanket. For a positive
> distribution, that boundary is unique and equals the neighbour set of
> X in the **minimal undirected I-map** ([Pearl
> 1988](#ref-pearlProbabilisticReasoningIntelligent1988); [Koller and
> Friedman 2009](#ref-kollerProbabilisticGraphicalModels2009)). The
> boundary is therefore the lower bound on the size of a blanket: every
> blanket contains a boundary, and the boundary is the smallest one
> (**?@fig-separation**, panel C).

> **Note 5: From a linear Gaussian Bayesian network to a joint normal**
>
> Order the G genes along a DAG. A linear Gaussian Bayesian network
> writes
>
> x_g=\mu_g+\sum\_{g'\in\mathrm{Pa}(g)}\Lambda\_{gg'}x\_{g'}+\varepsilon_g,
> \qquad \varepsilon_g\sim\mathcal{N}(0,q_g), \tag{34}
>
> with \Lambda\_{gg'}=0 unless g' is a parent of g. In matrix form
> (\mathbf{I}\_G-\boldsymbol{\Lambda})\boldsymbol{x}=\boldsymbol{\mu}+\boldsymbol{\varepsilon}
> with \boldsymbol{\Lambda} strictly triangular and
> \boldsymbol{Q}=\operatorname{diag}(q_1,\ldots,q_G), so
>
> \boldsymbol{\Sigma}=(\mathbf{I}\_G-\boldsymbol{\Lambda})^{-1}\boldsymbol{Q}(\mathbf{I}\_G-\boldsymbol{\Lambda})^{-\top},
> \qquad
> \boldsymbol{\Omega}=(\mathbf{I}\_G-\boldsymbol{\Lambda})^{\top}\boldsymbol{Q}^{-1}(\mathbf{I}\_G-\boldsymbol{\Lambda}).
> \tag{35}
>
> The precision has an edge between two parents of a common child
> (moralisation), so a sparse DAG can give a denser \boldsymbol{\Omega}.
> `bnlearn::gbn2mvnorm()` returns (\boldsymbol{\mu},\boldsymbol{\Sigma})
> from a fitted network ([Scutari 2026](#ref-R-bnlearn)). A DAG ground
> truth can therefore populate type-specific \boldsymbol{\Sigma}\_j in
> simulations before the bulk convolution. The dynamic counterpart is
> the Lyapunov covariance of [Note 3](#nte-cov-lyapunov), whose
> precision need not follow the edges of \boldsymbol{A}.

### Other strategies to benchmark GRNs inference algorithms

Propsoed methods to benchmark GRNs inference algorithms are **inspired
by** GRETA ([Badia-i-Mompel et al.
2025](#ref-badia-i-mompelComparisonEvaluationMethods2025)) and BEELINE
([Pratapa et al. 2020](#ref-pratapaBenchmarkingAlgorithmsGene2020)).

``` {mermaid}
%%| echo: false
%%| label: fig-metrics-families
%%| fig-cap: "Three core evaluation families for undirected cell-type GGMs. Perspectives that need a true skeleton, a DAG, extra assays, or perturbations are collected in this appendix."
%%{init: {"theme": "sandstone"}}%%
flowchart TD
  A["Estimated Omega_j"] --> B["Statistical robustness"]
  A --> C["Topology (undirected)"]
  A --> D["Knowledge-driven"]
  B --> B1["Technical bootstrap"]
  B --> B2["StARS-style instability"]
  B --> B3["KL, Hellinger, eBIC"]
  C --> C2["Degree, hubs, modules"]
  C --> C3["Concordance among estimators"]
  D --> D3["TF–target priors"]
  D --> D4["Pathway overlap"]
```

#### Topological comparison

These describe **shape and concordance**, not correctness against a true
DAG. The core object is the undirected adjacency
A\_{gg'}=\mathbf{1}\\\hat\omega\_{gg'}\neq 0\\.

- degree distribution and a power-law diagnostic (many biological
  networks are not strictly scale-free);
- hub overlap across types (rewiring of hubs is a DeCovarT-relevant
  summary);
- clustering coefficient, number of connected components, modularity;
- overlap coefficients of edge **sets** between estimators (intersection
  over the smaller set), which avoids punishing a method for returning a
  larger graph.

**Structural distances between two estimated undirected graphs** (no
true skeleton required) follow the `bnlearn` comparison helpers
([Comparing network
structures](https://www.bnlearn.com/examples/compare-dags/)):

- `hamming()` — Hamming distance: the number of edge additions and
  deletions needed to turn one skeleton into the other (no orientation
  term, because our graphs are undirected);
- `shd()` — structural Hamming distance (SHD). For DAGs it also counts
  reversals; on undirected skeletons it reduces to the same add/delete
  count. Report both the raw distance and a version normalised by
  G(G-1)/2.

> **Note 6: Visualisations**
>
> The aim is to **compare structure and inference**, not to decorate a
> methods section. Each display should answer one question. Penalty-path
> and `funkyheatmap` scoreboards live in the displays section of the
> reproducibility book; this section is about **supports, signs, and
> modules**.
>
> **Supports and concordance (one type, one time)**
>
> - Binary adjacency heatmaps, genes ordered by a **common**
>   hierarchical clustering (from a consensus distance d\_{ab}=1-\bar
>   r\_{ab} of methods, or from a biological ordering). Side-by-side
>   heatmaps of \widehat{\boldsymbol{\Omega}}\_{j} for two types make
>   rewiring visible; a third panel of
>   \|\hat\omega^{(j)}\_{gg'}-\hat\omega^{(\ell)}\_{gg'}\| is the
>   differential-network view.
> - **Upset plots of edge presence** across estimators, for example
>   `PLNnetwork` at several penalty levels, at a fixed type \times time:
>   how many edges are unique to one fit, shared by two, or shared by
>   all.
> - **Upset plots of edge sign**, which is stricter. An edge is a signed
>   pair \bigl(\\g,g'\\,\operatorname{sign}(\hat\omega\_{gg'})\bigr).
>   Two methods can share the support and still disagree on the sign of
>   the partial correlation; that disagreement is visible only in the
>   signed Upset.
> - On-diagonal degree bars or a simple graph drawing **only** for a
>   tiny TF subgraph; whole-transcriptome hairballs are not figures.
>
> ------------------------------------------------------------------------
>
> **Leiden modules from the precision weights**
>
> Treat \widehat{\boldsymbol{\Omega}}\_{j} as a weighted undirected
> graph with edge weights \|\hat\omega\_{gg'}\| (or the partial
> correlation
> \|\rho\_{gg'\mid\mathrm{rest}}\|=\|\omega\_{gg'}\|/\sqrt{\omega\_{gg}\omega\_{g'g'}})
> on the selected support. Cluster genes with Leiden
> ([`igraph::cluster_leiden()`](https://igraph.org/r/html/1.3.4/cluster_leiden.html)):
> the weights enter the quality function directly, so modules reflect
> the strength of conditional dependence rather than a binary adjacency.
> Compare partitions across estimators (adjusted Rand index) and across
> types (rewiring of modules). Do not feed the dense
> \check{\boldsymbol{\Omega}} into Leiden.
>
> ------------------------------------------------------------------------
>
> **Stability**
>
> - Edge-inclusion frequencies from the technical bootstrap as a heatmap
>   or as a reliability curve (precision among edges with inclusion \>t,
>   as t varies).

**Literature / knowledge (observational, undirected)**

- **Marker TFs**: is a known type marker present as a hub, or as a
  high-degree node in \widehat{\boldsymbol{\Omega}}\_{j} for that type?
- **TF–target edges**: if g is a TF and g' a curated target, does the
  undirected edge \\g,g'\\ appear? Resources: CollecTRI, DoRothEA, and
  mouse TF catalogues — all incomplete.
- **TF–TF via shared targets**: two TFs that share many neighbours may
  reflect a complex or an artefact of co-expression; report overlap with
  PPI / IntAct only as a soft score.

**Orthogonal multi-modal multi-omic assays**:

ChIP-seq, CUT&RUN, and ATAC-seq (or multiome) networks are closer to
**physical interaction** than a partial correlation. They are
orthogonal, complementary modalities; they are **not** measured in the
core Suppinger scRNA-seq table we use for \boldsymbol{\Omega}\_{j}. If a
later gastruloid multiome appears, GRETA is a possible evaluation
harness; SCENIC+ / CellOracle / Dictys remain out of the DeCovarT
**input**, because they return directed regulons, not SPD precisions.
The honest use is: project our undirected skeleton onto TF–CRE–gene
triples and score literature overlap; do not replace
\boldsymbol{\Omega}\_{j} with a regulon adjacency.

**Perturbation and interventional datasets**:

**CORNETO** ([Rodriguez-Mier et al.
2025](#ref-rodriguezMierUnifyingMultisample2025)) reformulates
knowledge-driven network inference as a joint constrained optimisation
problem (LP / MILP) over prior knowledge networks. It is **not** a GGM.
As a perspective scorer, it can take our data-driven support and ask
whether a sparse subnetwork of a PKN explains the omics under flow /
Steiner / CARNIVAL constraints. That tests **mechanistic plausibility**,
not Gaussian fit.

## Appendix

### Matrix factorisation, MOFA and the factor covariance

Probabilistic matrix factorisation (PMF), non-negative matrix
factorisation (NMF) and MOFA are latent factor models, like
[Eq. 14](#eq-cov-fa-model). Each factorises a different object. This
appendix places them against the two factorisations inside DeCovarT.

#### Two factorisations in DeCovarT

Stack the N bulks in the G\times N matrix \boldsymbol{Y} and their
compositions in the J\times N matrix \boldsymbol{P}. The mean of
DeCovarT is

\mathbb{E}\\\boldsymbol{Y}=\tilde{\boldsymbol{\mu}}\\\boldsymbol{P}\operatorname{diag}(c_1,\ldots,c_N),
\tag{36}

a rank-J product of two non-negative factors: the signature matrix of
per-cell mean counts and the scaled compositions. The covariance is a
second factorisation, signed and within one type
([Eq. 14](#eq-cov-fa-model)). The first runs across bulk samples, the
second across the cells of one type.

#### The factor covariance is the marginal of a linear latent model

[Eq. 14](#eq-cov-fa-model) integrates the factor scores out. A bulk sums
its cells, so the scores of its cells add too, and the mixture
covariance keeps the form low rank plus diagonal. With the factor
estimate
\boldsymbol{\Sigma}\_{W,j}=\boldsymbol{\Delta}\_j^{1/2}(\boldsymbol{B}\_j\boldsymbol{B}\_j^{\top}+\boldsymbol{\Psi}\_j)\boldsymbol{\Delta}\_j^{1/2}
for each type,

\boldsymbol{S}\_W(\boldsymbol{p})
=\boldsymbol{B}(\boldsymbol{p})\boldsymbol{B}(\boldsymbol{p})^{\top}
+\sum_jp_j\boldsymbol{\Delta}\_j^{1/2}\boldsymbol{\Psi}\_j\boldsymbol{\Delta}\_j^{1/2},
\qquad \boldsymbol{B}(\boldsymbol{p})
=\bigl\[\sqrt{p_1}\\\boldsymbol{\Delta}\_1^{1/2}\boldsymbol{B}\_1,\ldots,\sqrt{p_J}\\\boldsymbol{\Delta}\_J^{1/2}\boldsymbol{B}\_J\bigr\].
\tag{37}

\boldsymbol{B}(\boldsymbol{p}) has \sum_jH_j columns, so
[Eq. 16](#eq-cov-woodbury) evaluates the bulk likelihood with a
(\sum_jH_j)\times(\sum_jH_j) matrix in place of a G\times G one. Shared
loadings do not lower that count in general: the blocks
\boldsymbol{\Delta}\_j^{1/2}\boldsymbol{B} differ through the variances
of each type.

#### Probabilistic and non-negative matrix factorisation

PMF writes a data matrix as the product of a row-factor matrix and a
column-factor matrix, both signed, with zero-mean Gaussian priors and
Gaussian noise ([Salakhutdinov and Mnih
2007](#ref-salakhutdinovProbabilisticMatrixFactorization2007)) .
Integrating the column factors out gives every column the covariance of
probabilistic PCA, low rank plus isotropic noise. Factor analysis
replaces the isotropic noise by the diagonal \boldsymbol{\Psi}\_j
([Murphy 2012, ch. 12](#ref-murphyMachineLearningProbabilistic2012),
sec. 12.1, p. 381). [Eq. 14](#eq-cov-fa-model) is that marginal, fitted
to the cells of one type.

NMF writes a non-negative matrix as the product of two non-negative
matrices, a basis and its coefficients ([Hoyer 2004,
1458](#ref-hoyerNonnegativeMatrixFactorization2004)) ([Lee and Seung
1999](#ref-leeLearningPartsObjects1999)) . The squared error, the most
common objective ([Hoyer 2004,
1458–59](#ref-hoyerNonnegativeMatrixFactorization2004)), is the Gaussian
likelihood with equal variances. The generalised Kullback–Leibler
divergence is the Poisson likelihood. Applied to
[Eq. 36](#eq-cov-mean-factorisation),

\sum\_{g,i}\Bigl\\y\_{gi}\log\frac{y\_{gi}}{c_i(\tilde{\boldsymbol{\mu}}\boldsymbol{p}\_{\cdot
i})\_g}-y\_{gi}+c_i(\tilde{\boldsymbol{\mu}}\boldsymbol{p}\_{\cdot
i})\_g\Bigr\\
=-\sum\_{g,i}\log\mathcal{P}\bigl\\y\_{gi};\\c_i(\tilde{\boldsymbol{\mu}}\boldsymbol{p}\_{\cdot
i})\_g\bigr\\+\text{const}, \tag{38}

with 0\log0=0 and a constant free of c_i and \boldsymbol{p}\_{\cdot i}.
NMF with its basis fixed at \tilde{\boldsymbol{\mu}} is therefore a
Poisson deconvolution with independent genes. NMF learns the basis from
the bulks; DeCovarT takes it from the cells and adds the gene–gene
covariance.

**Where non-negativity belongs.** In DeCovarT it acts on the mean
factorisation: \tilde{\boldsymbol{\mu}} is a matrix of counts and
\boldsymbol{p}\_{\cdot i} lies on the simplex, so
\tilde{\boldsymbol{\mu}}\boldsymbol{p}\_{\cdot i}\ge0 without a link.
The covariance loadings stay signed. If \boldsymbol{B}\_j\ge0 entrywise,
every (\boldsymbol{B}\_j\boldsymbol{B}\_j^{\top})\_{gg'}\ge0 and the
common part cannot carry a negative correlation. Because
\boldsymbol{B}\_j\boldsymbol{O} gives the same covariance for every
orthogonal \boldsymbol{O} ([Murphy 2012, ch.
12](#ref-murphyMachineLearningProbabilistic2012), sec. 12.1.3, eq.
12.11, p. 384), a sign constraint restricts the model; it does not pick
one of several equivalent loadings. Nor does it fix the sign of \hat
c_i. Its numerator (\tilde{\boldsymbol{\mu}}\boldsymbol{p}\_{\cdot
i})^{\top}\boldsymbol{S}\_W^{-1}\boldsymbol{y}\_{\cdot i} is an inner
product in the metric \boldsymbol{S}\_W^{-1}, and a positive-definite
metric does not make the inner product of two non-negative vectors
positive. The only parameter that needs a positivity constraint is c_i.

#### MOFA without the multi-view layer

MOFA decomposes several data matrices, the views, into factors common to
all views times view-specific weights, plus view-specific noise
([Argelaguet et al. 2018](#ref-argelaguetMultiOmicsFactor2018),
Materials and Methods, “Multi-Omics Factor Analysis model”, eq. 1) .
Drop the views and take the cells of one type as the samples. Three
parts remain.

- **The factor model.** Standard normal factors and heteroscedastic
  Gaussian noise, one precision per feature. Its marginal covariance is
  [Eq. 14](#eq-cov-fa-model), with the weights in place of
  \boldsymbol{\Delta}\_j^{1/2}\boldsymbol{B}\_j and the noise variances
  in place of
  \boldsymbol{\Delta}\_j^{1/2}\boldsymbol{\Psi}\_j\boldsymbol{\Delta}\_j^{1/2}.
  MOFA fits it by variational Bayes; [Sec. 2.2](#sec-cov-factor) by
  maximum likelihood.
- **Priors on the weights.** An automatic relevance determination (ARD)
  prior gives each factor a precision learnt from the data and switches
  unused factors off. A spike-and-slab prior multiplies each weight by a
  Bernoulli indicator ([Argelaguet et al.
  2018](#ref-argelaguetMultiOmicsFactor2018), Materials and Methods,
  “Model regularization”) ([Argelaguet et al.
  2020](#ref-argelaguetMofaStatisticalFramework2020), Methods, “Model
  regularization”) . ARD replaces the rank grid of
  [Sec. 2.2](#sec-cov-factor): the number of active factors is inferred,
  not chosen on held-out cells or by the bulk likelihood. A
  spike-and-slab prior makes the low-rank part of \boldsymbol{\Sigma}\_j
  sparse, not the precision \boldsymbol{\Omega}\_j.
- **Likelihood-specific observation maps.** The identity for Gaussian
  data; for counts, a Poisson likelihood whose mean is the softplus of
  the linear predictor, the logarithm of one plus its exponential; a
  logistic map for binary data ([Argelaguet et al.
  2018](#ref-argelaguetMultiOmicsFactor2018), Materials and Methods,
  “Noise model”) . MOFA+ advises size-factor normalisation, a
  variance-stabilising transformation and the Gaussian likelihood where
  possible, and regressing technical factors such as the number of
  expressed genes out beforehand ([Argelaguet et al.
  2020](#ref-argelaguetMofaStatisticalFramework2020), Methods,
  “Non-Gaussian likelihoods” and “Guidelines for data processing”) .

**Where MOFA’s positive link departs from DeCovarT.** A bulk is the sum
of its cells, so DeCovarT’s mean and covariance are linear in the cell
moments on the count scale ([Eq. 7](#eq-bulk-sampling)). A positive link
applied to each cell does not commute with that sum: the bulk mean is
the sum of the cells’ softplus means, not the softplus of their summed
predictors. Once the factors are integrated out, a Poisson factor model
of the cells gives no closed-form law for the bulk; its linear-scale
moments would have to be computed and convolved, as for the
Poisson–lognormal model ([Eq. 22](#eq-pln-linear)). A positive link
applied after mixing, to \tilde{\boldsymbol{\mu}}\boldsymbol{p}\_{\cdot
i}, would break the additivity that the mixture encodes; positivity
belongs on c_i alone. Last, MOFA+ advises removing the size axis before
fitting, whereas DeCovarT keeps raw per-cell counts
([Sec. 1.1.5](#sec-cov-normalisation)). DeCovarT’s covariance therefore
keeps that axis, and the warning at the end of
[Sec. 2.2](#sec-cov-factor) applies.

Andrew, Bailey, Erica L Harris, James A Poulter, David R Westhead, and
Luisa Cutillo. 2026. ‘Making Multi-Axis Gaussian Graphical Models
Scalable to Millions of Cells’. *Bioinformatics* 42 (8): btag523.
<https://doi.org/10.1093/bioinformatics/btag523>.

Argelaguet, Ricard, Damien Arnol, Danila Bredikhin, et al. 2020. ‘MOFA+:
A Statistical Framework for Comprehensive Integration of Multi-Modal
Single-Cell Data’. *Genome Biology* 21 (1): 111.
<https://doi.org/10.1186/s13059-020-02015-1>.

Argelaguet, Ricard, Britta Velten, Damien Arnol, et al. 2018.
‘Multi-Omics Factor Analysis—a Framework for Unsupervised Integration of
Multi-Omics Data Sets’. *Molecular Systems Biology* 14 (6): MSB178124.
<https://doi.org/10.15252/msb.20178124>.

Badia-i-Mompel, Pau, Roger Casals-Franch, Lorna Wessels, et al. 2025.
*Comparison and Evaluation of Methods to Infer Gene Regulatory Networks
from Multimodal Single-Cell Data*. bioRxiv.
<https://doi.org/10.1101/2024.12.20.629764>.

Bergstra, James, and Yoshua Bengio. 2012. ‘Random Search for
Hyper-Parameter Optimization’. *Journal of Machine Learning Research*
13: 281–305. <https://www.jmlr.org/papers/v13/bergstra12a.html>.

Bernstein, Daniel Irving, and Hayden Outlaw. 2023. *Maximum Likelihood
Thresholds of Gaussian Graphical Models and Graphical Lasso*.
arXiv:2312.03145. <https://arxiv.org/abs/2312.03145>.

Bickel, Peter J., and Elizaveta Levina. 2004. ‘Some Theory for Fisher’s
Linear Discriminant Function, “Naive Bayes”, and Some Alternatives When
There Are Many More Variables Than Observations’. *Bernoulli* 10 (6):
989–1010. <https://doi.org/10.3150/bj/1106314847>.

Chandrasekaran, Venkat, Pablo A. Parrilo, and Alan S. Willsky. 2012.
‘Latent Variable Graphical Model Selection via Convex Optimization’.
*The Annals of Statistics* 40 (4). <https://doi.org/10.1214/11-aos949>.

Chiquet, Julien. 2015. ‘Contributions to Sparse Methods for Complex Data
Analysis’. PhD thesis, Université Paris-Saclay / AgroParisTech.

Chiquet, Julien, Yves Grandvalet, and Christophe Ambroise. 2011.
‘Inferring Multiple Graphical Structures’. *Statistics and Computing* 21
(4): 537. <https://doi.org/10.1007/s11222-010-9191-2>.

Chiquet, Julien, Yves Grandvalet, and Camille Charbonnier. 2012.
‘Sparsity with Sign-Coherent Groups of Variables via the
Cooperative-Lasso’. *The Annals of Applied Statistics* 6.
<https://doi.org/10.1214/11-aoas520>.

Chiquet, Julien, Mahendra Mariadassou, and Stéphane Robin. 2018.
*Variational Inference for Sparse Network Reconstruction from Count
Data*. arXiv. <https://doi.org/10.48550/arxiv.1806.03120>.

Chiquet, Julien, Mahendra Mariadassou, and Stéphane Robin. 2021. ‘The
Poisson-Lognormal Model as a Versatile Framework for the Joint Analysis
of Species Abundances’. *Frontiers in Ecology and Evolution* 9.
<https://doi.org/10.3389/fevo.2021.588292>.

Commenges, Daniel, and Helene Jacqmin-Gadda. 2015. *Dynamical
Biostatistical Models*. Chapman; Hall/CRC.
<https://doi.org/10.1201/b19109>.

Commenges, Daniel, Cécile Proust-Lima, Cécilia Samieri, and Benoit
Liquet. 2012. *A Universal Approximate Cross-Validation Criterion and
Its Asymptotic Distribution*. arXiv:1206.1753.
<https://arxiv.org/abs/1206.1753>.

Danaher, Patrick, Pei Wang, and Daniela M. Witten. 2012. *The Joint
Graphical Lasso for Inverse Covariance Estimation Across Multiple
Classes*. arXiv:1111.0324. arXiv.
<https://doi.org/10.48550/arxiv.1111.0324>.

Datta, Abhirup, and Hui Zou. 2017. ‘CoCoLasso for High-Dimensional
Error-in-Variables Regression’. *The Annals of Statistics* 45 (6):
2400–2426. <https://doi.org/10.1214/16-aos1527>.

Fang, Meichen, and Lior Pachter. 2025. *Extrinsic Biological
Stochasticity and Technical Noise Normalization of Single-Cell RNA
Sequencing Data*. bioRxiv preprint; bioRxiv.
<https://doi.org/10.1101/2025.05.11.653373>.

Ferrell, James E. 2002. ‘Self-Perpetuating States in Signal
Transduction: Positive Feedback, Double-Negative Feedback and
Bistability’. *Current Opinion in Cell Biology* 14 (2): 140–48.
<https://doi.org/10.1016/s0955-0674(02)00314-9>.

Foygel, Rina, and Mathias Drton. 2010. *Extended Bayesian Information
Criteria for Gaussian Graphical Models*. arXiv:1011.6640. arXiv.
<https://doi.org/10.48550/arxiv.1011.6640>.

Friedman, Jerome H. 1989. ‘Regularized Discriminant Analysis’. *Journal
of the American Statistical Association* 84 (405): 165–75.
<https://doi.org/10.1080/01621459.1989.10478752>.

Giacobino, Caroline, Sylvain Sardy, Jairo Diaz-Rodriguez, and Nick
Hengartner. 2017. ‘Quantile Universal Threshold’. *Electronic Journal of
Statistics* 11 (2): 4701–22. <https://doi.org/10.1214/17-ejs1366>.

Gorin, Gennady, Tara Chari, Maria Carilli, John J. Vastola, and Lior
Pachter. 2025. ‘Monod: Model-Based Discovery and Integration Through
Fitting Stochastic Transcriptional Dynamics to Single-Cell Sequencing
Data’. *Nature Methods* 22 (11): 2286–300.
<https://doi.org/10.1038/s41592-025-02832-x>.

Gross, Elizabeth, and Seth Sullivant. 2018. ‘The Maximum Likelihood
Threshold of a Graph’. *Bernoulli* 24 (1): 386–407.
<https://doi.org/10.3150/16-bej881>.

Hastie, Trevor, Robert Tibshirani, and Jerome Friedman. 2009. *The
Elements of Statistical Learning*. Springer New York.
<https://doi.org/10.1007/978-0-387-84858-7>.

Heinävaara, Otte, Janne Leppä-aho, Jukka Corander, and Antti Honkela.
2016. ‘On the Inconsistency of \ell1-Penalised Sparse Precision Matrix
Estimation’. *BMC Bioinformatics* 17 (Suppl 16): 448.
<https://doi.org/10.1186/s12859-016-1309-x>.

Holland, Paul W., Kathryn Blackmond Laskey, and Samuel Leinhardt. 1983.
‘Stochastic Blockmodels: First Steps’. *Social Networks* 5.
<https://doi.org/10.1016/0378-8733(83)90021-7>.

Hoyer, Patrik O. 2004. ‘Non-Negative Matrix Factorization with
Sparseness Constraints’. *The Journal of Machine Learning Research* 5:
1457–69. <https://www.jmlr.org/papers/v5/hoyer04a.html>.

Koller, Daphne, and Nir Friedman. 2009. *Probabilistic Graphical Models:
Principles and Techniques*. MIT Press.

Laszkiewicz, Mike, Asja Fischer, and Johannes Lederer. 2021.
‘Thresholded Adaptive Validation: Tuning the Graphical Lasso for Graph
Recovery’. *Proceedings of The 24th International Conference on
Artificial Intelligence and Statistics*, 1864–72.

Ledoit, Olivier, and Michael Wolf. 2004. ‘A Well-Conditioned Estimator
for Large-Dimensional Covariance Matrices’. *Journal of Multivariate
Analysis* 88 (2): 365–411.
<https://doi.org/10.1016/s0047-259x(03)00096-4>.

Lee, Daniel D., and H. Sebastian Seung. 1999. ‘Learning the Parts of
Objects by Non-Negative Matrix Factorization’. *Nature* 401 (6755):
788–91. <https://doi.org/10.1038/44565>.

Li, Yunfan, Bruce A. Craig, and Anindya Bhadra. 2019. *The Graphical
Horseshoe Estimator for Inverse Covariance Matrices*. arXiv:1707.06661.
arXiv. <https://doi.org/10.48550/arxiv.1707.06661>.

Liu, Han, Kathryn Roeder, and Larry Wasserman. 2010. ‘Stability Approach
to Regularization Selection (StARS) for High Dimensional Graphical
Models’. *Advances in Neural Information Processing Systems* 24 (2):
1432–40.

Loh, Po-Ling, and Martin J. Wainwright. 2012. ‘High-Dimensional
Regression with Noisy and Missing Data: Provable Guarantees with
Nonconvexity’. *The Annals of Statistics* 40 (3): 1637–64.
<https://doi.org/10.1214/12-aos1018>.

Lu, Songjian, Jiyuan Yang, Lei Yan, et al. 2025. ‘Transcriptome Size
Matters for Single-Cell RNA-seq Normalization and Bulk Deconvolution’.
*Nature Communications* 16 (1).
<https://doi.org/10.1038/s41467-025-56623-1>.

Marčenko, V A, and L A Pastur. 1967. ‘Distribution of Eigenvalues for
Some Sets of Random Matrices’. *Mathematics of the USSR-Sbornik* 1 (4):
457–83. <https://doi.org/10.1070/sm1967v001n04abeh001994>.

Maugé, Yann, and Elias Ventre. 2026. ‘CardamomOT: A Mechanistic Optimal
Transport-Based Framework for Gene Regulatory Network Inference,
Trajectory Reconstruction and Generative Modeling’. *PLOS Computational
Biology* 22 (10): e1014838.
<https://doi.org/10.1371/journal.pcbi.1014838>.

Meinshausen, Nicolai, and Peter Bühlmann. 2006. ‘High-Dimensional Graphs
and Variable Selection with the Lasso’. *The Annals of Statistics* 34
(3): 1436–62. <https://doi.org/10.1214/009053606000000281>.

Meinshausen, Nicolai, and Peter Bühlmann. 2010. ‘Stability Selection’.
*Journal of the Royal Statistical Society. Series B (Statistical
Methodology)* 72: 417–73.
<https://doi.org/10.1111/j.1467-9868.2010.00740.x>.

Melnykov, Volodymyr, Wei-Chen Chen, and Ranjan Maitra. 2012. ‘MixSim: An
R Package for Simulating Data to Study Performance of Clustering
Algorithms’. *Journal of Statistical Software* 51.
<https://doi.org/10.18637/jss.v051.i12>.

Melnykov, Volodymyr, Wei-Chen Chen, and Ranjan Maitra. 2024. *MixSim:
Simulating Data to Study Performance of Clustering Algorithms*.

Muirhead, Robb J. 1982. *Aspects of Multivariate Statistical Theory*.
Wiley.

Murphy, Kevin P. 2012. *Machine Learning: A Probabilistic Perspective*.
MIT Press.

Pearl, Judea. 1988. *Probabilistic Reasoning in Intelligent Systems:
Networks of Plausible Inference*. Morgan Kaufmann.

Peng, Jie, Pei Wang, Nengfeng Zhou, and Ji Zhu. 2009. ‘Partial
Correlation Estimation by Joint Sparse Regression Models’. *Journal of
the American Statistical Association* 104 (486): 735–46.
<https://doi.org/10.1198/jasa.2009.0126>.

Plaksienko, Anna, Magne Thoresen, and Vera Djordjilović. 2025. *Methods
for Differential Network Estimation: An Empirical Comparison*.
arXiv:2412.17922. arXiv. <https://doi.org/10.48550/arxiv.2412.17922>.

Pratapa, Aditya, Amogh P. Jalihal, Jeffrey N. Law, Aditya Bharadwaj, and
T. M. Murali. 2020. ‘Benchmarking Algorithms for Gene Regulatory Network
Inference from Single-Cell Transcriptomic Data’. *Nature Methods* 17
(2): 147–54. <https://doi.org/10.1038/s41592-019-0690-6>.

Ravikumar, Pradeep, Martin J. Wainwright, Garvesh Raskutti, and Bin Yu.
2011. ‘High-Dimensional Covariance Estimation by Minimizing ℓ1-Penalized
Log-Determinant Divergence’. *Electronic Journal of Statistics* 5
(none): 935–80. <https://doi.org/10.1214/11-ejs631>.

Rodriguez-Mier, Pablo, Martin Garrido-Rodriguez, Attila Gabor, and Julio
Saez-Rodriguez. 2025. ‘Unifying Multi-Sample Network Inference from
Prior Knowledge and Omics Data with CORNETO’. *Nature Machine
Intelligence* 7: 1168–86. <https://doi.org/10.1038/s42256-025-01069-9>.

Salakhutdinov, Ruslan, and Andriy Mnih. 2007. ‘Probabilistic Matrix
Factorization’. *Advances in Neural Information Processing Systems 20*.
<https://papers.nips.cc/paper_files/paper/2007>.

Sarkar, Abhishek, and Matthew Stephens. 2021. ‘Separating Measurement
and Expression Models Clarifies Confusion in Single-Cell RNA Sequencing
Analysis’. *Nature Genetics* 53 (6): 770–77.
<https://doi.org/10.1038/s41588-021-00873-4>.

Schäfer, Juliane, and Korbinian Strimmer. 2005. ‘A Shrinkage Approach to
Large-Scale Covariance Matrix Estimation and Implications for Functional
Genomics’. *Statistical Applications in Genetics and Molecular Biology*
4: Article32. <https://doi.org/10.2202/1544-6115.1175>.

Scutari, Marco. 2026. *Bnlearn: Bayesian Network Structure Learning,
Parameter Learning and Inference*. <https://www.bnlearn.com/>.

Self, Steven G., and Kung-Yee Liang. 1987. ‘Asymptotic Properties of
Maximum Likelihood Estimators and Likelihood Ratio Tests Under
Nonstandard Conditions’. *Journal of the American Statistical
Association* 82 (398): 605–10.
<https://doi.org/10.1080/01621459.1987.10478472>.

Song, Dongyuan, Qingyang Wang, Guanao Yan, Tianyang Liu, Tianyi Sun, and
Jingyi Jessica Li. 2024. ‘scDesign3 Generates Realistic in Silico Data
for Multimodal Single-Cell and Spatial Omics’. *Nature Biotechnology* 42
(2): 247–52. <https://doi.org/10.1038/s41587-023-01772-1>.

Stasinopoulos, D. Mikis, and Robert A. Rigby. 2007. ‘Generalized
Additive Models for Location Scale and Shape (GAMLSS) in r’. *Journal of
Statistical Software* 23 (7). <https://doi.org/10.18637/jss.v023.i07>.

Su, Chang, Jingfei Zhang, and Hongyu Zhao. 2024. ‘Estimating
Cell-Type-Specific Gene Co-Expression Networks from Bulk Gene Expression
Data with an Application to Alzheimer’s Disease’. *Journal of the
American Statistical Association* 119 (546): 811–24.
<https://doi.org/10.1080/01621459.2023.2297467>.

Sun, Tianyi, Dongyuan Song, Wei Vivian Li, and Jingyi Jessica Li. 2021.
‘scDesign2: A Transparent Simulator That Generates High-Fidelity
Single-Cell Gene Expression Count Data with Gene Correlations Captured’.
*Genome Biology* 22 (1): 163.
<https://doi.org/10.1186/s13059-021-02367-2>.

Svinin, Gleb, and Enrico Glaab. 2025. ‘Causal Network Analysis of Omics
Data Using Prior Knowledge Databases’. *Briefings in Bioinformatics* 26.
<https://doi.org/10.1093/bib/bbaf654>.

Uhler, Caroline. 2012. ‘Geometry of Maximum Likelihood Estimation in
Gaussian Graphical Models’. *The Annals of Statistics* 40 (1): 238–61.
<https://doi.org/10.1214/11-aos957>.

Vuong, Quang H. 1989. ‘Likelihood Ratio Tests for Model Selection and
Non-Nested Hypotheses’. *Econometrica* 57 (2): 307.
<https://doi.org/10.2307/1912557>.

Won, Joong-Ho, Johan Lim, Seung-Jean Kim, and Bala Rajaratnam. 2013.
‘Condition-Number-Regularized Covariance Estimation’. *Journal of the
Royal Statistical Society Series B: Statistical Methodology* 75 (3):
427–50. <https://doi.org/10.1111/j.1467-9868.2012.01049.x>.

Yuan, Huili, Ruibin Xi, Chong Chen, and Minghua Deng. 2017.
*Differential Network Analysis via the Lasso Penalized D-Trace Loss*.
arXiv:1511.09188. arXiv. <https://doi.org/10.48550/arxiv.1511.09188>.

Yuan, Ming, and Yi Lin. 2006. ‘Model Selection and Estimation in
Regression with Grouped Variables’. *Journal of the Royal Statistical
Society. Series B (Statistical Methodology)* 68: 49–67.
<https://doi.org/10.1111/j.1467-9868.2005.00532.x>.

Zhai, Wenli, Dan Zhou, Zhongshang Yuan, and Jiadong Ji. 2026. ‘PLNFGL:
Joint Estimation of Multi-Condition Gene Networks from Single-Cell
RNA-seq Data’. *Bioinformatics* 42 (7): btag485.
<https://doi.org/10.1093/bioinformatics/btag485>.

Zhang, Teng, and Hui Zou. 2014. ‘Sparse Precision Matrix Estimation via
Lasso Penalized D-trace Loss’. *Biometrika* 101 (1): 103–20.

Zimmerman, Kip D., Mark A. Espeland, and Carl D. Langefeld. 2021. ‘A
Practical Solution to Pseudoreplication Bias in Single-Cell Studies’.
*Nature Communications* 12 (1): 738.
<https://doi.org/10.1038/s41467-021-21038-1>.

Zwiernik, Piotr, Caroline Uhler, and Donald Richards. 2017. ‘Maximum
Likelihood Estimation for Linear Gaussian Covariance Models’. *Journal
of the Royal Statistical Society Series B: Statistical Methodology* 79
(4): 1269–92. <https://doi.org/10.1111/rssb.12217>.
