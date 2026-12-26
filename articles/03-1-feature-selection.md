# 3.1 Gene selection for the reference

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
>
> | Symbol | Meaning |
> |----|----|
> | **Gene screens** |  |
> | \psi_g | Negative binomial dispersion of gene g. |
> | \mathcal{D}\_g | Deviance of gene g in a count model. |
> | \delta\_{gj} | Detection rate of gene g in type j: the fraction of cells with a non-zero count. |
>
> Dispersion, deviance, and detection rate. {.table .caption-top}
>
> | Symbol | Meaning |
> |----|----|
> | **Overlap** |  |
> | \varpi\_{\ell \mid j}, \varpi\_{j\ell}, \bar{\varpi} | Probability of misclassifying a draw of type j into type \ell; pairwise overlap \varpi\_{j\ell} = \varpi\_{\ell \mid j} + \varpi\_{j \mid \ell}; and its average over pairs. |
>
> MixSim overlap between cell types. {.table .caption-top}

> **Scope**
>
> This chapter states which genes should enter a DeCovarT reference
> built from single-cell data, and why. It holds the theory: what the
> genes are for, the selection strategies of the literature, four tiers
> of selection, and the statistical tests and tail bounds behind them
> ([Gaspard-Boulinc et al.
> 2025](#ref-gaspard-boulincCelltypeDeconvolutionMethods2025); [Avila
> Cobos et al.
> 2018](#ref-avilacobosComputationalDeconvolutionTranscriptomics2018)).
> The reference considered here is a single-cell experiment on one
> specimen. Cross-cell consistency (tier ii,
> [Section 3](#sec-fs-consistency)) uses that reference alone;
> cross-platform consistency (tier iii,
> [Section 4](#sec-fs-cross-platform)) also needs a bulk sample that
> matches it. Cross-sample consistency, references from other
> technologies, dependent cells and covariance-driven selection are
> perspectives ([Section 7](#sec-perspectives)). The application to a
> real reference (filters as applied, settings, rank tables, code) is in
> the feature-selection chapter of the reproducibility book. Strategies
> compared on simulated references are in [Appendix
> S6](https://bastienchassagnol.github.io/DeCovarT/articles/S6-feature-screening-scenario.md).
> Marker-based abundance scores (enrichment modules) are out of scope
> ([Aran et al. 2017](#ref-aranXCellDigitallyPortraying2017)).

**Local symbols.** C=\sum_jC_j is the number of reference cells in one
time slot, and j(c) is the label of cell c. v\_{gj} is the g-th diagonal
entry of \boldsymbol{V}\_j. A gene panel is written
\mathcal{G}\subseteq\\1,\ldots,G\\. In the review, \mu\_{gj} is the mean
of gene g in type j on the scale of the method at hand, u\_{gj} its type
share and k a rank ([Equation 1](#eq-gini)). In the count models,
m\_{gc}=\operatorname{E}(x\_{gc}) is the mean of gene g in cell c,
V(m)=m+m^{2}/\psi_g the negative-binomial (NB) variance function,
\mathcal{D}\_g(M) the deviance of model M, \Lambda_g the
likelihood-ratio statistic, R^{2}\_{D,g} the deviance explained, r\_{gc}
the raw Pearson residual, r^{\mathrm{SP}}\_{gc} the standardised one,
\hat\phi_g the Pearson dispersion and h\_{gc} the leverage of cell c
([Section 3.1](#sec-sctransform), [Section 4.1](#sec-fs-leverage)). For
the bulk filter, \tilde\mu\_{gj} is the expected count of gene g in one
cell of type j, \hat{\tilde\mu}\_{gj} its average over the C_j reference
cells, \sigma^{2}\_{gj}=\tilde\mu\_{gj}+\tilde\mu\_{gj}^{2}/\psi_g the
per-cell NB variance, \delta^{\mathrm{R}}\_g the distance of the bulk to
the range of the reference means, D\_{gi} the plug-in discrepancy,
D^{b}\_{gi} the discrepancy after dividing the bulk by a plug-in
platform ratio \hat b_g=\tilde b_ge^{\varepsilon_g} with
v_g=\operatorname{Var}\varepsilon_g, L_g the mean transcript length, h_g
the leverage of gene g and \tau_g^{2} its residual variance, S_M the
standardised sum over a gene module M, K_D(u) the cumulant generating
function of D with argument u, and \chi_G the number of classes of a
colouring of a gene graph ([Section 4.2](#sec-fs-range-tail)).
\eta_1,\dots,\eta_4 are the parameters of the sub-exponential
properties, and \gamma,\gamma' absolute constants
([Note 1](#nte-fs-subexp), [Note 3](#nte-fs-bernstein)). B is the number
of permutations ([Section 3.2.1](#sec-fs-calibration)).

![Flowchart. UMI counts and labels feed tier one, quality control,
prior-knowledge markers and a presence gate, then tier two, cross-cell
consistency by four tests of the type effect with a false-discovery gate
and an effect-size rank, then tier three, cross-platform consistency by
Cook's distance and a bulk filter built on five tail statements with a
plug-in composition, then tier four, a generalised least-squares fit in
which the within-type covariance down-weights genes. Four dashed
perspective boxes sit below: cross-sample consistency below tier one,
linked from tier two; cross-technology references and dependent cells in
a tissue below tiers two and three, linked from tier three;
covariance-driven post hoc selection below tier four, linked from tier
three and feeding tier four.](figures/tikz/fig-fs-tiers.svg)

Figure 1: Four tiers of gene selection for a DeCovarT reference from one
specimen. Tiers (i) to (iii) remove or flag genes; tier (iv) keeps the
remaining genes and lets the fitted covariance down-weight them. Tier
(iii) needs a bulk sample matched to the reference. Dashed boxes are
perspectives: cross-sample consistency needs several specimens,
cross-technology references need a second reference, dependent cells
need a tissue neighbourhood graph, and covariance-driven selection needs
the estimated within-type covariances.

> **Warning 1: What the genes are for**
>
> The target is a set of genes that makes the reference moments
> (\boldsymbol{\mu}\_{\cdot j},\boldsymbol{\Sigma}\_{W,j}) estimable and
> informative about \boldsymbol{p}. This is not population-level
> differential expression, for two reasons.
>
> - **One specimen.** The reference is one technical scRNA-seq
>   experiment. Its cells are draws from one specimen, not biological
>   replicates, so every p-value below calibrates a *screen inside that
>   specimen*. Treating cells as replicates of a population contrast
>   inflates the false discoveries ([Zimmerman et al.
>   2021](#ref-zimmermanPracticalSolutionPseudoreplication2021); [Squair
>   et al. 2021](#ref-squairConfrontingFalseDiscoveries2021); [Crowell
>   et al. 2020](#ref-crowellMuscatDetectsSubpopulationspecific2020)).
>   Only the within-donor covariance \boldsymbol{\Sigma}\_{W,j} is
>   estimable; the between-donor part needs R\ge2 donors
>   ([2.1](https://bastienchassagnol.github.io/DeCovarT/articles/02-1-single-cell-generative-optimisation.html#sec-one-replicate)).
> - **Labels are given.** A test of the type effect is valid only if the
>   labels were fixed before the statistic is computed. Labels obtained
>   by clustering the same matrix make the test anti-conservative
>   (post-clustering inference, González-Delgado et al. 2025)
>   ([González-Delgado et al.
>   2025](#ref-gonzalezDelgadoPostclusteringInference2025)).
>
> Selection proceeds in four tiers ([Figure 1](#fig-fs-tiers)):
>
> 1.  quality control, prior-knowledge markers and a presence gate
>     ([Section 2](#sec-fs-qc));
> 2.  cross-cell consistency: tests of the type effect used as a gate,
>     then an effect-size rank ([Section 3](#sec-fs-consistency));
> 3.  cross-platform consistency between the reference and a matched
>     bulk: influence diagnostics and a bulk filter
>     ([Section 4](#sec-fs-cross-platform));
> 4.  down-weighting by the model instead of removal
>     ([Section 5](#sec-fs-weighting)).
>
> Tiers (i) to (iii) are filters; tier (iv) is part of the likelihood.
> Feature selection as a pre-modelling filter has the usual caveats
> ([Guyon and Elisseeff
> 2003](#ref-guyonIntroductionVariableFeature2003)): it is a proposal,
> to be checked by out-of-sample deconvolution error
> ([S6](https://bastienchassagnol.github.io/DeCovarT/articles/S6-feature-screening-scenario.html#sec-cv-selection)).

## 1 Review of gene-selection strategies used by deconvolution algorithms

Deconvolution methods choose genes in three ways:

- univariate one-versus-others screens
  ([Section 1.1](#sec-fs-univariate)): differential-expression and
  fold-change ranks ([Section 1.1.1](#sec-fs-de-rank)), the ANOVA F
  statistic ([Section 1.1.2](#sec-fs-anova-rank)) and specificity scores
  ([Section 1.1.3](#sec-gini-entropy));
- searches over the whole signature ([Section 1.2](#sec-fs-all-vs-all));
- no selection, with gene weights doing the work
  ([Section 5](#sec-fs-weighting)).

This section reviews them, states where they depart from the count model
used here ([Section 1.3](#sec-fs-critiques)), and compares
second-generation methods in [Table 2](#tbl-fs-review). Each method’s
likelihood is reviewed in
[5.1](https://bastienchassagnol.github.io/DeCovarT/articles/05-1-review-distribution-aware.html#sec-methods).

### 1.1 Univariate screens, one versus others

Classical signature pipelines score gene g for type j against the
remaining types, then concatenate the per-type shortlists ([Abbas et al.
2009](#ref-abbasDeconvolutionBloodMicroarray2009); [Newman et al.
2015](#ref-newmanRobustEnumerationCell2015); [Finotello et al.
2019](#ref-finotello_etal19)).

#### 1.1.1 Differential-expression and fold-change ranks

`limma`–voom, `edgeR` and `DESeq2` are the usual tools for
one-versus-rest contrasts ([Ritchie et al.
2015](#ref-ritchieLimmaPowersDifferential2015a); [Robinson et al.
2010](#ref-robinsonEdgeRBioconductorPackage2010); [Love et al.
2014](#ref-loveModeratedEstimationFold2014a)). CIBERSORT keeps genes
with adjusted p\le0.3, orders them by fold change and prunes the panel
by its condition number ([Newman et al.
2015](#ref-newmanRobustEnumerationCell2015)). Abbas et al. keep genes
whose expression in the target type exceeds that of the second- and
third-ranked types, then choose the panel with the smallest condition
number ([Abbas et al.
2009](#ref-abbasDeconvolutionBloodMicroarray2009)). On cells of one
specimen these tests treat cells as replicates
([Warning 1](#wrn-fs-estimand)); their pseudo-bulk versions need donors
([Section 7.1](#sec-fs-cross-sample)).

#### 1.1.2 ANOVA F statistic

Wang et al. rank genes by the F statistic of a type factor against an
intercept-only model ([Wang et al.
2010](#ref-wangSilicoEstimatesTissue2010)). This is one omnibus test per
gene instead of one test per type. Its count-model versions, and their
calibration, are the tests of tier (ii)
([Section 3.2](#sec-fs-omnibus)).

#### 1.1.3 Specificity scores

Long one-versus-rest lists are often compacted with the Shannon entropy
or the Gini coefficient of the type shares
u\_{gj}=\mu\_{gj}/\sum\_{\ell}\mu\_{g\ell}, as in `BioQC` ([Zhang et al.
2017](#ref-zhang_etal17)):

H_g=-\sum\_{j=1}^{J}u\_{gj}\log u\_{gj}, \qquad \mathrm{Gini}\_g =
\frac{1}{2J}\sum\_{j=1}^{J}\sum\_{\ell=1}^{J}\lvert
u\_{gj}-u\_{g\ell}\rvert =
\frac1J\sum\_{j=1}^{J}(2R\_{gj}-J-1)\\u\_{gj}, \tag{1}

with 0\log0=0; R\_{gj}=R(u\_{gj}) is the rank of u\_{gj} among the J
shares of gene g, and u\_{g(1)}\le\cdots\le u\_{g(J)} are its order
statistics, so that u\_{g(R\_{gj})}=u\_{gj} (rank-based notation of
Jaeckel and of Hettmansperger and McKean). H_g/\log J and
J\\\mathrm{Gini}\_g/(J-1) lie in \[0,1\]; low entropy and high Gini mean
that few types carry the mass. [Figure 2](#fig-gini-derivation) derives
the Gini coefficient in five steps, from the mean absolute difference of
the type means to the share form of [Equation 1](#eq-gini). The pairwise
and sorted forms agree because, the share of rank R\_{gj} is larger than
R\_{gj}-1 shares and smaller than J-R\_{gj} shares, so it enters the
double sum with the net weight 2R\_{gj}-J-1. Both scores reward
exclusive expression, which the presence gate
([Section 2.3](#sec-fs-presence)) excludes, and neither sees redundancy
between genes.

![Five rows joined by arrows on the left. Each row has a box with a step
title, a formula and one sentence, and a chart for two genes on the
right: blue for a gene with similar means in all eight types, orange for
a gene with most of its counts in type 8. Row A shows two eight-by-eight
heat maps of absolute differences between type means; the orange map is
dark only in the row and column of type 8. Mean differences are 2.625
and 19.25. Row B shows bar charts of means divided by the gene mean:
blue bars stay near 1, one orange bar reaches about 6.9. Gini values are
0.105 and 0.770. Row C plots sorted means against rank with the weights
minus 7 to 7 on the top axis; the orange curve stays near 0 then jumps
to 86 at rank 8. Row D plots each Gini value with an arrow to its
corrected value: 0.105 to 0.120, 0.770 to 0.880, and 0.875 to 1 for a
gene expressed in one type only, against a dashed line at 0.875. Row E
shows bar charts of type shares with a dashed line at one eighth and
repeats the values.](figures/fig_03_1_gini.svg)

Figure 2: Gini coefficient of one gene g across J=8 cell types, from
pairwise differences of the type means to the share form of
[Equation 1](#eq-gini). Left, boxes A to E: one formula per step; right,
the same step for two genes with integer type means, a low-Gini gene
(12,15,9,14,11,13,10,16) (blue) and a high-Gini gene (1,2,1,3,1,2,4,86)
(orange), both with mean \bar\mu_g=12.5 and every \mu\_{gj}\ge1. (A)
Heat maps of \lvert\mu\_{gj}-\mu\_{g\ell}\rvert (shade on a square-root
scale) and their mean, written \Delta_g in this figure only, in counts.
(B) Type means relative to the gene mean, with the line at 1;
\mathrm{Gini}\_g=\Delta_g/(2\bar\mu_g). (C) Order statistics
\mu\_{g(1)}\le\cdots\le\mu\_{g(J)} against the rank R\_{gj}, with the
weights 2R\_{gj}-J-1 on the top axis (dashed line: the sign change at
rank (J+1)/2); the weighted sum divided by J^2\bar\mu_g=800 gives the
same value. (D) Raw (open) and corrected (filled) coefficient, with the
maximum (J-1)/J=0.875 (dashed) reached by a gene expressed in one type
only (grey). (E) Type shares u\_{gj} with the line 1/J;
[Equation 1](#eq-gini) gives the same values. Code:
`scripts/theory_illustrations/fig_03_1_gini.R`.

For the two genes of [Figure 2](#fig-gini-derivation) the Gini
coefficients are 21/200=0.105 and 77/100=0.770, and the corrected values
J\\\mathrm{Gini}\_g/(J-1) are 3/25 and 22/25. A gene expressed in one
type only has u\_{g(J)}=1, so [Equation 1](#eq-gini) gives (J-1)/J, the
maximum.

Concatenation does not control redundancy. Two specific markers of
different types can still be nearly collinear rows of \boldsymbol{\mu}
when the types share a programme (a lineage, an activation axis), so the
union of per-type lists inflates \|\mathcal{G}\| while
\kappa_2(\boldsymbol{\mu}\_{\mathcal{G}}) stays large and NNLS or GLS
fits stay unstable ([Newman et al.
2015](#ref-newmanRobustEnumerationCell2015); [Avila Cobos et al.
2018](#ref-avilacobosComputationalDeconvolutionTranscriptomics2018)). A
criterion on the whole signature is then needed.

### 1.2 Searches over the whole signature

- **Condition number.** CIBERSORT and DWLS keep the candidate signature
  with the smallest \kappa_2(\boldsymbol{\mu}\_{\mathcal{G}}) ([Newman
  et al. 2015](#ref-newmanRobustEnumerationCell2015); [Tsoucas et al.
  2019, 7](#ref-tsoucasAccurateEstimationCelltype2019); [Gong and
  Szustakowski 2013](#ref-gongDeconRNASeqStatisticalFramework2013)).
- **Multi-objective genetic search.** `AutoGeneS` searches gene subsets
  with a genetic algorithm that minimises the correlation between type
  centroids and maximises their distance ([Aliee and Theis
  2021](#ref-alieeAutoGeneSAutomaticGene2021)); MOGAMUN applies the same
  kind of search to network modules ([Novoa-del-Toro et al.
  2021](#ref-novoa-del-toroMultiobjectiveGeneticAlgorithm2021)). The
  loss is defined on the full J-column signature, not on one-versus-rest
  lists.

Both criteria see the means only. Criteria that also use the within-type
covariance need \widehat{\boldsymbol{\Sigma}}\_{W,j}, so they come after
tier (ii) ([Section 7.4](#sec-fs-multivariate)).

#### 1.2.1 Spillover, compensation and overlapping types (cellGeometry)

`cellGeometry` treats the signature as a set of vectors ([Lau et al.
2026](#ref-lauCellGeometryUltrafastSinglecell2026)). Each gene is scaled
to unit length across cell types, \mathbf H=\boldsymbol\Phi\mathbf G
with \Phi\_{gg}=1/\lVert\mathbf G\_{g\cdot}\rVert, and the markers of a
type are the genes whose vector is closest in angle to that type’s axis
(p. 5). The bulk, scaled the same way, is projected on the type vectors,
\mathbf A=\boldsymbol Y_e^{\top}\mathbf H\boldsymbol\Omega with
\boldsymbol\Omega=\operatorname{diag}(1/\lVert\mathbf H\_{\cdot
j}\rVert^2). Because the type vectors are not orthogonal, part of one
type’s signal spills over into another. The paper borrows the
compensation of flow cytometry: with the spillover matrix \mathbf
S=\mathbf H^{\top}\mathbf H\boldsymbol\Omega, of unit diagonal, the
apparent amounts satisfy \mathbf A=\mathbf T\mathbf S and the
compensated amounts are \mathbf T=\mathbf A\mathbf S^{-1} (pp. 22–24).

Two readings make the link with the criteria above exact.

- **Compensation is weighted least squares.** \mathbf A\mathbf S^{-1}
  equals the least-squares coefficients of the bulk on the signature
  with gene weights 1/\lVert\mathbf G\_{g\cdot}\rVert^2 (ledger V56a),
  as the paper notes when it derives its standard errors from ordinary
  and weighted least squares (p. 10). The non-negative variant used in
  practice adjusts the compensation per type to avoid negative amounts,
  a regularisation the authors relate to ridge regression (p. 6).
- **Spillover is a cosine matrix.** \mathbf S has the eigenvalues of the
  cosine matrix of the scaled type vectors
  \boldsymbol\Omega^{1/2}\mathbf H^{\top}\mathbf
  H\boldsymbol\Omega^{1/2}, and equals \mathbf I only when they are
  orthogonal (ledger V56b). Choosing genes that “minimise the spillover
  matrix and reduce the compensation burden” (p. 23) therefore pushes
  the cosine matrix towards the identity and the column-normalised,
  sphere-scaled signature towards a small condition number: the
  criterion of CIBERSORT and DWLS, after a gene-wise rescaling.

**Overlapping types.** The paper measures how close two subclasses are
by the cosine similarity of their signatures and finds that the error of
a subclass grows as its largest similarity to another approaches 1
(pseudo-R^2=0.64 between RMSE and one minus the largest similarity,
Tabula Sapiens, p. 8). Its remedy is removal: “cell types that overlap
too closely with another can be removed from the signature matrix”
(p. 8); its “merging” refers to joining signatures from two single-cell
datasets (pp. 11–12). Merging two near-collinear subtypes into their
parent type keeps their cells in the bulk and changes the estimand to
the sum of their fractions (our proposal). The cosine sees the means
only. Two subtypes with collinear means and different within-type
covariances remain identifiable under DeCovarT ([population
identifiability](https://bastienchassagnol.github.io/DeCovarT/articles/01-2-population-inference.html#sec-identifiability)),
so whether to merge should also weigh the covariance information that
separates them ([covariance
share](https://bastienchassagnol.github.io/DeCovarT/articles/04-3-covariance-structures.html#sec-cs-fcov)).

### 1.3 Critiques of current marker rules

The reviewed marker rules ([Table 2](#tbl-fs-review)) depart from the
count model of tier (ii) in five ways.

- **Hurdle models on droplet counts.** DWLS defines markers with the
  `MAST` hurdle model ([Tsoucas et al. 2019,
  7](#ref-tsoucasAccurateEstimationCelltype2019)). Droplet UMI counts
  show no zero inflation beyond what the NB predicts ([Svensson
  2020](#ref-svenssonDropletScRNAseqNot2020)), and current data do not
  support zero-inflated *measurement* models ([Sarkar and Stephens 2021,
  5](#ref-sarkarSeparatingMeasurementExpression2021)). The hurdle splits
  one count into a detection and a magnitude test ([Finak et al.
  2015](#ref-finakMASTFlexibleStatistical2015)) where one NB test of
  [Equation 9](#eq-fs-nb-main) suffices.
- **Gaussian t-tests on counts.** ReDeconv uses a two-sample t-test
  between cells ([Lu et al. 2025,
  14](#ref-luTranscriptomeSizeMatters2025)); deMixSC uses a paired
  t-test of bulk against matched pseudo-bulk ([Guo et al. 2023,
  12](#ref-guoDeMixSCDeconvolutionFramework2023)).
- **Cells as independent replicates.** Every test above that runs on
  cells (DWLS, ReDeconv, BayesPrism’s marker option) treats them as
  replicates of a population contrast ([Warning 1](#wrn-fs-estimand)).
  Pseudo-bulk `DESeq2`, `edgeR` or `limma`–voom avoid this only with
  biological replicates at the level of the contrast
  ([Section 7.1](#sec-fs-cross-sample)).
- **No multiplicity control.** ReDeconv keeps genes with p\<0.05 in each
  comparison against every other type, with no FDR correction ([Lu et
  al. 2025, 14](#ref-luTranscriptomeSizeMatters2025)).
- **Graph-based screens before the graph is estimated.**
  Differential-network screens (`INDEED`, D-trace) and Markov-boundary
  growth of marker seeds need fitted graphs; here they are post hoc
  ([Section 7.4.6](#sec-markov-seeds)).

An exclusive marker is also fragile across platforms. It is sensitive to
the capture efficiency of each technology, to depth and non-detections,
to ambient RNA, to doublets and to annotation errors. A single-cell zero
does not imply that the transcript is absent. Without a gene-wise
calibration factor, a very specific and weakly variable marker weighs
heavily in the estimate, and a measurement bias on that gene passes
directly into the composition. DeMixSC ([Guo et al.
2023](#ref-guoDeMixSCDeconvolutionFramework2023)) and Bisque ([Jew et
al. 2020](#ref-jewAccurateEstimationCell2020)) document this transfer
problem; MuSiC favours genes that are stable across cells and across
individuals ([Wang et al. 2019](#ref-wangBulkTissueCell2019)). The
selection therefore compromises between five properties
([Table 1](#tbl-fs-gene-properties)).

| Property | Aim |
|----|----|
| Discrimination | Distinguish the cell types |
| Within-type stability | Do not depend on a few atypical cells |
| Transferability | Resist differences between platforms |
| Numerical stability | Estimate the moments without degeneracy |
| Complementarity | Add useful information in combination with the other genes |

Table 1: Properties sought for a gene of the panel.

### 1.4 Comparison of second-generation methods

[Table 2](#tbl-fs-review) summarises, method by method, the facts found
in the papers, with the columns in the order of the tiers. Page numbers
refer to the PDF pages of the local extractions (“supp.” marks a
supplement). A dash means that the item was not found in the extracted
text; it does not mean that the method has no such step. The same facts
are in Appendix C of the CardamomOT comparison note.

| Method | Cell QC (i) | Gene filter (i) | Marker rule (ii) | Cross-platform (iii) | Weighting (iv) |
|----|----|----|----|----|----|
| RNA-Sieve ([Erdmann-Pham et al. 2021](#ref-erdmann-phamLikelihoodbasedDeconvolutionBulk2021)) | optional: library size or pairwise distance ≥ 3 MAD from the type median (supp. p. 3) | non-zero in ≥ 20 % of the cells of ≥ 1 type (supp. p. 3) | none | range bound and MAD outliers on four statistics (Eqs 12–13, p. 11) | Gaussian composite likelihood from the CLT (Eq. 10, p. 10) |
| DECALS ([Cai et al. 2024](#ref-caiStatisticalInferenceCelltype2024)) | — | CIBERSORTx S-mode candidate genes (p. 13) | ∩ markers of Mathys et al. ([2019](#ref-mathysSinglecellTranscriptomicAnalysis2019)) (Fisher’s exact test, FDR): 159 genes (p. 13; supp. pp. 18–19) | S-mode batch correction (p. 13) | constrained OLS; GLS biased in practice (pp. 6, 9) |
| MEAD ([Xie et al. 2026](#ref-xieStatisticalInferenceCell2026)) | — | — | none; removing genes gains nothing unless noise differs (p. 17) | gene-wise ratios with mean 1 (pp. 5, 8) | WLS from the reference variance (pp. 17–18); sandwich (p. 13) |
| ReDeconv ([Lu et al. 2025](#ref-luTranscriptomeSizeMatters2025)) | — | — | t-test p\<0.05 against every other type, no FDR; fold change ≥ 2; smallest SD/mean, about 100 per type (p. 14) | length normalisation of the bulk only (p. 2) | Gaussian, composition-dependent variance (Eq. 5, p. 14) |
| MuSiC ([Wang et al. 2019](#ref-wangBulkTissueCell2019)) | — | all shared genes (p. 7) | none; small within-cluster variance in the tree-guided stage (pp. 3, 8) | optional gene- and subject-specific intercept (p. 7) | W-NNLS, weights from cross-subject variance (Eq. 10, p. 7) |
| deMixSC ([Guo et al. 2023](#ref-guoDeMixSCDeconvolutionFramework2023)) | \< 500 UMI, \< 200 genes, \> 50 % mitochondrial (p. 11) | detected in \< 5 % of cells removed (p. 11) | none | paired t-test bulk vs pseudo-bulk, BH; 5,000 genes down-weighted by a factor of 1,000 (p. 12) | W-NNLS, iterated weights (p. 12) |
| BayesPrism ([Chu et al. 2022](#ref-chuCellTypeGeneExpression2022)) | types with \< 20 cells excluded in one benchmark (supp. p. 15) | ribosomal, mitochondrial, X and Y genes (supp. pp. 14, 19) | optional scran markers, t-tests, up-regulated only (supp. pp. 14–15) | bulk-specific profiles; log-normal fold-change prior (supp. pp. 5–6) | Bayesian multinomial (supp. pp. 3–6) |
| DWLS ([Tsoucas et al. 2019](#ref-tsoucasAccurateEstimationCelltype2019)) | — | — | `MAST` hurdle, FDR \< 0.01, \log_2FC \> 0.5; 50–200 per type; smallest \kappa (p. 7) | none | dampened WLS (pp. 2, 7) |
| SCDC ([Dong et al. 2021](#ref-dongSCDCBulkGene2021)) | cells with a questionable type or low quality removed (p. 9) | genes with zero counts in every sample (p. 9) | none | ENSEMBLE over references (p. 3) | W-NNLS, maximal-variance weights clipped at the 15th/85th percentiles (p. 10) |
| RCTD ([Cable et al. 2022](#ref-cableRobustDecompositionCell2022a)) | spots ≥ 100 UMI (p. 9) | mean above 0.0625 counts per 500 (p. 7) | log-fold change ≥ 0.5 against the other types, no test (p. 7) | gene-wise platform random effect (pp. 3, 6) | Poisson–lognormal GLMM (p. 6) |
| cellGeometry ([Lau et al. 2026](#ref-lauCellGeometryUltrafastSinglecell2026)) | — | low-expression filter on the reference means (p. 5) | smallest angle between the sphere-scaled gene vector and the axis of its type (p. 5) | genes with extreme Studentised residuals removed over several passes (pp. 11, 30–31) | equal gene weights after sphere scaling; spillover compensation (pp. 6, 22–24) |
| CardamomOT 2.0.0 ([Maugé and Ventre 2026](#ref-maugeCardamomOTMechanisticOptimal2026)) | paper: —; code: per-cell depth factor, no cell removed | paper: gene sets of earlier studies (p. 32); code: no mitochondrial, ribosomal or non-coding genes | code: W_1 and entropy terminals, round robin of per-type Wilcoxon tests, NB separability, Steiner closure | not applicable (no bulk) | NB-mixture likelihood, \ell_1 towards a prior network (Eq. 10, p. 9) |

Table 2: Gene selection in second-generation deconvolution methods, by
tier. CardamomOT is a network-inference method, included for its gene
selection; its code facts are from release 2.0.0
(<https://github.com/eliasventre/CardamomOT>).

DeCovarT builds on these methods in three ways.

- **Covariance in the criterion.** Only DeCovarT puts gene–gene
  covariance into the criterion that estimates \boldsymbol{p}; DECALS
  and MEAD use it only for the variance of their estimators. The other
  methods treat genes as independent, the setting in which a univariate
  screen is also the objective
  ([Section 7.4.1](#sec-fs-screen-objective)). DeCovarT keeps the
  univariate screen as a gate (tier ii) and leaves the weighting to the
  covariance (tier iv).
- **One count test per gene.** The tests that select genes run on cells,
  mostly with Gaussian or hurdle models, and only DWLS (markers) and
  deMixSC (platform discrepancy) report a multiplicity correction.
  DeCovarT uses one test of the type effect per gene, chosen among four
  with known assumptions, and a Benjamini–Hochberg gate
  ([Section 3.2](#sec-fs-omnibus)).
- **No exclusive markers.** MuSiC and MEAD argue against marker
  pre-selection when the genes are weighted, and MEAD shows that
  exclusive markers break identifiability under gene-wise platform
  ratios ([Section 4](#sec-fs-cross-platform)); DWLS and DECALS still
  build marker-only signatures. DeCovarT removes exclusive markers with
  the presence gate and weights the remaining genes. An exclusive marker
  is a gene expressed in one cell type and absent from all the others.
  Enriched genes and differentially expressed genes stay eligible: the
  gate removes only the zero and single-cell patterns of
  [Equation 2](#eq-fs-presence).

## 2 Tier (i): quality control and prior knowledge

QC removes cells and genes that lie outside the support of any
expression model. The thresholds below are examples from the reviewed
methods ([Table 2](#tbl-fs-review)), not defaults of DeCovarT.

- **Cells.** Library size more than 3 median absolute deviations (MAD)
  from the median of its type, and cells more than 3 MAD from the median
  pairwise distance within their type (RNA-Sieve, optional; Erdmann-Pham
  et al.
  ([2021](#ref-erdmann-phamLikelihoodbasedDeconvolutionBulk2021)),
  supplement p. 3). Fewer than 500 UMIs, fewer than 200 detected genes,
  or more than 50 % mitochondrial UMIs (deMixSC; Guo et al.
  ([2023](#ref-guoDeMixSCDeconvolutionFramework2023)), p. 11).
- **Genes.** Ribosomal, mitochondrial and sex-chromosome genes, which
  reflect cell survival and donor sex rather than type (BayesPrism; Chu
  et al. ([2022](#ref-chuCellTypeGeneExpression2022)), supplement
  pp. 14, 19). Genes detected in fewer than 20 % of the cells of every
  type (RNA-Sieve, supplement p. 3). Genes detected in fewer cells than
  the smallest cluster of interest, for example 20 ([Luecken and Theis
  2019](#ref-lueckenCurrentBestPractices2019)); the threshold should
  scale with the number of cells and the downstream analysis. A
  data-driven rule,
  [`edgeR::filterByExpr()`](https://rdrr.io/pkg/edgeR/man/filterByExpr.html),
  sets the threshold from the smallest group size ([Chen et al.
  2016](#ref-chenReadsGenesPathways2016)). A filter is safe for a later
  test only if it is independent of the test statistic under the null
  ([Bourgon et al.
  2010](#ref-bourgonIndependentFilteringIncreases2010)); a filter
  computed on all cells without labels meets this condition, a filter
  computed per type does not. DeCovarT does not remove sex-chromosome,
  ribosomal or cell-cycle genes on principle. In a developmental system,
  proliferation, metabolism and the cell cycle are part of the cell
  state, and the normalisation of Fang and Pachter
  ([2025](#ref-fangExtrinsicBiologicalStochasticity2025)) can erase
  extrinsic biological variability together with technical noise.
  Modelling that variability instead of removing it is discussed in
  [5.3](https://bastienchassagnol.github.io/DeCovarT/articles/05-3-extensions-roadmap.html#sec-archetypes).

### 2.1 Multi-mapping (fractional) counts

Salmon/Alevin and alevin-fry resolve a UMI compatible with several genes
by expectation-maximisation, so part of the counts are fractions (1/2,
1/3, …). Discarding multi-mapping reads instead biases the counts of the
genes that share sequence with others, most strongly multi-copy loci
([Srivastava et al.
2019](#ref-srivastavaAlevinEfficientlyEstimates2019)). The genes are
therefore kept, with their fractional counts.

- **Models that accept fractions** take the counts as they are.
  `glmGamPoi` fits non-integer counts, and DESeq2 skips its integer
  check when it uses that fitter (`skipIntegerMode`) ([Love et al.
  2014](#ref-loveModeratedEstimationFold2014a)). edgeR 4 replaces the
  binomial coefficients of the negative-binomial likelihood by gamma
  functions, “to handle fractional data without the need for rounding”
  ([Y. Chen et al. 2025](#ref-chenEdgerV4Powerful2025)). `sctransform`
  ([Hafemeister and Satija
  2019](#ref-hafemeisterNormalizationVarianceStabilization2019)) runs on
  non-integer counts, more slowly (author’s reply in [sctransform issue
  \#28](https://github.com/satijalab/sctransform/issues/28)).
- **Methods that need integers** get the counts rounded to the nearest
  integer, as `DESeq2::DESeqDataSetFromTximport()` does for `tximport`
  estimates, which are “possibly fractional” ([Soneson et al.
  2016](#ref-sonesonDifferentialAnalysesRna2016)). No reference
  recommends rounding up.

Splitting one UMI over several genes creates artificial correlations
between those genes. This matters for DeCovarT, which estimates the
within-type covariance from the same counts.

### 2.2 Prior-knowledge markers

A short curated list of markers (lineage or signalling genes named by
the biology of the tissue) enters as hard prior knowledge. These genes
are kept whatever their rank in tier (ii), provided they pass the
presence gate, and they are reported as a separate group. Two rules keep
the list honest. It is fixed before the data-driven ranks are seen. It
is never used to score the data-driven panel, since a panel judged by
its overlap with the markers that were forced into it is judged by
construction. The overlap between the curated list and the genes that
the data-driven tiers keep can be reported as a description, for example
with a hypergeometric tail, as the reproducibility book does.

### 2.3 Presence gate in every type

> **Necessary, not sufficient**
>
> With n\_{gj} the number of cells of type j in which gene g is
> non-zero, a gene enters tier (ii) only if
>
> \sum\_{j}n\_{gj}\ge N\_{\min}, \qquad \min\_{j}n\_{gj}\ge n\_{\min}
> \quad\text{and}\quad \min\_{j}v\_{gj}\>0, \tag{2}
>
> with N\_{\min} the size of the smallest type of interest (for example
> 20, the rule of Luecken and Theis
> ([2019](#ref-lueckenCurrentBestPractices2019)), computed without
> labels) and n\_{\min}=2, both fixed before the ranks are seen. The
> first condition is the usual single-cell gene filter. The two per-type
> conditions are necessary conditions for a non-singular within-type
> covariance and for an identifiable \boldsymbol{p}; they are not
> sufficient. They use the labels, so they are not independent of a
> later test of the type effect ([Section 2](#sec-fs-qc)). Two cases
> show what the gate excludes.
>
> - **Zero in every cell of type j.** Then v\_{gj}=0 and the whole row
>   and column g of \boldsymbol{V}\_j are zero: \boldsymbol{V}\_j is
>   singular (\det\boldsymbol{V}\_j=0), the correlation
>   v\_{gh}/\sqrt{v\_{gg}v\_{hh}} is 0/0 and so undefined, and the
>   fitted type-j Gaussian is degenerate, a point mass in coordinate g.
>   This statement concerns the Gaussian fitted to the single-cell
>   reference; the consequence for the bulk likelihood is derived in
>   1.  
> - **Detected in a single cell c.** With count a in that cell, the
>   centred counts of g are a(\boldsymbol{e}\_c-\mathbf{1}/C_j), and its
>   correlation with any gene h is r\_{gh}=\tilde
>   h_c/(\sqrt{1-1/C_j}\\\lVert\tilde{\boldsymbol h}\rVert),
>   \tilde{\boldsymbol h} the centred counts of h: one cell sets it. Two
>   genes detected only in cell c have r=1 whatever their counts, a
>   perfect and degenerate correlation, and \boldsymbol{V}\_j is again
>   singular.
>
> With n\_{\min}=2 the gate keeps only genes with at least two non-zero
> cells in every type, which excludes both cases. It does not make
> \boldsymbol{V}\_j invertible: \operatorname{rank}\boldsymbol{V}\_j\le
> \min(C_j-1,G), so \boldsymbol{V}\_j is singular whenever G\ge C_j or
> genes satisfy an exact linear relation, and shrinkage is still needed
> ([3.2](https://bastienchassagnol.github.io/DeCovarT/articles/03-2-covariance-network-estimation.md)).
> The Schäfer–Strimmer shrinkage covariance estimator ([Schäfer and
> Strimmer 2005](#ref-sch%C3%A4ferShrinkageApproachLargescale2005))
> shrinks the correlations and keeps the empirical variances, so
> shrinkage cannot repair a zero variance. Nor does the gate make
> \boldsymbol{p} identifiable, which requires a non-singular Fisher
> information for \boldsymbol{p}
> ([1.2](https://bastienchassagnol.github.io/DeCovarT/articles/01-2-population-inference.html#sec-identifiability)).
> The gate also removes exclusive markers, whose effect under gene-wise
> platform ratios is in [Section 4](#sec-fs-cross-platform).

#### 2.3.1 Cost of the second condition for rare cell types

Take independent genes (diagonal within-type covariance) and two cell
types A and B. In the Gaussian single-cell model
([2.2](https://bastienchassagnol.github.io/DeCovarT/articles/02-2-single-cell-inference.html#eq-sc-model)),
gene g gives the Fisher information on p_A

I_g(p_A)=\frac{c^{2}\\(\mu\_{gA}-\mu\_{gB})^{2}}{\phi\\v_g(p_A)}
+\frac12\left(\frac{\sigma^{2}\_{gA}-\sigma^{2}\_{gB}}{v_g(p_A)}\right)^{2},
\qquad v_g(p_A)=p_A\sigma^{2}\_{gA}+(1-p_A)\sigma^{2}\_{gB}. \tag{3}

For an exclusive marker of A (\mu\_{gB}=\sigma^{2}\_{gB}=0),
v_g=p_A\sigma^{2}\_{gA}. The first term then grows as 1/p_A and the
second as 1/p_A^{2}. Exclusive markers are thus the most informative
genes for rare cell types, and the second condition of
[Equation 2](#eq-fs-presence) removes them, so the panel leans towards
abundant cell types. Near a face of the simplex the information diverges
as 1/p_A and 1/p_A^{2}, so Newton and L-BFGS-B steps become unstable.
The matrix \boldsymbol{S}\_W(\boldsymbol{p}) stays positive definite
inside the simplex and becomes singular at p_A=0. Gate 2 remains the
method: it protects the within-type covariance and the identifiability
argument above. The cost is a loss of information on rare cell types,
not a flaw of the estimator. Many exclusions also reflect detection
power rather than biological absence, because a gene missing from the
smallest cell type is lost by the gate.

Exclusive markers raise no identifiability problem in DeCovarT, which
has one scale factor c_i per bulk sample. When every type has at least
one exclusive marker, the reference mean matrix \tilde{\boldsymbol{\mu}}
is block diagonal, with one block per type, and has rank J. A single c_i
per sample cannot absorb a type-specific factor. An exclusive marker of
type j carries information on p\_{ji} of order n_i/p\_{ji}
([Equation 16](#eq-fs-single-marker)), so it is among the most
informative genes of the panel. The case changes once the model has a
free platform ratio per gene ([Section 4](#sec-fs-cross-platform)). A
variant that applies the gate only at the post hoc stage is listed in
[Section 7.4](#sec-fs-multivariate).

#### 2.3.2 A cell type absent from the bulk

A likelihood that tends to -\infty at the boundary of the simplex is
unbounded below. It acts as a barrier, and the maximum stays inside the
simplex. The harmful degeneracy is the opposite one, a supremum equal to
+\infty. Take the profile log-likelihood of the [single-cell
model](https://bastienchassagnol.github.io/DeCovarT/articles/02-2-single-cell-inference.html#eq-sc-profile-recap)
with the scale \phi concentrated out,

\ell(\boldsymbol{p})=-\frac{G}{2}\log\hat\phi(\boldsymbol{p})-\frac12\log\det\boldsymbol{S}\_W(\boldsymbol{p}),
\qquad
\hat\phi(\boldsymbol{p})=\frac{1}{G}\\\boldsymbol{r}^{\top}\boldsymbol{S}\_W(\boldsymbol{p})^{-1}\boldsymbol{r},
\tag{4}

with
\boldsymbol{r}=\boldsymbol{y}-c\tilde{\boldsymbol{\mu}}\boldsymbol{p},
and an exclusive marker g of A whose modelled variance
\varepsilon=p_A\sigma^{2}\_{gA} tends to 0.

- If the bulk expresses the marker (y_g\>0),
  r_g^{2}/\varepsilon\to\infty, so \hat\phi\sim y_g^{2}/(G\varepsilon)
  and \ell\approx-\tfrac{G-1}{2}\lvert\log\varepsilon\rvert\to-\infty.
  The boundary is a barrier that repels p_A.
- If the bulk is exactly 0 on the marker, the residual vanishes with p_A
  and -\tfrac12\log\varepsilon\to+\infty. The likelihood is then
  unbounded above and no maximum-likelihood estimate exists.

The likelihood is therefore unbounded, in the harmful direction, only
when the bulk is exactly 0 on an exclusive marker. The presence gate
removes these genes, so the case stays hypothetical here. The scope is
the bulk likelihood; the degenerate Gaussian of the reference is the
statement of [Section 2.3](#sec-fs-presence).

#### 2.3.3 Genes never detected: a Gamma–Poisson reading

A single-cell zero is not proof that the transcript is absent. Capture
efficiency, ambient RNA, doublets and annotation errors all separate the
observed count from the true expression. One way to keep a gene that is
never detected in a cell type models the uncertainty of the zeros. Give
the expression rate r a \mathrm{Gamma}(\alpha,\beta) prior and let the
counts follow a Poisson law. After zero counts over a total exposure L
(the summed library sizes of the cell type), the posterior mean is

\mathbb{E}(r\mid X=0)=\frac{\alpha}{\beta+L}. \tag{5}

This mean is not zero and decreases as L grows: the more we sequence
without seeing the gene, the lower its true expression probably is. A
flat 1/L prior and a Jeffreys 1/(2L) prior are special cases (ledger
V47f). The within-type variance would still need a prior.

Three sources of variability should stay separate: biological
variability between cells, uncertainty on the expression parameters and
measurement noise. A hierarchical Bayesian model, with priors on the
means, the dispersions and the capture efficiencies, fits this aim. A
variance floor or a penalised likelihood remain frequentist options. We
reject pseudocounts, which carry no probabilistic justification.

The Gamma prior gives a variance floor with a probabilistic reading. For
a gene with zero counts in type j, we would set the mean and the
variance of that type equal to \mathbb{E}(r\mid X=0), as for a Poisson
law, that is 1/L for a flat prior and 1/(2L) for a Jeffreys prior. A
rigorous justification moves from frequentist to Bayesian inference. A
frequentist reading remains: the penalty of the lasso or the ridge is a
prior whose mode is the penalised estimate, so the floor reads as a
regularisation of the within-type covariance. We would compare fits with
and without exclusive markers, with the floor added so that the problem
stays well defined. This extension is a perspective, not implemented,
and not part of DeCovarT.

## 3 Tier (ii): cross-cell consistency

MuSiC introduced “marker gene consistency” with two parts ([Wang et al.
2019, 2](#ref-wangBulkTissueCell2019)). Cross-cell consistency asks
whether a gene is stable across the cells of one type, so that biased
cell capture does not drive its selection; cross-cell consistent genes
have a low within-cluster variance ([Wang et al. 2019,
3](#ref-wangBulkTissueCell2019)). Cross-sample consistency asks whether
a gene’s type mean is stable across specimens (MuSiC’s cross-subject
consistency), and needs at least two of them. With a reference from one
specimen only cross-cell consistency can be assessed from the reference
alone; cross-sample consistency is a perspective
([Section 7.1](#sec-fs-cross-sample)), and consistency with a matched
bulk is tier (iii) ([Section 4](#sec-fs-cross-platform)). The natural
statistic for cross-cell consistency splits a gene’s variation into
between-type and within-type parts.

### 3.1 Count null model and Pearson residuals

The technical null fits each gene with library size as the only
covariate,

M\_{0}:\\ \log m\_{gc}=\beta\_{0g}+\log s\_{c}, \qquad
x\_{gc}\sim\mathrm{NB}(m\_{gc},\psi\_{g}), \qquad
\operatorname{Var}(x\_{gc})=V(m\_{gc})=m\_{gc}+\frac{m\_{gc}^{2}}{\psi_g}.
\tag{6}

M_0 is fitted gene by gene with our own NB GLM, with \psi_g estimated
per gene by maximum likelihood (for example with `glmGamPoi`
([Ahlmann-Eltze and Huber 2020](#ref-glmGamPoi2020)) or
[`MASS::glm.nb()`](https://rdrr.io/pkg/MASS/man/glm.nb.html)), and its
residuals are not clipped[^1]

The raw Pearson residual is

r\_{gc}=\frac{x\_{gc}-\hat m\_{gc}}{\sqrt{V(\hat m\_{gc})}}, \qquad
r^{\mathrm{SP}}\_{gc}=\frac{r\_{gc}}{\sqrt{\hat\phi_g\\(1-h\_{gc})}},
\tag{7}

and r^{\mathrm{SP}}\_{gc} is the standardised Pearson residual ([Agresti
2015](#ref-agrestiFoundationsLinearGeneralized2015)). \hat\phi_g is the
Pearson dispersion (the sum of squared r\_{gc} divided by the residual
degrees of freedom), and h\_{gc} the leverage of cell c in the weighted
hat matrix of the final IRLS step. The factor 1-h\_{gc} corrects for a
fitted value that a high-leverage cell partly sets itself. `SCTransform`
residuals are raw residuals: they carry neither \hat\phi_g nor
1-h\_{gc}, and they are clipped. Standardised does not mean Gaussian: at
low means Pearson residuals stay discrete and skewed, and randomised
quantile residuals (Dunn & Smyth 1996) ([Dunn and Smyth
1996](#ref-dunnRandomizedQuantileResiduals1996)) are the residuals to
compare with a normal reference.

The raw residuals of M_0 split as

\mathrm{SS}\_{\mathrm{B},g} = \sum\_{j=1}^{J}C\_{j}\bigl(\bar
r\_{gj}-\bar r\_{g}\bigr)^{2}, \qquad \mathrm{SS}\_{\mathrm{W},g} =
\sum\_{j=1}^{J}\sum\_{c:j(c)=j}\bigl(r\_{gc}-\bar r\_{gj}\bigr)^{2},
\tag{8}

with \bar r\_{gj} the mean residual in type j and \bar r\_{g} the
overall mean (\approx0). A lineage marker has a large between-type and a
small within-type part; a stress-response gene can have a large total
residual variance and still a small between-type part. The sums weight
every cell equally, so the abundant types dominate them; tests that
allow a different variance per type are in
[Section 3.2.1](#sec-fs-calibration). [Figure 3](#fig-sc-transform)
shows the steps of the null model on simulated counts.

![Four scatter panels joined by arrows and labelled with formulas. Panel
a: gene variance against gene mean on log scales, points above the
Poisson line and close to the negative-binomial curve. Panel b: counts
of one gene against the size factor for two cell types, with the fitted
mean rising in proportion to the size factor. Panel c: per-gene
dispersion estimates against the mean, scattered around an increasing
smooth curve. Panel d: Pearson residuals of the same gene against the
size factor, centred on zero with no depth trend, the two cell types at
different levels.](figures/fig_03_1_sctransform.svg)

Figure 3: Count null model M_0 on simulated counts (2,000 genes, 2,000
cells of two types, seed 20261101), drawn with the `SCTransform` (v2)
workflow. (a) Gene variance against gene mean: NB variance with the
smoothed dispersion (solid) and the Poisson line (dashed). (b) Counts of
one marker gene against the size factor, with the fitted mean of M_0
(library size as offset, no cell type). (c) Per-gene dispersion
estimates against the gene mean, which M_0 uses here, and their smooth
across genes, the empirical-Bayes regularisation that `SCTransform` uses
instead. (d) Raw Pearson residuals of the same gene: no trend with
depth, the type difference kept. Code:
`scripts/theory_illustrations/fig_03_1_sctransform.R`.

### 3.2 Four tests of the type effect

Add the type main effect to [Equation 6](#eq-fs-nb-null):

M\_{1}:\\ \log m\_{gc}=\beta\_{0g}+\beta\_{g,j(c)}+\log s\_{c}, \qquad
\beta\_{g1}=0, \qquad H\_{0g}:\beta\_{g2}=\cdots=\beta\_{gJ}=0 . \tag{9}

The joint null has J-1 degrees of freedom ([Agresti
2015](#ref-agrestiFoundationsLinearGeneralized2015)). One omnibus test
per gene replaces \binom{J}{2} pairwise or J one-versus-rest tests, and
a single Benjamini–Hochberg correction across genes follows. Four tests
of H\_{0g} are compared ([Table 3](#tbl-fs-tests)). The presence gate
removes the all-zero types near which the Wald test fails (Hauck–Donner
effect; Yee ([2022](#ref-yeeHauckDonnerEffectWald2022))), so the Wald
test is not used.

- **Likelihood ratio (analysis of deviance).**
  \Lambda_g=\mathcal{D}\_g(M_0)-\mathcal{D}\_g(M_1), with both models
  fitted at the \hat\psi_g of M_1, referred to \chi^2\_{J-1}. It needs
  one M_1 fit per gene, a one-way GLM with J coefficients.
- **One-way ANOVA F on variance-stabilised counts.** The shifted
  logarithm \log(x\_{gc}/s_c+y_0), with y_0=\psi_0/4 for a typical
  dispersion \psi_0, stabilises the NB variance and performs as well as
  more elaborate transformations in a published benchmark (Ahlmann-Eltze
  & Huber 2023) ([Ahlmann-Eltze and Huber
  2023](#ref-ahlmanneltzeComparisonTransformationsSingle2023)). The F
  statistic of the type factor on these values is referred to
  F\_{J-1,C-J} ([Wang et al. 2010](#ref-wangSilicoEstimatesTissue2010)).
  When the variance on the transformed scale still differs between
  types, Welch’s heteroscedastic one-way test (Welch 1951) ([WELCH
  1951](#ref-welchComparisonSeveralMean1951)) is the fallback.
- **Quasi-likelihood F.** Defined below ([Equation 10](#eq-fs-qlf)).
- **Permutation calibration.** Welch’s statistic on the residuals of
  M_0, referred to a permutation distribution
  ([Section 3.2.1](#sec-fs-calibration)).

**Quasi-likelihood F.** Dividing \Lambda_g/(J-1) by the Pearson
dispersion of M_1 gives

F\_{g} = \frac{\Lambda_g/(J-1)}{\hat\phi_g}, \qquad
\hat\phi_g=\frac{1}{C-J}\sum\_{c}\frac{(x\_{gc}-\hat
m^{(1)}\_{gc})^{2}}{V(\hat m^{(1)}\_{gc})}, \tag{10}

with \hat m^{(1)}\_{gc} the fitted means of M_1, referred to
F\_{J-1,C-J}. The mean model [Equation 9](#eq-fs-nb-main) and the
variance function V(m)=m+m^2/\psi_g are kept, and a scalar \phi_g
absorbs a variance larger or smaller than V predicts. This is the
quasi-likelihood F test of the edgeR pipeline and of
`glmGamPoi::test_de()`, which use the deviance in the numerator and also
shrink \hat\phi_g across genes ([Lund et al.
2012](#ref-lundDetectingDifferentialExpression2012); [Ahlmann-Eltze and
Huber 2020](#ref-glmGamPoi2020)). Three consequences follow.

- **Keep overdispersed genes.** Within-type overdispersion is the
  within-type scatter that the denominator already penalises, and the
  covariance that DeCovarT models. Removing such genes before the test
  removes that signal.
- **A scalar \phi_g cannot absorb a wrong variance function.** Under a
  Poisson null it cannot absorb the quadratic NB term, whose share grows
  with the type mean; the pooled \hat\phi_g is then wrong for every
  type. Use the NB variance, so that \phi_g\approx1 in every type. If
  the dispersion still differs between types, \hat\phi_g is an average
  dominated by the large types, and a statistic with one variance per
  type, Welch’s G referred to permutations, is needed
  ([Section 3.2.1](#sec-fs-calibration)).
- **Gate, then rank by effect size.** F_g grows with the counts of a
  gene as well as with its effect, so it serves as a gate, not as a
  rank. Genes that pass the FDR gate are ranked by an effect size, the
  deviance explained
  R^{2}\_{D,g}=1-\mathcal{D}\_g(M_1)/\mathcal{D}\_g(M_0) or the ratio
  \mathrm{SS}\_{\mathrm{B},g}/\mathrm{SS}\_{\mathrm{W},g} of
  [Equation 8](#eq-fs-ss), not by p-value.

| Test | Statistic | Reference law | Assumptions | R function |
|----|----|----|----|----|
| Analysis of deviance (LR) | \Lambda_g=\mathcal{D}\_g(M_0)-\mathcal{D}\_g(M_1) | \chi^2\_{J-1} | NB mean and variance correct; \psi_g treated as known; enough counts per type | [`MASS::glm.nb()`](https://rdrr.io/pkg/MASS/man/glm.nb.html) for both models, [`stats::pchisq()`](https://rdrr.io/r/stats/Chisquare.html) |
| One-way ANOVA F on the shifted logarithm | between/within mean squares of \log(x\_{gc}/s_c+y_0) | F\_{J-1,C-J} | equal variance across types on the transformed scale; approximately normal type means | `stats::oneway.test(var.equal = TRUE)`; Welch: `var.equal = FALSE` |
| Quasi-likelihood F | [Equation 10](#eq-fs-qlf) | F\_{J-1,C-J} | NB mean model and variance function up to one scalar \phi_g for all types | `glmGamPoi::test_de()`, [`edgeR::glmQLFTest()`](https://rdrr.io/pkg/edgeR/man/glmQLFTest.html) |
| Permuted Welch G | Welch’s G on the Pearson residuals of M_0 | permutation distribution, B label permutations shared by all genes | labels fixed in advance; residuals of M_0 exchangeable across cells under H\_{0g}; type-specific variances allowed | `permuco::aovperm()` (Freedman–Lane, linear models, permutes F); `flipscores::flipscores()` (GLMs) |

Table 3: Four tests of the type effect for one gene. C is the number of
cells and J the number of types.

Welch’s G weights each type mean by w_j=C_j/s_j^{2}, with C_j the number
of cells of type j and s_j^{2} the variance of its Pearson residuals
r\_{gc} of M_0. A type that is variable or rare has a less precise mean
and a lower weight:

G=\frac{\dfrac{1}{J-1}\sum_j w_j(\bar r_j-\bar r_w)^{2}}
{1+\dfrac{2(J-2)}{J^{2}-1}\sum_j\dfrac{(1-w_j/W)^{2}}{C_j-1}}, \qquad
W=\sum_j w_j,\quad \bar r_w=\frac{1}{W}\sum_j w_j\bar r_j . \tag{11}

When the NB variance function itself fails, quasi-likelihood with an
empirical variance function is the fallback ([Agresti
2015](#ref-agrestiFoundationsLinearGeneralized2015)). When the *shape*
differs between types (types that share a mean but differ in
dispersion), a location–scale model with type-specific \psi\_{gj} tests
both, on 2(J-1) degrees of freedom; this is the GAMLSS margin used by
scDesign3 ([Song et al.
2024](#ref-songScDesign3GeneratesRealistic2024)), Stasinopoulos & Rigby
(2007) ([Stasinopoulos and Rigby
2007](#ref-stasinopoulosGeneralizedAdditiveModels2007)). Whether a
dispersion difference should count as a type effect depends on the use:
for a gate on mean effects it is a false discovery, while for DeCovarT,
which models the within-type covariance, such a gene can still carry
information.

#### 3.2.1 Permutation calibration

A permutation null keeps a statistic and replaces its reference
distribution by the distribution under random relabelling of the cells.

- **Freedman–Lane.** With nuisance covariates (batch, cell line, cell
  cycle), a global label shuffle creates impossible combinations. The
  Freedman–Lane scheme fits the reduced model without type, permutes its
  residuals, adds them back to the reduced fit, refits the full model
  and recomputes the statistic ([Freedman and Lane
  1983](#ref-freedmanNonstochasticInterpretation1983)). In a comparison
  of permutation strategies for the general linear model, Winkler et al.
  2014. write “we recommend the Freedman–Lane and the Smith methods”
        (p. 393) ([Winkler et al.
        2014](#ref-winklerPermutationInferenceGeneral2014)). Here the
        nuisance part of M_0 is an intercept and the depth offset, so
        the reduced residuals are the label-free Pearson residuals of
        M_0, and Freedman–Lane reduces to permuting the labels against
        them.
- **Welch’s G, not F.** Welch’s statistic weights each type mean by C_j
  over its own within-type variance and corrects the denominator for the
  estimated variances (Winkler et al. 2014, Eqs 6–7). With one variance
  group G=F. Under heteroscedasticity F is not pivotal (p. 386): its
  null distribution then depends on the unknown type-specific variances,
  and a label permutation does not reproduce them. G stays approximately
  pivotal, so its permutation p-value remains close to its nominal
  level.
- **The combination is the contribution.** Permuting a studentised
  statistic is not new ([Chung and Romano
  2013](#ref-chungExactAsymptoticallyRobust2013); [Winkler et al.
  2014](#ref-winklerPermutationInferenceGeneral2014); [Freedman and Lane
  1983](#ref-freedmanNonstochasticInterpretation1983)). What we add is
  the combination of Welch’s G with a Freedman–Lane permutation of the
  Pearson residuals, applied to the type effect of every gene.
- **One permutation for all genes.** The same B permutations of the cell
  labels are applied to every gene. Each gene keeps its marginal
  distribution and its dependence on the other genes; only the link with
  the label is broken. Shuffling genes, or shuffling within cells, does
  not produce that null.
- **Meaning of the false discovery rate.** Benjamini–Hochberg at level q
  controls, under its conditions, the expected share of false
  discoveries among the genes retained ([Benjamini and Hochberg
  1995](#ref-benjaminiControllingFalseDiscovery1995)). It does not mean
  that each retained gene has a 95 % chance of being differentially
  expressed. We apply it at each time point separately. The union of the
  panels across time points carries no global false discovery rate
  guarantee.
- **Smallest p-value.** With p_g=(1+\\\\G^{\*}\_g\ge G_g\\)/(B+1), the
  smallest attainable value is 1/(B+1). For smaller p-values, a
  generalised Pareto fit to the upper tail of the permutation
  distribution gives an approximation (Knijnenburg et al. 2009; Winkler
  et al. 2016) ([Knijnenburg et al.
  2009](#ref-knijnenburgFewerPermutationsMore2009)) ([Winkler et al.
  2016](#ref-winklerFasterPermutationInference2016)).

`permuco` implements Freedman–Lane for linear models and ANOVA (Frossard
& Renaud 2021) ([Frossard and Renaud
2021](#ref-frossardPermutationTestsRegression2021)). For GLMs,
`flipscores` flips the signs of the score contributions instead of
permuting, and stays valid when the variance is misspecified (Hemerik,
Goeman & Finos 2020; De Santis et al. 2025) ([Hemerik et al.
2020](#ref-hemerikRobustTestingGeneralized2020)) ([De Santis et al.
2025](#ref-desantisInferenceGeneralizedLinear2025)). Neither package
computes Welch’s G; the figure script below permutes it directly.
PERMANOVA is the multivariate sum-of-squares version of the same
permutation test (Anderson 2001; `vegan::adonis2()`) ([Anderson
2001](#ref-andersonMethodNonParametric2001)); a module-level version is
a perspective ([Section 7.4.2](#sec-fs-multivariate-tests)).

#### 3.2.2 Reading a null calibration

A calibration asks whether a test rejects at its nominal rate when the
null is true. On real data the null is built by permuting the labels.

- **How the null is simulated.** The cell labels are permuted once,
  within strata (for example within batch), and every test is rerun on
  the permuted labels. Within a stratum the labels are exchangeable
  under H\_{0g}, so each gene keeps its counts, its size factors and its
  dependence on the other genes; only the link with the label is broken.
  A within-stratum permutation keeps the number of cells of each type in
  each stratum, and so it keeps any association between type and
  stratum. A test that ignores the stratum then reads a stratum effect
  as a type effect, and is anti-conservative even on permuted labels. A
  test that permutes within the same strata is not.
- **One permutation is one draw.** The m null p-values of one permuted
  dataset are dependent (same cells, correlated genes), so the curve is
  one realisation; a second permutation gives a slightly different
  curve.
- **The uniform QQ plot.** Under the null a p-value is uniform, so
  -\log\_{10}p is exponential with rate \log 10. Plotting the observed
  -\log\_{10}p\_{(i)} against the expected -\log\_{10}\\i/(m+1)\\ puts a
  calibrated test on the identity line. Points above the line are more
  small p-values than expected (anti-conservative), points below are
  fewer (conservative). The pointwise band holds the i-th order
  statistic of m independent uniforms with 95 % probability: its
  quantiles are those of \mathrm{Beta}(i,m-i+1). A simultaneous band
  (Kolmogorov–Smirnov, or the tail-sensitive band of Aldor-Noiman et al.
  2013. covers the whole curve at once and is wider ([Aldor-Noiman et
        al. 2013](#ref-aldorNoimanPowerSee2013)). Both assume
        independent genes, so they are too narrow when genes are
        correlated: a curve just outside the band is weak evidence, a
        curve far above it is not. `qqplotr` draws the points, the line
        and the band for any reference distribution ([Almeida et al.
        2019](#ref-almeidaGgplot2CompatibleQuantile2019)).
- **The p-value histogram before any adjustment.** With bins of 0.05, a
  null test gives a flat histogram of height m/20. A peak near 0 over a
  flat remainder is the expected shape when some genes are non-null; the
  height of the flat part estimates \pi_0 m/20, with \pi_0 the share of
  null genes (Storey 2002). A remainder that rises towards 1 signals a
  conservative or discrete test; gaps and spikes signal discreteness (a
  permutation p-value takes the values k/(B+1)); a bump in the middle
  signals a wrong reference law (Breheny, Stromberg & Lambert 2018)
  ([Breheny et al. 2018](#ref-brehenyPValueHistograms2018)) ([Storey
  2002](#ref-storeyDirectApproachFalse2002)). Splitting the histogram by
  mean expression shows where the power is: low-count genes have flatter
  histograms.

#### 3.2.3 The four tests on simulated counts

The choice of Welch’s G rests on calibration, not on power. The
simulation covers a dispersion that varies between types; laws other
than the negative binomial remain to be simulated.

The tests rank genes by the same type effect, so their gene orders
should agree; [Figure 4](#fig-fs-type-tests) measures how far they do.
The simulation has J=4 types of 2,000, 300, 60 and 25 cells and 1,000
genes: 600 nulls with one dispersion per gene, 300 nulls with the same
mean in every type but \psi\_{gj}=20 in the two large types and 1 in the
two small ones, and 100 genes with a type effect.

- **Gene order.** Over all genes, Kendall’s \tau_b is 0.98 between the
  LR and QL F rankings, 0.67 between LR and ANOVA, and 0.73 between LR
  and the permuted Welch G. Among the 100 alternatives, LR and ANOVA
  agree more (0.90) and the permuted G less (0.53 to 0.58).
- **Type I error.** Under the homoscedastic null all tests reject at
  most 4.8 % of the genes at 0.05. Under type-specific dispersion, LR,
  QL F and ANOVA reject 15 % to 19 % of the nulls, and the permuted F on
  the same residuals 18 %; the permuted G rejects 6 %. QL F behaves like
  LR because the median \hat\phi_g is 0.999 in both nulls: the pooled
  dispersion is set by the 2,300 cells of the large types.
- **Power.** The permuted G pays for its calibration. With
  Benjamini–Hochberg at 0.05 it makes 43 discoveries, with an empirical
  FDR of 0.05 and a power of 0.41; LR makes 105, with an FDR of 0.19 and
  a power of 0.85. 35 of the 100 alternatives reach the permutation
  floor 1/(B+1) with B=2{,}000, where the generalised Pareto tail would
  separate them. Welch’s G referred to its analytic F approximation
  instead of permutations (not drawn) rejects 11 % of the homoscedastic
  nulls; the skewness of the residuals of the 25-cell type is a likely
  cause (not checked).

![Three panels. Panel a: two quantile-quantile plots of null p-values on
a minus log10 scale. For the homoscedastic null all five curves follow
the diagonal inside the grey band. For the heteroscedastic null the
likelihood-ratio, quasi-likelihood F, shifted-log ANOVA and permuted F
curves rise above the band, to observed values between 3 and 7 at an
expected value of 2.8, while the permuted Welch curve stays close to the
band. Panel b: two four-by-four tile grids of Kendall's tau; the
likelihood-ratio and quasi-likelihood F rankings agree almost perfectly
(0.98 and 0.99) and the other pairs agree less (0.53 to 0.90). Panel c:
three dot plots; the likelihood-ratio, quasi-likelihood F, ANOVA and
permuted F tests give 91 to 107 discoveries with an empirical false
discovery rate of 0.16 to 0.21 and a power of 0.76 to 0.85, and the
permuted Welch test gives 43 discoveries, a false discovery rate of 0.05
and a power of 0.41.](figures/fig_03_1_type_tests.svg)

Figure 4: Four tests of the cell-type effect on simulated counts (J=4
types of 2,000, 300, 60 and 25 cells; 1,000 genes; log-normal size
factors with standard deviation 0.5; seed 20261101). Counts are negative
binomial with the size factor as offset. In 600 null genes one
dispersion \psi_g holds in every type (homoscedastic null). In 300 null
genes the mean is the same in every type, but \psi\_{gj}=20 in the two
large types and 1 in the two small ones (heteroscedastic null). The
remaining 100 genes have a log fold change of 0.5 to 1.5 in absolute
value in one or two types. Tests: the likelihood ratio of
[Equation 9](#eq-fs-nb-main) against [Equation 6](#eq-fs-nb-null) at the
\hat\psi_g of M_1 (LR, blue solid); the quasi-likelihood F of
[Equation 10](#eq-fs-qlf) (QL F, blue dashed; it overlaps LR); the
one-way ANOVA F on \log(x\_{gc}/s_c+5), the shifted logarithm for
\psi_0=20 (orange); Welch’s G on the Pearson residuals of M_0, referred
to B=2{,}000 permutations of the cell labels shared by all genes
(near-black solid); and the plain F on the same residuals and
permutations (near-black dashed). (a) Observed against expected
-\log\_{10}p for the null genes. The grey line is the identity and the
grey band the pointwise 95 % interval of uniform order statistics; a
curve above the band is anti-conservative. (b) Kendall’s \tau_b between
the p-value rankings of the four tests, over all genes and over the 100
alternatives. (c) Benjamini–Hochberg at 0.05 over the 1,000 genes:
discoveries (dotted line, the 100 true alternatives), empirical false
discovery rate (dotted line, 0.05) and power. Code:
`scripts/theory_illustrations/fig_03_1_type_tests.R`.

The trade-off is between a gate that is calibrated when dispersion
differs between types (permuted G) and a gate with more power when the
NB variance function holds (LR, QL F). Under type-specific dispersion
the GAMLSS test above answers a different question, a change in the
count law rather than in its mean.

## 4 Tier (iii): cross-platform consistency

A gene can be a perfect cross-cell marker and still be measured
differently by the reference and the bulk protocol. Cross-platform
consistency compares the bulk with the single-cell reference, and needs
a bulk sample that matches the reference (same tissue, ideally the same
specimen). The reviewed methods handle it in four ways.

- **Range bound (RNA-Sieve).** Per cell, the expected bulk is a convex
  combination of the type means, so on a common scale

  \min\_{j}\tilde\mu\_{gj}\\\le\\\operatorname{E}\tilde
  y\_{g}\\\le\\\max\_{j}\tilde\mu\_{gj}. \tag{12}

  RNA-Sieve removes genes whose bulk value falls outside this range by
  more than a sub-Gaussian tail allows
  ([Section 4.2](#sec-fs-range-tail)), and genes that are MAD outliers
  on four summary statistics (largest type mean, largest type standard
  deviation, largest coefficient of variation, and a bulk-to-reference
  ratio) ([Erdmann-Pham et al. 2021,
  11](#ref-erdmann-phamLikelihoodbasedDeconvolutionBulk2021), Eqs.
  12–13). The bound holds for any weights on the simplex, so it does not
  depend on whether \boldsymbol{p} or \boldsymbol{q} is the target. A
  gene-wise platform ratio \tilde b_g far from 1 moves the bulk outside
  the range; the filter detects that case.

- **Test against a matched benchmark (deMixSC).** A paired t-test of
  real bulk against pseudo-bulk of the same aliquots, with BH at 0.05;
  the discrepant genes are kept and down-weighted by a fixed factor of
  1,000 ([Guo et al. 2023,
  12](#ref-guoDeMixSCDeconvolutionFramework2023)).

- **Gene-wise platform ratios in the model.** MEAD lets the ratios vary
  by gene with mean 1 ([Xie et al. 2026, 5,
  8](#ref-xieStatisticalInferenceCell2026)); RCTD uses a gene-wise
  platform random effect, estimated once from a pooled pseudo-bulk and
  then fixed ([Cable et al. 2022, 3,
  6–7](#ref-cableRobustDecompositionCell2022a)); MuSiC allows a gene-
  and subject-specific intercept ([Wang et al. 2019,
  7](#ref-wangBulkTissueCell2019)).

- **Normalisation only.** ReDeconv applies gene-length normalisation to
  the bulk only ([Lu et al. 2025,
  2](#ref-luTranscriptomeSizeMatters2025)).

Gene-wise ratios have a price. With a free ratio per gene, the
first-moment model is

\mathbb{E}(\boldsymbol{y}\_{\cdot
i})=c_i\tilde{\boldsymbol{B}}\tilde{\boldsymbol{\mu}}\boldsymbol{p}\_{\cdot
i}, \qquad \tilde{\boldsymbol{B}}=\operatorname{diag}(\tilde
b_1,\ldots,\tilde b_G). \tag{13}

Identifiability is a property of the model, not of an estimator
([S1](https://bastienchassagnol.github.io/DeCovarT/articles/S1-identifiability.html#sec-identifiability-definition)).

**Proposition 1 (Identifiability with free platform ratios ([Xie et al.
2026](#ref-xieStatisticalInferenceCell2026), Theorem 1, p. 7))** For
N\ge J samples whose composition matrix has rank J, the composition of
[Equation 13](#eq-fs-mead-model) is identifiable if and only if (a)
\tilde{\boldsymbol{\mu}} has rank J, and (b) for every partition
\\I_1,\ldots,I_t\\ of the genes with t\ge2,
\sum\_{s=1}^{t}\operatorname{rank}(\tilde{\boldsymbol{\mu}}\_{I_s})\>J,
where \tilde{\boldsymbol{\mu}}\_{I_s} holds the rows of
\tilde{\boldsymbol{\mu}} indexed by I_s.

When all genes are exclusive markers, condition (b) fails and the
proportions are not identifiable: rescaling the ratios of the markers of
type j by a common factor is absorbed by the proportions. The presence
gate ([Section 2.3](#sec-fs-presence)) excludes these genes. Modelling a
gene-wise or module-wise scale \tilde b_g inside DeCovarT is a
perspective of
[5.3](https://bastienchassagnol.github.io/DeCovarT/articles/05-3-extensions-roadmap.md).

**A two-marker counterexample.** A model is identifiable if two
different parameter values never give the same law of the data. The mean
bulk expression of an exclusive marker of A depends on its reference
mean, on p_A and on a possible gene-wise multiplicative factor b_g that
corrects the difference between single-cell and bulk measurement. If
that factor is free, two compositions can produce exactly the same bulk,
and the signal cannot be attributed to composition or to the measurement
efficiency of the gene. Take two cell types and two exclusive markers,
one per type, with reference mean 100 in its own type. The observed bulk
is 20 for the marker of A and 80 for the marker of B. Without correction
(b_g=1), 100\\p_A=20 gives p_A=0.2. For any assumed p_A=p, the factors

b_A=\frac{0.2}{p}, \qquad b_B=\frac{0.8}{1-p} \tag{14}

reproduce the two observed values exactly, so every composition is
compatible with the data. For p=0.4 the factors are 0.5 and 4/3. Three
caveats limit the scope.

- Without a free gene-wise factor, as in DeCovarT, exclusive markers are
  very informative and the model stays identifiable. The problem arises
  with a free factor per gene, as in MEAD ([Xie et al.
  2026](#ref-xieStatisticalInferenceCell2026)).
- A known correction (gene length, for example) applied in the same way
  to the data and to the moments preserves identifiability.
- The second moments that DeCovarT uses can restore identifiability when
  the means alone do not suffice.

**General construction.** Let I_j be the set of exclusive markers of
type j, with \tilde\mu\_{gj}\>0 for g\in I_j and \tilde\mu\_{g\ell}=0
for \ell\ne j. Ordering the genes by type, \tilde{\boldsymbol{\mu}} is
block diagonal and each block of genes depends on one proportion only.
Only the simplex constraint links the blocks. For any
\boldsymbol{\kappa}\>0, one factor per type, set

\tilde b'\_g=\frac{\tilde b_g}{\kappa_j}\\ (g\in I_j),\qquad
p'\_{ji}=\frac{\kappa_jp\_{ji}}{\sum\_\ell\kappa\_\ell p\_{\ell
i}},\qquad c'\_i=c_i\sum\_\ell\kappa\_\ell p\_{\ell i}. \tag{15}

For g\in I_j one type contributes to the mean, and the factors \kappa_j
and \sum\_\ell\kappa\_\ell p\_{\ell i} cancel: c'\_i\tilde
b'\_g\tilde\mu\_{gj}p'\_{ji}=c_i\tilde b_g\tilde\mu\_{gj}p\_{ji}. The
mean is unchanged and \boldsymbol{p}'\ne\boldsymbol{p} as soon as the
\kappa_j differ. Condition (b) fails because the partition
\\I_1,\ldots,I_J\\ gives
\sum_j\operatorname{rank}(\tilde{\boldsymbol{\mu}}\_{I_j})=J. Exclusive
markers for every gene are unrealistic except for types at very low
resolution that are fully differentiated. That is not the case of the
gastruloids, where the types form a continuum. The first moments alone
lose identifiability, which is the situation of the estimating equation
of `MEAD`. A single type known only through its markers has an isolated
block and the same loss. The other genes identify \boldsymbol{p} if they
alone form a matrix of rank J.

The second moments break the \boldsymbol{\kappa}-invariance, but only at
order 1. With a ratio applied to both moments, the variance of an
exclusive marker of type j is \tilde b_g^2\phi_i\Sigma\_{W,j,gg}p\_{ji}.
The transformation multiplies it by 1/(\kappa_j\sum\_\ell\kappa\_\ell
p\_{\ell i}), a factor that depends on j and that a \phi_i common to all
genes cannot offset.

**One marker gene.** Let g be an exclusive marker of type j among
variable genes, with bulk mean c_i\tilde b_g m\\p\_{ji} and bulk
variance \phi_i s\\p\_{ji}. Its own information on p\_{ji} has a
Mahalanobis term and a covariance-derivative term,

I_g=\underbrace{\frac{n_i m^2}{p\_{ji}\\s}}\_{I^{\mathrm{Mah}}}
+\underbrace{\frac{1}{2p\_{ji}^{2}}}\_{I^{\mathrm{cov}}}, \qquad
I\_{g\mid\tilde b_g}=\frac{1}{2p\_{ji}^{2}}\\ \text{if }\tilde b_g\text{
is free (Schur complement)}, \tag{16}

with c_i^2/\phi_i=n_i and \tilde b_g=1 at the evaluation point. Without
a gene-wise factor, this gene identifies p\_{ji} alone, and its
information diverges as p\_{ji}\to0, a face where \boldsymbol{S}\_W is
singular. With a free \tilde b_g, the factor absorbs the whole O(n_i)
information of the mean, and only the O(1) information of the variance
remains, which is negligible asymptotically.

Our interest is not to depend on genes whose interpretation rests on a
strong assumption of comparability between platforms.

DeCovarT’s tier (iii) has two parts: influence diagnostics for cells and
genes ([Section 4.1](#sec-fs-leverage)), and a bulk filter whose
thresholds come from tail statements for a discrepancy between the bulk
and the reference ([Section 4.2](#sec-fs-range-tail)).

### 4.1 Outlier cells and genes: leverage and influence

Residual size, leverage and influence are three different quantities
([Agresti 2015](#ref-agrestiFoundationsLinearGeneralized2015)). Leverage
measures how unusual an observation is in the design, the residual how
badly the model predicts its response, and influence how much the fit
changes when the observation is removed. Influence needs both.

|  | Large standardised residual | Small standardised residual |
|----|----|----|
| **High leverage** | potentially influential: inspect | extreme design point, often benign |
| **Low leverage** | response outlier, limited influence | ordinary observation |

Table 4: Leverage and residual size combine into influence.

**Cells.** In the gene-wise GLM M_1 of [Equation 9](#eq-fs-nb-main),
leverage belongs to the cells, not to the gene. For a one-way design
with a log link the hat value of cell c is

h\_{gc}=\frac{w\_{gc}}{\sum\_{c':\\j(c')=j(c)}w\_{gc'}}, \qquad
w\_{gc}=\frac{\hat m\_{gc}^{2}}{V(\hat m\_{gc})}, \qquad
\mathrm{Cook}\_{gc} =
\frac{(r^{\mathrm{SP}}\_{gc})^{2}}{J}\\\frac{h\_{gc}}{1-h\_{gc}} =
\frac{r\_{gc}^{2}\\h\_{gc}}{J\\\hat\phi_g\\(1-h\_{gc})^{2}}, \tag{17}

with w\_{gc} the IRLS weight. The hat values of each type sum to 1, so a
cell of a type with C_j cells has h\_{gc}\approx1/C_j, and within a type
h\_{gc} grows with the fitted mean. Every cell of a rare type, and every
cell with a large fitted mean, has high leverage.
[Figure 5](#fig-fs-influence-cells) shows the consequence. The 25 cells
of the rare high-expression type have leverage near 0.04; the 23
consistent ones have small residuals and a Cook’s distance of at most
0.025. Two doublet-like cells of that type combine that leverage with a
residual near 6 and have the largest Cook’s distances, 0.36 and 0.34.
Three outliers of the 2,000-cell type have larger residuals, 6.1 to 7.3,
but a leverage below 10^{-3}, and their Cook’s distances stay below
0.01. No cell passes the conventional cut of 0.5, and the cut 4/C flags
12 of the 23 consistent rare-type cells on leverage alone.

![Four scatter panels of 2,385 simulated cells coloured by four cell
types. Panel a: randomised quantile residuals against the fitted mean on
a log scale; the rare orange type sits at fitted means near 30 to 100,
the other types near 1; five labelled injected cells lie above 3. Panel
b: a normal QQ plot on which the points follow the identity line except
the five injected cells at the top. Panel c: standardised Pearson
residual against leverage on a log scale; each type forms its own band,
from leverage near 0.0005 for the largest type to near 0.04 for the rare
type; the two rare-type doublets sit at high leverage with residuals
near 6, just inside the dashed Cook 0.5 contour, while three large-type
outliers have residuals of 6 to 7 at leverage below 0.001, far from the
contours. Panel d: Cook's distance against leverage ratio on log-log
axes with dotted lines of equal residual; the doublets and the
large-type outliers lie near the same residual line of 6, and the
doublets have a Cook's distance 40 to 80 times
larger.](figures/fig_03_1_influence_cells.svg)

Figure 5: Leverage and influence of cells in the one-way
negative-binomial GLM M_1 of [Equation 9](#eq-fs-nb-main), simulated for
one gene (J=4 types of 2,000, 300, 60 and 25 cells; log-normal size
factors, standard deviation 0.5 on the log scale; \psi_g=5; type means
per unit depth 1, 2, 0.5 and 30; seed 20261101). Colours: type 1 grey,
type 2 green, type 3 blue, type 4 (rare, high-expression marker) orange.
Triangles D1 and D2: doublet-like type-4 cells with counts four times
their fitted mean; squares O1–O3: type-1 cells with counts eight times
theirs. (a) Randomised quantile residual (Dunn & Smyth 1996) against the
fitted mean \hat m\_{gc} (log scale); dotted lines at \pm3. (b) Normal
QQ plot of the randomised quantile residuals, with the line y=x. (c)
Standardised Pearson residual against the leverage h\_{gc} (log scale),
with the Cook’s-distance contours
r^{\mathrm{SP}}=\pm\sqrt{0.5\\J(1-h)/h} (dashed) and \pm\sqrt{J(1-h)/h}
(solid). (d) Cook’s distance against h/(1-h), both on log scales; dotted
lines of equal \|r^{\mathrm{SP}}\| (1, 2, 3, 6); dashed line at 4/C;
values below 10^{-6} are drawn on the lower edge. Cook’s distance uses
\phi=1, as
[`cooks.distance()`](https://rdrr.io/r/stats/influence.measures.html)
does for a [`MASS::glm.nb`](https://rdrr.io/pkg/MASS/man/glm.nb.html)
fit; the Pearson estimate \hat\phi=1.007 changes it by under 1 %. Code:
`scripts/theory_illustrations/fig_03_1_influence.R`.

**Genes.** At the level of the bulk, the observations are genes: regress
the bulk per cell \tilde y\_{gi} on the reference signature, the row
\hat{\tilde{\boldsymbol\mu}}\_{g\cdot}, by weighted least squares with
weights 1/\tau_g^{2}, \tau_g^{2} the variance of the bulk residual of
gene g. With \boldsymbol{X} the G\times J matrix of reference means and
\boldsymbol{W}=\operatorname{diag}(1/\tau_g^{2}),

h_g=\frac{\hat{\tilde{\boldsymbol\mu}}\_{g\cdot}^{\top}\bigl(\boldsymbol{X}^{\top}\boldsymbol{W}\boldsymbol{X}\bigr)^{-1}\hat{\tilde{\boldsymbol\mu}}\_{g\cdot}}{\tau_g^{2}},
\qquad \mathrm{Cook}\_g=\frac{r_g^{2}}{J}\\\frac{h_g}{1-h_g}, \tag{18}

with r_g the standardised residual of gene g. h_g depends on the scaled
row \hat{\tilde{\boldsymbol\mu}}\_{g\cdot}/\tau_g. When \tau_g grows in
proportion to the level of the gene, the level cancels and the leverage
follows the direction of the gene’s profile across types, not its level.
In [Figure 6](#fig-fs-influence-genes) the markers of the rarest type
and a high-mean gene with a rare-type profile have the highest leverage,
0.024 to 0.044. A gene with a mean 50 times the median and an ordinary
profile has a leverage of 0.017, against 0.70 in an unweighted fit. All
of these genes have small residuals and a Cook’s distance below 0.021.
The ten platform-discordant genes (\tilde b_g=4) have residuals of 2.9
to 10.3; the largest Cook’s distances, 0.48 and 0.33, combine a residual
near 10 with a leverage near 0.02. The discordant genes also inflate the
residual variance of the fit, from 0.96 to 3.35, which shrinks every
standardised residual.

![Four scatter panels of 500 simulated genes. Panel a: standardised
residuals against the fitted bulk value on a log scale; most genes sit
in a band around zero, ten orange discordant genes lie between 3 and 10,
and two blue high-mean genes sit at the far right with small negative
residuals. Panel b: a normal QQ plot in which the bulk of genes follows
a solid quartile line flatter than the dotted identity line, and the ten
discordant genes rise far above both at the top right. Panel c:
standardised residual against leverage on a log scale; green rare-type
markers and the blue rare-type gene E2 have the highest leverage, near
0.03 to 0.04, with residuals near zero; the discordant genes span
leverages from 0.0015 to 0.018, and d9, with the largest residual, sits
just inside the dashed Cook 0.5 contour. Panel d: Cook's distance
against leverage ratio on log-log axes with dotted lines of equal
residual; the discordant genes lie above the 4/G line except one, the
high-leverage consistent genes lie below
it.](figures/fig_03_1_influence_genes.svg)

Figure 6: Leverage and influence of genes in the weighted least-squares
regression of a bulk profile on the reference signature (G=500 genes,
J=4 types, log-normal signature means with standard deviation 1.2 on the
log scale, composition \boldsymbol p=(0.5,0.3,0.15,0.05); seed
20261101). The bulk per cell is \tilde b_g\sum_jp_j\tilde\mu\_{gj} plus
Gaussian noise of variance \tau_g^2, which is 100 times the variance of
the mean of a negative-binomial cell mixture over n=10^4 cells plus the
sampling variance of reference means from C_j=2000,300,60,25 cells. The
fit uses weights 1/\tau_g^2, no intercept and no constraint;
\hat{\boldsymbol p} is interior, so non-negative least squares gives the
same fit. Orange triangles d1–d10: platform-discordant genes with \tilde
b_g=4. Blue squares: two consistent genes whose mean over types is 50
times the median, E1 with an ordinary profile and E2 with a type-4
profile. Green: consistent genes with at least 80 % of their signature
in type 4. Grey: other genes. (a) Standardised residual against the
fitted bulk value (log scale); dotted lines at \pm3. (b) Normal QQ plot
of the standardised residuals, with the quartile line (solid) and y=x
(dotted); the discordant genes raise the residual variance to 3.35, so
the other genes follow a line of slope below 1. (c) Standardised
residual against the leverage h_g (log scale), with Cook’s-distance
contours 0.5 (dashed) and 1 (solid). (d) Cook’s distance against
h/(1-h), both on log scales; dotted lines of equal \|r\| (1, 2, 3, 6);
dashed line at 4/G; values below 10^{-7} are drawn on the lower edge.
Code: `scripts/theory_illustrations/fig_03_1_influence.R`.

Two rules follow from [Table 4](#tbl-fs-leverage-residual) and the two
figures. A cell or a gene is flagged only when both its leverage and its
standardised residual are large; neither a fixed Cook cut (0.5 or 1
flags nothing in either figure) nor 4/C or 4/G alone separates the
injected outliers from consistent high-leverage observations. Rules that
shrink by size alone, such as residual clipping or SCDC’s clipping of
variance weights at the 15th and 85th percentiles ([Dong et al. 2021,
10](#ref-dongSCDCBulkGene2021)), shrink the informative high-leverage
observations together with the harmful ones.

**Iterated removal of residual outliers.** Two reviewed methods use the
bulk residual of a gene to set it apart. deMixSC splits the genes into a
low-discrepancy and a high-discrepancy set, the latter down-weighted
([Section 4.2.4](#sec-fs-plugin)). `cellGeometry` removes them: after
each deconvolution pass it computes Studentised residuals from the hat
matrix of the weighted signature, with (\mathbf X^{\top}\mathbf X)^{-1}
taken from the compensation matrix, and Cook’s distances; genes with
extreme residuals leave the signature, and the bulk is deconvolved again
([Lau et al. 2026, 30–31](#ref-lauCellGeometryUltrafastSinglecell2026)).
On whole blood deconvolved with a PBMC reference, four passes removed 13
genes, markers of granulocytes and red blood cells, the types missing
from the reference (p. 11). Studentised residuals account for leverage,
in line with the rule above. Two cautions apply. The residuals come from
a fit to the bulk being deconvolved, so the selection uses the outcome
([Section 6](#sec-fs-selection-effect)); and a cluster of outlying genes
that marks a missing type is a diagnosis of the reference, which removal
hides rather than repairs.

### 4.2 Bulk consistency filter

Two statistics compare one bulk sample i with the reference. The first
does not need the composition. RNA-Sieve’s bulk is the sum of n cells,
each drawn from the cell mixture \rho_g=\sum_k\alpha_k\nu\_{g,k}, with
genes independent ([Erdmann-Pham et al.
2021](#ref-erdmann-phamLikelihoodbasedDeconvolutionBulk2021), Eqs 2–5
and p. 10); the range filter rests on that model. RNA-Sieve writes it as
a probability ([Erdmann-Pham et al.
2021](#ref-erdmann-phamLikelihoodbasedDeconvolutionBulk2021), Eq. 12,
PDF p. 11, Genome Res. p. 1804):

\mathbb{P}\bigl(\delta^{\mathrm{R}}\_g\ge t\bigr), \qquad
\delta^{\mathrm{R}}\_g =\inf\Bigl\\\lvert\tilde y\_{gi}-a\rvert:\\
\min\_{j}\hat{\tilde\mu}\_{gj}\le
a\le\max\_{j}\hat{\tilde\mu}\_{gj}\Bigr\\, \tag{19}

the distance of the bulk per cell to the range of the reference means.
The paper states only that this probability “decays in t with
sub-Gaussian tails”, with constants that depend on the type variances,
and that computing “the precise tail bounds” requires the true
composition; it prints no constant. The second statistic uses a
composition \hat{\boldsymbol p}\_{\cdot i} and the scale a_i:

D\_{gi}=\frac{\tilde y\_{gi}}{a_i}-\sum\_{j=1}^{J}\hat
p\_{ji}\\\hat{\tilde\mu}\_{gj}, \qquad S_M=\sum\_{g\in
M}\frac{D\_{gi}}{\operatorname{sd}D\_{gi}}, \tag{20}

with S_M its standardised sum over a gene module M. Under a consistent
platform D\_{gi} is centred at 0; a gene-wise ratio \tilde b_g\neq1
shifts it by (\tilde b_g-1)\sum_jp\_{ji}\tilde\mu\_{gj};
[Section 4.2.5](#sec-fs-platform-ratio) divides a plug-in ratio out of
the bulk before D\_{gi} is formed;
[Section 4.2.6](#sec-fs-effective-cells) replaces the bulk cell count by
an estimated effective count, and
[Section 4.2.7](#sec-fs-multivariate-discrepancy) tests the genes
jointly under the deconvolution model. A gene is flagged when \lvert
D\_{gi}\rvert exceeds a threshold t\_{\alpha} that a consistent gene
exceeds with probability at most \alpha. The thresholds come from
concentration inequalities, recalled without proof in three notes, and
from five tail statements ([Section 4.2.2](#sec-fs-five-bounds)).

> **Note 1: Sub-exponential variables**
>
> Vershynin’s Proposition 2.8.1 (2nd ed., p. 44) states that, for a
> random variable X, the following properties are equivalent, with
> parameters \eta_i\>0 that differ by at most an absolute constant
> factor ([Vershynin
> 2026](#ref-vershyninHighDimensionalProbability2026)):
>
> - **(i) Tails.** \mathbb{P}\\\lvert X\rvert\ge t\\\le2\exp(-t/\eta_1)
>   for all t\ge0.
> - **(ii) Moments.** (\operatorname{E}\lvert
>   X\rvert^{\nu})^{1/\nu}\le\eta_2\\\nu for every moment order \nu\ge1.
> - **(iii) MGF of \lvert X\rvert.** \operatorname{E}\exp(\lvert
>   X\rvert/\eta_3)\le2.
> - **(iv) MGF.** If \operatorname{E}X=0, (i)–(iii) are also equivalent
>   to \operatorname{E}\exp(uX)\le\exp(\eta_4^{2}u^{2}) for all \lvert
>   u\rvert\le1/\eta_4.
>
> Property i implies property j with \eta_j\le\gamma'\eta_i for an
> absolute constant \gamma' (footnote 7). The sub-exponential norm is
> the smallest \eta_3 in (iii) (Definition 2.8.4, Eq. 2.25, p. 45):
>
> \lVert X\rVert\_{\psi_1}=\inf\bigl\\\eta\>0:\\
> \operatorname{E}\exp(\lvert X\rvert/\eta)\le2\bigr\\. \tag{21}
>
> Centring costs an absolute constant, \lVert
> X-\operatorname{E}X\rVert\_{\psi_1}\le\gamma'\lVert X\rVert\_{\psi_1}
> (Eq. 2.26, p. 46). Bounded variables are sub-Gaussian, and
> sub-Gaussian variables are sub-exponential (Remark 2.8.8, p. 46). A
> product of two sub-Gaussian variables is sub-exponential (Lemma
> 2.8.6), so sample variances and covariances, the inputs of
> [3.2](https://bastienchassagnol.github.io/DeCovarT/articles/03-2-covariance-network-estimation.md),
> concentrate as Bernstein’s inequality describes, not Hoeffding’s (our
> remark).
>
> **NB counts.** Let X follow an NB law with mean m and size \psi,
> \mathbb{P}(X=x)=\binom{x+\psi-1}{x}\pi^{x}(1-\pi)^{\psi} for
> x\in\\0,1,\dots\\, \pi=m/(m+\psi) and variance m+m^{2}/\psi (the law
> of [Equation 6](#eq-fs-nb-null) with m=m\_{gc}, \psi=\psi_g). Its
> moment generating function is (our derivation)
>
> M(u) =\operatorname{E}e^{uX} =\Bigl(\frac{1-\pi}{1-\pi
> e^{u}}\Bigr)^{\psi}, \qquad u\<-\log\pi , \tag{22}
>
> and it is infinite for u\ge-\log\pi. Finite in an open interval around
> 0, it gives property (iii) for the centred NB, which is therefore
> sub-exponential (our derivation). It is not sub-Gaussian: a
> sub-Gaussian variable has a finite moment generating function at every
> u, and [Equation 22](#eq-fs-nb-mgf) diverges at -\log\pi. On the log
> scale the tail \mathbb{P}(X\ge x) is linear in x, not quadratic.
> Vershynin’s list of sub-exponential laws contains the Poisson and the
> geometric but not the NB (Example 2.8.7, p. 46). For an integer \psi
> the NB is a sum of \psi geometric variables;
> [Equation 22](#eq-fs-nb-mgf) covers every \psi\>0.

> **Note 2: Hoeffding’s inequality**
>
> Let X_1,\dots,X_n be independent, and let X\_\nu take its values in an
> interval of length A\_\nu. Then, for every t\>0,
> \mathbb{P}\\\sum\_{\nu}(X\_\nu-\operatorname{E}X\_\nu)\ge
> t\\\le\exp(-2t^{2}/\sum\_{\nu}A\_\nu^{2}), and the same bound holds
> for the lower tail (Vershynin, Theorem 2.2.6, p. 30; Mohri,
> Rostamizadeh & Talwalkar 2012, Theorem D.1, p. 370) ([Mohri et al.
> 2012](#ref-mohriFoundationsMachineLearning2012), Appendix D,
> pp. 369-378). The variables must be bounded and independent. The bound
> uses the ranges, not the variances.

RNA-Sieve’s likelihood rests on “the classical CLT … as long as
\operatorname{Var}(\nu\_{g,k})\<\infty, which is true because gene
expression profiles are necessarily bounded” (PDF p. 10, Genome Res.
p. 1803). A central limit theorem gives no tail bound at finite sample
size; the sub-Gaussian claim follows from boundedness. With the
expression of gene g in one cell in \[0,A_g\], Hoeffding’s inequality
for the means of the n_i bulk cells and of the C_j reference cells, and
a union bound, give (our derivation)

\mathbb{P}\bigl(\delta^{\mathrm{R}}\_g\ge t\bigr) \\\le\\
2\exp\Bigl(-\frac{n_i\\t^2}{2A_g^2}\Bigr)
+2\sum\_{j=1}^{J}\exp\Bigl(-\frac{C_j\\t^2}{2A_g^2}\Bigr), \tag{23}

because the expected bulk lies in the range of the expected type means
([Equation 12](#eq-fs-range)), so \delta^{\mathrm{R}}\_g\ge t requires a
deviation of at least t/2 of the bulk mean or of one reference mean.
Like the paper’s model, the bound treats the bulk as n_i independent
cells; it is conservative. Counts have no bound A_g.

> **Note 3: Bernstein’s inequality**
>
> **Sub-exponential form** (Vershynin, Theorem 2.9.1, p. 47). Let
> X_1,\dots,X_n be independent, mean-zero, sub-exponential. Then, for
> every t\ge0,
>
> \mathbb{P}\Bigl\\\Bigl\lvert\sum\_{\nu=1}^{n}X\_\nu\Bigr\rvert\ge
> t\Bigr\\ \le
> 2\exp\Bigl\[-\gamma\min\Bigl(\frac{t^{2}}{\sum\_{\nu}\lVert
> X\_\nu\rVert\_{\psi_1}^{2}},\\ \frac{t}{\max\_\nu\lVert
> X\_\nu\rVert\_{\psi_1}}\Bigr)\Bigr\], \tag{24}
>
> where \gamma\>0 is an absolute constant that the theorem does not
> give. The bound “has *two tails* – gaussian and exponential” (Remark
> 2.9.3, p. 48): Gaussian for small deviations and exponential for large
> ones, where a single dominant term drives the tail (Remark 2.9.4,
> p. 48).
>
> **Bounded form, explicit constants** (Vershynin, Theorem 2.9.5,
> p. 49). If moreover \lvert X\_\nu\rvert\le A for all \nu, then
> \mathbb{P}\\\lvert\sum\_\nu X\_\nu\rvert\ge
> t\\\le2\exp\bigl(-\tfrac{t^{2}/2}{\operatorname{Var}(\sum\_\nu
> X\_\nu)+At/3}\bigr). Mohri et al. state the one-sided version for the
> mean, with X\_\nu\le A from above only (Exercise D.4, Eq. D.25,
> p. 378); with t equal to n times the deviation of the mean, it is the
> same bound. Unlike Hoeffding’s, this bound uses the variance.

Apply [Equation 24](#eq-fs-bernstein) to the centred cell counts. Let
L_0 be the \psi_1 norm of the centred count of gene g in one bulk cell,
and L_j that of one reference cell of type j. The union bound behind
[Equation 23](#eq-fs-range-tail) then gives (our derivation)

\mathbb{P}\bigl(\delta^{\mathrm{R}}\_g\ge t\bigr) \le
2\exp\Bigl\[-\gamma\\n_i\min\Bigl(\frac{t^{2}}{4L_0^{2}},\frac{t}{2L_0}\Bigr)\Bigr\]
+2\sum\_{j=1}^{J}\exp\Bigl\[-\gamma\\C_j\min\Bigl(\frac{t^{2}}{4L_j^{2}},\frac{t}{2L_j}\Bigr)\Bigr\].
\tag{25}

For t\le2L each term is a Gaussian tail, the shape of
[Equation 23](#eq-fs-range-tail) with the range A_g replaced by the
\psi_1 norm and an unknown constant; for t\ge2L it is an exponential
tail, linear in t. Under NB counts the tail of
[Equation 19](#eq-fs-rnasieve-12) is therefore sub-exponential in t, and
the sub-Gaussian decay that RNA-Sieve states holds only for small t (our
remark). A bulk cell is a mixture of types; its uncentred \psi_1 norm is
at most the largest norm of the types, so L_0 is finite for NB types
whatever the composition (our remark).

**An explicit bound for NB cells.** The constant \gamma is unknown, so
[Equation 25](#eq-fs-range-subexp) gives the shape of the tail but no
threshold. For the mean \bar X of n independent NB cells with mean m and
size \psi, Markov’s inequality applied to e^{un\bar X} and the exact
[Equation 22](#eq-fs-nb-mgf) give the Cramér–Chernoff bounds (our
derivation)

\mathbb{P}(\bar X-m\ge t)\le e^{-nK^{\ast}(m+t)}, \qquad \mathbb{P}(\bar
X-m\le-t)\le e^{-nK^{\ast}(m-t)}, \qquad K^{\ast}(\bar
x)=\sup\_{u\<-\log\pi}\bigl\[u\bar x-\log M(u)\bigr\], \tag{26}

for t\>0. The supremum is attained at e^{u^{\ast}}=\bar
x(m+\psi)/\\m(\bar x+\psi)\\ and has the closed form (our derivation)

K^{\ast}(\bar x)=\bar x\log\frac{\bar x(m+\psi)}{m(\bar
x+\psi)}+\psi\log\frac{m+\psi}{\bar x+\psi}, \qquad \bar x\ge0, \tag{27}

with 0\log0=0 and K^{\ast}(\bar x)=+\infty for \bar x\<0. K^{\ast} is
convex, with K^{\ast}(m)=0 and
K^{\ast}(0)=\psi\log(1+m/\psi)=-\log\mathbb{P}(X=0). As \psi\to\infty,
K^{\ast}(\bar x)\to\bar x\log(\bar x/m)-\bar x+m, the Poisson rate. The
union bound applied to \delta^{\mathrm{R}}\_g then gives, with
K^{\ast}\_j the rate of type j and K^{\ast}\_0 that of a bulk cell,

\mathbb{P}\bigl(\delta^{\mathrm{R}}\_g\ge t\bigr) \le
\sum\_{\pm}e^{-n_iK^{\ast}\_0(\operatorname{E}\tilde y\_{g}\pm t/2)}
+\sum\_{j=1}^{J}\sum\_{\pm}e^{-C_jK^{\ast}\_j(\tilde\mu\_{gj}\pm t/2)}.
\tag{28}

For the bulk mixture, K^{\ast}\_0 has no closed form and is a
one-dimensional numerical maximisation. Like the precise tail bounds
RNA-Sieve mentions, [Equation 28](#eq-fs-range-chernoff) needs the true
parameters (composition, means and sizes).

#### 4.2.1 Which sum is Gaussian: five asymptotic flavours

The tail statements below (T1–T5) and the likelihoods of the reviewed
methods rely on Gaussian limits of different sums, taken as different
quantities grow; a limit in one direction says nothing about another.

| What grows | Which sum is Gaussian | Here | Methods | Fails when |
|:---|:---|:---|:---|:---|
| Cells of each type, m_j=p_jn\to\infty, and C_j\to\infty | the bulk and reference averages of one gene (Lindeberg–Feller) | T1 ([Theorem 1](#thm-fs-clt)) | `RNA-Sieve`, `ReDeconv`, single-cell DeCovarT | a rare type has few cells |
| Dispersion \to0 (Jørgensen) | an average of n draws of an exponential dispersion model, with dispersion \sigma^2/n | T4 uses its exact cumulant generating function for NB cells | DeCovarT single cell, by analogy | the law is not an exponential dispersion model |
| Genes, G\to\infty, with a dependency graph of bounded degree | a standardised sum over genes (Chen–Shao) | T2 ([Theorem 2](#thm-fs-dep-clt)) | `MEAD`, `DECALS` | dense gene–gene correlation |
| Bulk samples, N\to\infty | estimating equations or likelihoods over independent samples | not used | `MEAD` Sect. 5, `RNA-Sieve` Eq. 11, DeCovarT with replicates | few samples (N=6 in the gastruloid design) |
| Reference cells or donors, C_j\to\infty | the plug-in moments converge; the reference term of [Equation 29](#eq-fs-var-d) vanishes | the C_j terms | every plug-in method | rare types, one donor |

Table 5: Five asymptotic flavours and what each makes Gaussian.

**Small dispersion and the NB cell.** Jørgensen
([1987](#ref-jorgensenExponentialDispersionModels1987)) shows that the
average of n independent draws of an exponential dispersion model
\mathrm{ED}(\mu,\sigma^2) is \mathrm{ED}(\mu,\sigma^2/n) (Eq. 2.10,
p. 131), that \sqrt\lambda(\boldsymbol y-\boldsymbol\mu) is
asymptotically normal as the index \lambda=1/\sigma^2 grows (Eq. 2.11),
and that a saddlepoint approximation holds in that limit (Eq. 4.4,
p. 135). An NB count with a fixed size \psi is the additive form of such
a model, with index \psi: the sum of m cells of one type is NB with size
m\psi, the convolution property of his Eq. 2.15 (p. 132). The exact
cumulant generating function used by T4, [Equation 30](#eq-fs-cgf-d), is
therefore the additive exponential-dispersion form, and T1 is its
first-order limit. A bulk mixes types with different means, so it is a
convolution of J such sums, not one exponential dispersion model.

**Genes and the dependency graph.** `MEAD` and `DECALS` let G grow for
one bulk sample. `MEAD` needs the noise of most genes to form a
dependency graph of bounded degree (Assumption 4, p. 11) and proves
\sqrt G(\hat{\boldsymbol p}\_{\cdot i}-\boldsymbol p\_{\cdot
i})\to\mathcal N (Theorem 3, p. 12) from Chen and Shao’s bound, which
`MEAD` prints as: if \mathbb E W^2=1, \mathbb E X_i=0 and \mathbb
E\lvert X_i\rvert^p\le\theta^p, then \sup_z\lvert\mathbb P(W\le
z)-\Phi(z)\rvert\le75D^{5(p-1)}\lvert V\rvert\theta^p for W=\sum\_{i\in
V}X_i on a graph of maximum degree D ([Xie et al.
2026](#ref-xieStatisticalInferenceCell2026), Lemma S4, pp. S16–S17;
[Chen and Shao 2004](#ref-chenNormalApproximationLocal2004), Theorem
2.7). `MEAD` prints no range for p. With W standardised, each X_i is of
order G^{-1/2}, so \lvert V\rvert\theta^p is of order G^{1-p/2} and the
bound vanishes for p\>2 when D stays fixed
([Figure 7](#fig-fs-dependency-graph)). With dense correlation D grows
with G and the bound is void; `DECALS` reports coverage near 0.65 in
that case
([review](https://bastienchassagnol.github.io/DeCovarT/articles/05-1-review-distribution-aware.html#sec-decals)).

![Two panels. Panel a: fourteen gene nodes with seventeen edges, maximum
degree four. One gene g is filled dark; its four neighbours are shaded
light and its two second neighbours grey. A dashed box Gamma 1 surrounds
two genes at the left and a dashed box Gamma 2 surrounds four genes at
the right, with no edge between the boxes. A note says the maximum
degree stays four whatever G, so the Chen-Shao bound goes to zero. Panel
b: seven genes on a circle, every pair linked; the note says every pair
is dependent, D equals G minus 1, and the bound grows with
G.](figures/tikz/fig-fs-dependency-graph.svg)

Figure 7: Dependency graphs over genes. (a) One sparse graph of 14
genes, drawn once from a seeded random construction with maximum degree
D=4. The sets used by local-dependence proofs are shaded around gene g:
its neighbours and its second neighbours. \Gamma_1 and \Gamma_2 have no
edge between them, so their noises are independent (`MEAD`, Definition
1, p. 10). As G grows with D fixed, Chen and Shao’s bound on the error
of the normal approximation vanishes. (b) Dense dependence: every pair
of genes is linked, D=G-1, and the bound gives nothing.

**A Markov graph is not a dependency graph.** The gene networks of the
simulation scenarios are sparse *precision* matrices: their zeros are
conditional independences, a Gaussian Markov graph. A dependency graph
needs zeros in the *covariance*, marginal independences. The inverse of
a sparse precision is dense in general: a chain of five genes, with a
tridiagonal precision, has a covariance with no zero entry (ledger
V55j). A sparse gene-regulatory network therefore does not supply the
bounded-degree dependency graph that the gene-wise limits of `MEAD` and
`DECALS` need; a block or banded covariance does.

#### 4.2.2 Five tail statements for the discrepancy

The range distance [Equation 19](#eq-fs-rnasieve-12) does not use the
composition and loses power through the union bound. The discrepancy
[Equation 20](#eq-fs-discrepancy) uses it, and its law has an exact
cumulant generating function under NB counts. The five statements below
are exactly those implemented in
`scripts/theory_illustrations/fig_03_1_tail_bounds.R`; they are ordered
by increasing complexity and labelled T1 to T5 as in the figures. They
hold under four assumptions, for one gene g and one bulk sample i (index
i dropped, D=D\_{gi}).

- **(A1) Cells.** Counts of different cells are independent. A cell of
  type j has an NB count with mean \tilde\mu\_{gj} and size \psi_g,
  \pi\_{gj}=\tilde\mu\_{gj}/(\tilde\mu\_{gj}+\psi_g)
  ([Equation 22](#eq-fs-nb-mgf)).
- **(A2) Composition.** The bulk contains exactly m\_{j}=p_jn cells of
  type j (fixed integers).
- **(A3) Platforms.** Bulk and reference cells of type j have the same
  law: a_i=1, no gene-wise platform ratio, no extra overdispersion. Bulk
  and reference are independent.
- **(A4) Known parameters.** \boldsymbol p, \tilde\mu\_{g\cdot} and
  \psi_g are known, so \hat p_j=p_j in
  [Equation 20](#eq-fs-discrepancy). No statement below accounts for
  estimated parameters ([Section 4.2.4](#sec-fs-plugin)).

Under (A1)–(A4), D=\tilde y\_{g}-\sum_jp_j\hat{\tilde\mu}\_{gj} is a sum
of n independent bulk terms and C_j independent reference terms per
type, with

\operatorname{E}D=0, \qquad
\operatorname{Var}D=\sum\_{j=1}^{J}\frac{p_j\sigma\_{gj}^2}{n}+\sum\_{j=1}^{J}\frac{p_j^2\sigma\_{gj}^2}{C_j},
\tag{29}

and cumulant generating function

K_D(u)=\log\operatorname{E}e^{uD}
=\sum\_{j=1}^{J}m\_{j}K\_{gj}\Bigl(\frac{u}{n}\Bigr)
+\sum\_{j=1}^{J}C_jK\_{gj}\Bigl(-\frac{u\\p_j}{C_j}\Bigr), \qquad
K\_{gj}(u)=-\psi_g\log\Bigl(1-\frac{\tilde\mu\_{gj}}{\psi_g}\bigl(e^{u}-1\bigr)\Bigr),
\tag{30}

K\_{gj} the per-cell cumulant generating function of type j
([Equation 22](#eq-fs-nb-mgf)), defined for u\_-\<u\<u\_+ with
u\_+=n\min_j(-\log\pi\_{gj}) and u\_-=\max_jC_j\log\pi\_{gj}/p_j\<0. K_D
is convex with K_D(0)=K_D'(0)=0. Its Legendre transforms

K_D^{+}(t)=\sup\_{0\<u\<u\_+}\bigl\[ut-K_D(u)\bigr\], \qquad
K_D^{-}(t)=\sup\_{u\_-\<u\<0}\bigl\[-ut-K_D(u)\bigr\], \qquad t\>0,
\tag{31}

are computed at the root of K_D'(u)=\pm t. The threshold t\_{0.01} of a
statement is the smallest t at which its tail probability, or its bound,
equals \alpha/2=0.01; for a Chernoff bound this means
K_D^{\pm}(t\_{0.01})=\log100. The reference means are averages over few
cells, so the reference term dominates the third cumulant of D and D is
left-skewed in the simulation (skewness -0.08 and -0.06): its lower tail
is the heavier one.

**Two sources, two weights.** The two terms of
[Equation 29](#eq-fs-var-d) come from different sampling. The bulk term
\sum_jp_j\sigma\_{gj}^2/n is linear in \boldsymbol p: it sums m_j=p_jn
independent cells, with the counts fixed by (A2). The reference term
\sum_jp_j^2\sigma\_{gj}^2/C_j is quadratic: it is the error of the
reference means, weighted by p_j and therefore squared. Quadratic
weights have three origins in these vignettes, with the same algebra and
different meanings: one random population profile per type (the
population law,
[2.3](https://bastienchassagnol.github.io/DeCovarT/articles/02-3-population-single-cell-bridge.html#sec-bridge-mechanisms)),
variation of type profiles across subjects (the cross-subject layer of
`MuSiC`,
[review](https://bastienchassagnol.github.io/DeCovarT/articles/05-1-review-distribution-aware.html#sec-music)),
and the estimation error of a finite reference, as here. If the cell
labels of the bulk were drawn at random instead of fixed, the bulk term
would gain the spread of the type means,
\sum_jp_j(\tilde\mu\_{gj}-\bar\mu_g)^2/n (ledger V55a); when that is
worth modelling is discussed in
[2.3](https://bastienchassagnol.github.io/DeCovarT/articles/02-3-population-single-cell-bridge.html#sec-bridge-random-composition).

**Modules.** For a module M of \lvert M\rvert genes, two further
assumptions describe the dependence between genes. Let
\mathcal{H}=(M,\mathcal{E}) be a gene graph with maximal degree
d\_{\max} and mean degree \bar d=2\lvert\mathcal{E}\rvert/\lvert
M\rvert.

- **(A5) Within-cell correlation.** In one cell of any type, the counts
  of genes g and h have correlation \varrho when (g,h)\in\mathcal{E} and
  0 otherwise; different cells are independent.
- **(A6) Dependency graph.** Sets of genes with no edge between them
  have independent counts in every cell. Genes of an independent set of
  \mathcal{H} are then mutually independent.

With c\_{ghj}=\varrho\\\sigma\_{gj}\sigma\_{hj} on an edge, and since
bulk and reference are independent,

\operatorname{Cov}(D_g,D_h)=\sum\_{j=1}^{J}\frac{p_j\\c\_{ghj}}{n}+\sum\_{j=1}^{J}\frac{p_j^2\\c\_{ghj}}{C_j},
\qquad \operatorname{Var}S_M=\lvert
M\rvert+2\sum\_{(g,h)\in\mathcal{E}}\operatorname{Corr}(D_g,D_h),
\tag{32}

with S_M=\sum\_{g\in M}Z_g, Z_g=D_g/\operatorname{sd}D_g and
\operatorname{Corr}(D_g,D_h)\le\varrho by Cauchy–Schwarz. In the
simulation (\lvert M\rvert=20 genes, 30 edges, d\_{\max}=6, \bar d=3,
\varrho=0.3), \operatorname{Var}S_M=37.2 against 20 for independent
genes. The statements below were written for graphs with d\_{\max}\le10
and \bar d\le3.

> **Theorem 1 (T1, Lindeberg–Feller Gaussian approximation)**
>
> Under (A1)–(A4), D is a sum of independent terms that are identically
> distributed within each of 2J groups, with finite variances, and a
> term of type j carries at most a fraction 1/m_j (bulk) or 1/C_j
> (reference) of \operatorname{Var}D. As every m_j and every C_j grow
> with \boldsymbol p fixed, Lindeberg’s condition holds and
> D/\operatorname{sd}D converges in law to \mathcal{N}(0,1). The
> approximation used is
>
> \mathbb{P}(D\ge
> t)\approx1-\Phi\Bigl(\frac{t}{\operatorname{sd}D}\Bigr), \qquad
> \mathbb{P}(D\le-t)\approx\Phi\Bigl(-\frac{t}{\operatorname{sd}D}\Bigr),
> \qquad t\_{0.01}=z\_{0.99}\operatorname{sd}D, \tag{33}
>
> with z\_{0.99}=2.326 and \operatorname{sd}D from
> [Equation 29](#eq-fs-var-d). It is an approximation, not a bound: no
> error term is evaluated, and it is symmetric in the two tails.

RNA-Sieve’s likelihood rests on this Gaussian approximation
([Erdmann-Pham et al.
2021](#ref-erdmann-phamLikelihoodbasedDeconvolutionBulk2021), Eqs 5, 7,
9). The Lindeberg argument above is ours and is not machine-checked.

> **Corollary 1 (T1-log, log-normal approximation of the ratio)**
>
> Let R=\tilde y\_{g}\big/\sum_jp_j\hat{\tilde\mu}\_{gj} and
> \bar\mu_g=\sum_jp_j\tilde\mu\_{gj}, with \tilde y_g\>0. To first order
> (delta method), \log R\approx D/\bar\mu_g and \operatorname{Var}\log
> R\approx\operatorname{Var}D/\bar\mu_g^{2}. Taking \log R Gaussian and
> centred at 0, and replacing the random denominator by \bar\mu_g, gives
> the thresholds
>
> t\_{0.01}^{+}=\bar\mu_g\bigl(e^{z\_{0.99}\operatorname{sd}D/\bar\mu_g}-1\bigr),
> \qquad
> t\_{0.01}^{-}=\bar\mu_g\bigl(1-e^{-z\_{0.99}\operatorname{sd}D/\bar\mu_g}\bigr).
> \tag{34}
>
> It is an approximation in three steps (delta method, normality of \log
> R without the -\operatorname{Var}\log R/2 shift, fixed denominator),
> not a bound.

The log-ratio form matches RNA-Sieve’s bulk-to-reference ratio, one of
its four MAD statistics; RNA-Sieve itself prints no log-scale central
limit theorem. Gibrat’s law does not apply: it gives a log-normal limit
for a *product* of many independent factors, and a bulk is a *sum* of
cells. The log-normal shape here comes only from the delta method. In
the simulation the variance step is accurate (Monte Carlo
\operatorname{sd}\log R=0.0601 against 0.0600 from the formula for the
low-expression gene), but the shape is not: the approximation implies a
right-skewed ratio, whereas D is left-skewed, so T1-log errs on the
anti-conservative side in the lower tail.

> **Theorem 2 (T2, Gaussian approximation on a dependency graph)**
>
> Under (A1)–(A6), \mathcal{H} is a dependency graph for (Z_g)\_{g\in
> M}, and the approximation used is
>
> \mathbb{P}(S_M\ge t)\approx1-\Phi\Bigl(\frac{t}{\sigma_S}\Bigr),
> \qquad \mathbb{P}(S_M\le-t)\approx\Phi\Bigl(-\frac{t}{\sigma_S}\Bigr),
> \tag{35}
>
> with \sigma_S^2=\operatorname{Var}S_M of
> [Equation 32](#eq-fs-module-var).
>
> Baldi & Rinott (1989) and Chen and Shao
> ([2004](#ref-chenNormalApproximationLocal2004), Theorem 2.7) bound the
> error of this normal approximation in terms of the maximal degree and
> of moments above the second. That error bound is not evaluated here.

([Baldi and Rinott
1989](#ref-baldiNormalApproximationsDistributions1989)) The Gaussian
approximation with \operatorname{Var}S_M=\lvert M\rvert, which ignores
the edges, is T1 for the module. The bound of Chen & Shao is the result
that MEAD uses for its central limit theorem across genes
([Section 8.4](#sec-fs-appendix)).

> **Theorem 3 (T3, Chernoff bound with Poisson cumulant generating
> functions)**
>
> Replace each K\_{gj} in [Equation 30](#eq-fs-cgf-d) by the Poisson
> cumulant generating function \tilde\mu\_{gj}(e^{u}-1):
>
> K^{\mathrm{Pois}}\_D(u)=\sum\_{j=1}^{J}m\_{j}\tilde\mu\_{gj}\bigl(e^{u/n}-1\bigr)
> +\sum\_{j=1}^{J}C_j\tilde\mu\_{gj}\bigl(e^{-up_j/C_j}-1\bigr), \qquad
> u\in\mathbb{R}. \tag{36}
>
> If the counts are Poisson (\psi_g=\infty) and (A1)–(A4) hold, then for
> t\>0, with the transforms [Equation 31](#eq-fs-legendre) of
> K^{\mathrm{Pois}}\_D, \mathbb{P}(D\ge
> t)\le\exp\\-K^{\mathrm{Pois},+}\_D(t)\\ and
> \mathbb{P}(D\le-t)\le\exp\\-K^{\mathrm{Pois},-}\_D(t)\\. For a single
> sum of n cells with mean m (no reference term), the rate has the
> closed form n\\\bar x\log(\bar x/m)-\bar x+m\\ at \bar x=m\pm t. Under
> NB counts the statement is not a bound: the Poisson model understates
> the per-cell variance by the factor 1+\tilde\mu\_{gj}/\psi_g.

For the module, T3 adds the transforms over genes as if they were
independent, with the NB standard deviations in Z_g; it is then
misspecified twice (Poisson margins, independence).

> **Theorem 4 (T4, Chernoff bound with the exact NB cumulant generating
> function)**
>
> Under (A1)–(A4), for every t\>0 and every n, C_j,
>
> \mathbb{P}(D\ge t)\le\exp\bigl\\-K_D^{+}(t)\bigr\\, \qquad
> \mathbb{P}(D\le-t)\le\exp\bigl\\-K_D^{-}(t)\bigr\\, \tag{37}
>
> with K_D^{\pm} the transforms [Equation 31](#eq-fs-legendre) of the
> exact [Equation 30](#eq-fs-cgf-d). The bound follows from Markov’s
> inequality applied to e^{uD}; its prefactor is 1 and it has no unknown
> constant, unlike [Equation 24](#eq-fs-bernstein) and
> [Equation 25](#eq-fs-range-subexp).

With J=1 and no reference noise (C_1=\infty), T4 reduces to
[Equation 26](#eq-fs-nb-chernoff) with n bulk cells. For the module, T4
sums the cumulant generating functions K\_{D_g}(u/\operatorname{sd}D_g)
over genes: it is a finite-sample bound if the genes are independent,
and it is not under (A5) with \varrho\>0.

> **Theorem 5 (T5, NB Chernoff bound after a proper colouring, after
> Janson)**
>
> Under (A1)–(A4) for every gene and (A6), let
> \mathcal{M}\_1,\dots,\mathcal{M}\_{\chi_G} be a proper colouring of
> \mathcal{H}, that is a partition of M into \chi_G classes with no edge
> inside a class. One exists with
>
> \chi_G\le\bar\chi_G=\min\Bigl(d\_{\max}+1,\\
> \frac{1+\sqrt{8\lvert\mathcal{E}\rvert+1}}{2}\Bigr). \tag{38}
>
> By convexity of the exponential and independence within each class,
> for every u in the domain,
>
> \operatorname{E}e^{uS_M}
> \le\frac{1}{\chi_G}\sum\_{c=1}^{\chi_G}\prod\_{g\in\mathcal{M}\_c}\operatorname{E}e^{\chi_GuZ_g}
> =\exp\bar K_S(u), \qquad \bar
> K_S(u)=\log\Bigl(\frac{1}{\chi_G}\sum\_{c=1}^{\chi_G}\exp\sum\_{g\in\mathcal{M}\_c}K\_{D_g}\Bigl(\frac{\chi_Gu}{\operatorname{sd}D_g}\Bigr)\Bigr),
> \tag{39}
>
> and therefore, for t\>0,
>
> \mathbb{P}(S_M\ge t)\le\inf\_{u\>0}\exp\\-ut+\bar K_S(u)\\, \qquad
> \mathbb{P}(S_M\le-t)\le\inf\_{u\<0}\exp\\ut+\bar K_S(u)\\, \tag{40}
>
> with \chi_Gu/\operatorname{sd}D_g inside the domain of every K\_{D_g}.
> The bound holds for any dependence between colour classes, does not
> use \varrho, and has no unknown constant.

([Janson 2004](#ref-jansonLargeDeviationsSums2004)) Both degree
conditions enter through \chi_G: the maximal degree through d\_{\max}+1,
the number of edges, hence the mean degree, through the second term of
[Equation 38](#eq-fs-colouring). The greedy colouring with vertices in
decreasing degree order (Welsh & Powell 1967) ([Welsh
1967](#ref-welshUpperBoundChromatic1967)) attains both bounds (our
remark); in the simulation it uses \chi_G=3 classes of 8, 7 and 5 genes,
against \bar\chi_G=7. The price of the colouring is the factor \chi_G
inside the argument: near u=0, \bar K_S(u)\approx \chi_G\lvert M\rvert
u^{2}/2, an effective variance of 60 against \operatorname{Var}S_M=37.2.
Janson (2004) states the bound for fractional covers by independent sets
with weights; the equal-weight proper colouring is the special case used
here (this remark is not checked against the paper). The dependent
Bernstein inequality of Zhang & Li, used by DECALS, has a constant equal
to \bar\chi_G and an unknown absolute constant in the exponent
([Equation 68](#eq-fs-bernstein-dep), [Section 8.4](#sec-fs-appendix)).

#### 4.2.3 Comparing the statements

[Figure 8](#fig-fs-bounds-gene) and [Figure 9](#fig-fs-bounds-module)
compare the statements with Monte Carlo tails for a bulk of n=10^4 cells
with \boldsymbol p=(0.6,0.3,0.1), a reference with C_j=2000,300,30 cells
and NB counts with \psi_g=2, all parameters known.
[Table 6](#tbl-fs-thresholds) reads the thresholds at the common level
\alpha/2=0.01 per side.

![Four panels of tail probability on a log scale, from 1 down to 10 to
the minus 5, against the deviation t. Top row: low-expression gene, t
from 0 to about 0.09. Bottom row: high-expression gene, t from 0 to
about 4. Left column: lower tail; right column: upper tail. A thick grey
Monte Carlo curve falls from 0.5. The dark blue Gaussian curve and the
dashed light blue log-normal curve run close to it; in the lower-tail
panels both lie slightly to the left of the grey curve, in the
upper-tail panels to its right. The green negative-binomial Chernoff
curve starts at 1 and stays to the right of the grey curve in all
panels. The orange Poisson Chernoff curve lies between the grey and
green curves for the low-expression gene, approaching the grey one in
the far upper tail, and drops steeply far to the left of all others for
the high-expression gene. A dotted horizontal line at 0.01 carries one
dot per curve at its threshold and a black diamond at the Monte Carlo
threshold.](figures/fig_03_1_tail_bounds_gene.svg)

Figure 8: Tail probabilities of the discrepancy D\_{gi} of
[Equation 20](#eq-fs-discrepancy) for one gene, under (A1)–(A4):
n_i=10^4 bulk cells of fixed composition \boldsymbol p=(0.6,0.3,0.1),
reference with C_j=2000,300,30 cells, NB counts with size \psi_g=2.
Rows: low expression, \tilde\mu\_{g\cdot}=(0.2,0.6,0.1), and high
expression, (20,60,10); the t axes differ between rows. Columns: lower
tail \mathbb P(D\le-t) and upper tail \mathbb P(D\ge t), log scale. Grey
band: Monte Carlo with exact NB sums (4\times10^6 replicates). T1,
Gaussian approximation ([Theorem 1](#thm-fs-clt), dark blue); T1-log,
log-normal approximation of the ratio ([Corollary 1](#cor-fs-clt-log),
light blue, dashed); T3, Poisson Chernoff ([Theorem 3](#thm-fs-poisson),
orange); T4, NB Chernoff ([Theorem 4](#thm-fs-nb), green). Dotted line:
\alpha/2=0.01; dots mark each statement’s threshold t\_{0.01}, the
diamond the Monte Carlo threshold. Code:
`scripts/theory_illustrations/fig_03_1_tail_bounds.R`.

![Two panels of tail probability on a log scale, from 1 down to 10 to
the minus 4, against the deviation t of the module sum, from 0 to about
35. Left: lower tail; right: upper tail; the two panels look almost the
same. A thick grey Monte Carlo curve falls from 0.5 and is overlaid by
the solid blue dependent Gaussian curve. Below 0.01 the three dashed
curves for independent genes lie to the left of the grey curve: blue
Gaussian, orange Poisson Chernoff, and green negative-binomial Chernoff,
which starts at 1 and crosses the grey curve just above 0.01. The solid
green colouring bound lies far to the right of all other curves. A
dotted horizontal line at 0.01 carries one dot per curve at its
threshold and a black diamond at the Monte Carlo threshold, at t about
14.](figures/fig_03_1_tail_bounds_module.svg)

Figure 9: Tail probabilities of the module sum S_M of
[Equation 20](#eq-fs-discrepancy) for \lvert M\rvert=20 genes, with the
setting of [Figure 8](#fig-fs-bounds-gene). Type means are log-normal
around the two genes of [Figure 8](#fig-fs-bounds-gene) (ten genes each,
log-scale standard deviation 0.5). Counts of two genes in one cell have
correlation \varrho=0.3 when the genes share an edge of a random gene
graph (30 edges, maximal degree 6, mean degree 3), and zero otherwise.
Left: lower tail; right: upper tail, log scale. Grey band: Monte Carlo
(5\times10^5 replicates) with a Gaussian copula on the NB totals of each
type, drawn independently for the bulk and the reference; the margins
are exact, but the copula on the totals only approximates the joint law
of the sums. Dashed curves assume independent genes: T1, Gaussian with
\operatorname{Var}S_M=20 (blue); T3, Poisson Chernoff (orange); T4, NB
Chernoff (green). Solid curves account for the dependence: T2, Gaussian
with \operatorname{Var}S_M=37.2 of [Equation 32](#eq-fs-module-var)
([Theorem 2](#thm-fs-dep-clt), blue; Monte Carlo variance 37.2); T5, NB
Chernoff bound after a colouring into \chi_G=3 classes
([Theorem 5](#thm-fs-nb-dep), green). Dotted line: 0.01; dots:
thresholds t\_{0.01}; diamond: Monte Carlo threshold. Code:
`scripts/theory_illustrations/fig_03_1_tail_bounds.R`.

| Unit, tail | T1 | T1-log | T2 | T3 | T4 | T5 | Monte Carlo \[95 % interval\] |
|----|----|----|----|----|----|----|----|
| low gene, lower | 0.0433 (0.98) | 0.0404 (0.91) | — | 0.0525 (1.19) | 0.0588 (1.33) | — | 0.0443 \[0.0442, 0.0444\] |
| low gene, upper | 0.0433 (1.03) | 0.0465 (1.10) | — | 0.0492 (1.17) | 0.0543 (1.29) | — | 0.0422 \[0.0421, 0.0422\] |
| high gene, lower | 1.928 (0.98) | 1.870 (0.95) | — | 0.510 (0.26) | 2.595 (1.32) | — | 1.964 \[1.961, 1.967\] |
| high gene, upper | 1.928 (1.02) | 1.990 (1.05) | — | 0.507 (0.27) | 2.440 (1.29) | — | 1.892 \[1.889, 1.894\] |
| module, lower | 10.40 (0.73) | — | 14.19 (0.99) | 8.84 (0.62) | 13.68 (0.96) | 24.54 (1.72) | 14.30 \[14.24, 14.37\] |
| module, upper | 10.40 (0.74) | — | 14.19 (1.01) | 8.67 (0.62) | 13.47 (0.96) | 23.92 (1.70) | 14.04 \[13.99, 14.11\] |

Table 6: Thresholds t\_{0.01} of the tail statements, with the ratio to
the Monte Carlo threshold in brackets. Low gene:
\operatorname{sd}D=0.0186; high gene: \operatorname{sd}D=0.829. The
Monte Carlo interval is the 95 % order-statistic interval of the
empirical quantile. A dash means that the statement does not apply to
that unit. Seed 20261101.

Read from [Table 6](#tbl-fs-thresholds):

- **Most conservative.** Per gene, T4 has the largest threshold in all
  four panels, 1.29 to 1.33 times the Monte Carlo one. Per module, T5
  has the largest, 1.70 to 1.72 times.
- **Least conservative.** T3 has the smallest threshold for the
  high-expression gene (a quarter of the Monte Carlo one) and for the
  module. For the low-expression gene, whose variance factor
  1+\tilde\mu\_{gj}/\psi_g is at most 1.3, T3 is the second most
  conservative statement.
- **Under-coverage.** A threshold below the Monte Carlo interval rejects
  more than 1 % of consistent genes in that tail. This happens for T1
  and T1-log in the lower tail of both genes, for T3 in both tails of
  the high-expression gene, for T1, T3 and T4 in both tails of the
  module, and for T2 in the lower tail of the module (0.8 % below Monte
  Carlo). Only the two finite-sample bounds whose assumptions hold, T4
  for one gene and T5 for a module, never under-cover.
- **Far tail.** In a separate run with the same seed, the T4 to Monte
  Carlo ratio falls from 1.29–1.33 at 0.01 to 1.11–1.14 at 10^{-5}, and
  the lower-tail T1 ratio from 0.98 to 0.94–0.95: the Gaussian
  under-coverage grows further out.

**Multiplicity.** The level \alpha/2=0.01 per side is per gene. Over
about 3,000 genes a correctly calibrated filter flags about 60
consistent genes at this level. A Bonferroni or Benjamini–Hochberg
correction moves the threshold into the far tail, where the Gaussian
statements under-cover more and the Chernoff bounds come closer to the
truth.

> **Note 4: Link with non-parametric quantile regression**
>
> Each statement bounds or approximates the (1-\alpha/2) quantile of
> \lvert D_g\rvert under a count model, gene by gene. Quantile
> regression (Koenker & Bassett 1978) ([Koenker and Bassett
> 1978](#ref-koenkerRegressionQuantiles1978)) estimates the conditional
> quantile Q\_{1-\alpha/2}(\tilde y\_{gi}\mid\hat y\_{gi}) of the bulk
> given the fitted bulk \hat y\_{gi}=\sum_j\hat
> p\_{ji}\hat{\tilde\mu}\_{gj}, pooled across genes and without a count
> model. Conformalised quantile regression (Romano, Patterson & Candès
> 2019) ([Romano et al.
> 2019](#ref-romanoConformalizedQuantileRegression2019)) adds a
> finite-sample coverage guarantee under exchangeability of the genes.
> Genes differ in mean and are correlated, so that guarantee is marginal
> over genes, not per gene. The two approaches answer the same question
> with different assumptions: the bounds need a correct model and known
> parameters, the band needs exchangeable genes. The reproducibility
> book compares the flags of all five statements with such a band on the
> Suppinger data.

#### 4.2.4 Plug-in parameters

Assumption (A4) never holds in practice. The application plugs in the
following estimates.

- **Composition.** \hat{\boldsymbol p}\_{\cdot i} comes from
  deMixSC-style iterated weighted NNLS of \tilde y\_{gi} on the
  reference means, with weights w\_{gi}^{-1}=\hat y\_{gi}^{2}+(\tilde
  y\_{gi}-\hat y\_{gi})^{2}+c_w, c_w=2 ([Guo et al.
  2023](#ref-guoDeMixSCDeconvolutionFramework2023), Eq. 4, PDF p. 12).
  deMixSC also splits the genes into a low-discrepancy set and a
  high-discrepancy set \mathcal{G}\_2 whose residuals are down-weighted.
  \mathcal{G}\_2 is empty here: deMixSC builds it from a benchmark of
  bulk and single-nucleus data from the same aliquots (PDF p. 11), which
  a one-specimen reference lacks.
- **Scale.** a_i is the sum of the NNLS coefficients, which estimate
  a_ip\_{ji}; \hat{\boldsymbol p}\_{\cdot i} is the normalised
  coefficient vector.
- **Dispersion.** \psi_g comes from the reference fit of tier (ii). The
  extra overdispersion between platforms is fixed at 1 (none), or
  estimated as one factor per sample through the effective cell count of
  [Section 4.2.6](#sec-fs-effective-cells).
- **Platform ratio.** \tilde b_g=1 for every gene (assumption A3).
  [Section 4.2.5](#sec-fs-platform-ratio) replaces it by a plug-in
  estimate.

With these plug-ins every statement is approximate, including T4 and T5:
they are exact only at the true parameters. Because \hat{\boldsymbol
p}\_{\cdot i} is fitted to the same bulk, the fitted discrepancies are
expected to be smaller than under the true composition, so the plug-in
thresholds should err on the conservative side for genes that do not
drive the fit (our remark, not checked by simulation).

#### 4.2.5 Plug-in gene-wise platform ratio

Every statement above tests D\_{gi} against the spread allowed by A3:
the same per-cell mean on both platforms. A full-length bulk library
yields reads in proportion to the number of molecules times the
transcript length, whereas a 3′ UMI library counts molecules ([Oshlack
and Wakefield 2009](#ref-oshlackTranscriptLengthBias2009)). Full-length
single-cell protocols show the same length bias as bulk RNA-seq, and UMI
protocols do not ([Phipson et al.
2017](#ref-phipsonGeneLengthDetection2017)). Between such a bulk and a
3′ reference, A3 therefore fails gene by gene, and so do the tail
statements. The relaxed mean is

\operatorname{E}\Bigl(\frac{\tilde y\_{gi}}{a_i}\Bigr) =\tilde
b_g\sum\_{j=1}^{J}p\_{ji}\tilde\mu\_{gj}, \tag{41}

with one ratio \tilde b_g per gene (notation of [2.1,
alignment](https://bastienchassagnol.github.io/DeCovarT/articles/02-1-single-cell-generative-optimisation.html#sec-alignment)).
Length predicts \log_2\tilde b_g=\log_2L_g+\text{const}, with L_g the
mean transcript length: a slope of 1. With a plug-in \hat b_g the
discrepancy and the range statistic become

D^{b}\_{gi}=\frac{\tilde y\_{gi}}{a_i\hat b_g}-\sum\_{j=1}^{J}\hat
p\_{ji}\hat{\tilde\mu}\_{gj}, \qquad \delta^{\mathrm{R},b}\_g
=\inf\Bigl\\\bigl\lvert\tilde y\_{gi}/\hat b_g-a\bigr\rvert:\\
\min\_{j}\hat{\tilde\mu}\_{gj}\le
a\le\max\_{j}\hat{\tilde\mu}\_{gj}\Bigr\\, \tag{42}

and (a_i,\hat{\boldsymbol p}\_{\cdot i}) are fitted on \tilde
y\_{gi}/\hat b_g.

**Ratio known.** If \hat b_g=\tilde b_g, then \tilde y\_{gi}/\tilde b_g
is a sum of a_i cells of the reference law, so D^{b}\_{gi} has the
cumulant generating function [Equation 30](#eq-fs-cgf-d) with n=a_i. The
thresholds of T1 to T5 are unchanged.

**Ratio estimated.** Write \hat b_g=\tilde b_ge^{\varepsilon_g} with
\operatorname{E}\varepsilon_g=0 and \operatorname{Var}\varepsilon_g=v_g,
and let \varepsilon_g be independent of the bulk sample under test.
Then, to first order in v_g,

\operatorname{Var}D^{b}\_{gi} \approx\operatorname{Var}D\_{gi}
+\Bigl(\sum\_{j=1}^{J}p\_{ji}\tilde\mu\_{gj}\Bigr)^{2}v_g . \tag{43}

The expansion also has a term 2v_g\operatorname{Var}D\_{gi}, small
relative to \operatorname{Var}D\_{gi} when v_g is small, and a bias
v_g\sum_jp\_{ji}\tilde\mu\_{gj}/2. Both are dropped. The extra term of
[Equation 43](#eq-fs-var-b) enters the standardised discrepancy and the
Gaussian statement T1. The Chernoff statements T3 to T5 are then
conditional on \hat b_g: they treat it as known.

**Identifiability.** The plug-in is defined only under four conditions.

- **Diagonal.** One scale per gene, \tilde{\mathbf
  B}=\operatorname{diag}(\tilde{\boldsymbol b}): length and capture act
  on each gene separately. The competition between genes for reads
  within a library is a common factor, which a_i absorbs.
- **Up to a common factor.** Multiplying every \tilde b_g by c and a_i
  by 1/c leaves [Equation 41](#eq-fs-platform-mean) unchanged, so a
  normalisation is needed, for example \operatorname{median}\_g\log\hat
  b_g=0.
- **Not from the sample under test.** With one sample and free
  \tilde{\boldsymbol b}, any composition \boldsymbol p' fits every mean
  with \tilde b'\_g=\tilde
  b_g\sum_jp\_{ji}\tilde\mu\_{gj}/\sum_jp'\_j\tilde\mu\_{gj}: the ratio
  absorbs the residual ([2.1,
  identifiability](https://bastienchassagnol.github.io/DeCovarT/articles/02-1-single-cell-generative-optimisation.html#sec-plugin-identifiability);
  MEAD, Theorem 1).
- **From samples whose compositions differ.** \tilde b_g cancels from
  the ratio of the means of one gene in two samples, so a pool of bulk
  samples of different compositions carries the information on
  \boldsymbol p. Cross-fitting uses this: the ratio applied to one
  sample is estimated on the other samples only. This also makes
  \varepsilon_g independent of that sample, as
  [Equation 43](#eq-fs-var-b) requires.

A ratio that depends on both the gene and the type, \tilde b\_{gj}, is
confounded with \tilde\mu\_{gj} and is not identified without paired
measurements of each type on both platforms.

**Estimators.** Three routes give \hat b_g under these conditions.

- **Moment ratio on a pool.** Alternate the deMixSC plug-in on \tilde
  y\_{gi}/\hat b_g with \log\hat
  b_g=\operatorname{median}\_i\log\\(\tilde y\_{gi}/a_i)/\sum_j\hat
  p\_{ji}\hat{\tilde\mu}\_{gj}\\ over the pooled samples. This is the
  first stage of `RCTD`, which fits a gene-wise platform effect on a
  pseudo-bulk of all spots and then holds it fixed ([Cable et al. 2022,
  3, 6–7](#ref-cableRobustDecompositionCell2022a)). v_g is the variance
  of the log ratios over the pooled samples, divided by their number.
- **Length model.** \log\hat b_g=f(\log_2L_g), with f a smooth function
  fitted on the pool. It has few parameters, so it is identified from
  fewer samples, but it leaves every effect other than length in the
  residual.
- **Transport between pseudo-bulk and bulk.** With paired pseudo-bulk
  and bulk samples, a gene-wise affine map is the `Bisque` estimator
  ([Jew et al. 2020](#ref-jewAccurateEstimationCell2020)). Its
  multivariate version is a Gaussian transport map ([2.1, pairing
  route](https://bastienchassagnol.github.io/DeCovarT/articles/02-1-single-cell-generative-optimisation.html#sec-av-linear);
  [5.1, two-scale
  transport](https://bastienchassagnol.github.io/DeCovarT/articles/05-1-review-distribution-aware.html#sec-bisque-ot)).
  Restricted to a diagonal, the map reduces to one scale per gene, the
  moment ratio above. It needs several pairs per gene.

The filter applies only if the residual discrepancy remains after
dividing by a cross-fitted \hat b_g: a gene whose ratio is stable across
samples is a platform effect to model, not a defect. The reproducibility
book compares, on the Suppinger data, no ratio, a length model and a
gene-wise ratio, all cross-fitted over three matched times.

#### 4.2.6 Effective cell count

Every statement of [Section 4.2.2](#sec-fs-five-bounds) depends on the
bulk sample through its number of cells n, and the application sets
n=a_i, the plug-in scale ([Section 4.2.4](#sec-fs-plugin)). That choice
is A3 again. In the deconvolution model of [1.2, final
model](https://bastienchassagnol.github.io/DeCovarT/articles/01-2-population-inference.html#sec-final-choice),
the mean scale is c_i=a_in_i and the variance scale \phi_i=a_i^{2}n_i,
with a_i a platform scale and n_i the number of cells, so

n_i=\frac{c_i^{2}}{\phi_i}. \tag{44}

The plug-in a_i of the filter estimates c_i, not n_i: setting n=a_i
assumes a platform scale of 1 and no variation between platforms beyond
the sampling of cells. Any remaining variation, for example what a
gene-wise ratio leaves ([Section 4.2.5](#sec-fs-platform-ratio)), widens
D\_{gi} beyond [Equation 29](#eq-fs-var-d).

**Model.** One factor \kappa_i\ge1 per sample multiplies the bulk term
of [Equation 29](#eq-fs-var-d). This is the same as a bulk of
n\_{\mathrm{eff},i}=a_i/\kappa_i cells of the reference law:

\operatorname{Var}D\_{gi}
=\sum\_{j=1}^{J}\frac{p\_{ji}\sigma\_{gj}^{2}}{n\_{\mathrm{eff},i}}
+\sum\_{j=1}^{J}\frac{p\_{ji}^{2}\sigma\_{gj}^{2}}{C_j}. \tag{45}

The statements T1 to T5 then apply with n=n\_{\mathrm{eff},i}. For T1
and T2 this only rescales the variance. For the Chernoff statements T3
to T5 it treats the overdispersion as a smaller number of independent
cells. That is a working model, not a property of the platforms (our
choice).

**Estimating equation.** With
z\_{gi}(n)=D\_{gi}/\operatorname{sd}D\_{gi} computed at n cells,
n\_{\mathrm{eff},i} solves

\operatorname\*{median}\_{g}\\z\_{gi}^{2}(n)=q\_{0.5}, \qquad
q\_{0.5}=0.455, \tag{46}

the median of a \chi^2_1 variable. The left side increases with n, so
the root is unique when it lies below a_i; otherwise
n\_{\mathrm{eff},i}=a_i, no extra dispersion. When the reference term is
negligible, z^{2}\_{gi}(n)=z^{2}\_{gi}(a_i)\\n/a_i and
n\_{\mathrm{eff},i}=a_i\\q\_{0.5}/\operatorname{median}\_gz^{2}\_{gi}(a_i).

- **Why the median.** The median of G values does not move while fewer
  than half the genes are inconsistent, so the genes under test do not
  set their own scale. The maximum-likelihood \hat\phi_i of DeCovarT is
  a mean of a quadratic form and has no such protection.
- **What a flag then means.** The scale is set by the typical gene of
  the sample. A flag says that \lvert D\_{gi}\rvert lies in a heavier
  tail than that of the typical gene. It no longer says that the gene is
  inconsistent under A3. Under the model, a share 2\alpha of the genes
  is flagged whatever \kappa_i; an excess over 2\alpha measures tails
  heavier than the model’s, not a platform shift.
- **What is ignored.** \hat n\_{\mathrm{eff},i} is a sample median over
  G genes, with relative error of order G^{-1/2}. The statements treat
  it as known (our remark, not checked by simulation).
- **Check against the multivariate fit.**
  [Equation 44](#eq-fs-n-from-scales) applied to the fitted \hat c_i and
  \hat\phi_i of the deconvolution model gives a second estimate of the
  cell count. The two estimates share no formula: one comes from
  univariate residuals of the deMixSC plug-in, the other from the
  multivariate likelihood.

#### 4.2.7 Multivariate discrepancy under the deconvolution model

The statistics of [Section 4.2.2](#sec-fs-five-bounds) standardise each
gene by its own variance. The modules alone use correlations, and only
through a dependency graph. The deconvolution model of [1.2, final
model](https://bastienchassagnol.github.io/DeCovarT/articles/01-2-population-inference.html#sec-final-choice)
gives the joint law of all genes in one bulk sample:

\boldsymbol y_i\sim\mathcal N\bigl(c_i\boldsymbol\mu\boldsymbol p_i,\\
\phi_i\mathbf S(\boldsymbol p_i)\bigr), \qquad \mathbf S(\boldsymbol
p)=\sum\_{j=1}^{J}p_j\boldsymbol\Sigma_j, \tag{47}

with \boldsymbol\Sigma_j the regularised covariance of type j
([3.2](https://bastienchassagnol.github.io/DeCovarT/articles/03-2-covariance-network-estimation.md)).
Plug in the fitted \hat{\boldsymbol p}\_i, \hat c_i and \hat\phi_i. Let
\boldsymbol r=\boldsymbol y_i-\hat c_i\boldsymbol\mu\hat{\boldsymbol
p}\_i, \mathbf V=\hat\phi_i\mathbf S(\hat{\boldsymbol p}\_i) and \mathbf
W=\mathbf V^{-1}.

**Gene statistic.** For gene g,

z_g=\frac{(\mathbf W\boldsymbol r)\_g}{\sqrt{W\_{gg}}}, \qquad
\frac{(\mathbf W\boldsymbol r)\_g}{W\_{gg}} =r_g-\mathbf
V\_{g,-g}\mathbf V\_{-g,-g}^{-1}\boldsymbol r\_{-g}, \qquad
\frac{1}{W\_{gg}}=\operatorname{Var}(y_g\mid\boldsymbol y\_{-g}).
\tag{48}

- **What it measures.** (\mathbf W\boldsymbol r)\_g/W\_{gg} is the
  residual of gene g after its regression on all other genes, and
  1/W\_{gg} is the variance of that residual (Schur complement). The
  part of a discrepancy that gene g shares with correlated genes is
  removed.
- **Its law.** \operatorname{Var}\mathbf W\boldsymbol r=\mathbf W, so
  z_g\sim\mathcal N(0,1) under [Equation 47](#eq-fs-mv-model) with known
  parameters.
- **Module statistic.** S_M=\sum\_{g\in M}z_g has the exact variance
  \mathbf 1^\top\mathbf C_M\mathbf 1, with \mathbf C=\mathbf
  D^{-1/2}\mathbf W\mathbf D^{-1/2} and \mathbf
  D=\operatorname{diag}\mathbf W. No dependency graph and no colouring
  are needed.
- **Thresholds.** Gaussian thresholds, \pm z\_{1-\alpha/2}. The NB
  Chernoff statements do not carry over, because the model is Gaussian.
- **Robust scale.** As in [Equation 46](#eq-fs-neff), z_g is divided by
  \sqrt{\hat\kappa}, with
  \hat\kappa=\operatorname{median}\_gz_g^{2}/q\_{0.5}. This is a
  median-based \hat\phi_i, which the genes under test do not set.

**Power against the diagonal statistic.** The diagonal statistic
r_g/\sqrt{V\_{gg}} ignores the other genes.

- **A defect in one gene.** Shift gene g by k marginal standard
  deviations. The conditional statistic moves by k\sqrt{V\_{gg}W\_{gg}},
  the diagonal one by k. Always V\_{gg}W\_{gg}=1/(1-R_g^{2})\ge1, with
  R_g^{2} the squared multiple correlation of gene g on the other genes;
  equality holds only for a gene uncorrelated with all others. So
  against a defect of one gene, the conditional test is at least as
  powerful whatever the sign of the correlations. The gain grows with
  R_g^{2}.
- **A defect shared by correlated genes.** Shift two genes of
  correlation \rho\>0 (unit variances) by k each. Each conditional
  statistic moves by k\sqrt{(1-\rho)/(1+\rho)}\<k: the shift is
  explained by the neighbour and partly removed. The two module sums
  move by the same \sqrt2\\k/\sqrt{1+\rho}.
- **Consequence.** The gene statistic of [Equation 48](#eq-fs-mv-gene)
  targets defects specific to a gene. A shift common to a correlated
  module, such as a platform effect shared by a pathway, is better seen
  in the module sum or in the diagonal statistic.

**No gene-wise ratio.** [Equation 47](#eq-fs-mv-model) has no gene-wise
platform ratio, and the test uses none.

- A ratio \tilde b_g\ne1 is a mean shift of one gene, which this test
  sees at full power.
- \phi_i absorbs only a dispersion common to all genes.
- With one sample, a free gene-wise ratio is not identified
  ([Section 4.2.5](#sec-fs-platform-ratio), identifiability).

The test therefore asks whether a gene departs from the deconvolution
model as fitted, platform effects included. It does not ask whether the
gene departs after a platform correction.

**What is ignored.**

- \hat{\boldsymbol p}\_i, \hat c_i and \hat\phi_i are fitted to the same
  sample.
- \boldsymbol\Sigma_j is a regularised estimate.
- The Gaussian law of \boldsymbol y_i is an approximation for a sum of
  many cells.

As in [Section 4.2.4](#sec-fs-plugin), every threshold is conditional on
these plug-ins.

## 5 Tier (iv): down-weighting by the model

Filters remove genes; a weighted likelihood keeps them and lets their
variance decide their influence. The reviewed methods sit on a ladder of
noise models ([Table 7](#tbl-fs-ladder); full ladder in
[5.1](https://bastienchassagnol.github.io/DeCovarT/articles/05-1-review-distribution-aware.md)).

| Rung | Variance of the bulk residual | Methods (anchors) |
|----|----|----|
| Weighted least squares | diagonal, gene-wise weights | MuSiC: bulk noise plus cross-subject variance, Eq. 10, p. 7; DWLS: fitted values, capped by a dampening constant, pp. 2, 7; SCDC: maximal-variance weights, clipped, pp. 5, 10; deMixSC: \hat y^2 plus squared residual plus a constant, p. 12; MEAD: reference variance with empirical-Bayes shrinkage, pp. 17–18 |
| Generalised least squares | full gene–gene covariance, depends on \boldsymbol{p} | DeCovarT: \sum_jp_j^2\boldsymbol{\Sigma}\_j (population) or \sum_jp_j\boldsymbol{\Sigma}\_{W,j} (single cell); DECALS: \sum_jp\_{ji}^2\boldsymbol{\Sigma}\_j for inference, pp. 7, 9 |
| Feasible GLS | covariance estimated, then iterated with \hat{\boldsymbol{p}} | DECALS Algorithm 1, p. 9; DeCovarT plug-in \widehat{\boldsymbol{\Sigma}}\_{W,j} |
| Sandwich / GEE | working covariance, robust variance | MEAD: sandwich over a dependence set, pp. 13, 18 |

Table 7: Down-weighting classes in the reviewed methods. Page anchors
refer to the PDFs extracted for this review.

Two observations follow.

- DECALS computes its point estimate by constrained *ordinary* least
  squares and uses the covariance only for inference, because a GLS fit
  with an estimated covariance per sample was biased in their
  experiments ([Cai et al. 2024,
  6](#ref-caiStatisticalInferenceCelltype2024)). The same risk applies
  to any feasible GLS whose covariance is estimated on few cells;
  shrinkage of \widehat{\boldsymbol{\Sigma}}\_{W,j} addresses it
  ([3.2](https://bastienchassagnol.github.io/DeCovarT/articles/03-2-covariance-network-estimation.md)).
- MEAD notes that removing genes brings no efficiency gain unless their
  noise levels differ ([Xie et al. 2026,
  17](#ref-xieStatisticalInferenceCell2026)). Once the covariance is in
  the model, hard filtering is needed only for genes outside the model’s
  support: the presence gate ([Section 2.3](#sec-fs-presence)) and, when
  a matched bulk exists, the cross-platform outliers of tier
  3.  ([Section 4](#sec-fs-cross-platform)).

## 6 Selection effect on the covariance

Selecting genes changes the covariance that is then estimated on them.

- **Small within-type variance by construction.** A ratio such as
  \mathrm{SS}\_{\mathrm{B},g}/\mathrm{SS}\_{\mathrm{W},g} of
  [Equation 8](#eq-fs-ss) rewards a small within-type part. ReDeconv
  goes further and keeps the genes with the smallest coefficient of
  variation ([Lu et al. 2025, 14](#ref-luTranscriptomeSizeMatters2025));
  MuSiC’s tree-guided stage keeps genes with small intra-cluster
  variance ([Wang et al. 2019, 8](#ref-wangBulkTissueCell2019)). A panel
  chosen this way removes much of the within-type covariance that
  DeCovarT models, and the estimated \boldsymbol{\Sigma}\_{W,j} on that
  panel is close to diagonal for that reason, not because genes are
  conditionally independent
  ([3.2](https://bastienchassagnol.github.io/DeCovarT/articles/03-2-covariance-network-estimation.md)).
- **Weak marginal effects hide interactions.** Genes with weak marginal
  effects are dropped by every univariate screen, and gene pairs whose
  signal lies in their covariance, not in their means, are then never
  examined. Covariance-aware criteria
  ([Section 7.4.4](#sec-optimal-design),
  2.  can recover them only from a shortlist that still contains them.

Screening on marginal effects first is the practice that the design of
experiments justifies with three principles (Wu & Hamada 2021, §4.6)
([Wu and Hamada 2021](#ref-wuExperimentsPlanningAnalysis2021),
sec. 4.6). Effect sparsity says that few effects are active (Box & Meyer
1986) ([Box and Meyer
1986](#ref-boxAnalysisUnreplicatedFractional1986)). Effect hierarchy
says that main effects are more likely to be active than two-factor
interactions, and these more than higher-order ones. Effect heredity
says that an interaction is active only if one (weak heredity) or both
(strong heredity) of its parent main effects are active; it guides the
analysis of designs with complex aliasing (Hamada & Wu 1992) and the
priors of Bayesian variable selection with related predictors (Chipman
1996) ([Hamada and Wu 1992](#ref-hamadaAnalysisDesignedExperiments1992))
([Chipman 1996](#ref-chipmanBayesianVariableSelection1996)). The
marginality principle of linear models, that a model with an interaction
should contain the main effects it involves, is the model-building
counterpart (Nelder 1977) ([Nelder
1977](#ref-nelderReformulationLinearModels1977)).

- **Empirical support.** The principles were checked on published
  experiments: a meta-analysis of 113 factorial data sets (Li,
  Sudarsanam & Frey 2006) and a meta-analysis of response-surface
  experiments (Ockuly et al. 2017) ([Li et al.
  2006](#ref-liRegularitiesDataFactorial2006)) ([Ockuly et al.
  2017](#ref-ockulyResponseSurfaceExperiments2017)). Their estimated
  frequencies are not quoted here; they are to be read from the papers.
- **Methods built on heredity.** The lasso for hierarchical interactions
  enforces heredity as a constraint (Bien, Taylor & Tibshirani 2013),
  and interaction screening for ultrahigh-dimensional data searches
  interactions among the variables kept by a marginal screen (Hao &
  Zhang 2014) ([Bien et al.
  2013](#ref-bienLassoHierarchicalInteractions2013)) ([Hao and Zhang
  2014](#ref-haoInteractionScreeningUltrahigh2014)).
- **Counter-examples.** Sure independence screening misses variables
  that are marginally uncorrelated with the response but jointly
  important, which motivated its iterated version (Fan & Lv 2008).
  Genetic models can show epistasis with no main effect at all
  (Culverhouse et al. 2002). Differential networking describes genes
  whose connections change between conditions while their expression
  level does not (de la Fuente 2010) ([Fan and Lv
  2008](#ref-fanSureIndependenceScreening2008)) ([Culverhouse et al.
  2002](#ref-culverhousePerspectiveEpistasisLimits2002)) ([Fuente
  2010](#ref-delafuenteDifferentialExpressionDifferential2010)).

Heredity is an empirical regularity, a default assumption rather than a
theorem, and it fails precisely for covariance-only signal. A gene pair
whose types differ only in their correlation has no parent main effect,
so a marginal screen followed by a heredity-constrained search cannot
find it.

A practical check is to compare the distribution of v\_{gj}, and of the
off-diagonal entries of \boldsymbol{V}\_j, between the selected panel
and the genes that pass the presence gate.

## 7 Perspectives

### 7.1 Cross-sample consistency

Cross-sample consistency compares a gene across specimens, the subjects
or donors of the reference. It needs at least two specimens, so a
one-specimen reference cannot assess it.

- **Cross-subject variance (MuSiC).** MuSiC’s cross-subject consistency
  guards against the choice of subjects ([Wang et al. 2019,
  2](#ref-wangBulkTissueCell2019)). Its weights down-weight genes with a
  large cross-subject variance (Eq. 10, p. 7), and an optional gene- and
  subject-specific intercept absorbs subject effects (p. 7). With R\ge2
  donors this variance is the between-donor covariance
  \boldsymbol{\Sigma}\_{B,j} of
  [2.1](https://bastienchassagnol.github.io/DeCovarT/articles/02-1-single-cell-generative-optimisation.html#sec-one-replicate).
- **Pseudo-bulk differential expression.** `DESeq2`, `edgeR` or
  `limma`–voom on donor-level pseudo-bulks test a population contrast
  with donors as replicates ([Love et al.
  2014](#ref-loveModeratedEstimationFold2014a); [Crowell et al.
  2020](#ref-crowellMuscatDetectsSubpopulationspecific2020)). Appendix
  S6 uses them only for multi-donor references
  ([S6](https://bastienchassagnol.github.io/DeCovarT/articles/S6-feature-screening-scenario.html#sec-four-scores)).

Two cell lines profiled in one experiment are the closest available
analogue of two specimens; the reproducibility book has a sensitivity
analysis on the two cell lines at 48 h.

### 7.2 Cross-technology references

Two single-cell references of the same tissue from different
technologies (droplet against plate-based, single-cell against
single-nucleus) measure the same types with different gene-wise capture
efficiencies b_g. Their comparison needs no composition: the type means
can be compared type by type, so the range and discrepancy statistics of
[Section 4.2](#sec-fs-range-tail) reduce to differences
\hat{\tilde\mu}^{(1)}\_{gj}-\hat{\tilde\mu}^{(2)}\_{gj}, with both sides
estimated from cells. Genes whose ratio
\hat{\tilde\mu}^{(1)}\_{gj}/\hat{\tilde\mu}^{(2)}\_{gj} varies across
types are inconsistent between technologies whatever the scale; a ratio
constant across types is a gene-wise capture ratio, which MEAD’s model
absorbs. This needs a common annotation of the types in both references.

### 7.3 Dependent cells in a tissue

Assumption (A1) treats the cells of one bulk as independent. In a
tissue, neighbouring cells share a microenvironment, so the counts of a
gene in two neighbouring cells can be correlated. A neighbourhood graph
on the cells of a bulk, gene by gene, would then play the role of the
gene graph \mathcal{H} of [Section 4.2.2](#sec-fs-five-bounds). The
colouring argument of [Theorem 5](#thm-fs-nb-dep) applies unchanged to
the sum over cells: with the cells coloured into \chi_G classes of
mutually independent cells, the moment generating function of the bulk
total is bounded by the average over classes of products of per-cell
terms evaluated at \chi_Gu. The dependency-graph central limit theorem
of [Theorem 2](#thm-fs-dep-clt) applies in the same way. Spatial
transcriptomics would supply the graph; its maximal degree sets \chi_G.

### 7.4 Covariance-driven (post hoc) feature selection

The gate of tier (ii) runs before any covariance is estimated, gene by
gene, and uses no per-type characteristic beyond the labels. The
criteria below treat the panel \mathcal{G} as a subset-selection problem
on the full J-column signature and use the within-type covariance or
precision matrices, so they can run only after
\widehat{\boldsymbol{\Sigma}}\_{W,j} (or
\widehat{\boldsymbol{\Omega}}\_j) has been estimated on a shortlist
([3.2](https://bastienchassagnol.github.io/DeCovarT/articles/03-2-covariance-network-estimation.md)).
The likelihood of DeCovarT depends on \boldsymbol{\mu}\boldsymbol{p} and
on the covariance mixture, so this is the geometry of the model; it is
also why the stage is post hoc.

> **Note 5: Presence gate at the post hoc stage only (not implemented)**
>
> The presence gate costs information on rare cell types
> ([Section 2.3.1](#sec-fs-presence-rare)). One option applies the gate
> only at the post hoc stage (contrasts and ranking) and keeps the
> excluded genes in the deconvolution panel with a variance floor. This
> is a perspective, not an implemented part of DeCovarT.

> **Warning 2: Circularity**
>
> A panel optimised for DeCovarT’s own information makes DeCovarT’s
> later performance on that panel uninterpretable: a gain can come from
> the panel or from the model. A comparison with other methods must use
> a panel chosen without the model, such as the tier (ii) gate, or
> report both panels, and every covariance-driven step must be repeated
> inside the training folds
> ([S6](https://bastienchassagnol.github.io/DeCovarT/articles/S6-feature-screening-scenario.html#sec-cv-selection)).

#### 7.4.1 The ANOVA ratio is a screen, not the objective

Take J=2, one gene, the population model of DeCovarT
([1.2](https://bastienchassagnol.github.io/DeCovarT/articles/01-2-population-inference.html#sec-fisher-p))
and equal within-type variances \sigma_g^2. Then
y_g\sim\mathcal{N}\bigl(p\mu\_{g1}+(1-p)\mu\_{g2},\\\sigma_g^2
s(p)\bigr) with s(p)=p^2+(1-p)^2, and the Fisher information for p is

I_g(p) = \frac{\Delta_g^{2}}{s(p)} +
\frac12\Bigl(\frac{s'(p)}{s(p)}\Bigr)^{2}, \qquad
\Delta_g=\frac{\mu\_{g1}-\mu\_{g2}}{\sigma_g}. \tag{49}

The second term is the same for every gene, so I_g(p) is affine in
\Delta_g^2 with a positive slope. Computed on the scale of the model,
the one-way ANOVA ratio
F_g=\\\mathrm{SS}\_{\mathrm{B},g}/(J-1)\\/\\\mathrm{SS}\_{\mathrm{W},g}/(C-J)\\
estimates \Delta_g^2: F_g is non-central F\_{1,C-2} with non-centrality
\tilde C\Delta_g^{2}, \tilde C=C_1C_2/C, so
\operatorname{E}F_g\approx1+\tilde C\Delta_g^2 (exactly, a factor
\nu/(\nu-2) with \nu=C-2 multiplies this). Ranking genes by F_g
therefore ranks them by I_g(p) at every p, and with independent genes,
whose informations add, the top-ranked genes by F_g maximise the total
information \sum\_{g\in\mathcal{G}}I_g(p). The univariate ratio is a
screen; the objective for a panel is the Fisher information for
\boldsymbol{p} of the whole panel. The ratio ignores:

- **redundancy and collinearity.** Two genes that separate the same pair
  of types add little information together, and concatenated
  one-versus-rest lists inflate the condition number of
  \boldsymbol{\mu}\_{\mathcal{G}};
- **the covariance DeCovarT models.** With \sigma\_{g1}\ne\sigma\_{g2}
  the information depends on p through
  p^2\sigma\_{g1}^2+(1-p)^2\sigma\_{g2}^2, and with correlated genes the
  informations add only at isolated values of the correlation;
- **the count mean–variance relation**, unless the ratio is computed on
  residuals of a model with the right variance function
  ([Section 3.2](#sec-fs-omnibus)).

#### 7.4.2 Multivariate tests

A multivariate test would replace the G gene-wise nulls by one null on
the vector \boldsymbol{x}\_{\cdot c}. Two routes are often confused.

- **Gene-wise GEE is still gene-wise.** GEE extends the quasi-score to a
  vector of correlated observations, with a working covariance (Liang &
  Zeger 1986) ([Liang and Zeger
  1986](#ref-liangLongitudinalDataAnalysis1986)). Fitted once per gene,
  it still returns G p-values and still needs FDR control:
  correlation-aware inference does not remove multiplicity.
- **A joint test needs \boldsymbol{\Sigma}\_j.** A Hotelling or MANOVA
  test of equal type means on the panel uses the within-type covariance,
  which is high-dimensional when C_j is not much larger than
  \|\mathcal{G}\|, as for rare types
  ([3.2](https://bastienchassagnol.github.io/DeCovarT/articles/03-2-covariance-network-estimation.md)).
  With a regularised \widehat{\boldsymbol{\Sigma}}\_{W,j} such a test is
  possible on a shortlist, but its calibration is open. PERMANOVA
  ([Section 3.2.1](#sec-fs-calibration)) avoids the inverse covariance
  by permuting a sum of squared distances, and a module-level version of
  the label permutation is a candidate.

##### 7.4.2.1 Variance-weighted condition number

With gene-wise uncertainties \tau_g^2 (biological, sampling and optional
reference-to-bulk discrepancy), standardise the rows and evaluate the
conditioning in the (J-1)-dimensional contrast space induced by
\sum_jp_j=1:

\kappa_2\bigl(\boldsymbol{T}\_{\mathcal{G}}^{-1/2}\boldsymbol{\mu}\_{\mathcal{G}}\boldsymbol{K}\bigr),
\qquad
\boldsymbol{T}\_{\mathcal{G}}=\operatorname{diag}(\tau_g^2)\_{g\in\mathcal{G}},
\tag{50}

where the J\times(J-1) matrix \boldsymbol{K} has orthonormal columns
orthogonal to \mathbf{1}. Unweighted \kappa_2 can favour quiet but
biased genes. [Equation 50](#eq-weighted-kappa) is the square root of
the condition number of the information of
[Section 7.4.4](#sec-optimal-design) with a diagonal covariance, so it
still misses the covariance-only regime in which DeCovarT identifies
types whose means agree
([1.2](https://bastienchassagnol.github.io/DeCovarT/articles/01-2-population-inference.html#sec-identifiability)).

#### 7.4.3 Spectral entropy of a covariance (Unico)

Unico quantifies “the amount of signal coming from the covariance
structure of a given gene” by the von Neumann entropy of the normalised
J\times J matrix of correlations between cell types of that gene \[Z. J.
Chen et al. ([2025](#ref-chenUnicoUnifiedModelCell2025)), pp. 19–20;
review in
[5.1](https://bastienchassagnol.github.io/DeCovarT/articles/05-1-review-distribution-aware.html#sec-unico)\].
The covariance is taken across samples of the cell-type-specific levels
of the gene. The paper prints no formula. Let \boldsymbol{R}\_g be that
correlation matrix, with eigenvalues \lambda_1,\dots,\lambda_J. A von
Neumann entropy needs a matrix of unit trace, and
\operatorname{tr}\boldsymbol{R}\_g=J, so we read the definition as (our
reading)

H^{\mathrm{vN}}\_g =-\sum\_{h=1}^{J}\tilde\lambda_h\log\tilde\lambda_h
=\log J-\frac1J\sum\_{h=1}^{J}\lambda_h\log\lambda_h, \qquad
\tilde\lambda_h=\frac{\lambda_h}{\operatorname{tr}\boldsymbol{R}\_g}=\frac{\lambda_h}{J},
\tag{51}

with 0\log0=0. The superscript separates it from the specificity entropy
H_g of [Equation 1](#eq-gini). The \tilde\lambda_h form a probability
vector, so 0\le H^{\mathrm{vN}}\_g\le\log J. The maximum \log J is
reached if and only if every \lambda_h=1, that is
\boldsymbol{R}\_g=\boldsymbol{I}. The minimum 0 is reached if and only
if \boldsymbol{R}\_g has rank one, that is all cross-type correlations
equal \pm1. The paper scales the values “to the range \[0,1\]” because
the entropy is bounded by a number that depends on the number of cell
types (p. 20); dividing by \log J does this.

Unico states that “High entropy corresponds to cases where no
substantial cell-type covariance structure exists, and low entropy
indicates strong positive or negative correlations between cell types”
(p. 20). A bound makes this precise (our remark). The Shannon entropy is
at least the Rényi entropy of order 2, -\log\sum_h\tilde\lambda_h^{2},
and
\sum_h\tilde\lambda_h^{2}=\operatorname{tr}(\boldsymbol{R}\_g^{2})/J^{2}.
With \overline{\rho^{2}}\_g the mean squared off-diagonal correlation,

H^{\mathrm{vN}}\_g\\\ge\\\log\frac{J}{1+(J-1)\\\overline{\rho^{2}}\_g}.
\tag{52}

Small correlations force a high entropy. A low entropy therefore
requires large correlations on average.

**How Unico uses it.** The entropy stratifies genes for evaluation; it
does not filter them. “Throughout our evaluation of the deconvolution
results, we grouped genes into high- and low-entropy groups”, with the
split at the median (p. 20). Fig. 1b shows the normalised entropy over
“the top 10,000 most highly expressed genes in scRNA-seq from PBMC”
(p. 2). On PBMC pseudo-bulks “the improvement of Unico is more
pronounced in genes that exhibit strong cell-type covariance structure
(low-entropy genes; average correlation improvement of 20.0%) compared
to high-entropy genes (average improvement of 14.9%)” (p. 6). Unico
keeps every gene; its benchmark gene sets are random or chosen by
variance (pp. 5, 7, 19). Reading the entropy as a gene filter would go
beyond the paper.

**The analogue for DeCovarT.** DeCovarT treats the cells of different
types as independent, so the J\times J cross-type correlation of a gene
is \boldsymbol{I}. Its entropy is the maximum \log J for every gene, and
the criterion carries no information there. Unico’s cross-type
covariance is a between-sample quantity: it is closest to the
between-donor covariance \boldsymbol{\Sigma}\_{B,j} of
[2.1](https://bastienchassagnol.github.io/DeCovarT/articles/02-1-single-cell-generative-optimisation.html#sec-one-replicate),
extended across types (our remark). The covariance DeCovarT does model
is the within-type covariance across genes. The analogue is then the
entropy [Equation 51](#eq-fs-vn-entropy) of the
\|\mathcal{G}\|\times\|\mathcal{G}\| within-type correlation
\boldsymbol{R}\_j of \widehat{\boldsymbol{\Sigma}}\_{W,j} restricted to
the panel, with J replaced by \|\mathcal{G}\| (our remark). Its
exponential \exp H^{\mathrm{vN}}(\boldsymbol{R}\_j) is the effective
rank of \boldsymbol{R}\_j ([Roy and Vetterli
2007](#ref-royEffectiveRankMeasure2007)): it equals \|\mathcal{G}\| for
independent genes and 1 for a single module of perfectly correlated
genes. A low entropy means a few strong shared modules, hence few
effective directions in type j.

- **Against \kappa_2.** The condition number uses the two extreme
  singular values of the mean matrix. The entropy uses the whole
  spectrum of a correlation matrix. Applied to \boldsymbol{R}\_j,
  \kappa_2 flags one near-null direction, and the entropy measures how
  evenly the variance spreads over all directions (our remark).
- **Against D-optimality.**
  \log\det\boldsymbol{R}\_j=\sum_h\log\lambda_h is also a function of
  the whole spectrum. With the trace fixed at \|\mathcal{G}\|, both
  \log\det and the entropy are largest at
  \boldsymbol{R}\_j=\boldsymbol{I} and decrease as the spectrum spreads
  (our remark). This does not make a low entropy bad for DeCovarT. The
  criteria of [Section 7.4.4](#sec-optimal-design) score the information
  for \boldsymbol{p}, not \boldsymbol{R}\_j, and in the example of
  [Figure 10](#fig-dea-design) a correlation of 0.8 raises \det I. What
  separates types is the difference between \boldsymbol{R}\_j and
  \boldsymbol{R}\_\ell, which the overlap \bar\varpi of 2 measures; a
  low entropy in each type is not enough.

The entropy uses no deconvolution fit, so the circularity of
[Warning 2](#wrn-fs-circularity) does not apply to it (our remark). It
still needs \widehat{\boldsymbol{\Sigma}}\_{W,j} on a shortlist, so it
is post hoc like the other criteria of this section.

#### 7.4.4 Fisher information for \boldsymbol{p}: D-, E- and A-optimality

For a panel \mathcal{G}, restrict the rows of \boldsymbol{\mu} and the
rows and columns of \boldsymbol{\Sigma}\_j to \mathcal{G} and compute
I\_{\mathcal{G}}(\boldsymbol{p}) from [1.2, Eq. for
I(\boldsymbol{p})](https://bastienchassagnol.github.io/DeCovarT/articles/01-2-population-inference.html#sec-fisher-p),
in J-1 free coordinates \boldsymbol\theta with
\boldsymbol{p}=\boldsymbol{p}\_0+\boldsymbol{K}\boldsymbol\theta.

For J=2 the information is a scalar. Under the single-cell model with a
common within-type covariance it is
n_i\boldsymbol\Delta^{\top}\boldsymbol{\Sigma}\_W^{-1}\boldsymbol\Delta,
\boldsymbol\Delta=\boldsymbol\mu\_{\cdot1}-\boldsymbol\mu\_{\cdot2}, the
squared Mahalanobis distance between the two type means, as in the
CardamomOT comparison note (section “DeCovarT”); every criterion below
then ranks panels by that distance. From J=3 on, I\_{\mathcal{G}} is a
matrix and the criteria differ. Because
\boldsymbol{\Sigma}(\boldsymbol{p}) depends on \boldsymbol{p}, a panel
is scored over a composition grid \mathcal{P}\subset\Delta^{J-1}
(balanced, rare-type, sparse and near-collinear compositions), and the
classical criteria ([Atkinson and Donev
1992](#ref-atkinsonOptimumExperimentalDesigns1992); [Pukelsheim
2006](#ref-pukelsheimOptimalDesignExperiments2006)) become

\max\_{\mathcal{G}}\min\_{\boldsymbol{p}\in\mathcal{P}} \log\det
I\_{\mathcal{G}}(\boldsymbol{p}) \\ \text{(robust D)}, \qquad
\max\_{\mathcal{G}}\min\_{\boldsymbol{p}\in\mathcal{P}}
\lambda\_{\min}\bigl(I\_{\mathcal{G}}(\boldsymbol{p})\bigr) \\
\text{(E)}, \qquad
\min\_{\mathcal{G}}\max\_{\boldsymbol{p}\in\mathcal{P}}
\operatorname{tr}I\_{\mathcal{G}}(\boldsymbol{p})^{-1} \\ \text{(A)}.
\tag{53}

D-optimality shrinks the volume of the confidence ellipsoid for
\hat{\boldsymbol{p}} and can leave one weak contrast; E-optimality
shortens its longest axis, the worst contrast; A-optimality minimises
the average variance.

The D-ranking does not depend on the basis \boldsymbol{K}, since \det
I\_{\boldsymbol{K}\boldsymbol{B}}=(\det\boldsymbol{B})^2\det
I\_{\boldsymbol{K}}. The E- and A-rankings do: they are basis-free only
when computed on
\operatorname{Cov}\hat{\boldsymbol{p}}=\boldsymbol{K}I\_{\boldsymbol{K}}^{-1}\boldsymbol{K}^{\top},
which amounts to an orthonormal \boldsymbol{K}. In the raw coordinates
(p_1,p_2), which drop the last type, the E-ranking of two panels can
reverse.

**Common covariance.** With
\boldsymbol{\Sigma}\_{W,j}=\boldsymbol{\Sigma}\_W for every type, the
covariance mixture
\sum_jp_j\boldsymbol{\Sigma}\_{W,j}=\boldsymbol{\Sigma}\_W does not
depend on \boldsymbol{p} and

I\_{\mathcal{G}} =
n_i\\\boldsymbol{K}^{\top}\boldsymbol{M}\_{\mathcal{G}}^{\top}\boldsymbol{\Sigma}\_W^{-1}\boldsymbol{M}\_{\mathcal{G}}\boldsymbol{K},
\tag{54}

with \boldsymbol{M}\_{\mathcal{G}} the \|\mathcal{G}\|\times J matrix of
type means. If \boldsymbol{\Sigma}\_W=\boldsymbol{I},
I\_{\mathcal{G}}=n_i\boldsymbol{A}^{\top}\boldsymbol{A} with
\boldsymbol{A}=\boldsymbol{M}\_{\mathcal{G}}\boldsymbol{K}: D-optimality
maximises the squared Gram volume of the contrasted mean columns, and
\kappa_2(I\_{\mathcal{G}})=\kappa_2(\boldsymbol{A})^2, the criterion of
[Section 7.4.2.1](#sec-weighted-kappa).

**Example.** Take J=3 types and two candidate panels of three genes with
unit variances ([Figure 10](#fig-dea-design)). In panel A the three
genes have type means (4,2,2), (4,2,0) and (2,1,4); in panel B, (2,4,2),
(0,2,4) and (0,2,3). With independent genes, panel A wins on the three
criteria (n_i=1, orthonormal \boldsymbol{K}: \det I=116/3 against 104/3,
\lambda\_{\min}=3.18 against 2.76, \operatorname{tr}I^{-1}=23/58 against
23/52). A correlation of 0.8 between genes 1 and 3 of panel A raises
\det I to 60, so D still prefers A, but lowers \lambda\_{\min} to 2.05
and raises \operatorname{tr}I^{-1} to 47/90, so E and A prefer B. The
correlation sharpens one contrast and blurs the other: the ellipse
shrinks in area and lengthens. A univariate screen sees neither change,
since the marginal law of each gene is the same in both cases.

![Three panels under a formula box. Panels a and b show a triangle for
the three-type simplex with two confidence ellipses at its centre. In
panel a the blue ellipse of panel A lies inside the orange ellipse of
panel B. In panel b the blue ellipse of correlated panel A is thinner
but longer than the orange one. Panel c is a dot plot: with independent
genes the three criteria D, E and A all favour panel A; with correlated
genes D favours A while E and A favour
B.](figures/fig_03_1_dea_design.svg)

Figure 10: D-, E- and A-optimal choice between two gene panels (J=3
types, three genes each, unit variances, n_i=25). (a) 95 % confidence
ellipses of \hat{\boldsymbol{p}} on the simplex plane at
\boldsymbol{p}=(1/3,1/3,1/3) with independent genes: panel A (blue)
against panel B (orange). (b) Correlation 0.8 between genes 1 and 3 of
panel A: its ellipse (blue) is smaller in area but longer; dashed grey,
panel A with independent genes. (c) Log advantage of panel A over panel
B for each criterion (positive favours A). Numbers: ledger V18d; code:
`scripts/theory_illustrations/fig_03_1_dea_design.R`.

This objective needs \widehat{\boldsymbol{\Sigma}}\_{W,j} on the
candidate genes, hence the covariance estimation of
[3.2](https://bastienchassagnol.github.io/DeCovarT/articles/03-2-covariance-network-estimation.md)
on a shortlist that tier (ii) has already produced. The search itself
(greedy exchange, NSGA-II) and its settings are in
[S6](https://bastienchassagnol.github.io/DeCovarT/articles/S6-feature-screening-scenario.html#sec-pareto-nsga2).

#### 7.4.5 Pareto search

`AutoGeneS` optimises two mean-only objectives with a genetic algorithm
([Section 1.2](#sec-fs-all-vs-all)). For DeCovarT the objectives are
\kappa_2(\boldsymbol{\mu}\_{\mathcal{G}}) (mean geometry) and the
average pairwise overlap \bar\varpi of the type laws
\mathcal{N}(\boldsymbol{\mu}\_{\cdot j},\boldsymbol{\Sigma}\_j)
restricted to \mathcal{G} ([Melnykov et al.
2012](#ref-melnykovMixSimPackageSimulating2012), [2024](#ref-R-MixSim)).
The overlap and the other separation measures (Hellinger, Bhattacharyya,
Jeffreys, affine-invariant distance) are defined in
[4.2](https://bastienchassagnol.github.io/DeCovarT/articles/04-2-distances-overlap-metrics.html#sec-overlap-tv);
unlike the `AutoGeneS` objectives they use both means and covariances. A
Pareto front of non-dominated panels is reported instead of one weighted
score ([Mersmann 2024](#ref-R-mco)); the planned optimiser is NSGA-II
via `mco::nsga2()`, with genes encoded as a mask in
\[0,1\]^{\|\mathcal{G}\_0\|} and thresholded to a target size.

> **Note 6: A third objective specific to DeCovarT (proposal)**
>
> The robust D- or E-criterion of [Equation 53](#eq-optimal-design) is a
> third objective, best used to choose among non-dominated panels. The
> two kinds of criteria need not agree: overlap measures how well the
> type laws can be told apart, Fisher information how well
> \boldsymbol{p} can be estimated. None of the reviewed methods uses the
> information for \boldsymbol{p} to choose genes
> ([Table 2](#tbl-fs-review)).

#### 7.4.6 Seeds and Markov boundaries

A panel can also grow from a few seeds (strong markers, genes with a
large contribution to I\_{\mathcal{G}}) by their neighbours in a fitted
graphical model of one type. A Markov blanket of gene g is any set that
makes g conditionally independent of the other genes; a Markov boundary
is a minimal blanket. For a positive distribution the boundary is unique
and equals the neighbour set of g in the minimal undirected I-map
([Pearl 1988](#ref-pearlProbabilisticReasoningIntelligent1988); [Koller
and Friedman 2009](#ref-kollerProbabilisticGraphicalModels2009)). In a
Gaussian graphical model these are the genes g' with \omega\_{gg'}\ne0
in \boldsymbol{\Omega}\_j ([Bolin et al.
2026](#ref-bolinExplicitLinkGraphical2026)), *if* the fitted graph is
taken as the minimal I-map. The construction uses undirected separation;
directed d-separation, with its colliders, belongs to DAGs and is a
different operation ([Figure 11](#fig-u-vs-dsep)). Boundary expansion
can reintroduce collinear means, so the expanded set returns to the
Pareto stage.

![](figures/markov_boundary_vs_dseparation.png)

Figure 11: Undirected Markov boundary versus directed Markov blanket:
left, neighbours of target g in a GGM; right, parents, children and
spouses in a DAG under d-separation.

Genes that change neighbourhood between types (differential networks,
`INDEED`, D-trace, cooperative penalties) are a further source of
candidates. Their theory is in [3.2, joint and differential
networks](https://bastienchassagnol.github.io/DeCovarT/articles/03-2-covariance-network-estimation.html#sec-cov-structured);
on one specimen their permutation nulls are technical nulls
([Warning 1](#wrn-fs-estimand)).

### 7.5 Continuous states

Many tissues, gastruloids included, are continua rather than discrete
types. A J-column signature is then a piecewise approximation of an
archetype geometry ([Hart et al.
2015](#ref-hartInferringBiologicalTasks2015)) or a potency axis ([Gulati
et al. 2020](#ref-gulatiSinglecellTranscriptionalDiversity2020)), and
the condition number of the means is large by construction. Scores along
inferred latent axes, and Fisher information evaluated on continuous
components, are open directions; hierarchical panels (lineage, then
subtype) remain the pragmatic choice ([Wang et al.
2019](#ref-wangBulkTissueCell2019)).

### 7.6 Mechanistic priors

Prior-knowledge networks can annotate a statistically chosen panel or
add soft coverage constraints. `CARNIVAL` contextualises a prior network
from expression footprints by integer programming ([Liu et al.
2019](#ref-liuFromExpressionFootprints2019)); `CORNETO` estimates a
shared backbone plus type-specific edges across samples ([Rodriguez-Mier
et al. 2025](#ref-rodriguezMierUnifyingMultisample2025)). Their outputs
depend on the prior network and are hypotheses; they do not replace the
criteria of [Section 7.4](#sec-fs-multivariate). CardamomOT makes the
same point about its own input: the selected gene set acts as prior
information ([Maugé and Ventre 2026,
27](#ref-maugeCardamomOTMechanisticOptimal2026)).

### 7.7 Validation agenda

Two checks remain open.

- **Partial nulls.** A global permutation of the labels does not
  necessarily give the null law of a contrast when some cell types
  differ and others do not. Simulate for example A=B with C different,
  or A equal to the mean of B and C while B and C differ, and check the
  error control of the whole hierarchical procedure.
- **Lineage and time are confounded.** In the Suppinger reference, the
  cell line is confounded with the time point (B-S and SBR at 48 h, SBR
  alone at 72 h, B-S alone at 96 h), so a comparison across time points
  also compares lines. Cells of one specimen are not independent
  biological replicates ([Zimmerman et al.
  2021](#ref-zimmermanPracticalSolutionPseudoreplication2021); [Squair
  et al. 2021](#ref-squairConfrontingFalseDiscoveries2021)); the
  procedure says which genes separate the cell types of this reference,
  not that the differences replicate in other specimens. Independent
  replicates would allow a pseudo-bulk validation per specimen and cell
  type.

## 8 Appendix

### 8.1 Which type drives the effect: post hoc inference

The omnibus tests of [Section 3.2](#sec-fs-omnibus) ask whether gene g
varies across the J types of one slot. They do not say which type
carries the difference. This section defines the follow-up hypotheses,
the error rate controlled, and the procedures dropped. The application
to the Suppinger reference is in the appendix of the feature-selection
chapter of the reproducibility book.

**Two hypotheses per gene and type.** With \eta\_{gj}=\log\mu\_{gj} the
log-mean of type j (the coefficient of a cell-means NB model,
[Equation 9](#eq-fs-nb-main) without intercept),

\Delta\_{gj}=\eta\_{gj}-\frac{1}{J-1}\sum\_{k\neq j}\eta\_{gk}, \qquad
A\_{gj}:\\ \Delta\_{gj}\>0, \qquad B\_{gj}:\\ \eta\_{gj}-\eta\_{gk}\>0\\
\\ \forall k\neq j . \tag{55}

- A\_{gj} (enrichment) compares type j with the equal-weighted average
  of the other types on the log scale, that is with their geometric
  mean. Equal weights make the contrast a property of the types, not of
  how many cells of each type were captured; a cell-weighted average
  would change with the composition of the slot. At 48 h, a mean
  weighted by cell counts would compare each type almost only with the
  epiblast, the largest type.
- B\_{gj} (unique superiority) is the stronger claim. It implies
  A\_{gj}, since the average of the J-1 positive differences is
  positive; the converse fails (means 10, 8, 1, 1 make both of the first
  two types enriched, and only the first one superior).
- With threshold \delta=0, the intersection of the J nulls
  \Delta\_{gj}\le0 is the omnibus null \eta\_{g1}=\cdots=\eta\_{gJ} (the
  \Delta\_{gj} sum to zero), so the omnibus test is the natural screen.
  With \delta\>0 that is no longer true, and the screen must be built
  from the directional p-values themselves, for example \min(1,J\min_j
  p\_{gj}).

**p-values.** For a fixed j, the intersection–union p-value of B\_{gj}
is the largest of the one-sided pairwise p-values, with no correction
across the competitors k (Berger 1982) ([Berger
1982](#ref-bergerMultiparameterHypothesisTesting1982)):

p^{B}\_{gj}=\max\_{k\neq j}p\_{gjk}, \qquad p\_{gjk}\\ \text{one-sided
for}\\ \eta\_{gj}-\eta\_{gk}\>0 . \tag{56}

Each omnibus test has its own post hoc family:

| Omnibus test | Contrast statistic | Reference |
|----|----|----|
| Likelihood ratio | Wald z on the NB coefficients; for a one-way design \operatorname{Var}\hat\eta\_{gj}=1/\sum\_{c\in j}w\_{gc} with w\_{gc}=m\_{gc}/(1+\phi_g m\_{gc}), \phi_g=1/\psi_g ([Equation 57](#eq-fs-nb-fisher)) | normal |
| Quasi-likelihood F | contrast F with the shrunk dispersion (`glmGamPoi::test_de(contrast =)`) | F\_{1,\\\cdot}, one-sided by sign |
| ANOVA, shifted log | t with the pooled residual variance; Tukey’s HSD for all pairs | t\_{C-J} |
| Permuted Welch G | Welch t per contrast on the Pearson residuals of M_0 (the Games–Howell statistic) | the same B label permutations |

Table 8: Post hoc families of the four omnibus tests.

For the NB fit with offset \log s_c and cell-means design, the Fisher
information of \eta\_{gj} is diagonal across types:

\mathcal{I}(\eta\_{gj})=\sum\_{c\in j}\frac{m\_{gc}}{1+\phi_g m\_{gc}},
\qquad m\_{gc}=s_c\\e^{\eta\_{gj}} . \tag{57}

`emmeans` gives the same contrasts from these coefficients and this
covariance: `contrast(method = "del.eff", side = ">")` for A and
`"pairwise"` for B ([Lenth 2026](#ref-emmeans)).

**Error rate: stage-wise, gene first.** The reporting unit is the gene.
Stage 1 screens genes with the omnibus test at Benjamini–Hochberg level
q; R of the G tested genes pass. Stage 2 tests the 2J hypotheses of each
screened gene with a family-wise procedure at

\alpha_I=q\\\frac{R}{G}. \tag{58}

This controls the overall false discovery rate over genes, the expected
share of reported genes for which at least one claim (screen or
confirmation) is false (Heller et al. 2009; Van den Berge et al. 2017,
`stageR`) ([Heller et al. 2009](#ref-hellerFlexibleTwoStage2009)) ([Van
den Berge et al. 2017](#ref-vandenbergeStagerGeneralStage2017)). It is a
false discovery rate over genes; within a gene the error is family-wise.
Two simpler designs are reported beside it: Holm on the J enrichment
hypotheses only (`stageR`’s Holm adjustment), and one Benjamini–Hochberg
over all gene \times type enrichment p-values, which controls the share
of false (gene, type) pairs instead.

**Within a gene: a graphical procedure.** Bretz et al. (2009) write a
family-wise procedure as a graph: each hypothesis has a weight, a
rejected hypothesis passes its weight along the edges, and the procedure
is a shortcut of a closed test ([Bretz et al.
2009](#ref-bretzGraphicalApproachSequentially2009)). Here
([Figure 12](#fig-fs-posthoc-graph)) each A\_{gj} starts with weight 1/J
and passes all of it to B\_{gj} (a fixed sequence, logical because B
implies A), and each B\_{gj} passes its weight equally to the other
enrichment hypotheses. With no edge into the B layer the procedure is
Holm on the A family. `graphicalMCP::graph_test_shortcut()` runs it ([Xi
and Brockmann 2026](#ref-graphicalMCP)).

![Graph with three blue boxes A1, A2, A3 in a top row, each labelled
with weight one third, and three grey boxes B1, B2, B3 below, each with
weight zero. A solid arrow of weight one goes from each A down to the B
of the same type. Dashed arrows of weight one half go from each B up to
the two other A boxes.](figures/tikz/fig-fs-posthoc-graph.svg)

Figure 12: Within-gene graph for J=3 types. Enrichment hypotheses A_j
(blue, initial weight 1/3) pass their weight to the unique-superiority
hypothesis B_j of the same type (weight 1, a fixed sequence); each B_j
passes its weight to the two other enrichment hypotheses (weight 1/2).
The graph is tested at the stage-wise level \\alpha_I of
[Equation 58](#eq-fs-alpha-stage).

The direction of the test depends on the aim
([Table 9](#tbl-fs-posthoc-direction)).

| Aim                                | Approach                        |
|------------------------------------|---------------------------------|
| Gene selection for deconvolution   | Two-sided or omnibus            |
| Positive biological programmes     | One-sided                       |
| Loss of transcriptional programmes | One-sided, negative             |
| Very specific markers              | Comparison with each other type |

Table 9: Test direction by aim.

**Two-sided variant.** A\_{gj} and B\_{gj} look for genes *above* the
other types only; a type marked by the loss of a gene is missed. The
two-sided hypotheses keep the same contrasts:

A^{(2)}\_{gj}:\\ \Delta\_{gj}\neq0, \qquad B^{(2)}\_{gj}:\\
\operatorname{sign}(\eta\_{gj}-\eta\_{gk})=\operatorname{sign}(\Delta\_{gj})\neq0\\
\\ \forall k\neq j , \tag{59}

that is, type j is above every other type or below every other type.
p^{A(2)}\_{gj} is the two-sided p-value of the contrast;
p^{B(2)}\_{gj}=\max\_{k\neq j}p^{(2)}\_{gjk} over the two-sided pairwise
p-values, set to 1 when a pairwise estimate has the other sign. Since
\Delta\_{gj} is the mean of the J-1 differences, B^{(2)}\_{gj} implies
A^{(2)}\_{gj} with the same sign, so the graph of
[Figure 12](#fig-fs-posthoc-graph) and the level \alpha_I carry over
unchanged; the sign of a rejected two-sided hypothesis is read from the
estimate. No fold-change threshold enters the tests (\delta=0, so the
omnibus screen stays valid); a threshold such as
\|\log_2\mathrm{FC}\|\ge1 is applied afterwards to report a panel and is
drawn on the volcano plots only. For the permutation family,
\|t^{\*}\|\ge\|t\| is counted on the same label permutations as the
one-sided test.

**Scope of the guarantee.** Cells of one specimen are not independent
biological replicates; the tests generalise to new cells of that
specimen, not to new specimens ([Zimmerman et al.
2021](#ref-zimmermanPracticalSolutionPseudoreplication2021); [Squair et
al. 2021](#ref-squairConfrontingFalseDiscoveries2021)). Labels must be
fixed before the counts are tested
([Section 3.2.1](#sec-fs-calibration)). At 48 h the analytic tests are
anti-conservative under permuted labels because the type mix differs
between the two cell lines; only the permutation family is calibrated
there.

**Strategies considered and dropped.**

| Strategy | Why it is not used |
|----|----|
| Tukey’s HSD on counts or on Pearson residuals | Tukey assumes normal errors with one common variance; counts are NB with a mean-dependent variance. Kept only for the ANOVA family, on the shifted log. |
| BH within each contrast, then BH again across contrasts | Adjusts twice and leaves no stated error rate; adjust the raw p-values once, over a family named in advance. |
| “Top type against runner-up” with an ordinary one-sided p | The two types are chosen on the same data; the p-value ignores the selection and is anti-conservative. B\_{gj} for every j replaces it. |
| \delta\>0 with the equality omnibus as screen | The omnibus null is then no longer the intersection of the directional nulls; use a screen built from the directional p-values. |
| Selective FDR over families (Benjamini & Bogomolov 2014) | Controls an average error over selected families, a different criterion from the gene-level OFDR; kept as a comparison only ([Benjamini and Bogomolov 2014](#ref-benjaminiSelectiveInferenceMultiple2014)). |
| IHW, AdaPT (covariate-weighted FDR) | Gain power from a covariate independent of the null p-value; with one mean-expression covariate shared by the J correlated contrasts of a gene the condition needs checking ([Ignatiadis et al. 2016](#ref-ignatiadisDataDrivenHypothesis2016)). |
| Local fdr, Kerfdr, `ashr` | Posterior quantities for ranking and shrinkage, not a frequentist FDR on the claims; `ashr`’s local false sign rate is an option for effect reporting ([Stephens 2016](#ref-stephensFalseDiscoveryRates2016)). |
| Knockoffs | Select genes that predict the type given the other genes, a conditional question, not a marginal type effect per gene. A group version on gene modules or enriched gene sets is a perspective ([Barber and Candès 2015](#ref-barberControllingFalseDiscovery2015)). |

Table 10: Post hoc strategies considered and dropped.

### 8.2 Empirical Bayes and DESeq2: shrinkage and all-zero types

A cell type that is entirely zero for a gene is common in bulk
differential expression (a gene switched off by a knock-out, a
tissue-specific gene). DESeq2 ([Love et al.
2014](#ref-loveModeratedEstimationFold2014a)) handles it by borrowing
information from the other genes. This section describes that machinery
and how it transposes to DeCovarT.

**Definition 1 (Empirical Bayes)** Let \beta_1,\ldots,\beta_G be one
parameter per gene, observed through estimates \hat\beta_g of law
p(\hat\beta_g\mid\beta_g), with a common prior g(\cdot\\;\eta) of
unknown hyperparameter \eta. The empirical Bayes approach estimates \eta
over all genes by maximising the marginal likelihood

\hat\eta=\arg\max\_{\eta}\\ \prod\_{g=1}^{G}\int
p(\hat\beta_g\mid\beta)\\g(\beta;\eta)\\\mathrm{d}\beta , \tag{60}

then applies Bayes’ rule to each gene with g(\cdot\\;\hat\eta) ([Efron
and Morris 1973](#ref-efronSteinSEstimation1973)). Information is
borrowed across genes, not across the groups of one gene.

**The DESeq2 model.** With g the gene, c the sample and x\_{cr} the
design matrix,

x\_{gc}\sim\mathrm{NB}(\mu\_{gc},\alpha_g),\qquad
\mu\_{gc}=s\_{c}\\q\_{gc},\qquad \log_2 q\_{gc}=\sum_r
x\_{cr}\beta\_{gr}, \tag{61}

where \alpha_g=1/\psi_g is the DESeq2 dispersion. It is common to all
groups of a gene, so a group without variance does not make it
degenerate as long as the other groups vary. It is then shrunk towards a
trend shared by genes of similar mean expression \bar\mu_g:

\log\alpha_g\sim\mathcal{N}\bigl(\log\alpha\_{\mathrm{tr}}(\bar\mu_g),\\\sigma_d^{2}\bigr),
\qquad \alpha\_{\mathrm{tr}}(\bar\mu)=a_0+\frac{a_1}{\bar\mu}. \tag{62}

The gene-wise estimate maximises the Cox–Reid adjusted profile
likelihood ([Cox and Reid
1987](#ref-coxParameterOrthogonalityApproximate1987)), and the final
value is the maximum a posteriori. A gene whose estimate lies more than
two residual standard deviations above the trend keeps its own estimate,
and a floor of 10^{-8} prevents a null dispersion. The procedure is
empirical Bayes ([Definition 1](#def-fs-empirical-bayes)).

**Contrast between two types (Wald test).** For an all-zero group the
maximum-likelihood estimate of its coefficient diverges to -\infty.
DESeq2 adds no pseudocount. By default the coefficients are fitted under
a very wide normal prior (standard deviation 1,000 on the \log_2 fold
change), which keeps the estimate finite but huge, with a huge standard
error. The Wald z and the log fold change then say nothing, and
`results()` sets the log fold change to 0 only when both compared groups
are zero. Three shrinkage rules for the log fold change are offered, all
empirical Bayes.

- `normal`, the 2014 version:
  \beta\_{gr}\sim\mathcal{N}(0,\sigma_r^{2}), with \sigma_r fitted on
  the upper 5 % quantile of \lvert\hat\beta\_{gr}\rvert.
- `apeglm` ([Zhu et al. 2019](#ref-zhuHeavyTailedPrior2019)), a
  heavy-tailed Cauchy prior and the posterior mode:
  \beta\_{gk}\sim\mathrm{Cauchy}(0,S_k), \qquad
  \tilde{\boldsymbol\beta}\_g=\arg\max\_{\boldsymbol\beta}\Bigl\\\ell_g(\boldsymbol\beta)+\sum_k\log
  p(\beta_k;S_k)\Bigr\\, \tag{63} where \ell_g is the NB log-likelihood
  of the gene and the scale S_k is estimated from the estimates of all
  genes. A Laplace approximation gives the posterior standard deviation.
  The heavy tails leave a large, well-estimated effect almost intact and
  pull a poorly estimated effect towards 0.
- `ashr` ([Stephens 2016](#ref-stephensFalseDiscoveryRates2016)) uses
  only the estimate \hat\beta_g and its standard error \hat s_g, with a
  prior that is unimodal at 0: a mixture of a point mass at 0 and
  Gaussians on a fixed grid \sigma_1\<\cdots\<\sigma_K: \begin{aligned}
  \hat\beta_g\mid\beta_g&\sim\mathcal{N}(\beta_g,\hat s_g^{2}), \qquad
  g(\cdot\\;\boldsymbol\pi)=\pi_0\\\delta_0+\sum\_{k=1}^{K}\pi_k\\\mathcal{N}(0,\sigma_k^{2}),\\
  \hat{\boldsymbol\pi}&=\arg\max\_{\boldsymbol\pi}\prod\_{g}\sum\_{k=0}^{K}\pi_k\\\mathcal{N}\bigl(\hat\beta_g;0,\sigma_k^{2}+\hat
  s_g^{2}\bigr) \quad(\sigma_0=0),\\
  \mathbb{E}(\beta_g\mid\hat\beta_g)&=\sum\_{k=1}^{K}w\_{gk}\\\frac{\sigma_k^{2}}{\sigma_k^{2}+\hat
  s_g^{2}}\\\hat\beta_g, \qquad
  w\_{gk}\propto\hat\pi_k\\\mathcal{N}\bigl(\hat\beta_g;0,\sigma_k^{2}+\hat
  s_g^{2}\bigr). \end{aligned} \tag{64} The weights w\_{gk} are
  normalised over k=0,\ldots,K; the point mass at 0 contributes nothing
  to the mean. The local false sign rate is
  \mathrm{lfsr}\_g=\min\\\Pr(\beta_g\ge0\mid\hat\beta_g),\Pr(\beta_g\le0\mid\hat\beta_g)\\.

For an all-zero group, \hat s_g explodes, the factor
\sigma_k^{2}/(\sigma_k^{2}+\hat s_g^{2}) tends to 0 and the log fold
change is pulled towards 0. Shrinkage makes the contrast finite by
declaring it uncertain. It does not use the information “absent from
this type” that an exclusive marker carries.

**Omnibus likelihood-ratio test.** To ask whether a gene changes in at
least one of k groups, as in a one-way ANOVA, DESeq2 compares the full
model with the intercept-only model at the same dispersion:

D_g=2\bigl\\\ell_g(\text{full})-\ell_g(\text{reduced})\bigr\\ \\
\underset{H_0}{\sim}\\ \chi^{2}\_{k-1}. \tag{65}

The degrees of freedom are the difference of the residual degrees of
freedom of the two models, here k-1. An all-zero group does not hinder
this test: the contribution of a zero to the likelihood,
\log\Pr(X=0)=-\alpha^{-1}\log(1+\alpha\mu), tends to 0 as \mu\to0 and
stays finite. A gene that is null in one group and expressed elsewhere
therefore receives a small p-value. The `log2FoldChange` column shown
with a likelihood-ratio test reports one coefficient (the last of the
design) and is unrelated to the p-value.

**Modelling the zeros separately.** Instead of shrinking an infinite log
fold change, one can separate the origin of the zeros. Two families
exist, here for type j and a count law f (NB or Poisson).

- The zero-inflated mixture ([Lambert
  1992](#ref-lambertZeroInflatedPoisson1992)) adds structural zeros of
  probability \pi_j: \Pr(X=0)=\pi_j+(1-\pi_j)f(0;\mu_j), \qquad
  \Pr(X=k)=(1-\pi_j)f(k;\mu_j)\quad(k\ge1). \tag{66} For an all-zero
  group the likelihood is maximal at the boundary (\pi_j=1 or \mu_j=0),
  and the two parameters cannot be separated from that group.
- The hurdle model ([Mullahy
  1986](#ref-mullahySpecificationTestingSome1986)) draws all zeros from
  a binary part and the positive counts from a zero-truncated law:
  \Pr(X=0)=\pi_j, \qquad
  \Pr(X=k)=(1-\pi_j)\\\frac{f(k;\mu_j)}{1-f(0;\mu_j)}\quad(k\ge1).
  \tag{67} It separates two questions. Detection (the share of positive
  cells per type) stays defined and very informative for an exclusive
  marker. The level, measured on positive cells only, is undefined for a
  type with no positive cell. MAST ([Finak et al.
  2015](#ref-finakMASTFlexibleStatistical2015)) follows this logic, with
  a Gaussian on the positives.

Requiring at least two positive cells per type, as the presence gate
does, is what is needed to estimate the mean and variance of the
positive part of a hurdle model. Such a model would keep exclusive
markers in the detection part without an infinite log fold change. The
limit is that, in droplet UMI data, the zeros are largely explained by
NB sampling, without inflation ([Svensson
2020](#ref-svenssonDropletScRNAseqNot2020)). A hurdle model is then
justified by the question (presence against level), not by an excess of
zeros.

**Transposition to DeCovarT.** Our tests run on the cells of one
specimen, with a gene-wise dispersion that is not shrunk for the
likelihood-ratio test and for Welch’s G (the quasi-likelihood F does
shrink it). Declining to shrink log fold changes requires the presence
gate at the post hoc stage. Since `ashr` needs only an estimate and its
standard error, it could be applied to the contrasts \hat\Delta\_{gj}
([Equation 55](#eq-fs-posthoc-hypotheses)) of Welch’s test.

### 8.3 Classifier-based marker selection: choices

The marginal two-stage selection (omnibus gate, then the post hoc
contrasts of [Section 8.1](#sec-fs-deg-posthoc)) asks whether each gene,
on its own, differs between types. Sparse classifiers ask a joint
question: which set of genes predicts the type. The two are compared on
the same slots in the reproducibility book; this section states why each
classifier was chosen and what was left out. The comparison is about the
genes selected, not about DE discoveries: a gene can differ between
types and be redundant for prediction.

> **Note 7: Counts are predictors, the type is the outcome**
>
> In a classifier the response is the categorical type and the counts
> are predictors, so the likelihood is multinomial, not negative
> binomial; the count model belongs to the normalisation step
> (\log(1+x/s) or Pearson residuals), fitted on training cells only.
> PLN-LDA is the exception that models the counts themselves: a Poisson
> log-normal law per type, with the library size as an explicit offset,
> and Bayes’ rule for the type ([Chiquet et al.
> 2021](#ref-chiquetPoissonLognormalModelVersatile2021)) ([PLNLDA
> vignette of
> `PLNmodels`](https://pln-team.github.io/PLNmodels/articles/PLNLDA.html)).

> **Note 8: Multinomial elastic net: ungrouped, symmetric, no p-values**
>
> `glmnet` fits P(Y=k\mid x)\propto\exp(\beta\_{0k}+x^\top\beta_k) with
> the penalty \lambda\\\alpha\\\beta\\\_1+(1-\alpha)\\\beta\\\_2^2/2\\
> ([Friedman et al. 2010](#ref-glmnet2010)) .
> `type.multinomial = "ungrouped"` gives each type its own sparse
> coefficient vector (type-specific markers); `"grouped"` keeps or drops
> a gene in all K equations at once. “Grouped” groups the K coefficients
> of one gene, not co-expressed genes. The parameterisation is symmetric
> (no reference type), so only differences \beta_k-\beta\_\ell have a
> log-odds meaning. Penalised coefficients have no valid naive standard
> errors; the classifier is judged on held-out prediction and selection
> stability, and formal inference stays with the post hoc contrasts.

> **Note 9: Sparse-group lasso on co-expression modules**
>
> `msgl` adds a group penalty
> (1-\alpha)\sum_m\gamma_m\\\beta\_{G_m}\\\_2 to the lasso term, so
> whole modules enter or leave while genes inside a selected module can
> still be zero ([Vincent and Hansen
> 2014](#ref-vincentSparseGroupLasso2014)) . Groups cannot overlap, so
> each gene belongs to one module (Ward clustering of 1-\|r\| on
> training cells). Overlapping groups (`grpregOverlap`) and `gglasso`,
> `SGL`, `grpreg` are not multinomial; `grpnet` (group elastic net) is
> left for later.
>
> `msgl` has no slot for external covariates: its design matrix holds
> the penalised features only. A cell line could enter only as an extra
> group with zero penalty weight, a workaround rather than a covariate
> in the model, so `msgl` is not used for the cell-line sensitivity. Its
> cost also grows quickly with the number of cells: with 2,000 genes, a
> 48 h fold of about 8,700 cells took 38.6 h in the reproducibility
> book.

> **Note 10: Trees predict well; their importances are fragile**
>
> Random forests and boosted trees capture interactions and non-linear
> effects without a link function ([Breiman
> 2001](#ref-breimanRandomForests2001)) ([Chen and Guestrin
> 2016](#ref-chenXgboostScalableTree2016)) . Impurity importance is
> biased towards variables with many split points, and permutation
> importance spreads over correlated genes ([Strobl et al.
> 2007](#ref-stroblBiasRandomForest2007)) . They are used first as
> predictive comparators; their gene lists are read through stability
> across resamples, not as independent effects.
>
> With strongly unbalanced types, class weights may not stop a forest
> from predicting the majority type everywhere. A balanced random forest
> bootstraps the same number of cells from every type for each tree
> ([Chen et al. 2004](#ref-chenUsingRandomForest2004)) : each tree sees
> few cells, but every type in equal shares.

> **Warning 3: Why not time splines**
>
> Spline models of time-course omics (linear mixed-model splines, and
> the time-series extensions of sPLS-DA built on them) assume repeated
> measures of the same subject over time ([Straube et al.
> 2015](#ref-straubeLinearMixedModel2015)) . Single-cell sequencing
> destroys the cell: a cell seen at 48 h is not the cell seen at 72 h,
> and no individual trajectory is observed. Claims can only be about
> populations at each time, so each time point is analysed on its own,
> and temporal generalisation, if wanted, is tested by holding out a
> time, not by a smooth within-cell curve.

> **Warning 4: Why not MINT sPLS-DA**
>
> MINT integrates independent studies that measure the same features and
> the same outcome categories, with study-specific shifts ([Rohart et
> al. 2017](#ref-rohartMintMultivariateIntegrative2017)) . The two cell
> lines of the Suppinger reference are not such studies: they are
> confounded with time (one line at 72 h, the other at 96 h) and, at 48
> h, with the type mix (one type is sampled in one line only), so a
> study-specific centring would remove type signal. `multilevel` designs
> fail for the same reason: destructive sampling gives no repeated cell.

> **Note 11: Cell line at 48 h: covariate or ComBat**
>
> Two corrections are compared with the uncorrected fit. An unpenalised
> cell-line covariate keeps the correction inside the model and is
> estimated on training cells only; it applies to methods whose design
> admits one (penalty factor 0 in `glmnet`, a fixed effect in PLN-LDA, a
> plain predictor for trees and sPLS-DA). The highly variable genes are
> chosen once per time point on the unadjusted counts of all cells,
> without the cell line, so the three fits share one gene list.
> ComBat-seq adjusts the counts with an NB model per gene and batch
> ([Zhang et al. 2020](#ref-zhangCombatSeqBatch2020)) ; run without the
> type labels, it uses no outcome, but where a type is sampled in one
> line only it removes type signal with the batch. Giving the labels to
> ComBat-seq would leak the outcome into the predictors.

### 8.4 Concentration results in MEAD and DECALS

**MEAD.** MEAD’s asymptotics are of another kind than those of
[Section 4.2.2](#sec-fs-five-bounds). Its central limit theorem runs
across genes (G\to\infty), not across cells, under local dependence: the
noise of most genes forms a dependency graph of bounded degree
(Assumption 4, PDF p. 11) ([Xie et al.
2026](#ref-xieStatisticalInferenceCell2026)). The normal approximation
is “Theorem 2.7 of Chen and Shao” (Lemma S4, supplement pp. S16–S17, PDF
pp. 46–47) ([Chen and Shao
2004](#ref-chenNormalApproximationLocal2004)), stated in
[Section 4.2.1](#sec-fs-clt-flavours). Theorem 3 gives the \sqrt G rate
for one sample when every p\_{ji}\>0 (p. 12).

**deMixSC and ReDeconv.** Neither paper gives an interval or a tail
result for its composition estimate.

- deMixSC fits iterated weighted NNLS ([Guo et al.
  2023](#ref-guoDeMixSCDeconvolutionFramework2023), Eq. 4, PDF p. 12).
- ReDeconv writes a Gaussian likelihood with mean \sum_tf_t\mu\_{it} and
  variance c\sum_tf_t\sigma^{2}\_{it}, where f_t=ck_t ([Lu et al.
  2025](#ref-luTranscriptomeSizeMatters2025), Eq. 5, p. 14). With
  (\boldsymbol f,c) free this is the diagonal of
  [Equation 47](#eq-fs-mv-model) reparametrised, mean scale \sum_tf_t
  and variance scale c\sum_tf_t, not a variance scale tied to the mean
  scale (ledger V55h). Its package (`redeconv` 1.2.1, `MLMD()`) does not
  maximise that likelihood: it runs six rounds of weighted least squares
  with weights 1/(\sum_t\lvert f_t\rvert\sigma^2\_{it})^{1/2} from the
  previous round, then divides by the total, so c plays no role.

A filter that uses either one as a plug-in therefore conditions on
\hat{\boldsymbol p} ([Section 4.2.4](#sec-fs-plugin)). DECALS’s sandwich
is the available route to a variance of \hat{\boldsymbol p} ([Cai et al.
2024](#ref-caiStatisticalInferenceCelltype2024), Theorem 1, supplement
p. 22), but it is written for its unweighted least-squares estimator.

> **Lemma 1 (Normal approximation under local dependence)**
>
> For W=\sum\_{g\in M}Z_g with \operatorname{E}W^2=1,
> \operatorname{E}Z_g=0, \operatorname{E}\lvert
> Z_g\rvert^{\nu}\le\vartheta^{\nu} and maximal degree d\_{\max}, MEAD
> prints \sum_z\lVert\mathbb{P}(W\le
> z)-\Phi(z)\rVert\le75\\d\_{\max}^{5(\nu-1)}\lvert
> M\rvert\\\vartheta^{\nu}. As printed, the range of \nu is not stated,
> and a supremum over z is presumably meant.

Assumption 5b (PDF p. 11) asks for uniformly bounded moments of order
above 4 of the bulk data, the reference data and the platform ratios.
Fourth moments are more than a central limit theorem for a mean needs:
MEAD’s estimator and its sandwich variance contain products of noise
terms, and the proof bounds their covariances (PDF p. 40), which takes
fourth moments. RNA-Sieve, by contrast, needs a finite per-cell variance
for its central limit theorem across cells, and boundedness for its
tail.

**DECALS.** Theorem 1 of DECALS assumes that the noise terms of the bulk
“are sub-exponential random variables” and states that this “includes
the negative binomial distribution that is often used to model read
counts from RNA-seq data” ([Cai et al.
2024](#ref-caiStatisticalInferenceCelltype2024), supplement p. 22). The
paper gives no derivation; [Equation 22](#eq-fs-nb-mgf) supplies one.
Its Lemma S3 (supplement p. 23) is property (ii) of
[Note 1](#nte-fs-subexp): the moments of a mean-zero sub-exponential
variable satisfy (\operatorname{E}\lvert
X\rvert^{\nu})^{1/\nu}\le\eta_2\nu for all \nu\ge1. Eq. S15 (supplement
p. 26) applies Lemma S3 to the scaled noise
Z\_{gj}=\tilde\mu\_{gj}\xi\_{gi}/\sqrt{\lvert\mathcal{G}\rvert}, with
\xi\_{gi} the noise of gene g in bulk i and \lvert\mathcal{G}\rvert the
number of signature genes: \operatorname{E}\lvert
Z\_{gj}\rvert^{\nu}\le\bigl(\eta_2\tilde\mu\_{gj}\\\nu/\sqrt{\lvert\mathcal{G}\rvert}\bigr)^{\nu}
for every \nu\ge2. This moment bound feeds their central limit theorem
across genes, Lemma S4, the same result as [Lemma 1](#lem-fs-chen-shao).
DECALS’s norm in Lemma S2 is the moment form
\sup\_{\nu\ge1}\nu^{-1}(\operatorname{E}\lvert X\rvert^{\nu})^{1/\nu},
the smallest \eta_2 of property (ii). It equals
[Equation 21](#eq-fs-psi1) up to an absolute factor. DECALS cites the
equivalences as “Proposition 2.7.1 in Vershynin (2018)”, the first
edition; the numbering in [Note 1](#nte-fs-subexp) follows the second
edition.

**Dependent genes (Zhang & Li).** DECALS’s Lemma S2 (supplement p. 23)
is Theorem 1 of Zhang & Li, cited as a 2022 preprint ([Zhang and Li
2025](#ref-zhangMultiTaskLearning2025)) .

> **Theorem 6 (Bernstein inequality on a dependency graph)**
>
> For \lvert M\rvert dependent mean-zero sub-exponential Y_g with
> dependency graph \mathcal{H}=(M,\mathcal{E}), an edge joining two
> dependent variables, maximal degree d\_{\max} and \bar\chi_G of
> [Equation 38](#eq-fs-colouring),
>
> \mathbb{P}\Bigl(\sum\_{g\in M}Y_g\ge t\Bigr) \le
> \bar\chi_G\exp\Bigl\[-\gamma\min\Bigl\\\frac{t^{2}}{\bar\chi_G^{2}\sum\_{g}\lVert
> Y_g\rVert\_{\psi_1}^{2}},\\ \frac{t}{\bar\chi_G\max_g\lVert
> Y_g\rVert\_{\psi_1}}\Bigr\\\Bigr\]. \tag{68}
>
> With no edge, d\_{\max}=0, \lvert\mathcal{E}\rvert=0 and \bar\chi_G=1:
> the one-sided form of [Equation 24](#eq-fs-bernstein) (our remark). A
> gene network of bounded degree, as DECALS assumes in its Theorem 1,
> costs a constant factor in the prefactor and in the exponent. In the
> module of [Section 4.2.2](#sec-fs-five-bounds),
> \bar\chi_G=\min(7,8.26)=7. Unlike [Theorem 5](#thm-fs-nb-dep), this
> bound keeps the unknown absolute constant \gamma, so it gives the
> shape of the module tail but no threshold.

Abbas, Alexander R., Kristen Wolslegel, Dhaya Seshasayee, Zora Modrusan,
and Hilary F. Clark. 2009. ‘Deconvolution of Blood Microarray Data
Identifies Cellular Activation Patterns in Systemic Lupus
Erythematosus’. *PloS One* 4.
<https://doi.org/10.1371/journal.pone.0006098>.

Agresti, Alan. 2015. *Foundations of Linear and Generalized Linear
Models*. Wiley.

Ahlmann-Eltze, Constantin, and Wolfgang Huber. 2020. ‘glmGamPoi: Fitting
Gamma-Poisson Generalized Linear Models on Single Cell Count Data’.
*Bioinformatics*, ahead of print.
<https://doi.org/10.1093/bioinformatics/btaa1009>.

Ahlmann-Eltze, Constantin, and Wolfgang Huber. 2023. ‘Comparison of
Transformations for Single-Cell RNA-Seq Data’. *Nature Methods* 20 (5):
665–72. <https://doi.org/10.1038/s41592-023-01814-1>.

Aldor-Noiman, Shari, Lawrence D. Hooper, Galit Shmueli, and Ayala Cohen.
2013. ‘The Power to See: A New Graphical Test of Normality’. *The
American Statistician* 67 (4): 249–67.
<https://doi.org/10.1080/00031305.2013.847865>.

Aliee, Hananeh, and Fabian J. Theis. 2021. ‘AutoGeneS: Automatic Gene
Selection Using Multi-Objective Optimization for RNA-seq Deconvolution’.
*Cell Systems* 12. <https://doi.org/10.1016/j.cels.2021.05.006>.

Almeida, Alexandre, Adam Loy, and Heike Hofmann. 2019. ‘Ggplot2
Compatible Quantile-Quantile Plots in r’. *The R Journal* 10 (2): 248.
<https://doi.org/10.32614/rj-2018-051>.

Anderson, Marti J. 2001. ‘A New Method for Non-Parametric Multivariate
Analysis of Variance’. *Austral Ecology* 26 (1): 32–46.
<https://doi.org/10.1111/j.1442-9993.2001.01070.pp.x>.

Aran, Dvir, Zicheng Hu, and Atul Butte. 2017. ‘xCell: Digitally
Portraying the Tissue Cellular Heterogeneity Landscape’. *Genome
Biology* 18. <https://doi.org/10.1186/s13059-017-1349-1>.

Atkinson, A C, and A N Donev. 1992. *Optimum Experimental Designs*.
Oxford University Press.
<https://doi.org/10.1093/oso/9780198522546.001.0001>.

Avila Cobos, Francisco, Jo Vandesompele, Pieter Mestdagh, and Katleen De
Preter. 2018. ‘Computational Deconvolution of Transcriptomics Data from
Mixed Cell Populations’. *Bioinformatics (Oxford, England)* 34.
<https://doi.org/10.1093/bioinformatics/bty019>.

Baldi, Pierre, and Yosef Rinott. 1989. ‘On Normal Approximations of
Distributions in Terms of Dependency Graphs’. *The Annals of
Probability* 17 (4): 1646–50. <https://doi.org/10.1214/aop/1176991178>.

Barber, Rina Foygel, and Emmanuel J. Candès. 2015. ‘Controlling the
False Discovery Rate via Knockoffs’. *The Annals of Statistics* 43 (5):
2055–85. <https://doi.org/10.1214/15-aos1337>.

Benjamini, Yoav, and Marina Bogomolov. 2014. ‘Selective Inference on
Multiple Families of Hypotheses’. *Journal of the Royal Statistical
Society Series B: Statistical Methodology* 76 (1): 297–318.
<https://doi.org/10.1111/rssb.12028>.

Benjamini, Yoav, and Yosef Hochberg. 1995. ‘Controlling the False
Discovery Rate: A Practical and Powerful Approach to Multiple Testing’.
*Journal of the Royal Statistical Society Series B: Statistical
Methodology* 57 (1): 289–300.
<https://doi.org/10.1111/j.2517-6161.1995.tb02031.x>.

Berger, Roger L. 1982. ‘Multiparameter Hypothesis Testing and Acceptance
Sampling’. *Technometrics* 24 (4): 295–300.
<https://doi.org/10.1080/00401706.1982.10487790>.

Bien, Jacob, Jonathan Taylor, and Robert Tibshirani. 2013. ‘A Lasso for
Hierarchical Interactions’. *The Annals of Statistics* 41 (3): 1111–41.
<https://doi.org/10.1214/13-aos1096>.

Bolin, David, Alexandre B. Simas, and Jonas Wallin. 2026. ‘An Explicit
Link Between Graphical Models and Gaussian Markov Random Fields on
Metric Graphs’. *Stochastic Processes and Their Applications* 196:
104925. <https://doi.org/10.1016/j.spa.2026.104925>.

Bourgon, Richard, Robert Gentleman, and Wolfgang Huber. 2010.
‘Independent Filtering Increases Detection Power for High-Throughput
Experiments’. *Proceedings of the National Academy of Sciences* 107
(21): 9546–51. <https://doi.org/10.1073/pnas.0914005107>.

Box, George E. P., and R. Daniel Meyer. 1986. ‘An Analysis for
Unreplicated Fractional Factorials’. *Technometrics* 28 (1): 11–18.
<https://doi.org/10.1080/00401706.1986.10488093>.

Breheny, Patrick, Arnold Stromberg, and Joshua Lambert. 2018. ‘P-Value
Histograms: Inference and Diagnostics’. *High-Throughput* 7 (3): 23.
<https://doi.org/10.3390/ht7030023>.

Breiman, Leo. 2001. ‘Random Forests’. *Machine Learning* 45 (1): 5–32.
<https://doi.org/10.1023/a:1010933404324>.

Bretz, Frank, Willi Maurer, Werner Brannath, and Martin Posch. 2009. ‘A
Graphical Approach to Sequentially Rejective Multiple Test Procedures’.
*Statistics in Medicine* 28 (4): 586–604.
<https://doi.org/10.1002/sim.3495>.

Cable, Dylan M., Evan Murray, Luli S. Zou, et al. 2022. ‘Robust
Decomposition of Cell Type Mixtures in Spatial Transcriptomics’. *Nature
Biotechnology* 40 (4): 517–26.
<https://doi.org/10.1038/s41587-021-00830-w>.

Cai, Biao, Emma Jingfei Zhang, Hongyu Li, Chang Su, and Hongyu Zhao.
2024. ‘Statistical Inference of Cell-Type Proportions Estimated from
Bulk Expression Data’. *Journal of the American Statistical Association*
119 (548): 2521–32. <https://doi.org/10.1080/01621459.2024.2382435>.

Chen, Chao, Andy Liaw, and Leo Breiman. 2004. *Using Random Forest to
Learn Imbalanced Data*. No. 666. Department of Statistics, University of
California, Berkeley.
<https://statistics.berkeley.edu/tech-reports/666>.

Chen, Louis H. Y., and Qi-Man Shao. 2004. ‘Normal Approximation Under
Local Dependence’. *The Annals of Probability* 32 (3): 1985–2028.
<https://doi.org/10.1214/009117904000000450>.

Chen, Tianqi, and Carlos Guestrin. 2016. ‘XGBoost: A Scalable Tree
Boosting System’. *Proceedings of the 22nd ACM SIGKDD International
Conference on Knowledge Discovery and Data Mining*, 785–94.
<https://doi.org/10.1145/2939672.2939785>.

Chen, Yunshun, Lizhong Chen, Aaron T L Lun, Pedro L Baldoni, and Gordon
K Smyth. 2025. ‘edgeR V4: Powerful Differential Analysis of Sequencing
Data with Expanded Functionality and Improved Support for Small Counts
and Larger Datasets’. *Nucleic Acids Research* 53 (2).
<https://doi.org/10.1093/nar/gkaf018>.

Chen, Yunshun, Aaron T. L. Lun, and Gordon K. Smyth. 2016. ‘From Reads
to Genes to Pathways: Differential Expression Analysis of RNA-Seq
Experiments Using Rsubread and the edgeR Quasi-Likelihood Pipeline’.
*F1000Research* 5: 1438.
<https://doi.org/10.12688/f1000research.8987.2>.

Chen, Zeyuan Johnson, Elior Rahmani, and Eran Halperin. 2025. ‘Unico: A
Unified Model for Cell-Type Resolution Genomics from Heterogeneous Omics
Data’. *Genome Biology* 26 (1).
<https://doi.org/10.1186/s13059-025-03776-3>.

Chipman, Hugh. 1996. ‘Bayesian Variable Selection with Related
Predictors’. *Canadian Journal of Statistics* 24 (1): 17–36.
<https://doi.org/10.2307/3315687>.

Chiquet, Julien, Mahendra Mariadassou, and Stéphane Robin. 2021. ‘The
Poisson-Lognormal Model as a Versatile Framework for the Joint Analysis
of Species Abundances’. *Frontiers in Ecology and Evolution* 9.
<https://doi.org/10.3389/fevo.2021.588292>.

Chu, Tinyi, Zhong Wang, Dana Pe’er, and Charles G. Danko. 2022. ‘Cell
Type and Gene Expression Deconvolution with BayesPrism Enables Bayesian
Integrative Analysis Across Bulk and Single-Cell RNA Sequencing in
Oncology’. *Nature Cancer* 3 (4): 505–17.
<https://doi.org/10.1038/s43018-022-00356-3>.

Chung, EunYi, and Joseph P. Romano. 2013. ‘Exact and Asymptotically
Robust Permutation Tests’. *The Annals of Statistics* 41 (2): 484–507.
<https://doi.org/10.1214/13-aos1090>.

Cox, D. R., and N. Reid. 1987. ‘Parameter Orthogonality and Approximate
Conditional Inference’. *Journal of the Royal Statistical Society:
Series B (Methodological)* 49 (1): 1–18.
<https://doi.org/10.1111/j.2517-6161.1987.tb01422.x>.

Crowell, Helena L., Charlotte Soneson, Pierre-Luc Germain, et al. 2020.
‘Muscat Detects Subpopulation-Specific State Transitions from
Multi-Sample Multi-Condition Single-Cell Transcriptomics Data’. *Nature
Communications* 11: 6077. <https://doi.org/10.1038/s41467-020-19894-4>.

Culverhouse, Robert, Brian K. Suarez, Jennifer Lin, and Theodore Reich.
2002. ‘A Perspective on Epistasis: Limits of Models Displaying No Main
Effect’. *The American Journal of Human Genetics* 70 (2): 461–71.
<https://doi.org/10.1086/338759>.

De Santis, Riccardo, Jelle J. Goeman, Jesse Hemerik, Samuel Davenport,
and Livio Finos. 2025. ‘Inference in Generalized Linear Models with
Robustness to Misspecified Variances’. *Journal of the American
Statistical Association* 120 (552): 2762–71.
<https://doi.org/10.1080/01621459.2025.2491775>.

Dong, Meichen, Aatish Thennavan, Eugene Urrutia, et al. 2021. ‘SCDC:
Bulk Gene Expression Deconvolution by Multiple Single-Cell RNA
Sequencing References’. *Briefings in Bioinformatics* 22.
<https://doi.org/10.1093/bib/bbz166>.

Dunn, Peter K., and Gordon K. Smyth. 1996. ‘Randomized Quantile
Residuals’. *Journal of Computational and Graphical Statistics* 5 (3):
236–44. <https://doi.org/10.1080/10618600.1996.10474708>.

Efron, Bradley, and Carl Morris. 1973. ‘Stein’s Estimation Rule and Its
Competitors–An Empirical Bayes Approach’. *Journal of the American
Statistical Association* 68 (341): 117–30.
<https://doi.org/10.1080/01621459.1973.10481350>.

Erdmann-Pham, Dan D., Jonathan Fischer, Justin Hong, and Yun S. Song.
2021. ‘Likelihood-Based Deconvolution of Bulk Gene Expression Data Using
Single-Cell References’. *Genome Research* 31 (10): 1794–806.
<https://doi.org/10.1101/gr.272344.120>.

Fan, Jianqing, and Jinchi Lv. 2008. ‘Sure Independence Screening for
Ultrahigh Dimensional Feature Space’. *Journal of the Royal Statistical
Society Series B: Statistical Methodology* 70 (5): 849–911.
<https://doi.org/10.1111/j.1467-9868.2008.00674.x>.

Fang, Meichen, and Lior Pachter. 2025. *Extrinsic Biological
Stochasticity and Technical Noise Normalization of Single-Cell RNA
Sequencing Data*. bioRxiv preprint; bioRxiv.
<https://doi.org/10.1101/2025.05.11.653373>.

Finak, Greg, Andrew McDavid, Masanao Yajima, et al. 2015. ‘MAST: A
Flexible Statistical Framework for Assessing Transcriptional Changes and
Characterizing Heterogeneity in Single-Cell RNA Sequencing Data’.
*Genome Biology* 16: 278. <https://doi.org/10.1186/s13059-015-0844-5>.

Finotello, Francesca, Clemens Mayer, Christina Plattner, et al. 2019.
‘Molecular and Pharmacological Modulators of the Tumor Immune Contexture
Revealed by Deconvolution of RNA-seq Data’. *Genome Medicine* 11.
<https://doi.org/10.1186/s13073-019-0638-6>.

Freedman, David, and Daryl Lane. 1983. ‘A Nonstochastic Interpretation
of Reported Significance Levels’. *Journal of Business & Economic
Statistics* 1 (4): 292–98.
<https://doi.org/10.1080/07350015.1983.10509359>.

Friedman, Jerome, Trevor Hastie, and Robert Tibshirani. 2010.
‘Regularization Paths for Generalized Linear Models via Coordinate
Descent’. *Journal of Statistical Software* 33 (1): 1–22.
<https://doi.org/10.18637/jss.v033.i01>.

Frossard, Jaromil, and Olivier Renaud. 2021. ‘Permutation Tests for
Regression, ANOVA, and Comparison of Signals: The Permuco Package’.
*Journal of Statistical Software* 99 (15).
<https://doi.org/10.18637/jss.v099.i15>.

Fuente, Alberto de la. 2010. ‘From ‘Differential Expression’ to
‘Differential Networking’ – Identification of Dysfunctional Regulatory
Networks in Diseases’. *Trends in Genetics* 26 (7): 326–33.
<https://doi.org/10.1016/j.tig.2010.05.001>.

Gaspard-Boulinc, Lucie C., Luca Gortana, Thomas Walter, Emmanuel
Barillot, and Florence M. G. Cavalli. 2025. ‘Cell-Type Deconvolution
Methods for Spatial Transcriptomics’. *Nature Reviews Genetics* 26.
<https://doi.org/10.1038/s41576-025-00845-y>.

Gong, Ting, and Joseph D. Szustakowski. 2013. ‘DeconRNASeq: A
Statistical Framework for Deconvolution of Heterogeneous Tissue Samples
Based on mRNA-Seq Data’. *Bioinformatics (Oxford, England)* 29.
<https://doi.org/10.1093/bioinformatics/btt090>.

González-Delgado, Javier, Mathis Deronzier, Juan Cortés, and Pierre
Neuvial. 2025. ‘Post-Clustering Inference Under Dependence’. *arXiv*,
ahead of print. <https://doi.org/10.48550/arxiv.2310.11822>.

Gulati, Gunsagar S., Shaheen S. Sikandar, Daniel J. Wesche, et al. 2020.
‘Single-Cell Transcriptional Diversity Is a Hallmark of Developmental
Potential’. *Science* 367 (6476): 405–11.
<https://doi.org/10.1126/science.aax0249>.

Guo, Shuai, Xiaoqian Liu, Xuesen Cheng, et al. 2023. ‘DeMixSC: A
Deconvolution Framework That Uses Single-Cell Sequencing Plus a Small
Benchmark Dataset for Improved Analysis of Cell-Type Ratios in Complex
Tissue Samples’. *bioRxiv*, 2023.10.10.561733.
<https://doi.org/10.1101/2023.10.10.561733>.

Guyon, Isabelle, and André Elisseeff. 2003. ‘An Introduction to Variable
and Feature Selection’. *Journal of Machine Learning Research* 3:
1157–82.

Hafemeister, Christoph, and Rahul Satija. 2019. ‘Normalization and
Variance Stabilization of Single-Cell RNA-Seq Data Using Regularized
Negative Binomial Regression’. *Genome Biology* 20 (1): 296.
<https://doi.org/10.1186/s13059-019-1874-1>.

Hamada, M., and C. F. J. Wu. 1992. ‘Analysis of Designed Experiments
with Complex Aliasing’. *Journal of Quality Technology* 24 (3): 130–37.
<https://doi.org/10.1080/00224065.1992.11979383>.

Hao, Ning, and Hao Helen Zhang. 2014. ‘Interaction Screening for
Ultrahigh-Dimensional Data’. *Journal of the American Statistical
Association* 109 (507): 1285–301.
<https://doi.org/10.1080/01621459.2014.881741>.

Hart, Yuval, Hila Sheftel, Jean Hausser, et al. 2015. ‘Inferring
Biological Tasks Using Pareto Analysis of High-Dimensional Data’.
*Nature Methods* 12 (3): 233–35. <https://doi.org/10.1038/nmeth.3254>.

Heller, Ruth, Elisabetta Manduchi, Gregory R. Grant, and Warren J.
Ewens. 2009. ‘A Flexible Two-Stage Procedure for Identifying Gene Sets
That Are Differentially Expressed’. *Bioinformatics* 25 (8): 1019–25.
<https://doi.org/10.1093/bioinformatics/btp076>.

Hemerik, Jesse, Jelle J. Goeman, and Livio Finos. 2020. ‘Robust Testing
in Generalized Linear Models by Sign Flipping Score Contributions’.
*Journal of the Royal Statistical Society Series B: Statistical
Methodology* 82 (3): 841–64. <https://doi.org/10.1111/rssb.12369>.

Ignatiadis, Nikolaos, Bernd Klaus, Judith B Zaugg, and Wolfgang Huber.
2016. ‘Data-Driven Hypothesis Weighting Increases Detection Power in
Genome-Scale Multiple Testing’. *Nature Methods* 13 (7): 577–80.
<https://doi.org/10.1038/nmeth.3885>.

Janson, Svante. 2004. ‘Large Deviations for Sums of Partly Dependent
Random Variables’. *Random Structures & Algorithms* 24 (3): 234–48.
<https://doi.org/10.1002/rsa.20008>.

Jew, Brandon, Marcus Alvarez, Elior Rahmani, et al. 2020. ‘Accurate
Estimation of Cell Composition in Bulk Expression Through Robust
Integration of Single-Cell Information’. *Nature Communications* 11.
<https://doi.org/10.1038/s41467-020-15816-6>.

Jørgensen, Bent. 1987. ‘Exponential Dispersion Models’. *Journal of the
Royal Statistical Society Series B: Statistical Methodology* 49 (2):
127–45. <https://doi.org/10.1111/j.2517-6161.1987.tb01685.x>.

Knijnenburg, Theo A., Lodewyk F. A. Wessels, Marcel J. T. Reinders, and
Ilya Shmulevich. 2009. ‘Fewer Permutations, More Accurate p -Values’.
*Bioinformatics* 25 (12): i161–68.
<https://doi.org/10.1093/bioinformatics/btp211>.

Koenker, Roger, and Gilbert Bassett. 1978. ‘Regression Quantiles’.
*Econometrica* 46 (1): 33. <https://doi.org/10.2307/1913643>.

Koller, Daphne, and Nir Friedman. 2009. *Probabilistic Graphical Models:
Principles and Techniques*. MIT Press.

Lambert, Diane. 1992. ‘Zero-Inflated Poisson Regression, with an
Application to Defects in Manufacturing’. *Technometrics* 34 (1): 1.
<https://doi.org/10.2307/1269547>.

Lau, Rachel, Cankut Çubuk, Athina Spiliopoulou, et al. 2026.
*cellGeometry: Ultra-Fast Single-Cell Deconvolution of Bulk RNA-Seq
Using a Geometric Solution*. bioRxiv.
<https://doi.org/10.64898/2026.01.24.701240>.

Lause, Jan, Philipp Berens, and Dmitry Kobak. 2021. ‘Analytic Pearson
Residuals for Normalization of Single-Cell RNA-seq UMI Data’. *Genome
Biology* 22 (1): 258. <https://doi.org/10.1186/s13059-021-02451-7>.

Lenth, Russell V. 2026. *emmeans: Estimated Marginal Means, Aka
Least-Squares Means*. <https://doi.org/10.32614/CRAN.package.emmeans>.

Li, Xiang, Nandan Sudarsanam, and Daniel D. Frey. 2006. ‘Regularities in
Data from Factorial Experiments’. *Complexity* 11 (5): 32–45.
<https://doi.org/10.1002/cplx.20123>.

Liang, Kung-Yee, and Scott L. Zeger. 1986. ‘Longitudinal Data Analysis
Using Generalized Linear Models’. *Biometrika* 73 (1): 13–22.
<https://doi.org/10.1093/biomet/73.1.13>.

Liu, Anika, Panuwat Trairatphisan, Enio Gjerga, Athanasios Didangelos,
Jonathan Barratt, and Julio Saez-Rodriguez. 2019. ‘From Expression
Footprints to Causal Pathways: Contextualizing Large Signaling Networks
with CARNIVAL’. *Npj Systems Biology and Applications* 5.
<https://doi.org/10.1038/s41540-019-0118-z>.

Love, Michael I., Wolfgang Huber, and Simon Anders. 2014. ‘Moderated
Estimation of Fold Change and Dispersion for RNA-seq Data with DESeq2’.
*Genome Biology* 15. <https://doi.org/10.1186/s13059-014-0550-8>.

Lu, Songjian, Jiyuan Yang, Lei Yan, et al. 2025. ‘Transcriptome Size
Matters for Single-Cell RNA-seq Normalization and Bulk Deconvolution’.
*Nature Communications* 16 (1).
<https://doi.org/10.1038/s41467-025-56623-1>.

Luecken, Malte D, and Fabian J Theis. 2019. ‘Current Best Practices in
Single-Cell RNA-Seq Analysis: A Tutorial’. *Molecular Systems Biology*
15 (6): e8746. <https://doi.org/10.15252/msb.20188746>.

Lund, Steven P., Dan Nettleton, Davis J. McCarthy, and Gordon K. Smyth.
2012. ‘Detecting Differential Expression in RNA-Sequence Data Using
Quasi-Likelihood with Shrunken Dispersion Estimates’. *Statistical
Applications in Genetics and Molecular Biology* 11 (5).
<https://doi.org/10.1515/1544-6115.1826>.

Mathys, Hansruedi, Jose Davila-Velderrain, Zhuyu Peng, et al. 2019.
‘Single-Cell Transcriptomic Analysis of Alzheimer’s Disease’. *Nature*
570. <https://doi.org/10.1038/s41586-019-1195-2>.

Maugé, Yann, and Elias Ventre. 2026. ‘CardamomOT: A Mechanistic Optimal
Transport-Based Framework for Gene Regulatory Network Inference,
Trajectory Reconstruction and Generative Modeling’. *PLOS Computational
Biology* 22 (10): e1014838.
<https://doi.org/10.1371/journal.pcbi.1014838>.

Melnykov, Volodymyr, Wei-Chen Chen, and Ranjan Maitra. 2012. ‘MixSim: An
R Package for Simulating Data to Study Performance of Clustering
Algorithms’. *Journal of Statistical Software* 51.
<https://doi.org/10.18637/jss.v051.i12>.

Melnykov, Volodymyr, Wei-Chen Chen, and Ranjan Maitra. 2024. *MixSim:
Simulating Data to Study Performance of Clustering Algorithms*.

Mersmann, Olaf. 2024. *Mco: Multiple Criteria Optimization Algorithms
and Related Functions*. <https://github.com/olafmersmann/mco>.

Mohri, Mehryar, Afshin Rostamizadeh, and Ameet Talwalkar. 2012.
*Foundations of Machine Learning*. MIT Press.

Mullahy, John. 1986. ‘Specification and Testing of Some Modified Count
Data Models’. *Journal of Econometrics* 33 (3): 341–65.
<https://doi.org/10.1016/0304-4076(86)90002-3>.

Nelder, J. A. 1977. ‘A Reformulation of Linear Models’. *Journal of the
Royal Statistical Society. Series A (General)* 140 (1): 48.
<https://doi.org/10.2307/2344517>.

Newman, Aaron, Chih Liu, Michael Green, et al. 2015. ‘Robust Enumeration
of Cell Subsets from Tissue Expression Profiles’. *Nature Methods* 12.
<https://doi.org/10.1038/nmeth.3337>.

Novoa-del-Toro, Elva María, Efrén Mezura-Montes, Matthieu Vignes, et al.
2021. ‘A Multi-Objective Genetic Algorithm to Find Active Modules in
Multiplex Biological Networks’. *PLOS Computational Biology* 17 (8):
e1009263. <https://doi.org/10.1371/journal.pcbi.1009263>.

Ockuly, Rebecca A., Maria L. Weese, Byran J. Smucker, David J. Edwards,
and Le Chang. 2017. ‘Response Surface Experiments: A Meta-Analysis’.
*Chemometrics and Intelligent Laboratory Systems* 164: 64–75.
<https://doi.org/10.1016/j.chemolab.2017.03.009>.

Oshlack, Alicia, and Matthew J Wakefield. 2009. ‘Transcript Length Bias
in RNA-seq Data Confounds Systems Biology’. *Biology Direct* 4 (1): 14.
<https://doi.org/10.1186/1745-6150-4-14>.

Pearl, Judea. 1988. *Probabilistic Reasoning in Intelligent Systems:
Networks of Plausible Inference*. Morgan Kaufmann.

Phipson, Belinda, Luke Zappia, and Alicia Oshlack. 2017. ‘Gene Length
and Detection Bias in Single Cell RNA Sequencing Protocols’.
*F1000Research* 6: 595.
<https://doi.org/10.12688/f1000research.11290.1>.

Pukelsheim, Friedrich. 2006. *Optimal Design of Experiments*. Society
for Industrial; Applied Mathematics.
<https://doi.org/10.1137/1.9780898719109>.

Ritchie, Matthew E., Belinda Phipson, Di Wu, et al. 2015. ‘Limma Powers
Differential Expression Analyses for RNA-sequencing and Microarray
Studies’. *Nucleic Acids Research* 43.
<https://doi.org/10.1093/nar/gkv007>.

Robinson, Mark D., Davis J. McCarthy, and Gordon K. Smyth. 2010. ‘edgeR:
A Bioconductor Package for Differential Expression Analysis of Digital
Gene Expression Data’. *Bioinformatics* 26.
<https://doi.org/10.1093/bioinformatics/btp616>.

Rodriguez-Mier, Pablo, Martin Garrido-Rodriguez, Attila Gabor, and Julio
Saez-Rodriguez. 2025. ‘Unifying Multi-Sample Network Inference from
Prior Knowledge and Omics Data with CORNETO’. *Nature Machine
Intelligence* 7: 1168–86. <https://doi.org/10.1038/s42256-025-01069-9>.

Rohart, Florian, Aida Eslami, Nicholas Matigian, Stéphanie Bougeard, and
Kim-Anh Lê Cao. 2017. ‘MINT: A Multivariate Integrative Method to
Identify Reproducible Molecular Signatures Across Independent
Experiments and Platforms’. *BMC Bioinformatics* 18 (1): 128.
<https://doi.org/10.1186/s12859-017-1553-8>.

Romano, Yaniv, Evan Patterson, and Emmanuel J. Candès. 2019.
‘Conformalized Quantile Regression’. *Advances in Neural Information
Processing Systems 32*. <https://doi.org/10.48550/arxiv.1905.03222>.

Roy, Olivier, and Martin Vetterli. 2007. ‘The Effective Rank: A Measure
of Effective Dimensionality’. *15th European Signal Processing
Conference (EUSIPCO 2007)*, 606–10.
<https://infoscience.epfl.ch/handle/20.500.14299/10320>.

Sarkar, Abhishek, and Matthew Stephens. 2021. ‘Separating Measurement
and Expression Models Clarifies Confusion in Single-Cell RNA Sequencing
Analysis’. *Nature Genetics* 53 (6): 770–77.
<https://doi.org/10.1038/s41588-021-00873-4>.

Schäfer, Juliane, and Korbinian Strimmer. 2005. ‘A Shrinkage Approach to
Large-Scale Covariance Matrix Estimation and Implications for Functional
Genomics’. *Statistical Applications in Genetics and Molecular Biology*
4: Article32. <https://doi.org/10.2202/1544-6115.1175>.

Soneson, Charlotte, Michael I. Love, and Mark D. Robinson. 2016.
‘Differential Analyses for RNA-Seq: Transcript-Level Estimates Improve
Gene-Level Inferences’. *F1000Research* 4: 1521.
<https://doi.org/10.12688/f1000research.7563.2>.

Song, Dongyuan, Qingyang Wang, Guanao Yan, Tianyang Liu, Tianyi Sun, and
Jingyi Jessica Li. 2024. ‘scDesign3 Generates Realistic in Silico Data
for Multimodal Single-Cell and Spatial Omics’. *Nature Biotechnology* 42
(2): 247–52. <https://doi.org/10.1038/s41587-023-01772-1>.

Squair, Jordan W., Matthieu Gautier, Claudia Kathe, et al. 2021.
‘Confronting False Discoveries in Single-Cell Differential Expression’.
*Nature Communications* 12 (1).
<https://doi.org/10.1038/s41467-021-25960-2>.

Srivastava, Avi, Laraib Malik, Tom Smith, Ian Sudbery, and Rob Patro.
2019. ‘Alevin Efficiently Estimates Accurate Gene Abundances from
dscRNA-Seq Data’. *Genome Biology* 20 (1).
<https://doi.org/10.1186/s13059-019-1670-y>.

Stasinopoulos, D. Mikis, and Robert A. Rigby. 2007. ‘Generalized
Additive Models for Location Scale and Shape (GAMLSS) in r’. *Journal of
Statistical Software* 23 (7). <https://doi.org/10.18637/jss.v023.i07>.

Stephens, Matthew. 2016. ‘False Discovery Rates: A New Deal’.
*Biostatistics*, kxw041. <https://doi.org/10.1093/biostatistics/kxw041>.

Storey, John D. 2002. ‘A Direct Approach to False Discovery Rates’.
*Journal of the Royal Statistical Society Series B: Statistical
Methodology* 64 (3): 479–98. <https://doi.org/10.1111/1467-9868.00346>.

Straube, Jasmin, Alain-Dominique Gorse, PROOF Centre of Excellence Team,
Bevan Emma Huang, and Kim-Anh Lê Cao. 2015. ‘A Linear Mixed Model Spline
Framework for Analysing Time Course ‘Omics’ Data’. *PLOS ONE* 10 (8):
e0134540. <https://doi.org/10.1371/journal.pone.0134540>.

Strobl, Carolin, Anne-Laure Boulesteix, Achim Zeileis, and Torsten
Hothorn. 2007. ‘Bias in Random Forest Variable Importance Measures:
Illustrations, Sources and a Solution’. *BMC Bioinformatics* 8 (1): 25.
<https://doi.org/10.1186/1471-2105-8-25>.

Svensson, Valentine. 2020. ‘Droplet scRNA-Seq Is Not Zero-Inflated’.
*Nature Biotechnology* 38 (2): 147–50.
<https://doi.org/10.1038/s41587-019-0379-5>.

Tsoucas, Daphne, Rui Dong, Haide Chen, Qian Zhu, Guoji Guo, and
Guo-Cheng Yuan. 2019. ‘Accurate Estimation of Cell-Type Composition from
Gene Expression Data’. *Nature Communications* 10.
<https://doi.org/10.1038/s41467-019-10802-z>.

Van den Berge, Koen, Charlotte Soneson, Mark D. Robinson, and Lieven
Clement. 2017. ‘stageR: A General Stage-Wise Method for Controlling the
Gene-Level False Discovery Rate in Differential Expression and
Differential Transcript Usage’. *Genome Biology* 18 (1).
<https://doi.org/10.1186/s13059-017-1277-0>.

Vershynin, Roman. 2026. *High-Dimensional Probability: An Introduction
with Applications in Data Science*. Cambridge University Press.
<https://doi.org/10.1017/9781009490672>.

Vincent, Martin, and Niels Richard Hansen. 2014. ‘Sparse Group Lasso and
High Dimensional Multinomial Classification’. *Computational Statistics
& Data Analysis* 71: 771–86.
<https://doi.org/10.1016/j.csda.2013.06.004>.

Wang, Xuran, Jihwan Park, Katalin Susztak, Nancy R. Zhang, and Mingyao
Li. 2019. ‘Bulk Tissue Cell Type Deconvolution with Multi-Subject
Single-Cell Expression Reference’. *Nature Communications* 10.
<https://doi.org/10.1038/s41467-018-08023-x>.

Wang, Yipeng, Xiao-Qin Xia, Zhenyu Jia, et al. 2010. ‘In Silico
Estimates of Tissue Components in Surgical Samples Based on Expression
Profiling Data’. *Cancer Research* 70.
<https://doi.org/10.1158/0008-5472.can-10-0021>.

WELCH, B. L. 1951. ‘ON THE COMPARISON OF SEVERAL MEAN VALUES: AN
ALTERNATIVE APPROACH’. *Biometrika* 38 (3-4): 330–36.
<https://doi.org/10.1093/biomet/38.3-4.330>.

Welsh, D. J. A. 1967. ‘An Upper Bound for the Chromatic Number of a
Graph and Its Application to Timetabling Problems’. *The Computer
Journal* 10 (1): 85–86. <https://doi.org/10.1093/comjnl/10.1.85>.

Winkler, Anderson M., Gerard R. Ridgway, Gwenaëlle Douaud, Thomas E.
Nichols, and Stephen M. Smith. 2016. ‘Faster Permutation Inference in
Brain Imaging’. *NeuroImage* 141: 502–16.
<https://doi.org/10.1016/j.neuroimage.2016.05.068>.

Winkler, Anderson M., Gerard R. Ridgway, Matthew A. Webster, Stephen M.
Smith, and Thomas E. Nichols. 2014. ‘Permutation Inference for the
General Linear Model’. *NeuroImage* 92: 381–97.
<https://doi.org/10.1016/j.neuroimage.2014.01.060>.

Wu, C. F. Jeff, and Michael Hamada. 2021. *Experiments: Planning,
Analysis, and Optimization*. Wiley.
<https://doi.org/10.1002/9781119470007>.

Xi, Dong, and Ethan Brockmann. 2026. *graphicalMCP: Graphical Multiple
Comparison Procedures*.
<https://CRAN.R-project.org/package=graphicalMCP>.

Xie, Dongyue, Lin Gui, and Jingshu Wang. 2026. ‘Statistical Inference
for Cell Type Deconvolution’. *Journal of the Royal Statistical Society
Series B: Statistical Methodology* 88 (4): 1449–68.
<https://doi.org/10.1093/jrsssb/qkag054>.

Yee, Thomas William. 2022. ‘On the Hauck-Donner Effect in Wald Tests:
Detection, Tipping Points, and Parameter Space Characterization’.
*Journal of the American Statistical Association* 117 (540): 1763–74.
<https://doi.org/10.1080/01621459.2021.1886936>.

Zhang, Jingfei, and Yi Li. 2025. ‘Multi-Task Learning for Gaussian
Graphical Regressions with High Dimensional Covariates’. *Journal of
Computational and Graphical Statistics* 34 (3): 961–70.
<https://doi.org/10.1080/10618600.2024.2421246>.

Zhang, Jitao David, Klas Hatje, Gregor Sturm, et al. 2017. ‘Detect
Tissue Heterogeneity in Gene Expression Data with BioQC’. *BMC Genomics*
18. <https://doi.org/10.1186/s12864-017-3661-2>.

Zhang, Yuqing, Giovanni Parmigiani, and W Evan Johnson. 2020.
‘ComBat-Seq: Batch Effect Adjustment for RNA-Seq Count Data’. *NAR
Genomics and Bioinformatics* 2 (3): lqaa078.
<https://doi.org/10.1093/nargab/lqaa078>.

Zhu, Anqi, Joseph G Ibrahim, and Michael I Love. 2019. ‘Heavy-Tailed
Prior Distributions for Sequence Count Data: Removing the Noise and
Preserving Large Differences’. *Bioinformatics* 35 (12): 2084–92.
<https://doi.org/10.1093/bioinformatics/bty895>.

Zimmerman, Kip D., Mark A. Espeland, and Carl D. Langefeld. 2021. ‘A
Practical Solution to Pseudoreplication Bias in Single-Cell Studies’.
*Nature Communications* 12 (1): 738.
<https://doi.org/10.1038/s41467-021-21038-1>.

[^1]: `SCTransform` with `vst.flavor = "v2"` fits the same model, with
    the depth slope fixed and library size as an offset, but it
    regularises \psi_g across genes and clips the residuals at
    \pm\sqrt{C/30} ([Hafemeister and Satija
    2019](#ref-hafemeisterNormalizationVarianceStabilization2019);
    [Lause et al. 2021](#ref-lauseAnalyticPearsonResiduals2021)).
    Clipping is harmful for gene selection: it shrinks exactly the cells
    with large residuals and large fitted means, which include the
    informative high-leverage cells of a rare type and of highly
    expressed genes, such as haemoglobins or master regulators
    ([Section 4.1](#sec-fs-leverage)).
