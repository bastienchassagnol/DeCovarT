# 2.2 Single-cell DeCovarT inference: profile information, intervals and the REML calibration

> **Scope**
>
> This vignette derives the intervals and tests for the single-cell
> mixture fitted by
> [`deconvolute_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_single_cell.md):
> one bulk sample, one single-cell reference, a composition on the
> simplex and two scale factors estimated with it. The model, the
> closed-form scales and the two solvers are in the [single-cell
> generative and optimisation
> vignette](https://bastienchassagnol.github.io/DeCovarT/articles/02-1-single-cell-generative-optimisation.html#sec-profile-newton).
> The population-level counterpart, with the regularity conditions, the
> three first-order tests and the boundary theory that this vignette
> reuses, is the [population inference
> vignette](https://bastienchassagnol.github.io/DeCovarT/articles/01-2-population-inference.md).
>
> 1.  [Sec. 1](#sec-sc-setting) states the model and its scale
>     equivariance, and [Sec. 1.1](#sec-sc-identifiability) its
>     identifiability, existence and consistency.
> 2.  [Sec. 2](#sec-sc-information) gives the information matrix and the
>     Schur complement that carries the cost of estimating the scales.
> 3.  [Sec. 3](#sec-sc-small-dispersion) states the limit that justifies
>     a first-order interval for one bulk sample.
> 4.  [Sec. 4](#sec-sc-intervals) derives the six interval methods of
>     [`confint_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/confint_single_cell.md),
>     and [Sec. 4.1](#sec-sc-reml) the calibration for few genes.
> 5.  [Sec. 5](#sec-sc-nuisance) gives the intervals for the scales,
>     [Sec. 6](#sec-sc-tests) the likelihood-ratio tests and the
>     boundary, with several absent types and the calibration by
>     simulation, [Sec. 7](#sec-sc-estimated-reference) the effect of an
>     estimated, regularised reference covariance, and
>     [Sec. 8](#sec-sc-groups) the comparison of two groups of bulk
>     samples: an omnibus test, then one two-sided contrast per type.
> 6.  [Sec. 9](#sec-sc-limits) says what none of these intervals covers,
>     and [Group procedures to avoid](#sec-sc-groups-avoid) lists the
>     group procedures not to use.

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

## Model and scale equivariance

For bulk sample i with n_i cells and capture ratio a_i, the average of
independent cells with fixed counts is

\boldsymbol{y}\mid\boldsymbol{p}
\sim\mathcal{N}\_G\bigl(c\\\tilde{\boldsymbol{\mu}}\boldsymbol{p},\\\phi\\\boldsymbol{S}\_W(\boldsymbol{p})\bigr),
\qquad
\boldsymbol{S}\_W(\boldsymbol{p})=\sum\_{j=1}^{J}p_j\boldsymbol{\Sigma}\_{W,j},
\qquad c=a_in_i,\quad\phi=a_i^{2}n_i, \tag{1}

with \tilde{\boldsymbol{\mu}}\_{\cdot j} the mean of a type-j cell on
raw counts and \boldsymbol{\Sigma}\_{W,j} its within-type covariance.
The composition is parametrised by the inverse ILR transformation
\boldsymbol{p}=\boldsymbol{\psi}(\boldsymbol{\rho})=\operatorname{softmax}(\mathbf{V}\boldsymbol{\rho})
with a Helmert basis \mathbf{V} ([ILR
transformation](https://bastienchassagnol.github.io/DeCovarT/articles/01-1-population-generative-optimisation.html#sec-ilr)).
Concentrating the scales out gives the profile log-likelihood

\ell^{\ast}(\boldsymbol{\rho}) =-\frac{G}{2}\log Q(\boldsymbol{p})
-\frac12\log\det\boldsymbol{S}\_W(\boldsymbol{p})+\text{const}, \qquad
Q(\boldsymbol{p})=\hat{\boldsymbol{r}}^{\top}\boldsymbol{S}\_W(\boldsymbol{p})^{-1}\hat{\boldsymbol{r}},
\tag{2}

with \hat{\boldsymbol{r}}=\boldsymbol{y}-\hat
c(\boldsymbol{p})\tilde{\boldsymbol{\mu}}\boldsymbol{p} the generalised
least-squares residual ([closed-form
scales](https://bastienchassagnol.github.io/DeCovarT/articles/02-1-single-cell-generative-optimisation.html#sec-profile-scales)).

**Scale equivariance.** Multiply the bulk by k\>0. The closed forms give
\hat c(k\boldsymbol{y})=k\hat c(\boldsymbol{y}), \hat{\boldsymbol{r}}
scales by k, Q by k^{2} and \hat\phi by k^{2}, so

\ell^{\ast}(\boldsymbol{\rho};k\boldsymbol{y})=\ell^{\ast}(\boldsymbol{\rho};\boldsymbol{y})-G\log
k . \tag{3}

The shift does not depend on \boldsymbol{\rho}. The estimate
\hat{\boldsymbol{p}}, the profile Hessian, every interval built from
them and every likelihood ratio are unchanged, while (\hat c,\hat\phi)
move to (k\hat c,k^{2}\hat\phi). The capture ratio and the number of
cells enter only through c and \phi. A fixed capture ratio is therefore
a relabelling of the scales and cannot change the composition, which is
why a simulation study need not cross it with the other factors.

### Identifiability, existence and consistency

This section mirrors the [population
properties](https://bastienchassagnol.github.io/DeCovarT/articles/01-2-population-inference.html#sec-mle-properties)
for the law [Eq. 1](#eq-sc-model), whose parameter-to-law map is
(\boldsymbol p,c,\phi)\mapsto\bigl(c\tilde{\boldsymbol\mu}\boldsymbol
p,\\ \phi\boldsymbol S_W(\boldsymbol p)\bigr).

**The domain is the non-negative cone.** \boldsymbol S_W(\boldsymbol p)
is a linear combination of covariances; with a negative weight it can
lose positive definiteness. The population covariance
\sum_jp_j^2\boldsymbol\Sigma\_{B,j} stays valid for any signed
\boldsymbol p\neq\boldsymbol 0, because squares are non-negative. Only
non-negative compositions define a single-cell law, and if every
\boldsymbol\Sigma\_{W,j} is positive definite every non-zero \boldsymbol
p\ge\boldsymbol 0 does.

**The unit sum identifies the composition.** Without \mathbf
1^{\top}\boldsymbol p=1, the triples (t\boldsymbol p,\\c/t,\\\phi/t),
t\>0, all give the same law (ledger V55b): a whole ray of parameters is
one distribution. With free scales, the simplex is therefore a
statistical identification constraint, not only the biological statement
that fractions add to one. The scaled population analogue has the same
ray with \phi/t^2 ([population
appendix](https://bastienchassagnol.github.io/DeCovarT/articles/01-1-population-generative-optimisation.html#sec-pop-improve));
the population law without scales has no such ray, because its mean
fixes the scale of \boldsymbol p.

**Injectivity on the simplex.** On the simplex, a full-rank
\tilde{\boldsymbol\mu} makes the mean map injective once c is profiled:
c\tilde{\boldsymbol\mu}\boldsymbol p=c'\tilde{\boldsymbol\mu}\boldsymbol
p' gives c\boldsymbol p=c'\boldsymbol p', and the unit sum gives c=c'.
As in the population case the condition is sufficient, not necessary:
the covariances can separate types whose means coincide. The free scale
\phi removes part of that help. With equal means and proportional
within-type covariances,
\boldsymbol\Sigma\_{W,j}=\kappa_j\boldsymbol\Sigma_0, the law depends on
\boldsymbol p only through \sum_j\kappa_jp_j, which \phi absorbs, so no
composition is identified (ledger V55b). The population law with the
same covariances, which has no \phi, still separates compositions up to
the level sets of \sum_j\kappa_jp_j^2 ([population
identifiability](https://bastienchassagnol.github.io/DeCovarT/articles/01-2-population-inference.html#sec-identifiability)).

**Existence.** If every \boldsymbol\Sigma\_{W,j} is positive definite,
\boldsymbol S_W(\boldsymbol p) is positive definite on the closed
simplex, and the profile log-likelihood [Eq. 2](#eq-sc-profile-recap) is
finite and continuous there as long as Q(\boldsymbol p)\>0, which needs
G\>J ([start and
identifiability](https://bastienchassagnol.github.io/DeCovarT/articles/02-1-single-cell-generative-optimisation.html#sec-profile-start)).
A maximiser then exists on the compact simplex.

**Consistency.** The Kullback–Leibler argument of the [population
theorem](https://bastienchassagnol.github.io/DeCovarT/articles/01-2-population-inference.html#thm-population)
applies to the single-cell law with (c,\phi) added: under the
identifiability above, the truth is the unique maximiser of the expected
log-likelihood. The limit in which the maximiser converges to it is the
small-dispersion limit of [Sec. 3](#sec-sc-small-dispersion), not a
limit in the number of genes.

**Regularity for N bulk samples.** For N independent bulks of the same
composition, the conditions (R1) to (R6) of the [population inference
vignette](https://bastienchassagnol.github.io/DeCovarT/articles/01-2-population-inference.html#sec-regularity)
hold. (R1) is the rank condition, (R2) assumes an interior true
composition, and (R3) fixes the dimension. (R4) holds because the
density is C^\infty in \boldsymbol p on the open simplex, where
\boldsymbol S_W is positive definite. (R5) holds because the information
is positive definite under the rank condition, and (R6) because the
support \mathbb R^G does not depend on \boldsymbol p. The
maximum-likelihood estimate is then consistent and \sqrt N-normal with
variance the inverse information. For a single bulk, the relevant limit
is the small-dispersion limit of [Sec. 3](#sec-sc-small-dispersion).

## Information and the Schur complement

Write \boldsymbol{\eta}=(c,\phi),
\boldsymbol{W}=\boldsymbol{S}\_W(\boldsymbol{p})^{-1} and
\boldsymbol{m}=\tilde{\boldsymbol{\mu}}\boldsymbol{p}. The expected
information of [Eq. 1](#eq-sc-model) has the blocks

I\_{c\phi}=0,\qquad I\_{\phi\phi}=\frac{G}{2\phi^{2}},\qquad
I\_{cc}=\frac{\boldsymbol{m}^{\top}\boldsymbol{W}\boldsymbol{m}}{\phi},\qquad
I\_{p_jc}=\frac{c\\\tilde{\boldsymbol{\mu}}\_{\cdot
j}^{\top}\boldsymbol{W}\boldsymbol{m}}{\phi},\qquad
I\_{p_j\phi}=\frac{\operatorname{tr}(\boldsymbol{W}\boldsymbol{\Sigma}\_{W,j})}{2\phi}.
\tag{4}

The two scales are orthogonal to each other, but neither is orthogonal
to the composition. The asymptotic covariance of \hat{\boldsymbol{\rho}}
is therefore the inverse of the Schur complement

I\_{\boldsymbol{\rho}\mid\boldsymbol{\eta}}
=I\_{\boldsymbol{\rho}\boldsymbol{\rho}}
-I\_{\boldsymbol{\rho}\boldsymbol{\eta}}I\_{\boldsymbol{\eta}\boldsymbol{\eta}}^{-1}I\_{\boldsymbol{\eta}\boldsymbol{\rho}},
\tag{5}

The Schur complement is never larger than
I\_{\boldsymbol{\rho}\boldsymbol{\rho}}: estimating the scales widens
the composition intervals, and the Schur complement accounts for it
without a separate correction. When an interest parameter is orthogonal
to the nuisance, its standard error is the same whether the nuisance is
known or estimated ([Cox and Reid
1987](#ref-coxParameterOrthogonalityApproximate1987));
[Eq. 4](#eq-sc-information) shows that this does not happen here. A
scalar interest parameter can always be made orthogonal by
reparametrisation; a vector one in general cannot.

The Schur complement splits exactly into a Mahalanobis term and a
covariance-derivative term. The mean
c\tilde{\boldsymbol{\mu}}\boldsymbol{p} does not depend on \phi, and the
covariance \phi\boldsymbol{S}\_W(\boldsymbol{p}) does not depend on c.
Hence I\_{c\phi}=0, the cross block \mathbf{I}\_{pc} and I\_{cc} have a
Mahalanobis term only, and \mathbf{I}\_{p\phi} and I\_{\phi\phi} have a
covariance-derivative term only. In the \boldsymbol{p} coordinates,

\mathbf{I}\_{p\mid\boldsymbol{\eta}}
=\Bigl\[\mathbf{I}\_{pp}^{\mathrm{Mah}}-\frac{\mathbf{I}\_{pc}\mathbf{I}\_{cp}}{I\_{cc}}\Bigr\]
+\Bigl\[\mathbf{I}\_{pp}^{\mathrm{cov}}-\frac{\mathbf{I}\_{p\phi}\mathbf{I}\_{\phi
p}}{I\_{\phi\phi}}\Bigr\], \qquad
I\_{p_j\phi}=\frac{\operatorname{tr}(\boldsymbol{S}\_W^{-1}\boldsymbol{\Sigma}\_{W,j})}{2\phi},
\quad I\_{\phi\phi}=\frac{G}{2\phi^{2}}, \tag{6}

and the same split holds in \boldsymbol{\rho} by congruence ([bridge
vignette](https://bastienchassagnol.github.io/DeCovarT/articles/02-3-population-single-cell-bridge.html#eq-congruence)).
The check V57h verifies it on the full 4\times4 information of
(p_1,p_2,c,\phi) at three rational points, and the population law has
the same structure (V55c). Each part loses only its own nuisance. This
agrees with the statement of the bridge vignette that the efficient
information does not depend on the capture ratio (V52d).

At the flat-EEV barycentre,
\boldsymbol{S}\_W(\boldsymbol{p}\_0)=\kappa\mathbf{I}\_G and
\operatorname{tr}(\boldsymbol{S}\_W^{-1}\boldsymbol{\Sigma}\_{W,j})=G
for every j. Then \boldsymbol{d}^{\top}\mathbf{I}\_{p\phi}=0 on the
tangent space (V57i), so estimating \phi costs no covariance information
there. Only the Mahalanobis term loses information, through c.

**The contrast form.** A contrast \boldsymbol d\in\mathbb R^J is a
direction of displacement on the simplex, with \sum_jd_j=0 so that
\boldsymbol p+h\boldsymbol d keeps unit sum. It moves the mean through
the linear combination \tilde{\boldsymbol\mu}\boldsymbol d of the
columns of \tilde{\boldsymbol\mu}, which plays the role of the design
matrix. For example \boldsymbol d=(1,-1,0,\ldots) transfers mass from
type 2 to type 1. Along \boldsymbol d, the cross terms of
[Eq. 4](#eq-sc-information) are

I\_{d\phi}=\frac{\sum_jd_j\operatorname{tr}\\\boldsymbol S_W(\boldsymbol
p)^{-1}\boldsymbol\Sigma\_{W,j}\\}{2\phi}, \qquad
I\_{dc}=\frac{c\\(\tilde{\boldsymbol\mu}\boldsymbol d)^{\top}\boldsymbol
S_W^{-1}\tilde{\boldsymbol\mu}\boldsymbol p}{\phi} \tag{7}

(ledger V48d). The term I\_{d\phi} vanishes for every contrast if and
only if the traces \operatorname{tr}(\boldsymbol
S_W^{-1}\boldsymbol\Sigma\_{W,j}) are equal, for example when the
within-type covariances are identical. The term I\_{dc} vanishes only if
\tilde{\boldsymbol\mu}\boldsymbol d is \boldsymbol S_W^{-1}-orthogonal
to the mean. The non-orthogonality does not disappear when the number of
reference cells C_j grows: the terms are non-zero at the true
covariances. Estimating the scales widens the intervals by the Schur
complement of [Eq. 5](#eq-sc-schur), and plugging them in from outside
would give narrower intervals. Spike-ins remain the only absolute
measure of RNA content per cell.

**Two levels of orthogonality.** Level 1 is orthogonality of the Fisher
information, discussed above: it fails in general. Level 2 concerns the
whitened residuals. With \boldsymbol\beta=c\boldsymbol p the mean
\tilde{\boldsymbol\mu}\boldsymbol\beta is linear. At a fixed point of a
GLS or IRLS with frozen weights,
\tilde{\boldsymbol\mu}^{\top}\boldsymbol W\boldsymbol r=\boldsymbol 0,
so (\boldsymbol W^{1/2}\boldsymbol m)^{\top}(\boldsymbol
W^{1/2}\boldsymbol r)=0 exactly: after whitening, the residual is
orthogonal to the fitted value, as for a projection. At the
maximum-likelihood estimate, \tilde{\boldsymbol\mu}^{\top}\boldsymbol
W\boldsymbol r equals minus the covariance score, which is of order 1
against n for the Mahalanobis term, so the orthogonality holds only
asymptotically (ledger V48e). Its cause is the covariance score, not the
isometric log-ratio transformation: stationarity in the interior of the
simplex does not depend on the transformation. On a face, only the
Karush–Kuhn–Tucker inequality remains.

**Why profiling remains the right tool.** Non-orthogonality does not
disqualify the profile likelihood; it is the right way to treat scales
that are not orthogonal to the composition.

1.  Profiling is joint estimation. Maximising over (c,\phi) at each
    \boldsymbol p, then over \boldsymbol p, gives the joint maximum. By
    the envelope theorem the curvature of the profile is the Schur
    complement, so profile Wald and likelihood-ratio intervals are
    first-order correct.
2.  What non-orthogonality forbids is plugging the scales in as if they
    were known. Fixing c or \phi from outside without propagating their
    uncertainty keeps only I\_{pp} and gives intervals that are too
    narrow. With orthogonality that shortcut would cost nothing.
3.  The cost is in small samples. The profile likelihood has a bias of
    order 1/n because it treats the profiled scales as known. The
    Cox–Reid adjustment needs an orthogonal reparametrisation, not
    always available for a vector \boldsymbol p. DeCovarT uses the REML
    correction of \phi instead ([Sec. 4.1](#sec-sc-reml)).
4.  The Schur complement is at most I\_{pp}, so profiling widens the
    intervals. That is the honest price of estimating the scales.

The fit uses the observed counterpart. By the envelope theorem the
negative Hessian of the profile log-likelihood
[Eq. 2](#eq-sc-profile-recap) is the Schur complement of the observed
information at the closed-form scales ([profile
Hessian](https://bastienchassagnol.github.io/DeCovarT/articles/02-1-single-cell-generative-optimisation.html#sec-profile-derivatives)),
so profile-based and joint Wald intervals coincide.
[`vcov_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/vcov_single_cell.md)
and the fit return

\widehat{\operatorname{Var}}(\hat{\boldsymbol{\rho}})=\bigl(-\nabla^{2}\ell^{\ast}(\hat{\boldsymbol{\rho}})\bigr)^{-1},
\qquad \widehat{\operatorname{Var}}(\hat{\boldsymbol{p}})
=\mathbf{J}\_{\boldsymbol{\psi}}\\\widehat{\operatorname{Var}}(\hat{\boldsymbol{\rho}})\\\mathbf{J}\_{\boldsymbol{\psi}}^{\top},
\tag{8}

as `vcov_rho` and `vcov`, with \mathbf{J}\_{\boldsymbol{\psi}} the [ILR
Jacobian](https://bastienchassagnol.github.io/DeCovarT/articles/01-1-population-generative-optimisation.html#sec-ilr-deriv).
The complementary Schur complement, which removes \boldsymbol{\rho} from
the scale block, gives `vcov_nuisance` for (c,\phi).

## Small-dispersion asymptotics in the number of cells

One bulk sample has no replicate, so the usual limit in the number of
independent observations does not apply, and the G genes are not
independent replicates either. Divide the bulk by c: the per-cell bulk
\tilde{\boldsymbol{y}}=\boldsymbol{y}/c satisfies

\tilde{\boldsymbol{y}}\sim\mathcal{N}\_G\bigl(\tilde{\boldsymbol{\mu}}\boldsymbol{p},\\n^{-1}\boldsymbol{S}\_W(\boldsymbol{p})\bigr),
\qquad n=c^{2}/\phi, \tag{9}

a family whose dispersion 1/n shrinks as the number of cells grows. That
is the small-dispersion limit of Jørgensen
([1987b](#ref-j%C3%B8rgensenSmallDispersionAsymptotics1987)). Under it
the maximum-likelihood estimate is asymptotically normal around the
realised composition, with covariance the inverse of
[Eq. 5](#eq-sc-schur), and the likelihood-ratio statistic is
asymptotically \chi^{2}. The approximation improves with the number of
cells of every type, m_j=np_j, not with G. The number of genes enters
through the residual degrees of freedom of the covariance scale
([Sec. 4.1](#sec-sc-reml)). With Gaussian cells the sum is exactly
Gaussian at any n; with counts, [Eq. 9](#eq-sc-per-cell) is a
central-limit approximation that needs every m_j to be large.

The analogy with exponential dispersion models is exact on one point and
only an analogy on another. Jørgensen
([1987a](#ref-jorgensenExponentialDispersionModels1987), Eq. 2.10,
p. 131) shows that the average of n independent draws from an
exponential dispersion model keeps its law with dispersion divided by n,
and that small-dispersion limits give normal estimates and \chi^2
deviances (Eqs 4.1–4.3, p. 135). [Eq. 9](#eq-sc-per-cell) has the same
1/n dispersion, but it is not an exponential dispersion model: its
covariance is not \sigma^2 times the variance function of a cumulant
generating function
([2.3](https://bastienchassagnol.github.io/DeCovarT/articles/02-3-population-single-cell-bridge.html#sec-bridge-curved)).
The limit applies by analogy only; the [population inference
vignette](https://bastienchassagnol.github.io/DeCovarT/articles/01-2-population-inference.html#sec-regularity)
lists what carries over from Jørgensen’s single-observation theorems
([Jørgensen 1987b](#ref-j%C3%B8rgensenSmallDispersionAsymptotics1987))
and what does not.

Four limits appear across these vignettes, and a statement proved in one
does not carry over to another.

| What grows | What it justifies | Where it is used |
|:---|:---|:---|
| Cells of every type, m_j=np_j\to\infty | a Gaussian bulk for fixed counts; intervals for one bulk (small dispersion) | this section; `RNA-Sieve`, `ReDeconv` |
| Independent bulk samples, N\to\infty | the usual likelihood-ratio and Wald theory; composition regressions | [population regularity](https://bastienchassagnol.github.io/DeCovarT/articles/01-2-population-inference.html#sec-regularity), [Sec. 8](#sec-sc-groups), `MEAD` Sect. 5 |
| Reference cells or donors, C_j\to\infty | consistency of the plug-in moments; the reference term of the variance vanishes | [Sec. 7](#sec-sc-estimated-reference) |
| Genes, G\to\infty | only under sparse dependence between genes: `MEAD`, `DECALS`; not for dense correlation | [CLT flavours](https://bastienchassagnol.github.io/DeCovarT/articles/03-1-feature-selection.html#sec-fs-clt-flavours) |

Table 1: Four asymptotic regimes and what each justifies.

**Theorem 1 (Small-dispersion limit for one bulk)** Assume c and \phi
known with n=c^2/\phi, \tilde{\boldsymbol\mu} of rank J, every
\boldsymbol\Sigma\_{W,j} positive definite and \boldsymbol p_0 in the
interior of the simplex. Let \mathbf V be a basis of the contrasts and
\boldsymbol p=\boldsymbol p_0+\mathbf V\boldsymbol t. When n\to\infty:

1.  \hat{\boldsymbol p}\to\boldsymbol p_0 in probability;
2.  \sqrt n\\(\hat{\boldsymbol t}-\boldsymbol
    t_0)\rightsquigarrow\mathcal N\bigl(\boldsymbol 0,\\\mathbf
    V^{\top}\tilde{\boldsymbol\mu}^{\top}\boldsymbol S_W(\boldsymbol
    p_0)^{-1}\tilde{\boldsymbol\mu}\mathbf V\\^{-1}\bigr);
3.  \hat{\boldsymbol t}-\boldsymbol
    t_0=(I^{\mathrm{Mah}})^{-1}\boldsymbol U^{\mathrm{Mah}}+O_p(1/n):
    the covariance score enters only at order 1/n;
4.  the expected log-likelihood is maximal at \boldsymbol p_0.

*Proof.* (i) Let \tilde{\boldsymbol y}=\boldsymbol y/c\sim\mathcal
N(\tilde{\boldsymbol\mu}\boldsymbol p_0,\boldsymbol S_W(\boldsymbol
p_0)/n). Up to a constant,

\frac{\ell_n(\boldsymbol p)}{n} =-\frac12\\(\tilde{\boldsymbol
y}-\tilde{\boldsymbol\mu}\boldsymbol p)^{\top}\boldsymbol
S_W(\boldsymbol p)^{-1}(\tilde{\boldsymbol
y}-\tilde{\boldsymbol\mu}\boldsymbol p) -\frac{1}{2n}\log\det\boldsymbol
S_W(\boldsymbol p). \tag{10}

Since \tilde{\boldsymbol y}\to\tilde{\boldsymbol\mu}\boldsymbol p_0 and
\log\det\boldsymbol S_W is bounded on the closed simplex, \ell_n/n
converges uniformly to -\tfrac12D(\boldsymbol p), with D(\boldsymbol
p)=\\\tilde{\boldsymbol\mu}(\boldsymbol p_0-\boldsymbol
p)\\^{\top}\boldsymbol S_W(\boldsymbol
p)^{-1}\\\tilde{\boldsymbol\mu}(\boldsymbol p_0-\boldsymbol p)\\. This
is zero if and only if \boldsymbol p=\boldsymbol p_0, by the rank
condition. The argmax theorem ([Vaart
2000](#ref-vaartAsymptoticStatistics2000), Thm 5.7) gives consistency.

2.  A Taylor expansion of the score around \boldsymbol t_0 gives
    \hat{\boldsymbol t}-\boldsymbol
    t_0=\\-\nabla^2\ell_n(\tilde{\boldsymbol t})\\^{-1}\\\boldsymbol
    U^{\mathrm{Mah}}+\boldsymbol U^{\mathrm{cov}}\\. The term
    \boldsymbol U^{\mathrm{Mah}} is the GLS quasi-score of the [bridge
    vignette](https://bastienchassagnol.github.io/DeCovarT/articles/02-3-population-single-cell-bridge.html#eq-bridge-score-split).
    It is of order \sqrt n, with variance I^{\mathrm{Mah}}=n\mathbf
    V^{\top}\tilde{\boldsymbol\mu}^{\top}\boldsymbol
    S_W^{-1}\tilde{\boldsymbol\mu}\mathbf V. The covariance score
    \boldsymbol U^{\mathrm{cov}} is of order 1, with mean zero and a
    variance I^{\mathrm{cov}} that does not depend on n (ledger V47a,
    V47b). Because -\nabla^2\ell_n/n converges to \mathbf
    V^{\top}\tilde{\boldsymbol\mu}^{\top}\boldsymbol
    S_W^{-1}\tilde{\boldsymbol\mu}\mathbf V, parts (ii) and (iii)
    follow.

3.  The expected log-likelihood is \mathbb E\\\ell_n(\boldsymbol
    p)=-\tfrac n2D(\boldsymbol
    p)-\tfrac12\bigl\[\operatorname{tr}\\\boldsymbol S_W(\boldsymbol
    p)^{-1}\boldsymbol S_W(\boldsymbol p_0)\\+\log\det\boldsymbol
    S_W(\boldsymbol p)\bigr\]+\mathrm{const}. The first term is maximal
    at \boldsymbol p_0, and the bracket is minimal when \boldsymbol
    S_W(\boldsymbol p)=\boldsymbol S_W(\boldsymbol p_0) (ledger V48a).

When (c,\phi) are estimated, c stays identified by the first moments
through the simplex constraint, and the Schur complement of
[Sec. 2](#sec-sc-information) replaces I^{\mathrm{Mah}}. The reservation
that the log-determinant is not multiplied by n has no first-order
effect: it enters only at O(1/n). \square

## Intervals for the composition

[`confint_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/confint_single_cell.md)
takes the bulk and the reference moments, refits, and returns one of six
intervals. Its `estimate` is the composition that the likelihood
optimises, before any conversion between cell and transcript fractions.

| `method` | Interval | Inside \[0,1\] | On a face |
|:---|:---|:---|:---|
| `"wald"` | \hat p_j\pm z\_{1-\alpha/2}\\\mathrm{SE}\_j from [Eq. 8](#eq-sc-vcov) | no | undefined |
| `"ilr"` (default) | Wald in \boldsymbol{\rho}, mapped by \boldsymbol{\psi} | yes | undefined |
| `"profile"` | likelihood-ratio inversion, scales concentrated out | yes | needs the boundary test |
| `"firth"` | Wald at the penalised estimate, also mapped by \boldsymbol{\psi} | ILR version only | estimate stays interior |
| `"bootstrap"` | parametric percentile | yes | automatic |
| `"reference"` | percentile over resampled references | yes | automatic |

Table 2: Composition intervals of the single-cell mixture.

**Delta method.** The `"wald"` interval uses the diagonal of
[Eq. 8](#eq-sc-vcov). It is symmetric and can leave \[0,1\] for a rare
type.

**Inverse ILR transformation.** The `"ilr"` interval forms the Wald
interval in \boldsymbol{\rho} and maps it back. For J=2 the endpoints of
the single coordinate are mapped by \boldsymbol{\psi}. For J\>2, draws
\boldsymbol{\rho}^{(b)}\sim\mathcal{N}\bigl(\hat{\boldsymbol{\rho}},\widehat{\operatorname{Var}}(\hat{\boldsymbol{\rho}})\bigr),
b=1,\ldots,`n_draws`, are mapped to
\boldsymbol{\psi}(\boldsymbol{\rho}^{(b)}) and the interval is the
marginal quantile of each proportion. Every draw is a composition, so
the interval stays inside the simplex. Pass `seed` for a reproducible
Monte Carlo map.

**Profile likelihood.** The `"profile"` interval
([`confint_profile_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/confint_profile_single_cell.md))
fixes p_j at a trial value, refits the other proportions and both scales
with
[`restricted_mle_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/restricted_mle_single_cell.md),
and keeps the values whose deviance stays below the \chi^{2}\_{1}
quantile ([Wilks
1938](#ref-wilksLargeSampleDistributionLikelihood1938)). The restricted
fit has J-2 free proportions plus the two scale factors; J-2 is the
dimension of that fit, not the degrees of freedom of the test, which
constrains one coordinate and has one degree of freedom. It does not
depend on the transformation and stays in \[0,1\]. An endpoint that
lands on a face is not a Wilks interval and must be read with the
boundary test of [Sec. 6](#sec-sc-tests). When both scales are given
(`mean_scale`, `variance_scale`), no nuisance parameter is profiled: the
interval is then the ordinary inversion of the likelihood-ratio test at
those scales.

**Firth penalty.** The `"firth"` interval maximises
\ell^{\ast}(\boldsymbol{\rho})+\tfrac12\log\det\\-\nabla^{2}\ell^{\ast}(\boldsymbol{\rho})\\
([`fit_firth_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/fit_firth_single_cell.md))
([Firth 1993](#ref-firthBiasReductionMaximum1993)), then reports the
Wald interval at the penalised estimate. The penalty uses the observed
profile information, with the scales concentrated out, so it adds no
free scale. The information in \boldsymbol{\rho} inherits the factor
\mathbf{S}(\boldsymbol{p}) of the ILR Jacobian, whose determinant
vanishes at a face, so the penalty tends to -\infty there and the
penalised estimate is always interior. Firth’s exact removal of the
first-order bias holds for the canonical parameter of an exponential
family; this curved Gaussian family needs a simulation check ([Firth
penalisation](https://bastienchassagnol.github.io/DeCovarT/articles/01-2-population-inference.html#sec-firth)).

**Parametric bootstrap.** The `"bootstrap"` interval
([`bootstrap_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/bootstrap_single_cell.md))
draws \boldsymbol{Y}^{(b)}\sim\mathcal{N}\bigl(\hat
c\\\tilde{\boldsymbol{\mu}}\hat{\boldsymbol{p}},\hat\phi\\\boldsymbol{S}\_W(\hat{\boldsymbol{p}})\bigr),
refits the profile model, and returns percentile intervals for the
composition and for both scales ([Efron
1979](#ref-efronBootstrapMethodsAnother1979)). The reference moments
stay fixed. When the true composition lies on a face of the simplex, the
bootstrap distribution of the estimate is not consistent ([Andrews
2000](#ref-andrewsInconsistencyBootstrapWhen2000)); a type that may be
absent is tested with [Sec. 6](#sec-sc-tests) rather than read from a
percentile interval.

**Reference bootstrap.** The `"reference"` interval
([`reference_bootstrap_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/reference_bootstrap_single_cell.md))
propagates the uncertainty of the reference itself. When every type has
at least two donors it resamples donors within each type, rebuilds
(\tilde{\boldsymbol{\mu}},\boldsymbol{\Sigma}\_{W,j}) and refits the
observed bulk. With one donor it resamples cells within each type and
regenerates the bulk from the fitted model with the original moments,
then refits with the resampled moments. Drawing that bulk from the
resampled moments instead would hide the reference error, since the bulk
and the reference would then agree by construction. Shuffling cell-type
labels is not an interval: the fitted composition moves with the labels,
which is equivariance, not sampling variability.

### Few genes: the REML calibration

The covariance scale is estimated from the whitened residual,
\hat\phi=Q(\hat{\boldsymbol{p}})/G, after fitting J mean parameters (J-1
coordinates of \boldsymbol{\rho} and c). It has \nu=G-J residual degrees
of freedom, and the maximum-likelihood divisor G biases it downwards by
a factor of about \nu/G. Every interval that plugs in \hat\phi is then
too narrow when G is small: with G=20 and J=4, \nu/G=0.8.

`variance = "reml"` in
[`confint_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/confint_single_cell.md)
and
[`confint_profile_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/confint_profile_single_cell.md)
corrects for those degrees of freedom, as restricted maximum likelihood
does for a variance component:

- the covariances of [Eq. 8](#eq-sc-vcov) are inflated by G/\nu;
- Wald and ILR quantiles come from t\_{\nu} instead of the normal, with
  a multivariate t for the Monte Carlo inverse ILR transformation when
  J\>2;
- \phi gets the chi-square interval
  \bigl\[G\hat\phi/\chi^{2}\_{\nu;1-\alpha/2},\\G\hat\phi/\chi^{2}\_{\nu;\alpha/2}\bigr\];
- the profile interval uses the cut-off

D\_{\alpha}=G\log\Bigl(1+\frac{F\_{1,\nu;1-\alpha}}{\nu}\Bigr), \tag{11}

in place of \chi^{2}\_{1;1-\alpha}.

[Eq. 11](#eq-sc-reml-cutoff) is exact in a linear model with an unknown
variance: with the variance profiled out, twice the log likelihood ratio
for one linear constraint equals G\log(1+F/\nu) for an F\_{1,\nu}
statistic. As \nu\to\infty it tends to \chi^{2}\_{1}. The bootstrap
methods ignore `variance`, because they draw \hat\phi afresh in every
replicate. The Monte Carlo check of these calibrations is
`scripts/benchmark_metrics/check_confidence_interval_coverage.R`
([Morris et al. 2019](#ref-morrisUsingSimulationStudies2019)): the
maximum-likelihood intervals under-cover with G=10 genes, and the REML
calibration brings them back to the nominal level.

## Intervals for the two scales

[`confint_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/confint_single_cell.md)
also returns `nuisance`, intervals for c and \phi. The default
`nuisance$interval` is a Wald interval on (\log c,\log\phi) from the
complementary Schur complement, which removes \boldsymbol{\rho}, mapped
back by the exponential, so both limits are positive.
`nuisance$interval_wald` is the symmetric normal interval on (c,\phi)
itself. Under `variance = "reml"`, \phi gets the chi-square interval of
[Sec. 4.1](#sec-sc-reml). The bootstrap methods replace both with
percentile intervals.

I\_{c\phi}=0 does not reduce this block to two one-parameter problems:
the complement still accounts for the estimation of the composition. The
derived quantities \hat a=\hat\phi/\hat c and \hat n=\hat c^{2}/\hat\phi
inherit the downward bias of \hat\phi, so \hat n is biased upwards. They
describe the sample; \hat n is a number of cells only when the capture
ratio is known, from the same platform or from paired samples
([Erdmann-Pham et al.
2021](#ref-erdmann-phamLikelihoodbasedDeconvolutionBulk2021)).

## Likelihood-ratio tests and the boundary

[`lrt_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/lrt_single_cell.md)
tests a value of the composition with the scales profiled out under both
hypotheses. An interior null, p_j=c_0\in(0,1), is calibrated by \chi^{2}
with as many degrees of freedom as constraints. A null on a face, p_j=0,
puts the true parameter on the boundary of the simplex: the limit is the
projection of a Gaussian score on the tangent cone, and for one absent
type with orthogonal information the statistic follows
\tfrac12\chi^{2}\_{0}+\tfrac12\chi^{2}\_{1} ([Chernoff
1954](#ref-hermanDistributionLikelihoodRatio1954); [Self and Liang
1987](#ref-selfAsymptoticPropertiesMaximum1987)).
[`lrt_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/lrt_single_cell.md)
counts the null proportions on the boundary and switches to the
chi-bar-square calibration automatically. The chi-bar-square law is a
limit. With one bulk and few genes, it can be checked by simulating
bulks under the restricted fit, recomputing the statistic on each, and
reporting the Monte Carlo p-value (1+\\\\T_b\ge T\\)/(B+1) ([North et
al. 2002](#ref-northNoteCalculationEmpirical2002)). That simulation is
under the null, not a resampling of the estimate, which is not
consistent at the boundary ([Andrews
2000](#ref-andrewsInconsistencyBootstrapWhen2000)). The restricted fit
on a face,
[`restricted_mle_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/restricted_mle_single_cell.md),
uses the same trust-region Newton driver on the remaining coordinates,
with the scales concentrated out. The theory and the chi-bar-square
weights are in the [population inference
vignette](https://bastienchassagnol.github.io/DeCovarT/articles/01-2-population-inference.html#sec-boundary).

[`deconvolute_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_single_cell.md),
which maximises by L-BFGS-B by default, can return an exact zero. There
the ILR coordinates and the Wald covariances are undefined (`NA`).
[`confint_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/confint_single_cell.md)
refits by Newton–Raphson, whose estimate stays inside the simplex, but
its Wald and ILR intervals are uninformative next to a face; the profile
interval and the boundary test are the procedures that remain valid.

### Several absent types

A null with k\ge2 absent types, p_j=0 for j\in\mathcal A, puts the truth
on a face of codimension k. The local parameter space is then a cone,
the nonnegative orthant of the k free directions, and the limit of the
likelihood-ratio statistic is a chi-bar-square mixture
\sum\_{u=0}^{k}w_u\chi^2_u ([Self and Liang
1987](#ref-selfAsymptoticPropertiesMaximum1987)). The weights are the
probabilities that the projection of a Gaussian vector onto the cone has
u positive components, the Gaussian having the inverse of the active
block of the (efficient) information as covariance. They equal the
binomial weights \binom ku2^{-k} of [the population
vignette](https://bastienchassagnol.github.io/DeCovarT/articles/01-2-population-inference.html#sec-boundary)
only when that block is diagonal, that is when the absent types carry
independent signal. Two absent types with correlated mean profiles, the
usual case for sibling cell types, do not. The weights can be computed
by Monte Carlo, drawing the Gaussian, projecting it on the cone by a
nonnegative least-squares fit in the information metric and counting the
positive components, and passed to
[`chi_bar_square_pvalue()`](https://bastienchassagnol.github.io/DeCovarT/reference/chi_bar_square_pvalue.md)
as `weights`. With estimated scales the active block is the Schur
complement of [Eq. 5](#eq-sc-schur) restricted to \mathcal A.

### Calibration by simulation under the null

The chi-bar-square law is a limit in the number of cells of every
present type ([Sec. 3](#sec-sc-small-dispersion)), with weights that
depend on the information at the unknown truth. With one bulk and few
genes, the primary calibration is a parametric bootstrap under the null
boundary:

1.  fit the restricted model, with p_j=0 for j\in\mathcal A;
2.  draw B bulks from that fit, with the reference moments fixed;
3.  refit both the full and the restricted model on each draw and record
    the statistic T_b;
4.  report (1+\\\\T_b\ge T\\)/(B+1) ([North et al.
    2002](#ref-northNoteCalculationEmpirical2002)).

When the scales are known and the null fixes every free coordinate (for
instance J=2 and p_2=0), the null law has no nuisance parameter and the
test is exact up to its Monte Carlo error. Otherwise the restricted fit
supplies the nuisance values, and the test is asymptotically valid
because it simulates under a law that satisfies the null; resampling the
unrestricted estimate instead is not consistent at the boundary
([Andrews 2000](#ref-andrewsInconsistencyBootstrapWhen2000)). The full
fit inside each replicate must start in the interior of the simplex: a
solver started on the null face can stop there, return T_b=0 and make
the test conservative. In the bivariate single-cell benchmark, a start
at the vertex chosen by non-negative least squares produced exactly that
on 5% of the null bulks
([R1](https://bastienchassagnol.github.io/DeCovarT/articles/R1-bivariate-single-cell.html#sec-scb-boundary-results)).

## An estimated, regularised reference covariance

Every interval above treats the reference moments as known. In practice
\boldsymbol\Sigma\_{W,j} is estimated from the C_j reference cells of
type j, and with C_j close to or below G the sample covariance is
singular; the plug-in is a regularised estimate
([3.2](https://bastienchassagnol.github.io/DeCovarT/articles/03-2-covariance-network-estimation.html#sec-cov-estimators)).
Three consequences follow.

**The fitted law is the wrong one, by a known amount.** With
\hat{\boldsymbol\Sigma}\_{W,j}=(1-\lambda)\boldsymbol
V_j+\lambda\boldsymbol T_j, shrinkage towards a target \boldsymbol T_j
(the diagonal of \boldsymbol V_j, or \bar v\mathbf I), the plug-in
mixture \hat{\boldsymbol S}\_W(\boldsymbol
p)=\sum_jp_j\hat{\boldsymbol\Sigma}\_{W,j} is biased towards the target.
The maximum-likelihood estimate under a wrong covariance converges to
the composition that minimises the Kullback–Leibler divergence to the
true law, not to the truth, and the observed information no longer
equals the variance of the score: a sandwich, or a bootstrap, is needed
for honest intervals.

**Shrinkage attenuates the covariance information.** With a diagonal
target and one \lambda for every type, the off-diagonal entries of the
differences
\hat{\boldsymbol\Sigma}\_{W,j}-\hat{\boldsymbol\Sigma}\_{W,k} are
(1-\lambda) times those of \boldsymbol V_j-\boldsymbol V_k, while the
diagonal entries are unchanged (ledger V52e). The derivative
\partial\boldsymbol S_W/\partial\boldsymbol p along a contrast is built
from those differences, so the off-diagonal (correlation) part of the
covariance information is attenuated, and the fit leans more on the
means and the gene variances. A diagonal target also rotates the
eigenvectors of \boldsymbol V_j, because the two matrices need not
commute; an isotropic target \bar v\mathbf I keeps them.

**The plug-in interval misses the reference error.** The variance of
\hat{\boldsymbol p} has a second term, from the sampling error of the
reference moments, that no interval of [Sec. 4](#sec-sc-intervals)
contains. With \boldsymbol\vartheta the reference moments and \mathbf
C=\mathbb
E\[-\partial^2\ell/\partial\boldsymbol\rho\\\partial\boldsymbol\vartheta^{\top}\],
the first-order two-step variance is \mathbf I^{-1}+\mathbf
I^{-1}\mathbf C\operatorname{Var}(\hat{\boldsymbol\vartheta})\mathbf
C^{\top}\mathbf I^{-1}. ([Murphy and Topel
1985](#ref-murphyEstimationInferenceTwoStep1985)) The second term
shrinks as 1/C_j, so it matters for rare types and for C_j of the order
of G. The reference bootstrap
([`reference_bootstrap_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/reference_bootstrap_single_cell.md),
[Sec. 4](#sec-sc-intervals)) estimates it by re-estimating
\boldsymbol\vartheta, shrinkage intensity included, on resampled
reference cells. The shrinkage intensity \lambda is chosen by the bulk
likelihood, as in [the covariance
vignette](https://bastienchassagnol.github.io/DeCovarT/articles/03-2-covariance-network-estimation.html#sec-cov-bulk-selection)
and in the article: the profile log-likelihood summed over the bulk
samples. The true compositions are never used, so no target leaks into
the plug-in. Tuning \lambda on the bulk samples that are then
deconvolved is a form of unsupervised domain adaptation, not independent
validation, and the interval widths do not correct for that selection.

### Parametric bootstrap at fixed parameters

A parametric bootstrap that redraws bulks from the fitted law, with the
reference moments fixed, measures the **sampling** uncertainty of
\hat{\boldsymbol p} for that composition and that reference. It does not
measure **design heterogeneity**: the spread of performance across
covariance structures or across references, which is a property of a
simulation design, not of one bulk. A simulation keeps the two apart. It
draws many bulks at exactly the same \boldsymbol p and the same
covariances (conditional bias, root mean square error and coverage), and
only then averages the conditional summaries across covariance
realisations. Methods that model several bulks jointly, such as MEAD or
RNA-Sieve, estimate a cross-sample variance from the cohort; with bulks
drawn at one fixed composition, that cohort variance is the sampling
variance, and their intervals are scored against it.

## Comparing two groups of bulk samples

The intervals above describe one bulk sample. A treatment effect is a
statement about several gastruloids. This section builds an omnibus test
of a composition change between two groups of bulk samples, then one
two-sided test and one marginal interval per cell type, from the fits of
[`deconvolute_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_single_cell.md).
There is no multiplicity adjustment: each per-type interval answers its
own question. The application, the early pulse (Chir pulse at 24 h)
against the control (Chir pulse at 48 h) in mouse gastruloids at three
time points, is in the [reproducibility
book](https://bastienchassagnol.github.io/DeCovarT_reproducibility/05-early-wnt-inference.html).

### Design and target

Each time point is analysed on its own: the reference, the gene panel
and the shrinkage intensity change with time, so time is not a
covariate. The general composition regression with sample covariates, of
which this design is the two-arm case, and its extension to repeated
samples of one individual are in the [extensions
roadmap](https://bastienchassagnol.github.io/DeCovarT/articles/05-3-extensions-roadmap.html#sec-covariates).
At one time, bulk sample i=1,\ldots,N carries the indicator

D_i=\mathbb{I}(\text{bulk } i \text{ is treated})
=\begin{cases}1&\text{treated arm (early pulse, Chir pulse at 24
h)},\\0&\text{reference arm (control, Chir pulse at 48 h)},\end{cases}
\qquad N_d=\\\\i:D_i=d\\, \tag{12}

so that an intercept is the reference-arm mean and a slope is the
treated-minus-reference difference. The independent unit is the bulk
sample, one gastruloid (or one pool), not a gene and not a cell. The G
genes sharpen each \hat{\boldsymbol{p}}\_{\cdot i}
([Sec. 3](#sec-sc-small-dispersion)) but add no replicate: with
N_0=N_1=3 the between-sample degrees of freedom are those of six
observations.

Each composition is a draw from an arm-specific law,
\boldsymbol{p}\_{\cdot i}\mid D_i=d\sim\mathcal{P}\_d, and the target is
the difference of arm means. Inference is conditional on the reference:
\tilde{\boldsymbol{\mu}}, \boldsymbol{\Sigma}\_{W,j} and the shrinkage
level \lambda are plug-in quantities, as everywhere in this vignette
except the reference bootstrap.

### Two estimands

Write \boldsymbol{\pi}\_d=E(\boldsymbol{p}\_{\cdot i}\mid D_i=d) for the
arithmetic mean composition of arm d. The two candidate estimands are

\boldsymbol{\vartheta}=\boldsymbol{\pi}\_1-\boldsymbol{\pi}\_0, \qquad
\boldsymbol{\beta}\_1=E(\boldsymbol{\rho}\_i\mid
D_i=1)-E(\boldsymbol{\rho}\_i\mid D_i=0), \tag{13}

with \boldsymbol{\rho}\_i=\mathbf{V}^{\top}\log\boldsymbol{p}\_{\cdot i}
the ILR coordinates. \mathbf{1}^{\top}\boldsymbol{\vartheta}=0, so
\boldsymbol{\vartheta} has J-1 free components, as many as
\boldsymbol{\beta}\_1.

|  | \boldsymbol{\vartheta}, mean proportions | \boldsymbol{\beta}\_1, mean ILR coordinates | \operatorname{alr}\boldsymbol\pi_1-\operatorname{alr}\boldsymbol\pi_0, log-ratio of mean proportions |
|:---|:---|:---|:---|
| Unit | percentage points of cells | log-ratios between balances of types | log-ratios of arm-mean shares |
| Per-type reading | absolute: type j gains \vartheta_j | relative to the other types | relative to the reference type |
| Geometry | closed: one gain is another’s loss | Euclidean (Aitchison) | Euclidean in alr coordinates |
| A type at zero | allowed | undefined | allowed in a sample, not in an arm mean |
| Heteroscedastic arms | unaffected | null differs from \boldsymbol{\vartheta}=\mathbf{0} | null equals \boldsymbol{\vartheta}=\mathbf{0} |

Table 3: The estimands of a composition change. The third column is
`MEAD`’s coefficient under a softmax link
([Sec. 8.5](#sec-sc-groups-mead)).

Under the logistic-normal law \boldsymbol{\rho}\_i\mid
D_i=d\sim\mathcal{N}\_{J-1}(\boldsymbol{\beta}\_0+\boldsymbol{\beta}\_1d,\boldsymbol{\Xi}\_d)
([Aitchison and Shen 1980,
261–72](#ref-aitchisonLogisticnormalDistributionsProperties1980)),

\boldsymbol{\pi}\_d=\int\boldsymbol{\psi}(\boldsymbol{z})\\
\varphi\_{J-1}(\boldsymbol{z};\boldsymbol{\beta}\_0+\boldsymbol{\beta}\_1d,\boldsymbol{\Xi}\_d)\\d\boldsymbol{z}
\neq\boldsymbol{\psi}(\boldsymbol{\beta}\_0+\boldsymbol{\beta}\_1d)
\tag{14}

as soon as \boldsymbol{\Xi}\_d\neq\mathbf{0}, because \boldsymbol{\psi}
is not linear (Jensen’s inequality). An interval for
\boldsymbol{\beta}\_1 mapped through \boldsymbol{\psi} is therefore not
an interval for \boldsymbol{\vartheta}, even with the same data and the
same model.

The two global nulls coincide when the arms share one covariance.
\Phi(\boldsymbol{b})=E\log\sum_je^{(\mathbf{V}(\boldsymbol{b}+\boldsymbol{\varepsilon}))\_j},
\boldsymbol{\varepsilon}\sim\mathcal{N}(\mathbf{0},\boldsymbol{\Xi}),
has gradient \mathbf{V}^{\top}\boldsymbol{\pi}(\boldsymbol{b}) and
Hessian E\\\mathbf{V}^{\top}\mathbf{S}(\boldsymbol{p})\mathbf{V}\\,
positive definite because
\mathbf{S}(\boldsymbol{p})=\operatorname{diag}(\boldsymbol{p})-\boldsymbol{p}\boldsymbol{p}^{\top}
has kernel \operatorname{span}(\mathbf{1}) and
\mathbf{V}^{\top}\mathbf{1}=\mathbf{0}. A strictly convex function has
an injective gradient, so with \boldsymbol{\Xi}\_0=\boldsymbol{\Xi}\_1,
\boldsymbol{\vartheta}=\mathbf{0} if and only if
\boldsymbol{\beta}\_1=\mathbf{0}. With
\boldsymbol{\Xi}\_0\neq\boldsymbol{\Xi}\_1 the two nulls differ: two
arms can share their mean log-ratios and still differ in mean
proportions. The same convexity makes
\boldsymbol{b}\mapsto\boldsymbol{\pi}(\boldsymbol{b}) invertible by
Newton’s method, which is how the proportion null is imposed when the
covariances differ.

A per-type ILR contrast does not escape the relative reading. Rotating
\mathbf{V} so that its first column is
\boldsymbol{u}\_j\propto\mathbf{V}^{\top}(\boldsymbol{e}\_j-\mathbf{1}/J)
gives the pivot coordinate of type j ([Fišerová and Hron 2011,
455–68](#ref-fiserovaInterpretationOrthonormalCoordinates2011)), and

\boldsymbol{u}\_j^{\top}\boldsymbol{\rho}=\sqrt{\tfrac{J}{J-1}}\\
\operatorname{clr}\_j(\boldsymbol{p}) =\sqrt{\tfrac{J}{J-1}}\Bigl\\\log
p_j-\tfrac1J\textstyle\sum\_\ell\log p\_\ell\Bigr\\. \tag{15}

A pivot contrast is a rescaled centred log-ratio contrast: it can be
positive while p_j falls, if the other types fall faster. The benefit of
the ILR transformation is a full-rank omnibus in J-1 coordinates, not an
absolute per-type effect; only \vartheta_j has that reading.

An additive log-ratio \log(p_j/p_r) against a reference type r reads as
an odds ratio and would be the natural per-type scale if one type kept
its share across arms. On the gastruloid estimates no type does (the
[book](https://bastienchassagnol.github.io/DeCovarT_reproducibility/05-early-wnt-inference.html#sec-ewnt-design)
gives the numbers), so it stays a remark.

### Strategies for the omnibus test

The two-level model separates the two sources of variation:

\boldsymbol{\rho}\_i\mid
D_i\sim\mathcal{N}\_{J-1}\bigl(\boldsymbol{\beta}\_0+\boldsymbol{\beta}\_1D_i,\\\boldsymbol{\Xi}\_{D_i}\bigr),
\qquad
\hat{\boldsymbol{\rho}}\_i\mid\boldsymbol{\rho}\_i\approx\mathcal{N}\_{J-1}\bigl(\boldsymbol{\rho}\_i,\\\boldsymbol{U}\_i\bigr),
\qquad
\boldsymbol{U}\_i=\widehat{\operatorname{Var}}(\hat{\boldsymbol{\rho}}\_i),
\tag{16}

where \boldsymbol{\Xi}\_d is the between-gastruloid covariance of arm d
and \boldsymbol{U}\_i is `vcov_rho` of [Eq. 8](#eq-sc-vcov). Three
strategies differ in what they do with \boldsymbol{U}\_i.

1.  **Plug-in.** \boldsymbol{U}\_i=\mathbf{0}:
    \hat{\boldsymbol{\rho}}\_i is treated as observed. The
    between-sample spread absorbs the deconvolution error, with no way
    to tell the two apart.
2.  **Propagated.** \boldsymbol{U}\_i enters once. It is the inverse of
    a Schur complement ([Eq. 5](#eq-sc-schur)), so the estimation of c_i
    and \phi_i is already in it; adding a variance for c_i, \phi_i, or
    for a_i=\phi_i/c_i and n_i=c_i^2/\phi_i, counts it twice.
3.  **Ignored.** The proportions \hat{\boldsymbol{p}}\_{\cdot i} are
    compared directly, for example with a Welch test per type
    ([Sec. 8.4](#sec-sc-groups-glh)). Their spread mixes both sources.

**Marginalising \boldsymbol{\rho}\_i.** With the Gaussian measurement
layer of [Eq. 16](#eq-sc-groups-model),

\hat{\boldsymbol{\rho}}\_i\sim\mathcal{N}\_{J-1}\bigl(\boldsymbol{\beta}\_0+\boldsymbol{\beta}\_1D_i,\\\boldsymbol{\Xi}\_{D_i}+\boldsymbol{U}\_i\bigr).
\tag{17}

This closed form assumes a quadratic profile log-likelihood around
\hat{\boldsymbol{\rho}}\_i, the regime of
[Sec. 3](#sec-sc-small-dispersion). The exact alternative integrates the
profile likelihood of each bulk itself,

L_i(\boldsymbol{\beta},\boldsymbol{\Xi})=\int
\exp\bigl\\\ell^{\ast}\_i(\boldsymbol{\rho})-\ell^{\ast}\_i(\hat{\boldsymbol{\rho}}\_i)\bigr\\\\
\varphi\_{J-1}(\boldsymbol{\rho};\boldsymbol{\beta}\_0+\boldsymbol{\beta}\_1D_i,\boldsymbol{\Xi}\_{D_i})\\d\boldsymbol{\rho},
\tag{18}

an integrated profile likelihood: \ell^{\ast}\_i is not a density in
\boldsymbol{\rho}, so [Eq. 18](#eq-sc-groups-integrated) is a
pseudo-likelihood. It needs numerical integration in J-1 dimensions:
Laplace’s method at the mode of the integrand ([Tierney and Kadane 1986,
82–86](#ref-tierneyAccurateApproximationsPosterior1986)), adaptive
Gauss–Hermite quadrature ([Pinheiro and Bates 1995,
12–35](#ref-pinheiroApproximationsLogLikelihoodFunction1995)), or
quasi-Monte Carlo importance sampling. Fixing the nodes
\boldsymbol{\rho}\_{ik} once per bulk turns
[Eq. 18](#eq-sc-groups-integrated) into a weighted sum,
\sum_k\omega\_{ik}\varphi(\boldsymbol{\rho}\_{ik};\cdot), so
\ell^{\ast}\_i is evaluated once per node and never inside the
second-stage optimiser. The arm means [Eq. 14](#eq-sc-groups-mean) are
also fixed-node sums. On a face of the simplex the profile likelihood is
flat along the face direction: \hat{\boldsymbol{\rho}}\_i is at infinity
and \boldsymbol{U}\_i does not exist, so
[Eq. 17](#eq-sc-groups-gaussian) is undefined, while
[Eq. 18](#eq-sc-groups-integrated) stays finite because \varphi decays.
Such a bulk needs a broad proposal for its nodes rather than one built
from \boldsymbol{U}\_i. The logistic-normal law itself puts no mass on a
face: a type that is truly absent in an arm needs a zero-augmented
model.

**Integration rules.** Write d=J-1 for the dimension of
\boldsymbol{\rho}\_i. The optimiser evaluates
[Eq. 18](#eq-sc-groups-integrated) for every bulk at every trial value
of the second-stage parameters, so the cost of one evaluation of
\ell^{\ast}\_i (one G\times G factorisation) decides what is feasible.
Five rules are available.

*Gaussian route.* Replace \ell^{\ast}\_i by its quadratic expansion at
\hat{\boldsymbol{\rho}}\_i with covariance \boldsymbol{U}\_i. The
integral becomes a convolution of two Gaussians,

\log L_i\approx\tfrac12\log\lvert\boldsymbol{U}\_i\rvert
-\tfrac12\log\lvert\boldsymbol{U}\_i+\boldsymbol{\Xi}\_{D_i}\rvert
-\tfrac12(\hat{\boldsymbol{\rho}}\_i-\boldsymbol{m}\_i)^{\top}
(\boldsymbol{U}\_i+\boldsymbol{\Xi}\_{D_i})^{-1}(\hat{\boldsymbol{\rho}}\_i-\boldsymbol{m}\_i),
\tag{19}

with \boldsymbol{m}\_i=\boldsymbol{\beta}\_0+\boldsymbol{\beta}\_1D_i.
It is closed-form and differentiable in the parameters, and exact when
\ell^{\ast}\_i is quadratic. It degrades when the mass of the integrand
moves away from \hat{\boldsymbol{\rho}}\_i. The displacement diagnostic
\delta_i measures that shift: the distance of the integrand mode from
\hat{\boldsymbol{\rho}}\_i in standard errors of
\hat{\boldsymbol{\rho}}\_i.

*Laplace.* Find by Newton steps the mode \boldsymbol{\rho}\_i^{\ast} of
f_i=\ell^{\ast}\_i+\log\varphi(\cdot;\boldsymbol{m}\_i,\boldsymbol{\Xi}\_{D_i}),
and integrate the Gaussian with the curvature
\boldsymbol{A}\_i=-\nabla^{2}f_i(\boldsymbol{\rho}\_i^{\ast}), which
gives \log L_i\approx
f_i(\boldsymbol{\rho}\_i^{\ast})-\ell^{\ast}\_i(\hat{\boldsymbol{\rho}}\_i)+\tfrac
d2\log 2\pi-\tfrac12\log\lvert\boldsymbol{A}\_i\rvert. On a quadratic
profile Laplace returns [Eq. 19](#eq-route-gaussienne) exactly (V61c).
On any other profile it follows the mode where the Gaussian route stays
at \hat{\boldsymbol{\rho}}\_i.

*Adaptive Gauss–Hermite quadrature (AGHQ).* Place a Gauss–Hermite grid
of k nodes per dimension at \boldsymbol{\rho}\_i^{\ast}, scaled by
\boldsymbol{A}\_i^{-1/2} ([Liu and Pierce
1994](#ref-liuNoteGaussHermite1994)). The rule is exact for a Gaussian
times a polynomial of degree at most 2k-1 (V61d), and k=1 is Laplace. It
costs k^{d} evaluations of \ell^{\ast}\_i. Pinheiro and Bates
([1995](#ref-pinheiroApproximationsLogLikelihoodFunction1995)) compare
it with Laplace, non-adaptive quadrature and importance sampling in
nonlinear mixed-effects models. ([Jin and Andersson
2020](#ref-jinNoteAccuracyAdaptive2020)) correct the error rate stated
by Liu and Pierce and relate the AGHQ error to that of Laplace.
([Bilodeau et al. 2024](#ref-bilodeauStochasticConvergenceRates2024))
give stochastic convergence rates for a family of adaptive rules that
includes AGHQ, and recover the Laplace rate at k=1. A reference
implementation is the R package `aghq` ([Stringer
2021](#ref-stringerImplementingApproximateBayesian2021)).

*Non-adaptive grids.* Gauss–Hermite or quasi-Monte-Carlo points centred
at \hat{\boldsymbol{\rho}}\_i and scaled by \boldsymbol{U}\_i, without a
mode search. The nodes miss the mass of the integrand when the group law
pulls the mode away from \hat{\boldsymbol{\rho}}\_i.

*Hybrid route.* The optimiser keeps the closed form
[Eq. 19](#eq-route-gaussienne). For each bulk with \delta_i above a
threshold \delta\_{\mathrm{close}}, the pair
(\hat{\boldsymbol{\rho}}\_i,\boldsymbol{U}\_i) is replaced by the
Gaussian pseudo-observation that reproduces the Laplace expansion at
\boldsymbol{\rho}\_i^{\ast}, and the parameters are refitted. The aim is
Laplace accuracy without leaving the closed form. This route is not in
the package: `fit_groups_hybrid()` belongs to the companion book code.

| Rule | Cost per bulk | Main limit |
|----|----|----|
| Gaussian route | none (closed form) | biased when \delta_i is large |
| Laplace | Newton to the mode, then one evaluation | error from the skewness of the profile |
| AGHQ of order k | Newton to the mode, then k^{d} | cost exponential in d |
| Non-adaptive grids | k^{d} (Gauss–Hermite) or N points (QMC) | nodes misplaced when the mode shifts |
| Hybrid route | Laplace for distant bulks, none inside the optimiser | iterations may fail to stabilise |

Table 4: Integration rules for [Eq. 18](#eq-sc-groups-integrated).

The accuracy of Laplace depends on d relative to the information
available. Recent bounds require in general d^{2}\ll n and propose a
skewness correction ([Katsevich
2023](#ref-katsevichLaplaceApproximationAccuracy2023)). Here n plays
roughly the role of the number of genes. This comparison is heuristic,
since the profile of a misspecified reference can be far from quadratic.

*Implementation policy.* The package default of
[`log_marginal_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/log_marginal_single_cell.md)
is `method = "adaptive"` with `order = 3` (Laplace is
`method = "laplace"` or `order = 1`; the Gaussian route is
`method = "gaussian"`). The policy is to fit with the Gaussian route,
correct with the hybrid route for the bulks with
\delta_i\>\delta\_{\mathrm{close}}, and check with AGHQ of order 3 while
3^{d} stays small. A small grid centred at the mode beats a large grid
misplaced from it. For the mean composition
\mathbb{E}\[\operatorname{softmax}(\mathbf{V}\boldsymbol{z})\], a tensor
grid of order 7 in d=13 would need 360.9 GiB of indices (V61e), so we
switch to quasi-Monte Carlo points at larger d.

**A part at zero in one arm.** The Gaussian routes stay available on the
sub-composition of the K parts present in every bulk. Log-ratios among
kept parts do not depend on the parts left out, which is
subcompositional coherence ([Aitchison 1982,
139–60](#ref-aitchisonStatisticalAnalysisCompositional1982)). An
interior bulk gives
\hat{\boldsymbol{\rho}}^{K}\_i=\mathbf{V}\_K^{\top}\log\hat{\boldsymbol{p}}\_{K,i}
and, by the delta method,
\boldsymbol{U}^{K}\_i=\mathbf{A}\boldsymbol{U}\_i\mathbf{A}^{\top} with
\mathbf{A}=\mathbf{V}\_K^{\top}\mathbf{E}\_K(\mathbf{I}-\mathbf{1}\hat{\boldsymbol{p}}\_{\cdot
i}^{\top})\mathbf{V}, \mathbf{E}\_K the rows of the kept parts. A bulk
on the face of the dropped parts is the maximum-likelihood fit of the
reduced model without them, so its \boldsymbol{U}^{K}\_i is the observed
covariance of that reduced fit. The dropped part is tested on its own,
by the boundary likelihood-ratio test of [Sec. 6](#sec-sc-tests). When
fewer than two parts remain in an arm (a vertex: one type alone), no
log-ratio contrast exists, and an interval for that type would need a
zero model or a prior; none is given. The expected information
([`expected_vcov_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/expected_vcov_single_cell.md))
is a check of the observed \boldsymbol{U}\_i at interior points; it is
singular on a face for the same reason.

**The between-sample covariance.** Within one arm of three samples the
centred empirical covariance has rank at most N_d-1=2; pooled over two
arms, at most N-2=4. An unrestricted \boldsymbol{\Xi}\_d is not
estimable for J-1\>2. Three structures are used, from one to J-1
parameters: \tau^2\mathbf{I}, \tau_d^2\mathbf{I} (one per arm, the
default of
[`fit_composition_groups()`](https://bastienchassagnol.github.io/DeCovarT/reference/fit_composition_groups.md),
because nothing says that both arms vary equally), and a common
diagonal. With \tau^2\mathbf{I} the two nulls of
[Sec. 8.2](#sec-sc-groups-estimands) coincide; with \tau_d^2\mathbf{I}
they do not.

**Reference laws.** The likelihood-ratio statistic
T\_{\mathrm{LR}}=2\\\ell(\hat{\boldsymbol{\theta}})-\ell(\hat{\boldsymbol{\theta}}\_0)\\
is referred to \chi^2\_{J-1} by Wilks’ theorem ([Wilks 1938,
60–62](#ref-wilksLargeSampleDistributionLikelihood1938)), a limit in the
number of samples, not of genes. Classical MANOVA on
\hat{\boldsymbol{\rho}}\_i (plug-in, homoscedastic Gaussian errors)
offers four statistics built from the eigenvalues of
\mathbf{E}^{-1}\mathbf{H}, with \mathbf{H} and \mathbf{E} the hypothesis
and error cross-product matrices:

| Statistic | Measures | Usual strength |
|:---|:---|:---|
| Pillai’s trace | between-group share of the total variation | most robust to unequal covariances |
| Wilks’ \Lambda | share of variation not explained by groups | classical benchmark when assumptions hold |
| Hotelling–Lawley trace | sum of between/within ratios | power when the effect lies on one direction |
| Roy’s largest root | the largest ratio only | most powerful on one direction, liberal otherwise |

Table 5: The four MANOVA statistics.

With two groups \mathbf{H} has rank one, so the four statistics are
monotone functions of Hotelling’s
T^2=\frac{N_0N_1}{N}\bar{\boldsymbol{\delta}}^{\top}\mathbf{S}\_{\mathrm{pooled}}^{-1}\bar{\boldsymbol{\delta}}
([Hotelling 1931,
360–78](#ref-hotellingGeneralizationStudentsRatio1931)) and give one
exact F\_{J-1,\\N-J} p-value. Pillai’s robustness buys nothing in a
two-arm design, Box’s test of equal covariances cannot be computed with
rank-two arm covariances, and with J-1=4 and N=6 the reference law is
F\_{4,1}. Heteroscedastic alternatives calibrate the statistic by
resampling: the bootstrap MANOVA of Konietschke et al. ([2015,
291–301](#ref-konietschkeParametricNonparametricBootstrap2015)), or a
parametric bootstrap under the fitted null with Monte Carlo p-value
(1+\\\\T_b\ge T\\)/(B+1) ([North et al. 2002,
439](#ref-northNoteCalculationEmpirical2002)). The parametric bootstrap
is either conditional (summary level: draw
\hat{\boldsymbol{\rho}}\_i^{(b)} from [Eq. 17](#eq-sc-groups-gaussian)
with \boldsymbol{U}\_i fixed) or full (draw bulks from the fitted
single-cell model, refit each one). Neither is consistent when the true
composition sits on a face ([Andrews 2000,
399–405](#ref-andrewsInconsistencyBootstrapWhen2000)).

### General linear hypothesis and per-type contrasts

Stack
\boldsymbol{\theta}=(\boldsymbol{\beta}\_0^{\top},\boldsymbol{\beta}\_1^{\top})^{\top}\in\mathbb{R}^{2(J-1)}.
The ILR global null is linear,

H_0:\mathbf{L}\boldsymbol{\theta}=\mathbf{0},\qquad
\mathbf{L}=\begin{pmatrix}\mathbf{0}\_{(J-1)\times(J-1)}&\mathbf{I}\_{J-1}\end{pmatrix},
\qquad\operatorname{rank}\mathbf{L}=J-1, \tag{20}

with Wald statistic
T\_{\mathrm{W}}=(\mathbf{L}\hat{\boldsymbol{\theta}})^{\top}\\\mathbf{L}\widehat{\operatorname{Var}}(\hat{\boldsymbol{\theta}})\mathbf{L}^{\top}\\^{-1}\mathbf{L}\hat{\boldsymbol{\theta}}
and the likelihood-ratio statistic of
[Sec. 8.3](#sec-sc-groups-strategies). Writing all J equalities
\pi\_{1j}=\pi\_{0j} adds one redundant row: the proportion null has J-1
independent constraints,
H_0:\mathbf{V}^{\top}(\boldsymbol{\pi}\_1-\boldsymbol{\pi}\_0)=\mathbf{0},
nonlinear in
(\boldsymbol{\beta}\_0,\boldsymbol{\beta}\_1,\boldsymbol{\Xi}\_0,\boldsymbol{\Xi}\_1).

For type j, H\_{0j}:\vartheta_j=0 against \vartheta_j\neq0, with three
routes to a 95 % marginal interval and a two-sided p-value.

1.  **Delta method.** h_j(\boldsymbol{\theta})=\pi\_{1j}-\pi\_{0j} and
    \widehat{\operatorname{Var}}(\hat\vartheta_j)=\nabla
    h_j^{\top}\widehat{\operatorname{Var}}(\hat{\boldsymbol{\theta}})\nabla
    h_j. Cheap, symmetric, and calibrated by a normal limit that six
    samples do not reach; a diagnostic.

2.  **Profile inversion.** Fix \vartheta_j=v, refit the other parameters
    (the constraint is solved along the pivot direction
    \boldsymbol{u}\_j, along which p_j increases strictly), and keep the
    v whose deviance stays below \chi^2\_{1;0.95}
    ([Sec. 4](#sec-sc-intervals)). The interval respects
    \vartheta_j\in(-1,1); its calibration can be checked by a bootstrap.

3.  **Welch test on the proportions.** \hat\vartheta_j=\bar p\_{1j}-\bar
    p\_{0j}, \widehat{\operatorname{se}}^2=s\_{1j}^2/N_1+s\_{0j}^2/N_0
    and

    \nu_j=\frac{\bigl(s\_{1j}^2/N_1+s\_{0j}^2/N_0\bigr)^2}
    {\frac{(s\_{1j}^2/N_1)^2}{N_1-1}+\frac{(s\_{0j}^2/N_0)^2}{N_0-1}}
    \tag{21}

    degrees of freedom ([Welch 1947,
    28–35](#ref-welchGeneralizationStudentsProblem1947); [Satterthwaite
    1946,
    110–14](#ref-satterthwaiteApproximateDistributionEstimates1946)). It
    assumes Gaussian proportions with unequal variances. The empirical
    variance s\_{dj}^2 already holds both biological and deconvolution
    variation, so no Fisher variance is added to it. Splitting the two,
    \hat\tau\_{dj}^2=\max\\0,s\_{dj}^2-N_d^{-1}\sum\_{i:D_i=d}\widehat{\operatorname{Var}}(\hat
    p\_{ji})\\ and
    \widehat{\operatorname{Var}}(\hat\vartheta_j)=\sum_d\\\hat\tau\_{dj}^2/N_d+N_d^{-2}\sum\_{i:D_i=d}\widehat{\operatorname{Var}}(\hat
    p\_{ji})\\, subtracts two noisy numbers when N_d=3; the two-level
    model does the same split by likelihood.

A Monte Carlo alternative to routes 1 and 2 is the percentile interval
of a parametric bootstrap from the full fit, with the p-value that
inverts it,
\min\\1,2\min(\\\\\vartheta_j^{(b)}\le0\\+1,\\\\\vartheta_j^{(b)}\ge0\\+1)/(B+1)\\,
so that interval and p-value agree.

The \boldsymbol{U}\_i used throughout are observed information. The
expected counterpart follows from the Gaussian information formula
applied to [Eq. 1](#eq-sc-model): the block missing from
[Eq. 4](#eq-sc-information) is

I\_{p_jp_k}=\frac{c^2}{\phi}\tilde{\boldsymbol{\mu}}\_{\cdot
j}^{\top}\boldsymbol{W}\tilde{\boldsymbol{\mu}}\_{\cdot k}
+\frac12\operatorname{tr}\bigl(\boldsymbol{W}\boldsymbol{\Sigma}\_{W,j}\boldsymbol{W}\boldsymbol{\Sigma}\_{W,k}\bigr),
\tag{22}

and
I\_{\boldsymbol{\rho}\boldsymbol{\rho}}=\mathbf{J}\_{\boldsymbol{\psi}}^{\top}I\_{\boldsymbol{p}\boldsymbol{p}}\mathbf{J}\_{\boldsymbol{\psi}},
I\_{\boldsymbol{\rho}\boldsymbol{\eta}}=\mathbf{J}\_{\boldsymbol{\psi}}^{\top}I\_{\boldsymbol{p}\boldsymbol{\eta}}
before the Schur complement [Eq. 5](#eq-sc-schur).

### Relation to MEAD’s composition regression

`MEAD` regresses the composition on sample covariates, \mathbb
E\boldsymbol p\_{\cdot i}=h(\boldsymbol b_0+\mathbf
A_0^{\top}\boldsymbol f_i), with h “the identity or softmax”, and fits
it by the estimating equation \tfrac1N\sum_i\\\hat{\boldsymbol
p}\_{1:(J-1),i}-h(\boldsymbol b+\mathbf A^{\top}\boldsymbol
f_i)\_{1:(J-1)}\\\tilde{\boldsymbol f}\_i^{\top}=\mathbf 0,
\tilde{\boldsymbol f}\_i=(1,\boldsymbol f_i^{\top})^{\top}, with a
sandwich variance ([Xie et al.
2026](#ref-xieStatisticalInferenceCell2026), Eqs 8–10, pp. 14–16). Its
compositions are random (“the GLM framework assumes that they are
random”, Remark 4, p. 15), independent across individuals (Assumption
7), with no law stated; the simulations draw them from a Dirichlet law
(p. 21). With the arm indicator as the only covariate, \boldsymbol
f_i=D_i, the model reduces to our design.

- **Identity link.** \mathbf A_0=\boldsymbol\vartheta, our proportion
  estimand. The estimating equation gives \hat{\mathbf
  A}=\bar{\boldsymbol p}\_1-\bar{\boldsymbol p}\_0 (MEAD centres
  \boldsymbol f_i, which changes \boldsymbol b only), and the sandwich
  with the empirical plug-in of \operatorname{Cov}(\boldsymbol p\_{\cdot
  i}) is \hat\sigma\_{1j}^2/N_1+\hat\sigma\_{0j}^2/N_0 with divisor N_d:
  the Welch route 3 of [Sec. 8.4](#sec-sc-groups-glh) with variances
  shrunk by (N_d-1)/N_d, two thirds when N_d=3 (ledger V55e).
- **Softmax link.** With the last logit fixed at zero (the paper does
  not state its parametrisation), \mathbf A_0 is the additive log-ratio
  difference of the arm-mean compositions,
  \operatorname{alr}\boldsymbol\pi_1-\operatorname{alr}\boldsymbol\pi_0
  (ledger V55e). It targets a log-ratio of means, not the mean log-ratio
  \boldsymbol\beta_1, so its null is \boldsymbol\vartheta=\mathbf 0
  whatever the arm covariances ([Table 3](#tbl-sc-groups-estimands)).
- **Tests.** `MEAD` tests the global null H_0:\mathbf A_0=\mathbf 0
  (p. 17), and its group comparisons use “a naive two-sample t-test”
  (p. 24); it gives no contrast matrix. Its validity needs N=o(G)
  (Theorem 4, pp. 16–17), easily met with N=6 bulks; its reported
  coverage of group differences falls from 0.93 with 86 samples to 0.81
  with 1000 (Table 5, p. 27).

The two-level logistic-normal model of
[Sec. 8.3](#sec-sc-groups-strategies) adds four things to that
regression. (a) The general linear hypothesis
[Eq. 20](#eq-sc-groups-glh) gives both the omnibus test and one contrast
and interval per type. (b) The measurement layer \boldsymbol U_i
separates the deconvolution error from the spread between gastruloids,
\boldsymbol\Xi_d; `MEAD` plugs \hat{\boldsymbol p}\_{\cdot i} in, so its
sandwich mixes the two, as the “ignored” strategy does. (c) Arm-specific
covariances \boldsymbol\Xi_d are allowed. (d) The proportion null is
imposed exactly, through the Newton inversion of \boldsymbol
b\mapsto\boldsymbol\pi(\boldsymbol b). “Logistic-normal” names the law
of the compositions; “multinomial” is kept for cell counts ([random
compositions](https://bastienchassagnol.github.io/DeCovarT/articles/02-3-population-single-cell-bridge.html#sec-bridge-random-composition)).

### Functions

| Step | Function |
|:---|:---|
| per-bulk \hat{\boldsymbol{\rho}}\_i, \boldsymbol{U}\_i | `deconvolute_single_cell(optimiser = "newton")` (`rho`, `vcov_rho`) |
| arm means [Eq. 14](#eq-sc-groups-mean) | [`mean_composition_logistic_normal()`](https://bastienchassagnol.github.io/DeCovarT/reference/mean_composition_logistic_normal.md), [`standard_normal_nodes()`](https://bastienchassagnol.github.io/DeCovarT/reference/standard_normal_nodes.md) |
| two-level fit, Gaussian or integrated marginal | [`fit_composition_groups()`](https://bastienchassagnol.github.io/DeCovarT/reference/fit_composition_groups.md), [`integration_nodes_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/integration_nodes_single_cell.md) |
| omnibus test, \chi^2 or bootstrap | [`test_composition_groups()`](https://bastienchassagnol.github.io/DeCovarT/reference/test_composition_groups.md) |
| per-type contrasts | [`contrast_composition_groups()`](https://bastienchassagnol.github.io/DeCovarT/reference/contrast_composition_groups.md) |

Table 6: Functions of the group comparison.

## What these intervals do not cover

- **The reference is a plug-in.** Every method except the reference
  bootstrap treats (\tilde{\boldsymbol{\mu}},\boldsymbol{\Sigma}\_{W,j})
  as known. No sandwich or higher-order term corrects for the estimation
  of \boldsymbol{\Sigma}\_{W,j}; the reference bootstrap is the
  implemented route.
- **One donor has no between-donor layer.** \phi inflates the covariance
  globally but cannot correct its shape, so with a reference from one
  donor the intervals describe within-donor variation only.
- **The variance function must be right.** The determinant term of the
  likelihood adds information only if
  \phi\\\boldsymbol{S}\_W(\boldsymbol{p}) is the true covariance.
  Otherwise the quasi-score of the [quasi-likelihood
  view](https://bastienchassagnol.github.io/DeCovarT/articles/01-2-population-inference.html#sec-decovart-glm)
  is the safer estimator.
- **Gaussian cells.** The sum of Gaussian cells is exactly Gaussian. For
  count data, [Eq. 9](#eq-sc-per-cell) is a central-limit approximation
  that needs many cells of every type.

| Question | Procedure | Function |
|:---|:---|:---|
| interval for a proportion, interior estimate | inverse ILR transformation, or profile | `confint_single_cell(method = "ilr")`, [`confint_profile_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/confint_profile_single_cell.md) |
| few genes, G-J small | the same, with the REML calibration | `variance = "reml"` |
| proportion close to zero | Firth penalty, or profile | `confint_single_cell(method = "firth")` |
| is type j absent? | boundary likelihood-ratio test | [`lrt_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/lrt_single_cell.md) |
| no trust in the asymptotics | parametric bootstrap | [`bootstrap_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/bootstrap_single_cell.md) |
| uncertainty of the reference | reference bootstrap | [`reference_bootstrap_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/reference_bootstrap_single_cell.md) |
| capture ratio and number of cells | log-scale Wald or REML chi-square | `confint_single_cell()$nuisance` |
| did the composition change between two arms? | likelihood-ratio test of the two-level model | [`test_composition_groups()`](https://bastienchassagnol.github.io/DeCovarT/reference/test_composition_groups.md) |
| which types changed, and by how much? | per-type contrast of mean proportions | [`contrast_composition_groups()`](https://bastienchassagnol.github.io/DeCovarT/reference/contrast_composition_groups.md) |

Table 7: Which single-cell procedure answers which question.

## Group procedures to avoid

Each procedure below has been proposed for a composition change between
arms with few replicates. Each answers another question, or answers this
one with a wrong calibration.

> **Centred log-ratio contrasts with a replicate bootstrap**
>
> The contrast
> \overline{\operatorname{clr}}\_{1j}-\overline{\operatorname{clr}}\_{0j},
> with
> \operatorname{clr}\_j(\boldsymbol{p})=\log(p_j+\varepsilon)-J^{-1}\sum\_\ell\log(p\_\ell+\varepsilon),
> and a percentile bootstrap of the replicates within each arm, makes a
> good picture and a poor test.
>
> 1.  The N_0N_1=9 early-minus-standard pairwise differences come from
>     six samples: they span a space of dimension N-1=5, so they are not
>     nine observations, and their range is not an interval.
> 2.  A bootstrap of three values per arm has ten distinct resamples per
>     arm; its percentile interval has no claim to 95 % coverage.
> 3.  It treats \hat{\boldsymbol{p}}\_{\cdot i} as exact and drops
>     \boldsymbol{U}\_i, so deconvolution error and biological variation
>     are not separated.
> 4.  \sum_j\operatorname{clr}\_j=0, so the J\times J covariance of the
>     centred log-ratios has rank J-1 and cannot be inverted for a
>     multivariate test; the ILR coordinates remove the redundant
>     direction.
> 5.  The pseudo-count changes the estimand,
>     \log(p_j+\varepsilon)-\overline{\log(\boldsymbol{p}+\varepsilon)}
>     \neq\operatorname{clr}\_j(\boldsymbol{p}), most for rare types and
>     for exact zeros.
>
> A centred log-ratio contrast is also relative
> ([Eq. 15](#eq-sc-groups-pivot)): a type can come out “up” because the
> others went down, with its own share unchanged or lower.

> **Chi-square independence test on pooled pseudo-counts**
>
> Turning \hat{\boldsymbol{p}}\_{\cdot i} into counts
> N_i\hat{\boldsymbol{p}}\_{\cdot i} and testing independence in the
> 2\times J table of arm by type ([Agresti 2013, sect.
> 3.2](#ref-agrestiCategoricalDataAnalysis2013)), or fitting the
> equivalent log-linear or multinomial-logit model, invents the total
> N_i: the p-value shrinks without limit as N_i grows. Pooling the three
> gastruloids of an arm replaces biological replication by cells, a
> pseudo-replication. Bulk RNA-seq observes no cell counts.

> **scCODA and voomCLR on deconvolution estimates**
>
> scCODA ([Büttner et al. 2021, 1](#ref-buttnerScCODABayesianModel2021))
> and voomCLR ([Assefa et al.
> 2024](#ref-assefaAssessingDifferentialCell2024), abstract) model
> observed cell-type counts of single-cell experiments, with low sample
> sizes in mind. Their likelihoods and variance models are those of
> counts; fed with estimated fractions they inherit the invented totals
> of the previous callout and ignore \boldsymbol{U}\_i. They are
> references for the design question, not tools for DeCovarT output.

> **Exact permutation with three samples per arm**
>
> There are \binom{6}{3}=20 allocations of the labels; a symmetric
> two-sided permutation test has smallest p-value 2/20=0.1 and cannot
> reject at 5 %. Its exactness also needs equal laws under the null,
> which unequal arm variances break.

> **Unconstrained arm covariances and classical MANOVA**
>
> An arm of three samples has a covariance of rank at most two. A model
> with two unrestricted \boldsymbol{\Xi}\_d, or a MANOVA that needs one
> covariance per arm, is not estimable once J-1\>2; any apparent
> arm-specific correlation is set by the penalty or the prior, not by
> the data.

> **Wilks’ chi-square justified by the number of genes**
>
> The genes sharpen each per-sample estimate; they are not replicates of
> the treatment effect. A \chi^2\_{J-1} reference for six samples is an
> approximation to check by simulation or to replace by a bootstrap.

> **Variance counted twice**
>
> Adding the per-sample Fisher variances to the empirical variance of
> \hat{\boldsymbol{p}}\_{\cdot i}, or adding a variance for c_i and
> \phi_i to \boldsymbol{U}\_i, counts the deconvolution error twice
> ([Sec. 8.3](#sec-sc-groups-strategies)).

## References

Agresti, Alan. 2013. *Categorical Data Analysis*. 3rd edn. Wiley.

Aitchison, J. 1982. ‘The Statistical Analysis of Compositional Data’.
*Journal of the Royal Statistical Society: Series B (Methodological)* 44
(2): 139–60. <https://doi.org/10.1111/j.2517-6161.1982.tb01195.x>.

Aitchison, J., and S. M. Shen. 1980. ‘Logistic-Normal Distributions:
Some Properties and Uses’. *Biometrika* 67 (2): 261–72.
<https://doi.org/10.1093/biomet/67.2.261>.

Andrews, Donald W. K. 2000. ‘Inconsistency of the Bootstrap When a
Parameter Is on the Boundary of the Parameter Space’. *Econometrica* 68
(2): 399–405. <https://doi.org/10.1111/1468-0262.00114>.

Assefa, Alemu Takele et al. 2024. ‘Assessing Differential Cell
Composition in Single-Cell Studies Using voomCLR’. *bioRxiv*, ahead of
print. <https://doi.org/10.1101/2024.09.12.612645>.

Bilodeau, Blair, Alex Stringer, and Yanbo Tang. 2024. ‘Stochastic
Convergence Rates and Applications of Adaptive Quadrature in Bayesian
Inference’. *Journal of the American Statistical Association* 119 (545):
690–700. <https://doi.org/10.1080/01621459.2022.2141635>.

Büttner, M., J. Ostner, C. L. Müller, F. J. Theis, and B. Schubert.
2021. ‘scCODA Is a Bayesian Model for Compositional Single-Cell Data
Analysis’. *Nature Communications* 12: 6876.
<https://doi.org/10.1038/s41467-021-27150-6>.

Chernoff, Herman. 1954. ‘On the Distribution of the Likelihood Ratio’.
*The Annals of Mathematical Statistics* 25 (3): 573–78.
<https://doi.org/10.1214/aoms/1177728725>.

Cox, D. R., and N. Reid. 1987. ‘Parameter Orthogonality and Approximate
Conditional Inference’. *Journal of the Royal Statistical Society:
Series B (Methodological)* 49 (1): 1–18.
<https://doi.org/10.1111/j.2517-6161.1987.tb01422.x>.

Efron, B. 1979. ‘Bootstrap Methods: Another Look at the Jackknife’. *The
Annals of Statistics* 7 (1): 1–26.
<https://doi.org/10.1214/aos/1176344552>.

Erdmann-Pham, Dan D., Jonathan Fischer, Justin Hong, and Yun S. Song.
2021. ‘Likelihood-Based Deconvolution of Bulk Gene Expression Data Using
Single-Cell References’. *Genome Research* 31 (10): 1794–806.
<https://doi.org/10.1101/gr.272344.120>.

Firth, David. 1993. ‘Bias Reduction of Maximum Likelihood Estimates’.
*Biometrika* 80 (1): 27–38. <https://doi.org/10.1093/biomet/80.1.27>.

Fišerová, Eva, and Karel Hron. 2011. ‘On the Interpretation of
Orthonormal Coordinates for Compositional Data’. *Mathematical
Geosciences* 43 (4): 455–68.
<https://doi.org/10.1007/s11004-011-9333-x>.

Hotelling, Harold. 1931. ‘The Generalization of Student’s Ratio’. *The
Annals of Mathematical Statistics* 2 (3): 360–78.
<https://doi.org/10.1214/aoms/1177732979>.

Jin, Shaobo, and Björn Andersson. 2020. ‘A Note on the Accuracy of
Adaptive Gauss–Hermite Quadrature’. *Biometrika* 107 (3): 737–44.
<https://doi.org/10.1093/biomet/asz080>.

Jørgensen, Bent. 1987a. ‘Exponential Dispersion Models’. *Journal of the
Royal Statistical Society Series B: Statistical Methodology* 49 (2):
127–45. <https://doi.org/10.1111/j.2517-6161.1987.tb01685.x>.

Jørgensen, Bent. 1987b. ‘Small Dispersion Asymptotics’. *Brazilian
Journal of Probability and Statistics* 1 (1): 59–90.

Katsevich, Anya. 2023. *The Laplace Approximation Accuracy in High
Dimensions: A Refined Analysis and New Skew Correction*. arXiv.
<https://doi.org/10.48550/arxiv.2306.07262>.

Konietschke, Frank, Arne C. Bathke, Solomon W. Harrar, and Markus Pauly.
2015. ‘Parametric and Nonparametric Bootstrap Methods for General
MANOVA’. *Journal of Multivariate Analysis* 140: 291–301.
<https://doi.org/10.1016/j.jmva.2015.05.001>.

Liu, Qing, and Donald A. Pierce. 1994. ‘A Note on Gauss–Hermite
Quadrature’. *Biometrika* 81 (3): 624–29.
<https://doi.org/10.1093/biomet/81.3.624>.

Morris, Tim P., Ian R. White, and Michael J. Crowther. 2019. ‘Using
Simulation Studies to Evaluate Statistical Methods’. *Statistics in
Medicine* 38 (11): 2074–102. <https://doi.org/10.1002/sim.8086>.

Murphy, Kevin M., and Robert H. Topel. 1985. ‘Estimation and Inference
in Two-Step Econometric Models’. *Journal of Business & Economic
Statistics* 3 (4): 370–79.
<https://doi.org/10.1080/07350015.1985.10509471>.

North, B. V., D. Curtis, and P. C. Sham. 2002. ‘A Note on the
Calculation of Empirical p Values from Monte Carlo Procedures’. *The
American Journal of Human Genetics* 71 (2): 439–41.
<https://doi.org/10.1086/341527>.

Pinheiro, José C., and Douglas M. Bates. 1995. ‘Approximations to the
Log-Likelihood Function in the Nonlinear Mixed-Effects Model’. *Journal
of Computational and Graphical Statistics* 4 (1): 12–35.
<https://doi.org/10.1080/10618600.1995.10474663>.

Satterthwaite, F. E. 1946. ‘An Approximate Distribution of Estimates of
Variance Components’. *Biometrics Bulletin* 2 (6): 110–14.
<https://doi.org/10.2307/3002019>.

Self, Steven G., and Kung-Yee Liang. 1987. ‘Asymptotic Properties of
Maximum Likelihood Estimators and Likelihood Ratio Tests Under
Nonstandard Conditions’. *Journal of the American Statistical
Association* 82 (398): 605–10.
<https://doi.org/10.1080/01621459.1987.10478472>.

Stringer, Alex. 2021. *Implementing Approximate Bayesian Inference Using
Adaptive Quadrature: The Aghq Package*. arXiv.
<https://doi.org/10.48550/arxiv.2101.04468>.

Tierney, Luke, and Joseph B. Kadane. 1986. ‘Accurate Approximations for
Posterior Moments and Marginal Densities’. *Journal of the American
Statistical Association* 81 (393): 82–86.
<https://doi.org/10.1080/01621459.1986.10478240>.

Vaart, A. W. van der. 2000. *Asymptotic Statistics*. Cambridge
University Press.

Welch, B. L. 1947. ‘The Generalization of “Student’s” Problem When
Several Different Population Variances Are Involved’. *Biometrika* 34
(1–2): 28–35. <https://doi.org/10.1093/biomet/34.1-2.28>.

Wilks, S. S. 1938. ‘The Large-Sample Distribution of the Likelihood
Ratio for Testing Composite Hypotheses’. *The Annals of Mathematical
Statistics* 9 (1): 60–62. <https://doi.org/10.1214/aoms/1177732360>.

Xie, Dongyue, Lin Gui, and Jingshu Wang. 2026. ‘Statistical Inference
for Cell Type Deconvolution’. *Journal of the Royal Statistical Society
Series B: Statistical Methodology* 88 (4): 1449–68.
<https://doi.org/10.1093/jrsssb/qkag054>.
