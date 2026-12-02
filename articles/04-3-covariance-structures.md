# 4.3 Covariance structures and the covariance share of the Fisher information

> **Scope**
>
> The simulations of this package need cell-type covariances whose
> geometry is set by design, not inherited from a random graph. This
> vignette gives the generators of the matched core experiment
> ([§2.4](https://bastienchassagnol.github.io/DeCovarT/articles/R2-matched-core.md))
> and of the reference-estimation experiment ([§2.4, reference
> estimation](https://bastienchassagnol.github.io/DeCovarT/articles/R4-reference-estimation.md)):
>
> 1.  [Sec. 1](#sec-cs-laws) states the two bulk laws the covariances
>     enter;
> 2.  [Sec. 2](#sec-cs-gpcm) builds covariances from a volume, a shape
>     and an orientation, the parametrisation of model-based clustering;
> 3.  [Sec. 3](#sec-cs-block) groups genes into modules;
> 4.  [Sec. 4](#sec-cs-factor) adds a size-like direction and a low-rank
>     biological subspace, with prescribed principal angles between cell
>     types;
> 5.  [Sec. 5](#sec-cs-fcov) perturbs the covariances so that the share
>     of the Fisher information carried by the covariance reaches a
>     target, with the mean information held fixed.
>
> Mean profiles are in
> [4.1](https://bastienchassagnol.github.io/DeCovarT/articles/04-1-synthetic-scenarios.html#sec-lr-block-mu),
> covariances from sparse gene networks in
> [4.4](https://bastienchassagnol.github.io/DeCovarT/articles/04-4-network-overlap.md),
> and the estimation of a covariance from reference cells in
> [3.2](https://bastienchassagnol.github.io/DeCovarT/articles/03-2-covariance-network-estimation.md).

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

## Two covariance laws

A covariance generator returns one G\times G matrix per cell type. The
bulk law decides how they combine. A purified profile per type, drawn
once and mixed, gives the population (quadratic) law; a sum of m_j=np_j
independent cells per type, divided by the number of cells n, gives the
single-cell (linear) law:

\boldsymbol V\_{\mathrm{pop}}(\boldsymbol p)=\boldsymbol S_B(\boldsymbol
p) =\sum_jp_j^2\boldsymbol\Sigma\_{B,j}, \qquad \boldsymbol
V\_{\mathrm{sc}}(\boldsymbol p)=\frac1n\boldsymbol S_W(\boldsymbol p)
=\frac1n\sum_jp_j\boldsymbol\Sigma\_{W,j}. \tag{1}

> **Note 1: Where the two weights come from**
>
> A profile drawn once per type and scaled by p_j contributes
> p_j^2\boldsymbol\Sigma\_{B,j} (random-profile model); m_j=np_j
> independent cells contribute m_j\boldsymbol\Sigma\_{W,j}
> (fixed-composition aggregation), hence \boldsymbol V\_{\mathrm{sc}} on
> the per-cell scale. The derivations and the class the two laws share
> are in
> [2.3](https://bastienchassagnol.github.io/DeCovarT/articles/02-3-population-single-cell-bridge.html#sec-bridge-mechanisms);
> [`simulate_bulk_mixture()`](https://bastienchassagnol.github.io/DeCovarT/reference/simulate_bulk_mixture.md)
> draws the first.

Both laws are drawn with a Cholesky factor: with \boldsymbol
V=\boldsymbol L\boldsymbol L^{\top} and
\boldsymbol\varepsilon\sim\mathcal N_G(\boldsymbol 0,\mathbf I),
\boldsymbol\mu\boldsymbol p+\boldsymbol L\boldsymbol\varepsilon has the
required law (the affine-image property above). One
\boldsymbol\varepsilon fed to the factors of both laws gives a pair of
bulks on common random numbers, with the correct marginal law for each.

## Volume, shape and orientation

Every covariance has the eigendecomposition
\boldsymbol\Sigma_j=\lambda_j\mathbf D_j\mathbf A_j\mathbf D_j^{\top},
with volume \lambda_j=\|\boldsymbol\Sigma_j\|^{1/G} (the geometric mean
of the eigenvalues), shape \mathbf A_j (diagonal, determinant one, the
relative eigenvalues) and orientation \mathbf D_j (orthogonal, the
eigenvectors). Celeux and Govaert
([1995](#ref-celeuxGaussianParsimoniousClustering1995)) built the
parsimonious families of Gaussian model-based clustering on that
decomposition: each of the three parts is equal across groups (E),
variable (V), or the identity (I). The same letters label the `mclust`
models ([Fraley et al. 2026](#ref-R-mclust); [Fraley and Raftery
2002](#ref-fraleyModelbasedClustering2002)).

| Geometry    | Families                               |
|-------------|----------------------------------------|
| Spherical   | EII, VII                               |
| Diagonal    | EEI, VEI, EVI, VVI                     |
| Ellipsoidal | EEE, EVE, VEE, VVE, EEV, VEV, EVV, VVV |

Table 1: The fourteen volume–shape–orientation families.

[`generate_gpcm_covariances()`](https://bastienchassagnol.github.io/DeCovarT/reference/generate_gpcm_covariances.md)
draws seven of them, one per question.

| Family | What differs between types | Role in the simulations |
|----|----|----|
| VII | volume only, spherical | negative control: no correlation, isotropic noise |
| VEI | volume only, shared diagonal shape | type-specific scale of independent genes |
| VVI | volume and gene variances | independent genes with type-specific variances |
| EEE | nothing | one covariance for every type |
| VEE | volume only, shared correlated shape | one gene programme at type-specific scales |
| EEV | orientation only | main hypothesis: same spectrum, rotated gene programmes |
| VVE | volume and shape, same orientation | counterpoint to EEV |

Table 2: Families drawn by
[`generate_gpcm_covariances()`](https://bastienchassagnol.github.io/DeCovarT/reference/generate_gpcm_covariances.md).

The conclusion of Celeux and Govaert ([1995,
792](#ref-celeuxGaussianParsimoniousClustering1995)) recommends the
families with varying volumes and a common shape and orientation,
\[\lambda_k\mathbf I\], \[\lambda_k\mathbf B\] and \[\lambda_k\mathbf
C\], that is VII, VEI and VEE; EEV and VVE stay as the orientation and
shape contrasts. Fitted with known labels, the ellipsoidal families
whose `mclust` M-step inverts each type’s scatter matrix (VEE, EVE, VVE,
EEV, VEV, EVV, VVV) need C_j\ge G+1 cells of each type, EEE needs
\sum_j(C_j-1)\ge G, and the diagonal and spherical families need
C_j\ge2.
[`family_minimum_cells()`](https://bastienchassagnol.github.io/DeCovarT/reference/family_minimum_cells.md)
returns these conditions and the free-parameter counts of their Table 1
(ledger V54b, V54c).

EEE has a special status. With
\boldsymbol\Sigma\_{W,j}=\boldsymbol\Sigma for every type, the
single-cell covariance \boldsymbol S_W(\boldsymbol p)=\boldsymbol\Sigma
does not depend on the composition, and the covariance part of the
single-cell information is zero; the population law still carries
covariance information away from the barycentre
([2.3](https://bastienchassagnol.github.io/DeCovarT/articles/02-3-population-single-cell-bridge.html#sec-fisher-bridge)).
EEV isolates the hypothesis that cell types differ by the orientation of
their gene programmes while volume and shape stay comparable. That
hypothesis is plausible; the simulations test it, they do not assume it.

Show the code

``` r

eev <- generate_gpcm_covariances("EEV", n_genes = 20, n_celltypes = 3, seed = 1)
# Same eigenvalues, different eigenvectors.
apply(eev$sigma, 3, function(s) round(eigen(s)$values[1:3], 3))
```

## Gene modules

[`generate_block_covariance()`](https://bastienchassagnol.github.io/DeCovarT/reference/generate_block_covariance.md)
groups the genes of each type into modules: genes of one module share a
correlation, genes of different modules are uncorrelated. Module
membership is drawn per type, so two types with the same block sizes and
correlation couple different genes. A module is the simplest stand-in
for a pathway; a known module is also where a structured penalty would
apply a lower penalty when the covariance is estimated
([3.2](https://bastienchassagnol.github.io/DeCovarT/articles/03-2-covariance-network-estimation.html#sec-cov-structured)).

## Size direction and low-rank biological subspace

### Generator

A cell of type j is the mean plus a size-like factor, a low-rank
biological factor and an isotropic residual:

\boldsymbol x_c=\tilde{\boldsymbol\mu}\_{\cdot j}+\tau\boldsymbol u_jt_c
+\mathbf U_j\boldsymbol\Lambda^{1/2}\boldsymbol
z_c+\boldsymbol\varepsilon_c, \qquad t_c\sim\mathcal N(0,1),\\
\boldsymbol z_c\sim\mathcal N_d(\boldsymbol 0,\mathbf I),\\
\boldsymbol\varepsilon_c\sim\mathcal N_G(\boldsymbol 0,\sigma^2\mathbf
I), \tag{2}

so that

\boldsymbol\Sigma\_{W,j}=\tau^2\boldsymbol u_j\boldsymbol u_j^{\top}
+\mathbf U_j\boldsymbol\Lambda\mathbf U_j^{\top}+\sigma^2\mathbf I,
\qquad \boldsymbol u_j=\tilde{\boldsymbol\mu}\_{\cdot
j}/\lVert\tilde{\boldsymbol\mu}\_{\cdot j}\rVert . \tag{3}

- The size direction is the mean profile itself. A cell-wide factor
  (cell size, cycle phase, capture) moves every gene in proportion to
  its mean, which is the rank-one extrinsic term of the count covariance
  ([3.3](https://bastienchassagnol.github.io/DeCovarT/articles/03-3-measurement-expression-models.html#eq-count-covariance)).
  Adding a technical rank-one factor and, separately, a multiplicative
  size process would count that variation twice.
- The biological subspace \mathbf U_j (G\times d, d=2 by default) is
  orthogonal to every size direction. That is a convention that makes
  the three parts of [Eq. 3](#eq-cs-factor) identifiable in the
  simulation; it is not a statement about biology.
- [`generate_factor_covariances()`](https://bastienchassagnol.github.io/DeCovarT/reference/generate_factor_covariances.md)
  returns the three parts separately, so their contribution to the
  Fisher information and to the estimation error can be read one by one.

Probabilistic principal component analysis is the special case \tau=0,
\mathbf U_j\boldsymbol\Lambda\mathbf U_j^{\top}=\mathbf W\mathbf
W^{\top} with a spherical residual; factor analysis replaces
\sigma^2\mathbf I by a diagonal of uniquenesses (Murphy 2022, sect.
20.2.1–20.2.2; Tipping and Bishop 1999). TODO-cite: Murphy 2022,
Probabilistic Machine Learning: An Introduction, MIT Press, ISBN
9780262046824; Tipping & Bishop 1999, JRSS-B 61(3):611–622,
doi:10.1111/1467-9868.00196. Neither is in inst/REFERENCES.bib.

### Principal angles between types

The orientation of the biological subspace of type j relative to type 1
is set by its principal angles. With \mathbf Q orthonormal and
orthogonal to \mathbf U_1 (and to the size directions),

\mathbf U_j=\mathbf U_1\mathbf C+\mathbf Q\mathbf S, \qquad \mathbf
C=\operatorname{diag}(\cos\theta_k),\\ \mathbf
S=\operatorname{diag}(\sin\theta_k), \tag{4}

has orthonormal columns and principal angles exactly \theta_k to \mathbf
U_1
([`rotate_subspace()`](https://bastienchassagnol.github.io/DeCovarT/reference/rotate_subspace.md),
checked by
[`principal_angles()`](https://bastienchassagnol.github.io/DeCovarT/reference/principal_angles.md)).
Spectrum, trace and determinant of the biological part are unchanged, so
the angle moves the orientation only, as in the EEV family. The
simulations use \theta\in\\30^\circ,60^\circ,90^\circ\\. An angle of
0^\circ is excluded: the two subspaces would coincide, and with equal
spectra the biological parts of the types would be identical.

### Identifiability of the factors

The loadings of a factor model are not identified: for any orthogonal
\mathbf R, \mathbf W\mathbf R gives the same covariance \mathbf W\mathbf
W^{\top}+\boldsymbol\Psi. A G\times d factor model therefore has
G+Gd-d(d-1)/2 identifiable parameters, not G+Gd; the usual remedies are
orthonormal loadings ordered by eigenvalue, a lower triangular loading
matrix with a positive diagonal, sparsity priors, rotation criteria such
as varimax, or non-Gaussian latent factors (Murphy 2022, sect. 20.2.4
and its footnote 3).

Two consequences for this package:

- The simulations score covariances and subspaces, never loadings. The
  Frobenius error of \hat{\boldsymbol\Sigma} and the principal angles
  between estimated and true subspaces are invariant to \mathbf R
  ([`covariance_error()`](https://bastienchassagnol.github.io/DeCovarT/reference/covariance_error.md)).
- Fitting the factor model with free loadings is exploratory: it finds a
  subspace, not the true axes. Fixing the loading pattern from prior
  knowledge, a confirmatory use, removes the rotation but needs that
  knowledge; `estimate_covariance_factor(structure = "fixed_loadings")`
  covers the case where the loadings are known and only the uniquenesses
  are estimated. This distinction is ours; the textbook chapter above
  does not use the terms exploratory and confirmatory.

## A target covariance share of the information

### Why not the overlap

The MixSim average overlap \bar\varpi measures how hard it is to tell
the cell types apart from one cell, and predicts the error of every
method
([4.2](https://bastienchassagnol.github.io/DeCovarT/articles/04-2-distances-overlap-metrics.md)).
It mixes the information of the means and of the covariances, so it
cannot say why a covariance-aware fit would beat a mean-only fit. The
tangent Fisher information separates them
([4.1](https://bastienchassagnol.github.io/DeCovarT/articles/04-1-synthetic-scenarios.html#nte-desc-fisher)):

\mathbf I_T=\mathbf I_T^{\mathrm{mean}}+\mathbf I_T^{\mathrm{cov}},
\qquad f\_{\mathrm{cov}}=\frac{\operatorname{tr}\mathbf
I_T^{\mathrm{cov}}}{\operatorname{tr}\mathbf I_T}, \tag{5}

with \mathbf I_T=\mathbf B^{\top}\mathbf I\mathbf B for an orthonormal
basis \mathbf B of the contrasts (\mathbf B^{\top}\mathbf 1=\boldsymbol
0). The matched core experiment sets f\_{\mathrm{cov}} by design and
records \bar\varpi as a secondary descriptor.
[`fisher_split()`](https://bastienchassagnol.github.io/DeCovarT/reference/fisher_split.md)
returns both parts under either law.

### Where the two parts come from

For a Gaussian whose mean \boldsymbol m(\boldsymbol\vartheta) and
covariance \boldsymbol V(\boldsymbol\vartheta) both depend on the
parameter, the expected information is \boldsymbol m_a^{\top}\boldsymbol
V^{-1}\boldsymbol m_b+\tfrac12\operatorname{tr}(\boldsymbol
V^{-1}\boldsymbol V_a\boldsymbol V^{-1}\boldsymbol V_b), with
\boldsymbol m_a=\partial\boldsymbol m/\partial\vartheta_a and
\boldsymbol V_a=\partial\boldsymbol V/\partial\vartheta_a. Signal
processing calls it the Slepian–Bangs formula, after Slepian (1954) and
Bangs (1971); El Bouch et al. ([2024,
1306](#ref-elbouchFullSlepianBangsFormula2024)) recall that attribution
before extending the formula to parameters on Lie groups. Its derivation
from the score and the Hessian is
[`thm-score-general`](https://bastienchassagnol.github.io/DeCovarT/articles/02-1-single-cell-generative-optimisation.html#thm-score-general)
of 2.1, and the symmetric-matrix argument behind the factor \tfrac12 is
in
[4.1](https://bastienchassagnol.github.io/DeCovarT/articles/04-1-synthetic-scenarios.html#nte-desc-fisher).
The two summands of [Eq. 5](#eq-cs-fcov) are its two terms.

The split starts in the score. With \boldsymbol r=\boldsymbol
y-\boldsymbol m and \boldsymbol K=\boldsymbol V^{-1},

s_a=\underbrace{\boldsymbol m_a^{\top}\boldsymbol K\boldsymbol
r}\_{\text{mean}} +\underbrace{\tfrac12\bigl\\\boldsymbol
r^{\top}\boldsymbol K\boldsymbol V_a\boldsymbol K\boldsymbol
r-\operatorname{tr}(\boldsymbol K\boldsymbol
V_a)\bigr\\}\_{\text{covariance}} . \tag{6}

A weighted or generalised least-squares fit with a frozen working
covariance solves the quasi-score \boldsymbol m_a^{\top}\boldsymbol
K\boldsymbol r=0 and drops the second bracket, which has mean zero. It
keeps \mathbf I_T^{\mathrm{mean}} and loses \mathbf I_T^{\mathrm{cov}}.
The second derivative of the log-likelihood holds terms linear in
\boldsymbol r and a \boldsymbol V\_{ab} term; the expectation removes
both, which is why the expected information has only the two terms above
while the observed information used by the fit has more. The nested
estimators of
[2.3](https://bastienchassagnol.github.io/DeCovarT/articles/02-3-population-single-cell-bridge.html#sec-bridge-baselines)
separate the two parts on one bulk: GLS at a frozen covariance against
the full likelihood.

### Construction at fixed mean information

Fix an anchor composition \boldsymbol p_0 in the interior of the
simplex, a base covariance \boldsymbol S, symmetric modes \mathbf E_q
and loadings \boldsymbol a_q\in\mathbb R^J with \boldsymbol
p_0^{\top}\boldsymbol a_q=0, q=1,\ldots,Q:

\boldsymbol\Sigma\_{W,j}(t)=\boldsymbol S+t\sum\_{q=1}^Qa\_{jq}\mathbf
E_q . \tag{7}

Then \boldsymbol S_W(\boldsymbol p_0)=\boldsymbol S+t\sum_q(\boldsymbol
p_0^{\top}\boldsymbol a_q)\mathbf E_q=\boldsymbol S for every t (ledger
V48h), so the whole tangent mean information \mathbf
I_T^{\mathrm{mean}}=n\mathbf
B^{\top}\tilde{\boldsymbol\mu}^{\top}\boldsymbol
S^{-1}\tilde{\boldsymbol\mu}\mathbf B is fixed at \boldsymbol p_0,
while, with whitened modes \mathbf H_q=\boldsymbol S^{-1/2}\mathbf
E_q\boldsymbol S^{-1/2}, \mathbf A=\[\boldsymbol a_1,\ldots,\boldsymbol
a_Q\] and the Gram \mathbf G_E(q,r)=\operatorname{tr}(\mathbf H_q\mathbf
H_r),

\mathbf I_T^{\mathrm{cov}}(t)=\frac{t^2}2\\(\mathbf B^{\top}\mathbf
A)\\\mathbf G_E\\(\mathbf B^{\top}\mathbf A)^{\top} \tag{8}

grows as t^2 (ledger V48j). With Q\ge J-1, \mathbf B^{\top}\mathbf A of
full rank and linearly independent \mathbf H_q, every contrast receives
covariance information. Writing M=\operatorname{tr}\mathbf
I_T^{\mathrm{mean}} and K=\operatorname{tr}\mathbf
I_T^{\mathrm{cov}}(1), f\_{\mathrm{cov}}(t)=t^2K/(M+t^2K) and a target
f^\star\in\[0,1) is reached at

t^\star=\sqrt{\frac{f^\star M}{(1-f^\star)K}} \tag{9}

(ledger V48i). Every \boldsymbol\Sigma\_{W,j}(t) is positive definite if
and only if 1+t\lambda_k(\mathbf B_j)\>0 for all k, with \mathbf
B_j=\sum_qa\_{jq}\mathbf H_q; for t\ge0 the admissible range is
t\<t\_{\max}=\min_j\\-1/\lambda\_{\min}(\mathbf B_j)\\ over the types
with a negative eigenvalue. A target is used only when
t^\star\le0.85\\t\_{\max}, because the conditioning of the covariances
degrades near the boundary.

[`fcov_modes()`](https://bastienchassagnol.github.io/DeCovarT/reference/fcov_modes.md)
draws modes with \operatorname{tr}\mathbf H_q=0 and \lVert\mathbf
H_q\rVert_F=1, and loadings in the orthogonal complement of \boldsymbol
p_0. The zero trace has a second use: when the scales c and \phi are
estimated rather than known, the cross information
I\_{p_j\phi}=\operatorname{tr}(\boldsymbol
S^{-1}\boldsymbol\Sigma\_{W,j})/(2\phi) does not depend on t, so the
covariance information is not lost to the Schur complement of the
scales.
[`perturb_covariances_fcov()`](https://bastienchassagnol.github.io/DeCovarT/reference/perturb_covariances_fcov.md)
returns the covariances at t^\star, t\_{\max}, the achieved share, M and
K.

Show the code

``` r

gram <- matrix(c(1, 0.9, 0.1, 0.9, 1, 0.1, 0.1, 0.1, 1), 3)
mu <- generate_mean_signature_matrix(20, 3, mean_scale = 10, target_gram = gram,
  nonnegative = TRUE, seed = 1)
s <- generate_factor_covariances(mu, angle = 60, seed = 2)$total[, , 1]
p0 <- rep(1, 3) / 3
out <- perturb_covariances_fcov(5000 * s, mu, p0, target = 0.25,
  n_cells = 100, seed = 3)
c(t = out$t, t_max = out$t_max, f_cov = out$f_cov)
fisher_split(p0, mu, out$sigma, law = "single_cell", n_cells = 100)$f_cov
```

### The number of cells caps the reachable share

\mathbf I_T^{\mathrm{mean}} is proportional to the number of cells n
while \mathbf I_T^{\mathrm{cov}} does not depend on it
([2.3](https://bastienchassagnol.github.io/DeCovarT/articles/02-3-population-single-cell-bridge.html#sec-fisher-bridge)).
The admissible range does not depend on n or on the scale of \boldsymbol
S either (the modes are whitened by \boldsymbol S). The largest
reachable share is therefore

f\_{\max}(n)=\frac{K\\(0.85\\t\_{\max})^2}{n\\M_1+K\\(0.85\\t\_{\max})^2},
\qquad M=nM_1, \tag{10}

which falls as n grows. Inflating \boldsymbol S by a factor s divides
M_1 by s and leaves K and t\_{\max} unchanged: the per-cell noise level
is the knob that makes a share reachable. With fixed per-cell
covariances, increasing n makes the means more precise and lowers the
share the covariance can carry; that is the regime of real bulks, where
n is in the thousands.

### Flat modes on an isotropic base: an EEV family

Random modes concentrate the perturbation on a few eigenvectors, which
reach the positive-definite boundary early and keep t\_{\max} small. The
matched core
([§2.4](https://bastienchassagnol.github.io/DeCovarT/articles/R2-matched-core.md))
uses instead \boldsymbol S=\mathbf I_G (G even) and two modes of flat
spectrum,

\mathbf H_1=\frac{1}{\sqrt G}\begin{pmatrix}\mathbf I&\mathbf 0\\\mathbf
0&-\mathbf I\end{pmatrix}, \qquad \mathbf H_2=\frac{1}{\sqrt
G}\begin{pmatrix}\mathbf 0&\mathbf I\\\mathbf I&\mathbf 0\end{pmatrix},
\qquad \boldsymbol\Sigma\_{W,j}(t)=\kappa\\\mathbf U\Bigl(\mathbf
I+t\sum\_{q=1}^2a\_{jq}\mathbf H_q\Bigr)\mathbf U^{\top}, \tag{11}

with one random rotation \mathbf U per covariance realisation and the
loadings \mathbf A an orthonormal basis of the contrasts
(`fcov_modes(spectrum = "flat")`). Both modes are traceless, of unit
Frobenius norm, with every eigenvalue \pm1/\sqrt G, and they
anticommute: \mathbf H_1\mathbf H_2+\mathbf H_2\mathbf H_1=\mathbf 0 and
\mathbf H_q^2=\mathbf I/G (ledger V53a). Each row of \mathbf A has
squared norm 2/3 for three types, so \mathbf B_j=\sum_qa\_{jq}\mathbf
H_q satisfies \mathbf B_j^2=\tfrac{2}{3G}\mathbf I, and

\lambda\bigl(\boldsymbol\Sigma\_{W,j}\bigr)=\kappa\Bigl(1\pm
t\sqrt{\tfrac{2}{3G}}\Bigr), \qquad t\_{\max}=\sqrt{3G/2}, \qquad
\operatorname{cond}\boldsymbol\Sigma\_{W,j}=\frac{1+x}{1-x}\\
\text{at}\\ t=xt\_{\max} \tag{12}

(ledger V53b). The three types share their volume, shape and spectrum
and differ in orientation only: an EEV family in the notation of
[Sec. 2](#sec-cs-gpcm). At t=0.7\\t\_{\max} the condition number is
5.67.

At the barycentre, \boldsymbol S_W(\boldsymbol p_0)=\kappa\mathbf I, the
tangent mean information is (n/\kappa)\mathbf
A^{\top}\tilde{\boldsymbol\mu}^{\top}\tilde{\boldsymbol\mu}\mathbf A of
trace nM_1/\kappa, M_1=\lVert\tilde{\boldsymbol\mu}\mathbf A\rVert_F^2,
and the tangent covariance information is \tfrac{t^2}{2}\mathbf I_2,
equal in every direction and free of \kappa and n (ledger V53c). The
calibration is then analytic. With the largest target f\_{\max} placed
at t_l=x\\t\_{\max} and n_0 cells,

\kappa=\frac{n_0M_1f\_{\max}}{(1-f\_{\max})\\t_l^2}, \qquad
t(f)=\sqrt{\frac{f\\n_0M_1}{(1-f)\\\kappa}}, \qquad
\operatorname{tr}\mathbf I_T(n_0)=\frac{t_l^2}{f\_{\max}} \tag{13}

(ledger V53d). The last identity matters for the design: at the
calibration point, the total information is set by f\_{\max} and t_l
alone, whatever the scale of the means. The mean Gram only decides how
that information is shared between contrasts. A smaller f\_{\max}
therefore buys more absolute information, at the price of a smaller
covariance share; the widget of
[2.3](https://bastienchassagnol.github.io/DeCovarT/articles/02-3-population-single-cell-bridge.html#sec-bridge-interactive)
shows the trade-off.

### Anchored population covariances

The matched core compares both laws on the same covariances. Setting
\boldsymbol\Sigma\_{B,j}=\boldsymbol\Sigma\_{W,j}/(np\_{0j}) gives

\boldsymbol V\_{\mathrm{pop}}(\boldsymbol
p_0)=\sum_jp\_{0j}^2\frac{\boldsymbol\Sigma\_{W,j}}{np\_{0j}}
=\frac1n\boldsymbol S_W(\boldsymbol p_0)=\boldsymbol
V\_{\mathrm{sc}}(\boldsymbol p_0), \tag{14}

so both laws have the same covariance, hence the same mean information,
at the anchor, for every t. Their derivatives differ by a factor two, so
the population law carries four times the covariance information there
([2.3](https://bastienchassagnol.github.io/DeCovarT/articles/02-3-population-single-cell-bridge.html#sec-bridge-laws),
ledger V52a).

## Which family for which question

| Question | Generator |
|----|----|
| Is the gain of a covariance-aware fit driven by the covariance share of the information? | [Sec. 5](#sec-cs-fcov) on a factor base |
| Does a rotation of gene programmes, at equal spectrum, carry information? | EEV, or [Sec. 4](#sec-cs-factor) with \theta |
| What does a covariance estimator lose on a given structure? | the eight families of the reference-estimation experiment: VII, VVI, EEE, EEV, VVE, modules, low-rank plus isotropic, low-rank plus size direction |
| How do sparse gene networks behave? | [4.4](https://bastienchassagnol.github.io/DeCovarT/articles/04-4-network-overlap.md) |

Table 3: Generators by question.

## References

Celeux, Gilles, and Gérard Govaert. 1995. ‘Gaussian Parsimonious
Clustering Models’. *Pattern Recognition* 28 (5): 781–93.
<https://doi.org/10.1016/0031-3203(94)00125-6>.

El Bouch, Sara, Samy Labsir, Alexandre Renaux, Jordi Vilà-Valls, and
Eric Chaumette. 2024. ‘Full Slepian-Bangs Formula for Fisher Information
on Lie Groups’. *2024 58th Asilomar Conference on Signals, Systems, and
Computers*, 1306–10.
<https://doi.org/10.1109/ieeeconf60004.2024.10943026>.

Fraley, Chris, and Adrian E. Raftery. 2002. ‘Model-Based Clustering,
Discriminant Analysis, and Density Estimation’. *Journal of the American
Statistical Association* 97 (458): 611–31.
<https://doi.org/10.1198/016214502760047131>.

Fraley, Chris, Adrian E. Raftery, and Luca Scrucca. 2026. *Mclust:
Gaussian Mixture Modelling for Model-Based Clustering, Classification,
and Density Estimation*. <https://mclust-org.github.io/mclust/>.
