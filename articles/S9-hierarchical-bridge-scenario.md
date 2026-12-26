# Appendix S9: hierarchical bridge between the population and single-cell laws (perspective)

> **Scope**
>
> A design, not a run: no result is reported. The first advanced
> simulation (version 3 of
> [R3-advanced-simulation](https://bastienchassagnol.github.io/DeCovarT/articles/R3-advanced-simulation.md))
> compared the population and single-cell laws by making their
> covariances equal at one anchor composition; the current one fits the
> single-cell law alone. This appendix plans the second comparison: a
> reference with R\ge2 biological replicates, in which both layers of
> variation are present at every composition, and the population law is
> the limit of many cells per bulk. The theory is in [2.1, four
> layers](https://bastienchassagnol.github.io/DeCovarT/articles/02-1-single-cell-generative-optimisation.html#sec-av-replicates)
> and [2.3, the
> bridge](https://bastienchassagnol.github.io/DeCovarT/articles/02-3-population-single-cell-bridge.html#sec-fisher-bridge).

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

## Generative model

Replicate r=1,\ldots,R (a donor, an embryo, a gastruloid) has its own
mean profile per type, drawn around the type mean with the
between-replicate covariance \boldsymbol\Sigma\_{B,j}; the cells of that
replicate vary around it with the within-replicate covariance
\boldsymbol\Sigma\_{W,j}. A bulk of n cells from one replicate, at fixed
counts m_j=np_j and on the per-cell scale, has

\tilde{\boldsymbol y}\mid\boldsymbol p\sim\mathcal
N_G\Bigl(\tilde{\boldsymbol\mu}\boldsymbol p,\\ \boldsymbol
S_B(\boldsymbol p)+\frac1n\boldsymbol S_W(\boldsymbol p)\Bigr), \qquad
\boldsymbol S_B(\boldsymbol p)=\sum_jp_j^2\boldsymbol\Sigma\_{B,j},\quad
\boldsymbol S_W(\boldsymbol p)=\sum_jp_j\boldsymbol\Sigma\_{W,j} \tag{1}

([2.1, four-layer
law](https://bastienchassagnol.github.io/DeCovarT/articles/02-1-single-cell-generative-optimisation.html#eq-av-four-layer)
without the bulk residual, divided by c^2). Drawn with one Cholesky
factor of the total covariance per composition, or as the sum of the two
layers with independent normal vectors; both give the same law.

- As n\to\infty the within layer vanishes and the population law
  \boldsymbol S_B(\boldsymbol p) is recovered at every composition, not
  only at an anchor (ledger V52b).
- With \boldsymbol\Sigma\_{B,j}=\boldsymbol 0 (one replicate) the
  single-cell law of the advanced simulation is recovered.
- The covariance derivative mixes both layers, \partial\boldsymbol
  V/\partial
  p_j=2p_j\boldsymbol\Sigma\_{B,j}+\boldsymbol\Sigma\_{W,j}/n, so the
  covariance information comes from the between layer at large n and
  from the within layer at small n.

## Design

| Factor | Levels |
|----|----|
| Genes, types, means, compositions | as in the first advanced simulation: G=20, J=3, the Gram with cosines 0.9 and 0.1, three compositions |
| Between-replicate covariances \boldsymbol\Sigma\_{B,j} | the core covariances (factor base perturbed to a target covariance share) |
| Within-replicate covariances \boldsymbol\Sigma\_{W,j} | a controlled multiple of \boldsymbol\Sigma\_{B,j}, or an independent factor family ([4.3](https://bastienchassagnol.github.io/DeCovarT/articles/04-3-covariance-structures.md)) |
| Cells per bulk n | 10, 10^2, 10^3, 10^4, \infty (population law) |
| Replicates in the reference R | 2, 5, 20 |
| Fitted law | population, single-cell, hierarchical |

Table 1: Factors of the hierarchical bridge.

The comparison of interest is the **fitted law against the generating
law**. A population fit to hierarchical bulks ignores the within layer,
which dominates at small n; a single-cell fit ignores the between layer,
which dominates at large n. The hierarchical fit needs both covariances,
and \boldsymbol\Sigma\_{B,j} is estimable only with R\ge2 (the [three
regimes](https://bastienchassagnol.github.io/DeCovarT/articles/02-1-single-cell-generative-optimisation.html#sec-three-regimes)).
With \boldsymbol\Sigma\_{B,j}\neq\boldsymbol 0, the estimated number of
cells \hat n_i=c_i^2/\hat\phi_i tends to a bounded effective number as n
grows (ledger V47c).

## Performance measures

As in the core: bias, root mean square error and coverage of the
composition at fixed \boldsymbol p (sampling uncertainty), with Monte
Carlo standard errors, then averaged across covariance realisations
(design heterogeneity); the mean and covariance parts of the expected
information under the hierarchical law, computed with the [Gaussian
information](https://bastienchassagnol.github.io/DeCovarT/articles/02-3-population-single-cell-bridge.html#eq-bridge-gaussian-fisher)
and \boldsymbol V of [Eq. 1](#eq-s9-hier); the gap between the
population and hierarchical fits as a function of n.

## Data with biological replicates

A real test needs a design with one single-cell library per biological
replicate, for instance per-structure pseudo-bulks of gastruloids
labelled by MULTI-seq (Villaronga-Luque et al. 2025). ([Villaronga-Luque
et al.
2025](#ref-villaronga-luqueIntegratedMolecularphenotypicProfiling2025))

## References

Villaronga-Luque, Alba, Ryan G. Savill, Natalia López-Anguita, et al.
2025. ‘Integrated Molecular-Phenotypic Profiling Reveals Metabolic
Control of Morphological Variation in a Stem-Cell-Based Embryo Model’.
*Cell Stem Cell* 32 (5): 759–77.
<https://doi.org/10.1016/j.stem.2025.03.012>.
