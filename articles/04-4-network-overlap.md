# 4.4 Gene networks with a target overlap

> **Scope**
>
> This vignette builds cell-type covariances from sparse gene networks:
> a graph skeleton per type, signed partial correlations, a
> positive-definite precision, and a global covariance scale chosen to
> reach a target MixSim average overlap \bar\varpi
> ([4.2](https://bastienchassagnol.github.io/DeCovarT/articles/04-2-distances-overlap-metrics.html#sec-fig03-scale)).
> It was part of
> [4.1](https://bastienchassagnol.github.io/DeCovarT/articles/04-1-synthetic-scenarios.md).
> The network-driven scenario of the single-cell perspective
> ([S7](https://bastienchassagnol.github.io/DeCovarT/articles/S7-single-cell-network-driven.md))
> and the population scenario of §2.3 use it. The matched core
> experiment controls the covariance share of the Fisher information
> instead
> ([4.3](https://bastienchassagnol.github.io/DeCovarT/articles/04-3-covariance-structures.html#sec-cs-fcov)):
> the overlap mixes the information of the means and of the covariances,
> so the core records it as a secondary descriptor. No sparse-precision
> estimator (graphical lasso or other) is used, as truth or as
> estimator.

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
> | **Overlap** |  |
> | \varpi\_{\ell \mid j}, \varpi\_{j\ell}, \bar{\varpi} | Probability of misclassifying a draw of type j into type \ell; pairwise overlap \varpi\_{j\ell} = \varpi\_{\ell \mid j} + \varpi\_{j \mid \ell}; and its average over pairs. |
>
> MixSim overlap between cell types. {.table .caption-top}

## Undirected Gaussian Markov network generation

\mathcal{G} \longrightarrow W(\mathcal{G}) \longrightarrow \Omega \succ
0 \longrightarrow \boldsymbol{x}\_{\cdot c} \sim
\mathcal{N}\_G(\boldsymbol{\mu}\_{\cdot j},\Omega^{-1}) \tag{1}

Here \mathcal{G} is an **undirected** graph on the G genes, not the gene
count. W(\mathcal{G}) is a symmetric weighted matrix with the same
off-diagonal support, \Omega a strictly positive-definite precision, and
\boldsymbol{x}\_{\cdot c} a cell profile. This section covers
**undirected** Gaussian Markov / precision-graph simulation only.
[`generate_random_network_skeleton()`](https://bastienchassagnol.github.io/DeCovarT/reference/generate_random_network_skeleton.md)
draws \mathcal{G};
[`build_normalised_precision()`](https://bastienchassagnol.github.io/DeCovarT/reference/build_normalised_precision.md)
completes it to \Omega\succ 0 by an affine spectral shift;
[`build_covariance_array_from_precision()`](https://bastienchassagnol.github.io/DeCovarT/reference/build_covariance_array_from_precision.md)
maps each slice \boldsymbol{\Sigma}\_j=\boldsymbol{\Omega}\_j^{-1} (cell
types need not share one network).

![Graphical model. A fixed graph script-G determines signed weights
W(script-G), which determine the positive-definite precision Omega.
Inside a plate over i = 1 to n, Omega and a fixed mean mu_i generate the
latent Gaussian profile X_i, which optionally generates observed counts
Y_i through a dashed arrow.](figures/tikz/fig-ggm-pipeline.svg)

Figure 1: Undirected simulation pipeline from topology to observations
(optional observation layer dashed).

### Graph structure generators

\varrho\_{gh\mid -\\g,h\\} =
-\frac{\Omega\_{gh}}{\sqrt{\Omega\_{gg}\Omega\_{hh}}} \tag{2}

[Table 1](#tbl-topologies) compares the main **undirected** topology
families used in GGM benchmarks, with R entry points.
[Figure 2](#fig-topologies) sketches the six families most often used in
random-like network structure generation.

| Structure | Definition and controls | R entry points | Advantages | Limitations |
|----|----|----|----|----|
| **Erdős–Rényi** | Each edge present independently with probability q; q=d\_{\mathrm{avg}}/(p-1) targets average degree | `huge::huge.generator(graph="random")` ([Jiang et al. 2026](#ref-R-huge)); `BDgraph::graph.sim(graph="random")` ([Mohammadi and Wit 2025](#ref-R-BDgraph)); DeCovarT `graph_model = "erdos_renyi"` | Exact sparsity control in expectation; few nuisance parameters | Narrow degree distribution; little modular organisation |
| **Band / AR** | Edge j–k if 1\le\lvert j-k\rvert\le b | `huge.generator(graph="band")` ([Jiang et al. 2026](#ref-R-huge)); `BDgraph::bdgraph.sim(graph="AR(1)")` / `"AR(2)"` ([Mohammadi and Wit 2025](#ref-R-BDgraph)) | Local dependence and controlled max degree | Artificial gene ordering; no hubs or modules |
| **Hub / star** | g groups; one centre linked to remaining members | `huge.generator(graph="hub")` ([Jiang et al. 2026](#ref-R-huge)); `graph.sim(graph="hub")` / `"star"` ([Mohammadi and Wit 2025](#ref-R-BDgraph)); DeCovarT `graph_model = "hub"` | Stress-tests high-degree regulators | Pure stars omit cross-talk |
| **Scale-free** | Preferential attachment (e.g. Barabási–Albert with m edges per new node) | `huge.generator(graph="scale-free")` ([Jiang et al. 2026](#ref-R-huge)); DeCovarT `graph_model = "scale_free"` | Heterogeneous degrees | Weak modularity under plain BA growth |
| **Cluster / SBM** | Within-block edge probability exceeds between-block ([Holland et al. 1983](#ref-hollandStochasticBlockmodelsFirst1983)) | `huge.generator(graph="cluster")` ([Jiang et al. 2026](#ref-R-huge)); DeCovarT `graph_model = "stochastic_block_model"` | Pathway / module structure | Equal blocks can be unrealistically regular |
| **Small-world / lattice / circle** | High clustering with short paths, or fixed neighbourhoods ([Watts and Strogatz 1998](#ref-wattsCollectiveDynamicsSmallworld1998)) | DeCovarT `graph_model = "small_world"` (Watts–Strogatz); `BDgraph::graph.sim(graph="smallworld")` ([Mohammadi and Wit 2025](#ref-R-BDgraph)) | Local modules and spatial organisation | Narrow degrees; needs a defensible ordering |

Table 1: Topology families for undirected GGM simulation (R-focused).

![](figures/fig_network_topologies_six.png)

Figure 2: Six undirected topology families used in GGM simulation:
Erdős–Rényi, Barabási–Albert (preferential attachment / scale-free),
stochastic block (cluster), band / AR, star / hub, and small-world
(Watts–Strogatz).

Not every topology is equally useful as a **gene-regulatory** prior. The
three simulation studies in [Table 3](#tbl-studies), together with
classical network biology, suggest the following reading.

| Family | Biological reading | Why it matters for DeCovarT |
|----|----|----|
| **Star / hub** | Master-regulator TF with many targets; one-to-many signalling | Stress-tests recovery of a few high-degree hubs that dominate partial correlations ([Wu and Luo 2022](#ref-wuEstimatingHeterogeneousGene2022); [Federico et al. 2023](#ref-federicoStructureLearningGene2023)) |
| **Scale-free (BA)** | Preferential attachment produces a heavy-tailed degree distribution and several hubs ([Barabási and Albert 1999](#ref-barabasiEmergenceScalingRandom1999)) | Standard high-dimensional GGM stress test used by SILGGM via `huge` ([Zhang et al. 2018](#ref-zhangSILGGMExtensivePackage2018)); useful for testing degree heterogeneity, but not a default empirical model of gene regulation |
| **Cluster / SBM** | Co-regulated modules / pathways with dense within-block links ([Holland et al. 1983](#ref-hollandStochasticBlockmodelsFirst1983)) | Matches pathway organisation; BLGGM’s global block partition is SBM-like before finer within-block motifs ([Wu and Luo 2022](#ref-wuEstimatingHeterogeneousGene2022)) |
| **Small-world** | High local clustering with short paths (ring + shortcuts) ([Watts and Strogatz 1998](#ref-wattsCollectiveDynamicsSmallworld1998)) | Local co-expression neighbourhoods plus long-range regulatory shortcuts; useful when modularity is soft rather than hard blocks ([Federico et al. 2023](#ref-federicoStructureLearningGene2023)) |
| **Band / AR** | Ordered local dependence only | Useful numerical control, but gene indices rarely encode a natural order—limited biological fidelity ([Zhang et al. 2018](#ref-zhangSILGGMExtensivePackage2018)) |
| **Erdős–Rényi** | Homogeneous random wiring | Null / baseline sparsity; little pathway or hub structure ([Zhang et al. 2018](#ref-zhangSILGGMExtensivePackage2018)) |

Table 2: Biological interpretability of undirected topology families.

> **Note 1: The scale-free hypothesis: a useful stress test, not a
> biological default**
>
> The phrase *scale-free network* usually means that the degree
> distribution follows a power law, \Pr(K=k)\propto k^{-\alpha}, at
> least above a lower cut-off. This statistical statement is distinct
> from the Barabási–Albert (BA) growth mechanism. Preferential
> attachment can generate a power law, but observing a heavy-tailed
> degree distribution does not establish preferential attachment; other
> mechanisms can produce similar tails, and variants of preferential
> attachment need not produce a pure power law ([Lima-Mendez and van
> Helden 2009](#ref-lima-mendezPowerfulLawPower2009); [Broido and
> Clauset 2019](#ref-broidoScalefreeNetworksAre2019)).
>
> Whether biological networks are scale-free has therefore remained
> contested. Early claims often relied on approximately straight log–log
> degree plots. Such plots are not goodness-of-fit tests: binning, the
> plotting scale, a small number of hubs, and incomplete or biased
> sampling can all make non-power-law distributions appear linear. The
> underlying graph representation matters as well. For example, pool
> metabolites can become artificial hubs in metabolic graphs, while
> protein-interaction networks depend strongly on the assay and sampling
> scheme ([Lima-Mendez and van Helden
> 2009](#ref-lima-mendezPowerfulLawPower2009)). A power law should
> instead be fitted to the discrete degree data, tested for
> plausibility, and compared on the same support with alternatives such
> as log-normal, exponential, stretched-exponential, and
> power-law-with-cut-off distributions.
>
> The evidence is not uniformly negative. Using adjacency-spectrum
> distributions rather than degree alone, Takahashi and colleagues
> classified eight protein–protein interaction networks as scale-free
> ([Takahashi et al.
> 2012](#ref-takahashiDiscriminatingDifferentClasses2012)). This was a
> relative model-selection result: BA-like networks fitted better than
> the two candidate alternatives, Erdős–Rényi and Watts–Strogatz
> networks. It did not show that a power law was an adequate absolute
> model, that preferential attachment generated the observed networks,
> or that unobserved interactions would preserve the classification. The
> authors explicitly noted both the restricted candidate set and
> possible sampling artefacts.
>
> A broader test of 928 real-world network data sets reached a more
> cautious conclusion ([Broido and Clauset
> 2019](#ref-broidoScalefreeNetworksAre2019)). Across all domains, only
> 4% met the strongest scale-free criterion, whereas a log-normal
> distribution fitted as well as or better than a power law for 88% of
> degree distributions. Among the biological networks, 63% showed
> neither direct nor indirect evidence of scale-free structure, although
> 6% met the strongest criterion, principally metabolic networks. These
> proportions depend on the network corpus and the operational
> definition of scale-freeness, but they reject a universal scale-free
> law rather than excluding scale-free structure from every biological
> system.

[Table 3](#tbl-studies) summarises how recent simulation studies combine
topology, precision construction, and mean / observation models.

| Source | Graph structures | Precision construction | Mean / observation | Purpose |
|----|----|----|----|----|
| PLNnetwork ([Chiquet et al. 2018](#ref-chiquetVariationalInferenceSparse2018)) | Erdős–Rényi, preferential attachment, affiliation | \Omega = v\mathbf{A}\_{\mathcal{G}} + \operatorname{diag}(\lvert\lambda\_{\min}(v\mathbf{A}\_{\mathcal{G}})\rvert + u) (their paper writes vG for the adjacency) | Latent log-abundance XB; compositional / multinomial counts | Count-network estimators under compositionality |
| SILGGM ([Zhang et al. 2018](#ref-zhangSILGGMExtensivePackage2018)) | Band, hub, Erdős–Rényi, scale-free via `huge` | Package covariance / precision simulation | Centred Gaussian; focus on precision entries | Large-p inferential and computational stress tests |
| BLGGM ([Wu and Luo 2022](#ref-wuEstimatingHeterogeneousGene2022)) | Block mixtures of dense, circle, star, signed modules | Module matrices with structured signed off-diagonals | Cell-type-specific \mu_k, \Omega_k; expression-dependent dropout | Joint clustering, heterogeneous networks, zero inflation |

Table 3: Literature survey of undirected graph → precision → observation
designs.

Several conclusions follow.

1.  **Band** is not intrinsically a random-graph model: its support is
    usually deterministic once the bandwidth is fixed. Hub constructions
    are often partly deterministic as well. Erdős–Rényi, preferential
    attachment, and stochastic block models are genuinely stochastic.
2.  A positive off-diagonal entry in \Omega encodes a **negative**
    partial correlation ([Eq. 2](#eq-partial-cor)). Uniformly positive
    precision weights therefore induce uniformly negative edgewise
    partial correlations; random or signed biological weights are needed
    when activation-like and inhibition-like associations matter.
3.  **BLGGM is a two-scale hybrid** ([Wu and Luo
    2022](#ref-wuEstimatingHeterogeneousGene2022)), shown in
    [Figure 3](#fig-blggm-two-pronged):
    - **Global partition.** Genes are assigned to blocks (a
      stochastic-block–like cut); between-block edges are sparse.
    - **Local motifs.** Inside each block the topology can be a dense
      clique, a circle, a star / hub, or a signed dense module, so
      distinct blocks can stand for distinct regulatory regimes
      (co-expression programmes, cyclic motifs, master-regulator hubs).
      Signs may differ across modules or cell types.

    The construction remains fully undirected, but it is richer than a
    flat Erdős–Rényi draw. DeCovarT’s exported generators currently
    expose the three families most useful as standalone benchmarks:
    `scale_free`, `stochastic_block_model`, and `small_world`.

![](figures/fig_blggm_two_pronged.png)

Figure 3: Two-pronged BLGGM-style topology: a global stochastic-block
partition of genes, then a local motif (dense module, star, or circle)
inside each block ([Wu and Luo
2022](#ref-wuEstimatingHeterogeneousGene2022)).

### Weight design and random signs

Topology generators return a binary undirected support E. **Signs and
magnitudes** are a separate design layer W(\mathcal{G}) in
[Eq. 1](#eq-ggm-pipeline): they are assigned *after* (or jointly with)
the skeleton, then completed to an SPD precision. Remember that

\operatorname{sign}(\varrho\_{gh\mid -\\g,h\\}) =
-\operatorname{sign}(\Omega\_{jk}) \tag{3}

see [Eq. 2](#eq-partial-cor), so a positive precision weight is an
inhibitory partial correlation. [Table 4](#tbl-weights) contrasts three
standard undirected strategies.

| Approach | What is randomised | How \Omega is obtained | When to use |
|----|----|----|----|
| **i.i.d. edge signs** | For each \\j,k\\\in E, draw s\_{jk}\in\\-1,+1\\ (e.g. fair coin or \mathbb{P}(+)=\pi) and magnitude m\_{jk}\>0; set W\_{jk}=W\_{kj}=s\_{jk}m\_{jk} | Support-preserving SPD map of W (spectral shift, diagonal dominance, …) | Simple signed ER / hub / SBM benchmarks; explicit control of the inhibitory fraction |
| **Partial-correlation scaling** | Fill a symmetric matrix P with P\_{gh}=0 off E and P\_{gh}\in(-1,1) (signed) on E; ensure \operatorname{sr}(P)\<1 | \Omega = A^{1/2}(I-P)A^{1/2} ([Eq. 6](#eq-partial-scale)) | Direct control of partial-correlation signs and strengths |
| **G-Wishart** (`BDgraph::rgwish()`) | Continuous random \Omega on the fixed graph zeros | \Omega\sim W\_{\mathcal{G}}(b,D) already SPD ([Mohammadi and Wit 2025](#ref-R-BDgraph), [2019](#ref-BDgraph2019)) | Heterogeneous random weights without hand-tuned magnitudes; Bayesian-style replicates |

Table 4: Three undirected strategies for signed / random edge weights
after a fixed skeleton.

#### i.i.d. signs on a fixed skeleton

Draw \mathcal{G} (ER, band, hub, …). Independently for each undirected
edge,

W\_{jk}=W\_{kj}=s\_{jk}\\m\_{jk}, \qquad s\_{jk}\in\\-1,+1\\, \quad
m\_{jk}\>0, \tag{4}

then apply a support-preserving SPD completion (next section). Uniform
positive loadings W=v\mathbf{A}\_{\mathcal{G}} (adjacency of
\mathcal{G}) are the special case s\_{jk}\equiv +1 used by PLN-style and
many `huge` simulations ([Chiquet et al.
2018](#ref-chiquetVariationalInferenceSparse2018))—all partial
correlations then share the same sign. DeCovarT uses i.i.d. signs with
inhibitory fraction `prop_inhibitory` and magnitude v
(`precision_scale`) baked into \boldsymbol{W} before the spectral SPD
completion.

#### Partial-correlation scaling and why I-P

In a Gaussian Markov model the **matrix of partial correlations** (with
ones on the diagonal) relates to the precision by a diagonal congruence.
Write the off-diagonal partial correlations as a symmetric matrix P with

P\_{gg}=0, \qquad P\_{gh} = \begin{cases} \varrho\_{gh\mid -\\g,h\\} &
\\g,h\\\in E,\\ 0 & \\g,h\\\notin E, \end{cases} \tag{5}

and choose magnitudes so that the spectral radius satisfies
\operatorname{sr}(P)\<1. Then

\Omega = A^{1/2}(I-P)A^{1/2} \tag{6}

for a positive diagonal A (often A=I after standardising margins). P is
this partial-correlation matrix, not a donor count, and \varrho is a
partial correlation, not an ILR coordinate.

#### G-Wishart draws on a fixed graph

Given adjacency \mathcal{G}, `BDgraph::rgwish()` samples \Omega\sim
W\_{\mathcal{G}}(b,D) already positive definite and with \Omega\_{jk}=0
whenever (j,k)\notin E ([Mohammadi and Wit 2025](#ref-R-BDgraph),
[2019](#ref-BDgraph2019)). Signs and magnitudes arise from the
continuous distribution rather than from an explicit coin-flip layer.
This is the most “automatic” signed-weight generator once the skeleton
is fixed; the trade-off is less direct control of the inhibitory
fraction than [Eq. 4](#eq-iid-signs) or [Eq. 6](#eq-partial-scale).

### Positive-definiteness strategies

[Table 5](#tbl-pd) contrasts constructions that turn a weighted support
W (or a partial-correlation design) into \Omega\succ 0. DeCovarT’s
[`build_normalised_precision()`](https://bastienchassagnol.github.io/DeCovarT/reference/build_normalised_precision.md)
implements the uniform spectral shift below, with diagonal cushion u
(`precision_shift`):

\boldsymbol{\Omega} = \boldsymbol{W} + \bigl(
\lvert\lambda\_{\min}(\boldsymbol{W})\rvert + u \bigr) \mathbf{I}.

| Construction | Formula | Support preserved? | Role |
|----|----|:--:|----|
| Spectral / PLN loading | \Omega=W+(\lvert\lambda\_{\min}(W)\rvert+u)I | Yes | DeCovarT default; same affine shift as `huge` / PLN ([Chiquet et al. 2018](#ref-chiquetVariationalInferenceSparse2018)) |
| Partial-correlation scaling | \Omega=A^{1/2}(I-P)A^{1/2}, \operatorname{sr}(P)\<1 | Yes | Signs and strengths set on the partial-correlation scale ([Eq. 6](#eq-partial-scale)) |
| Graph Laplacian / M-matrix | \Omega=L\_{\mathcal{G}}+\varepsilon I | Yes | Off-diagonals non-positive ⇒ all edgewise partial correlations positive |
| G-Wishart | \Omega\sim W\_{\mathcal{G}}(b,D) | Yes | Heterogeneous random weights; `BDgraph::rgwish()` ([Mohammadi and Wit 2025](#ref-R-BDgraph)) |

Table 5: Support-preserving maps from a weighted graph to \Omega\succ 0.
Eigenvalue clipping (reconstruct Q\Lambda\_{\mathrm{clip}}Q^{\top})
fills structural zeros, so it is omitted from the generative truth;
nearest-PD projections are repair tools, not support-preserving
simulators.

#### Why the uniform spectral shift is attractive

If W=Q\Lambda Q^{\top}, then ([Eq. 7](#eq-spectral-shift))

W+cI = Q(\Lambda+cI)Q^{\top}. \tag{7}

Every eigenvalue increases by c, while every off-diagonal of W is
unchanged, so the edge set

E=\\(j,k):j\<k,\\ \Omega\_{jk}\neq 0\\ \tag{8}

is identical before and after loading—and **signs of** W are preserved.

The floor \varepsilon also controls the condition number

\kappa(\Omega)=\frac{\lambda\_{\max}(\Omega)}{\lambda\_{\min}(\Omega)}.
\tag{9}

Large loading yields a well-conditioned but weakly dependent network;
loading only slightly above -\lambda\_{\min} strengthens dependence but
can make estimation fragile. Benchmarks should report
partial-correlation distributions and \kappa(\Omega), not only the
adjacency.

If a Cholesky factor of \boldsymbol{\Omega} still fails after this
loading,
[`build_normalised_precision()`](https://bastienchassagnol.github.io/DeCovarT/reference/build_normalised_precision.md)
repeats the same affine shift with a larger u until
\boldsymbol{\Omega}\succ 0 strictly. If
\boldsymbol{\Sigma}=\boldsymbol{\Omega}^{-1} then fails to
factor—typical of hub graphs with a tiny
u—[`simulate_hierarchical_grn_moments()`](https://bastienchassagnol.github.io/DeCovarT/reference/simulate_hierarchical_grn_moments.md)
(and
[`build_covariance_array_from_precision()`](https://bastienchassagnol.github.io/DeCovarT/reference/build_covariance_array_from_precision.md))
increases that same diagonal loading on \boldsymbol{\Omega} until both
matrices are strictly positive definite. Off-diagonal support and signs
of W are unchanged.

### Cell-type covariances: `build_covariance_array_from_precision()`

By default each cell type has its own precision (and thus covariance),

\boldsymbol{\Sigma}\_j = \boldsymbol{\Omega}\_j^{-1}, \qquad
j=1,\ldots,J,

stacked as an array in \mathcal{M}\_{G\times G\times J}. Shared networks
remain available by supplying the same adjacency (or the same graph
model seed path) for every type.

## References

Barabási, Albert-László, and Réka Albert. 1999. ‘Emergence of Scaling in
Random Networks’. *Science* 286.
<https://doi.org/10.1126/science.286.5439.509>.

Broido, Anna D., and Aaron Clauset. 2019. ‘Scale-Free Networks Are
Rare’. *Nature Communications* 10.
<https://doi.org/10.1038/s41467-019-08746-5>.

Chiquet, Julien, Mahendra Mariadassou, and Stéphane Robin. 2018.
*Variational Inference for Sparse Network Reconstruction from Count
Data*. arXiv. <https://doi.org/10.48550/arxiv.1806.03120>.

Federico, Anthony, Joseph Kern, Xaralabos Varelas, and Stefano Monti.
2023. ‘Structure Learning for Gene Regulatory Networks’. *PLOS
Computational Biology* 19.
<https://doi.org/10.1371/journal.pcbi.1011118>.

Holland, Paul W., Kathryn Blackmond Laskey, and Samuel Leinhardt. 1983.
‘Stochastic Blockmodels: First Steps’. *Social Networks* 5.
<https://doi.org/10.1016/0378-8733(83)90021-7>.

Jiang, Haoming, Xinyu Fei, Han Liu, et al. 2026. *Huge: High-Dimensional
Undirected Graph Estimation*. <https://github.com/Gatech-Flash/huge>.

Lima-Mendez, Gipsi, and Jacques van Helden. 2009. ‘The Powerful Law of
the Power Law and Other Myths in Network Biology1’. *Molecular
BioSystems(MBS)* 5. <https://doi.org/10.1039/b908681a>.

Mohammadi, Reza, and Ernst Wit. 2019. ‘BDgraph: An R Package for
Bayesian Structure Learning in Graphical Models’. *Journal of
Statistical Software* 89 (3): 1–30.
<https://doi.org/10.18637/jss.v089.i03>.

Mohammadi, Reza, and Ernst Wit. 2025. *BDgraph: Bayesian Structure
Learning in Graphical Models Using Birth-Death MCMC*.
<https://www.uva.nl/profile/a.mohammadi>.

Takahashi, Daniel Yasumasa, João Ricardo Sato, Carlos Eduardo Ferreira,
and André Fujita. 2012. ‘Discriminating Different Classes of Biological
Networks by Analyzing the Graphs Spectra Distribution’. *PLOS ONE* 7.
<https://doi.org/10.1371/journal.pone.0049949>.

Watts, Duncan J., and Steven H. Strogatz. 1998. ‘Collective Dynamics of
“Small-World” Networks’. *Nature* 393 (6684): 440–42.
<https://doi.org/10.1038/30918>.

Wu, Qiuyu, and Xiangyu Luo. 2022. ‘Estimating Heterogeneous Gene
Regulatory Networks from Zero-Inflated Single-Cell Expression Data’.
*The Annals of Applied Statistics* 16.
<https://doi.org/10.1214/21-aoas1582>.

Zhang, Rong, Zhao Ren, and Wei Chen. 2018. ‘SILGGM: An Extensive R
Package for Efficient Statistical Inference in Large-Scale Gene
Networks’. *PLOS Computational Biology* 14.
<https://doi.org/10.1371/journal.pcbi.1006369>.
