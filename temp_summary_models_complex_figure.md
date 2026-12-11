I would make Figure 3 substantially different from Figure 2 in its scientific message:

- **Figure 2 — Bivariate simulation:** how the geometry of the cell-type distributions affects estimation accuracy and uncertainty.
- **Figure 3 — Hierarchical multivariate simulation:** when, why, and by how much exploiting composition-dependent covariance improves deconvolution.




## **1. My shortlist of four summary plots**

| Panel                                 | X-axis                                  | Y-axis                      | Scientific message                                       |
| ------------------------------------- | --------------------------------------- | --------------------------- | -------------------------------------------------------- |
| **A. Estimator hierarchy**            | Number of cells \\(n_i\\)               | Relative RMSE by method     | When does DeCovarT outperform alternative methods?       |
| **B. Predicted versus observed gain** | Theoretical Cramér–Rao gain             | Empirical RMSE gain         | Does the Fisher decomposition explain the improvement?   |
| **C. Absolute estimation accuracy**   | Contrast-specific CR standard deviation | DeCovarT RMSE               | Does Fisher information predict estimation difficulty?   |
| **D. Uncertainty calibration**        | Theoretical CR interval width           | Empirical LR interval width | Are the confidence intervals informative and calibrated? |

I would prioritise these four over an additional overlap-based plot, which could remain in the appendix.

Together, they establish the progression:

**Empirical improvement**

Comparison against alternative estimators

**Mathematical explanation**

Additional information carried by covariance

**Absolute accuracy**

Relationship between information and estimation error

**Statistical uncertainty**

Confidence interval precision and coverage

## **2. First, preserve the hierarchy of the three contrasts**

This is arguably the most important feature of your redesigned simulation. I would make it the common visual language throughout Figure 3.

CT1 − CT2

65% covariance information

CT3 − CT4

15% covariance information

Parent A − B

0% covariance information

Mean information

Covariance information

Actual calibration targets of the new EEV design at n₀ = 1,000 and the barycentre. The covariance shares change with bulk size and composition.

This schematic could replace the mean hierarchy and cosine heatmaps that you plan to transfer to the pipeline figure.

One important nuance: in the implemented simulation, the uncentred cosines are all close to one because of the constant shift introduced to ensure positivity. It is the **centred Pearson correlation and absolute mean-contrast geometry**, rather than the uncentred cosine, that illustrate the separation of parental populations.

## **3. Panel A — Gain across methods, contrasts and simulation factors**

### **The central comparative performance figure**

I would substantially simplify your existing [fig07f_ladder.svg](https://github.com/bastienchassagnol/DeCovarT/blob/main/vignettes/figures/fig07/fig07f_ladder.svg?utm_source=chatgpt.com), while incorporating the four factors you proposed.

Define the relative error as

\\[ R\_{m,k}= \frac{\operatorname{RMSE}\_{m}(L_k)} {\operatorname{RMSE}\_{\mathrm{DeCovarT}}(L_k)}, \\]

where \\(m\\) denotes the method and \\(L_k\\) the contrast.

A ratio of 2 means that the alternative method has twice the RMSE of DeCovarT. I prefer this orientation to its inverse because larger values naturally correspond to a larger advantage for DeCovarT.

### **Actual results already available**

The following example uses the reported median RMSEs of the current simulation, without generating hypothetical results.

### **Relative error of oracle GLS versus DeCovarT**

EEV scenarios · Ratio of median RMSEs across scenarios

CT1 − CT2CT3 − CT4Parents

0.511.522.52501,0004,000

Ratios calculated from the rounded values in the R2 results table. These are ratios of medians, not medians of scenario-specific ratios.

CT1 − CT2, n = 250

# **57%**

Lower RMSE with DeCovarT

CT3 − CT4, n = 250

# **23%**

Lower RMSE with DeCovarT

Parent contrast

# **≈ 0%**

Essentially equivalent

This is already an excellent demonstration of the specificity of your method.&#x20;

2026-12-10-171955-any-update-from-logsfig07round4status2026-12.txt



### **How to represent all four simulation factors**

I would use a compact faceted matrix of connected points, rather than a radar plot or a four-dimensional heatmap.

### **Proposed layout — Relative RMSE**

Layout mock-up only; the plotted trajectories are schematic.

| Columns        | Contrast category   |
| -------------- | ------------------- |
| Rows           | Composition entropy |
| X-axis         | Number of cells n   |
| Colour         | Estimator           |
| Point shape    | 40, 80 or 160 genes |
| Reference line | RMSE ratio = 1      |

For the main article, I would restrict the methods to `lsei`, NNLS, WLS, oracle GLS and DeCovarT, optionally adding ReDeconv and RNA-Sieve as representative competitors. Keep the exhaustive algorithm benchmark in the appendix.

If space is particularly constrained, fix \\(G=80\\) in panel A and exploit the variation in \\(G\\) primarily in panels B–D.

### **Should entropy be used?**

Yes, but primarily as a labelling or stratification variable.

The normalised Shannon entropy is

\\[ H(\boldsymbol p)= -\frac{\sum\_{j=1}^{J}p_j\log p_j}{\log J}. \\]

**C1 — Balanced**

H = 1.00

25%

25%

25%

25%

**C2**

H = 0.96

35%

15%

30%

20%

**C3**

H = 0.86

45%

10%

35%

10%

**C4 — Unbalanced**

H = 0.77

55%

30%

10%

CT1

CT2

CT3

CT4

However, entropy does not identify which populations are rare or which contrast is difficult. Two compositions can have the same entropy and radically different Fisher information matrices.

I would therefore retain the C1–C4 identifiers alongside entropy and avoid interpreting entropy as an independently manipulated causal factor.

## **4. Panel B — Observed gain versus theoretical Fisher gain**

**This would be my favourite panel scientifically.**

It directly connects the theoretical contribution of DeCovarT to its observed performance.

With

\\[ \mathbf I_T= \mathbf I_T^{\mathrm{mean}} +\mathbf I_T^{\mathrm{cov}}, \\]

we can derive the expected variance reduction resulting from using the full likelihood rather than a frozen-covariance GLS estimator.

### **Use the inverse information matrix, not simply directional information**

For a contrast

\\[ L_k=\boldsymbol l_k^\top\boldsymbol p, \\]

define the tangent-space representation

\\[ \boldsymbol u_k=\mathbf B^\top\boldsymbol l_k. \\]

The appropriate theoretical gain in standard deviation is

\\[ \boxed{ \mathcal G\_{\mathrm{CR},k} = \sqrt{ \frac{ \boldsymbol u_k^\top (\mathbf I_T^{\mathrm{mean}})^{-1} \boldsymbol u_k }{ \boldsymbol u_k^\top (\mathbf I_T^{\mathrm{mean}}+\mathbf I_T^{\mathrm{cov}})^{-1} \boldsymbol u_k }} } \\]

while its empirical counterpart is

\\[ \boxed{ \mathcal G\_{\mathrm{obs},k} = \frac{\operatorname{RMSE}\_{\mathrm{GLS}}(L_k)} {\operatorname{RMSE}\_{\mathrm{DeCovarT}}(L_k)} } \\]

This distinction is essential away from the barycentre, where your two within-pair contrasts become coupled.

At the barycentre, when the information matrices are diagonal in the hierarchical basis, the expression simplifies to

\\[ \mathcal G\_{\mathrm{CR},k} =\frac{1}{\sqrt{1-f\_{\mathrm{cov},k}}}. \\]

### **Theoretical behaviour**

### **Theoretical gain from covariance information**

Covariance share at calibration

**65%**

Evaluated cells per bulk

2501,0004,000

n = 250

n = 1,000

n = 4,000

Actual covariance share

# **31.7%**

Predicted SD gain

# **1.21×**

Predicted SD reduction

# **17.4%**

Analytical predictions at the barycentre for decoupled contrasts and known technical scales.

### **Proposed empirical plot**

### **Does the theoretical gain predict the observed gain?**

Selected actual values reported in retour_figure_3.qmd for CT1 − CT2 at the barycentre. The three orange points correspond to n = 250. The EEE control is shown at its theoretical equality point.

Your observed Spearman correlation of **0.979** between theoretical and empirical gains is particularly compelling. The discrepancy at small \\(n\\), and its reduction as \\(G\\) increases, is scientifically interesting rather than problematic.&#x20;

2026-12-10-171955-any-update-from-logsfig07round4status2026-12.txt



For the final plot, use contrast as colour, \\(G\\) as point size or shape, and \\(n\\) as a connecting trajectory. EEE should appear around \\((1,1)\\), providing an explicit negative control.

## **5. Panel C — Absolute RMSE versus Fisher information**

I would retain the equivalent of panel `d_iv` from your new [Figure 2 generating script](https://github.com/bastienchassagnol/DeCovarT/blob/main/article/scripts/fig02_bivariate_single_cell.R?utm_source=chatgpt.com#L437-L451).

However, in the multivariate framework, using the trace of the Fisher information matrix would be a mistake.

The parent contrast is deliberately extremely well identified, so it can dominate the trace while concealing the difficulty of estimating CT1 versus CT2.

### **Contrast-specific information**

Instead, calculate

\\[ I\_{\mathrm{eff},k} = \frac{1}{ \boldsymbol u_k^\top \mathbf I_T^{-1} \boldsymbol u_k }. \\]

Then define

\\[ \boxed{ \sigma\_{\mathrm{CR},k} =\frac1{\sqrt{I\_{\mathrm{eff},k}}}. } \\]

Plot this quantity against the observed RMSE of DeCovarT.

### **Absolute estimation accuracy**

CT1 − CT2

CT3 − CT4

Parents

Illustrative layout, not actual benchmark values.

The three contrast categories should occupy different ranges of the plot, providing a visual demonstration of the hierarchy of estimation difficulty.

I would also consider adding a global compositional statistic, but in this case the corresponding theoretical quantity is

\\[ \sigma\_{\mathrm{CR,global}} = \sqrt{\frac1J\operatorname{tr}(\mathbf I_T^{-1})}, \\]

assuming an orthonormal tangent basis.

Notice that this is the **trace of the inverse information matrix**, not the inverse of its trace.

### **Why include both panels B and C?**

They answer genuinely different questions.

| Panel B                             | Panel C                                                     |
| ----------------------------------- | ----------------------------------------------------------- |
| Relative improvement over GLS       | Absolute estimation accuracy                                |
| How useful is covariance?           | How difficult is the estimation problem?                    |
| A high gain is desirable            | A low RMSE is desirable                                     |
| Can be large in difficult scenarios | Directly reveals whether estimates are sufficiently precise |

This prevents a reviewer from interpreting a large relative improvement as evidence that the underlying inference problem is necessarily easy.

## **6. Panel D — Confidence interval precision and asymptotic calibration**

I would combine confidence interval width and coverage in a single scatter plot.

For each marginal proportion or contrast, calculate the theoretical 95% Cramér–Rao-based width

\\[ W\_{\mathrm{CR},k} = 2z\_{0.975} \sqrt{ \boldsymbol u_k^\top \mathbf I_T^{-1} \boldsymbol u_k }. \\]

Compare it with the empirical mean interval width

\\[ \overline W\_{\mathrm{LR},k} = \frac1N\sum\_{i=1}^{N} (U\_{ik}-L\_{ik}). \\]

The ratio

\\[ \boxed{ R\_{\mathrm{width},k} = \frac{\overline W\_{\mathrm{LR},k}}{W\_{\mathrm{CR},k}} } \\]

then measures agreement between the finite-sample confidence interval and the local Gaussian approximation.

### **Proposed confidence interval calibration plot**

Empirical coverage

90%95%100%

Illustrative layout. Colour is centred on nominal 95% coverage; point size can encode G.

This has the advantage of simultaneously representing interval calibration, theoretical precision and empirical precision.

In your actual results, the marginal likelihood-ratio intervals are already particularly convincing:

| Family | Cells per bulk | Coverage | Mean width |
| ------ | -------------- | -------- | ---------- |
| EEE    | 250            | 96.4%    | 0.368      |
| EEV    | 250            | 94.4%    | 0.237      |
| EEE    | 1,000          | 95.6%    | 0.244      |
| EEV    | 1,000          | 94.7%    | 0.182      |
| EEE    | 4,000          | 95.2%    | 0.143      |
| EEV    | 4,000          | 94.7%    | 0.124      |

### **Observed marginal LR confidence interval width**

EEE — Constant covarianceEEV — Composition-dependent covariance

0.080.160.240.320.42501,0004,000

Actual reported mean widths, averaged over 24 scenarios per family and bulk size.

At \\(n=250\\), exploiting the composition-dependent covariance reduces mean interval width by approximately **36%**, while retaining coverage close to the nominal 95%.&#x20;

2026-12-10-171955-any-update-from-logsfig07round4status2026-12.txt



That is an important result: DeCovarT does not merely improve the point estimates; it also improves inferential precision.

One caution for implementation: distinguish the marginal LR intervals from the contrast-specific Wald and bootstrap intervals generated in the additional contrast stage. Do not mix their coverage and width statistics under a common label unless the interval construction and estimand are identical.

## **7. Increasing&#x20;**\\(n\\)**&#x20;versus increasing&#x20;**\\(G\\)**: two fundamentally different regimes**

This distinction deserves particular emphasis in the figure caption.

Under the current generative model,

\\[ \mathbf I_T(n)= n\mathbf M_T+\mathbf C_T. \\]

Increasing the number of cells primarily increases mean information. Increasing the number of genes, under your particular covariance and mean construction, increases both mean and covariance information proportionally.

Consequently:

**Increasing cells&#x20;**\\(n_i\\)

Relative advantage from covariance decreases.

**Increasing genes&#x20;**\\(G\\)

Absolute precision increases while the relative covariance share is preserved in this design.

The most interesting scenario for DeCovarT is therefore **large&#x20;**\\(G\\)**, but moderate&#x20;**\\(n_i\\).

This is where you can simultaneously retain a substantial covariance contribution, improve absolute estimation precision and reduce the discrepancy between the empirical and theoretically predicted gain.

It is also important not to claim that increasing the number of cells and genes automatically establishes classical maximum-likelihood asymptotic normality in every model. Increasing \\(G\\) introduces additional potentially correlated features, not necessarily independent observations. Your structured covariance construction makes this comparison useful, but the asymptotic justification remains model-specific.



## **8. MixSim overlap versus QDA classification error**

I would deprioritise both metrics for Figure 3, despite their relevance to Figure 2.

There are now two qualitatively different types of statistical problems:

**Distributional classification**

MixSim overlap or Gaussian Bayes classification error.

**Composition estimation**

Likelihood curvature and contrast-specific Fisher information.

A particularly important feature of the round-4 design is that changing the within-pair Pearson correlation from 0.99 to 0.90 does not change the local mean or covariance information of the two child contrasts. It primarily modifies the parental separation and can affect child estimates through the simplex constraints.

This means that a general classification-based separation metric could vary substantially without explaining the corresponding child-contrast estimation error.

### **My ranking of the general difficulty metrics**

| Metric                                       | Usefulness for Figure 3                   |
| -------------------------------------------- | ----------------------------------------- |
| Contrast-specific inverse Fisher information | Excellent                                 |
| Theoretical gain from covariance             | Excellent                                 |
| Trace of inverse Fisher information          | Good global summary                       |
| Pairwise MixSim overlap                      | Useful supplementary analysis             |
| QDA Bayes classification error               | Largely redundant with overlap            |
| Global weighted overlap                      | Can obscure the hierarchical structure    |
| Trace of Fisher information                  | Can be dominated by the parental contrast |

If you nevertheless retain overlap, I would calculate **pair-specific overlap for CT1–CT2 and CT3–CT4**, rather than an overall weighted overlap across the four cell types.

A useful supplementary figure could compare the predictive ability of overlap, mean Fisher information and total Fisher information for empirical RMSE, separately by contrast. This would test the usefulness of Fisher information rather than assuming it.

## **9. Proposed final layout for Figure 3**

For the article, I would organise the entire figure around the hierarchical information structure, rather than reproduce the relatively dense existing `fig07a–f` figures.

## **Figure 3 — Covariance-aware resolution of hierarchical cell populations**

Top — Generative model and contrast-specific information

CT1 − CT2

CT3 − CT4

Parents

Middle — Likelihood profiles by contrast

Full likelihood versus frozen-covariance GLS.

A · Method performance

B · Covariance gain

C · Estimation accuracy

D · Interval calibration

Conceptual figure composition. The bottom block contains the four proposed empirical summary panels; the data trajectories are schematic.

### **Reuse of your six existing figures**

| Existing figure             | Recommendation                                                  |
| --------------------------- | --------------------------------------------------------------- |
| `fig07a_mean_hierarchy`     | Move to pipeline or appendix                                    |
| `fig07b_information_blocks` | Retain a simplified version at the top                          |
| `fig07c_share_and_width`    | Retain theoretical information-share curves or move to appendix |
| `fig07d_contrast_profiles`  | Keep a simplified three-contrast row                            |
| `fig07e_paired_rmse`        | Replace with panel B, observed versus predicted gain            |
| `fig07f_ladder`             | Simplify into panel A, relative method performance              |

Panels C and D would be newly derived from the existing benchmark results, without requiring the expensive simulation to be rerun.

## **10. A few important qualifications for the article**

I would moderate three claims in the manuscript.

**First, DeCovarT is not strictly the top performer everywhere.** The current results show a systematic advantage on the covariance-dominated contrast, a smaller advantage on the second contrast and essentially equivalent results with GLS on the parental contrast. Under matched EEE, equivalence with GLS is the expected and desirable outcome.

**Second, not every deconvolution algorithm resolves the parental contrast accurately.** CIBERSORT is an important counterexample in this particular synthetic design. The constant shift and algorithm-specific preprocessing influence its behaviour. The stronger defensible claim concerns appropriately specified mean-based estimators, rather than all competitors.

**Third, Cramér–Rao predictions are not finite-sample performance guarantees.** At small \\(n\\), constrained estimators can be biased and the simplex can considerably reduce the observed RMSE relative to the unconstrained theoretical standard deviation. This explains why the empirical gain can be smaller than the theoretical gain.

These qualifications make the matched EEE control particularly valuable: it shows that DeCovarT's gain arises from composition-dependent covariance rather than an arbitrary advantage of the optimisation algorithm.

## **11. Recommended final scientific message**

I would structure the results paragraph around the following conclusion:

The benefit of covariance-aware deconvolution depends on the information available along individual cellular contrasts. Mean-based estimators accurately recover the separation between distinct parental lineages, whereas the discrimination of closely related populations benefits from modelling composition-dependent covariance. The observed improvement over generalised least squares follows the gain predicted by the Fisher information decomposition and approaches this prediction as the amount of information increases. Furthermore, the full likelihood provides narrower confidence intervals while maintaining coverage close to the nominal level. Under composition-independent covariance, DeCovarT reduces to generalised least squares, confirming the specificity of the improvement.

Of the four proposed panels, **B is the most original methodological contribution**, A is the essential comparative benchmark, and C–D establish that the additional information translates into meaningful estimation accuracy and statistical uncertainty.

I would not sacrifice any of these four to include another MixSim or QDA plot.
