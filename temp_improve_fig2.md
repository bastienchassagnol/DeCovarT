I would indeed redesign the bottom summary plots of the bivariate single-cell simulation. Rather than demonstrating the superiority of DeCovarT over `lsei`, the objective of this experiment should be to **explain how the geometry of the cell-type distributions affects the accuracy, identifiability and uncertainty of the estimated cellular proportions.**

I would reserve comparisons against other deconvolution algorithms, and against the population-level model, for the supplementary material.

The main distinction I would introduce is between three complementary quantities:

- **Distributional separation:** how distinguishable are the two cell types?
- **Composition information:** how much information does one bulk profile provide about its underlying proportions?
- **Inferential performance:** how accurately are the proportions estimated, and how reliable are their confidence intervals?

These quantities are related, but they are not interchangeable.

## **1. Which descriptors should be retained?**

I checked the [current R3 vignette source](https://github.com/bastienchassagnol/DeCovarT/blob/main/vignettes/R3-bivariate-single-cell.qmd?utm_source=chatgpt.com). Its factorial design already provides a particularly convenient framework:

- Two genes and two cell types.
- Two levels of mean separation.
- Three cellular compositions.
- 81 combinations of gene–gene correlations.
- Fixed marginal variances and known technical scales.

The following descriptors would be relevant, but I would not give them all equal importance.

| Descriptor                             | Interpretation                                      | Priority                                |
| -------------------------------------- | --------------------------------------------------- | --------------------------------------- |
| Absolute covariance contrast           | Difference between cell-type covariance structures  | High                                    |
| Gaussian overlap                       | Overall distributional separation                   | High                                    |
| Total Fisher information               | Local difficulty of estimating proportions          | Essential                               |
| Covariance share of Fisher information | Relative contribution of covariance differentiation | Essential                               |
| Mahalanobis distance                   | Separation of the means accounting for covariance   | High                                    |
| QDA classification error               | Discriminability of the component distributions     | Optional; partly redundant with overlap |
| Aitchison distance                     | Relative compositional estimation error             | Supplementary                           |

## **2. RMSE as a function of covariance contrast**

Your first suggestion is particularly easy to implement and interpret in this bivariate setting.

The per-cell covariance matrices are proportional to

\\[ R_1= \begin{pmatrix} 1&\rho_1\\\ \rho_1&1 \end{pmatrix}, \qquad R_2= \begin{pmatrix} 1&\rho_2\\\ \rho_2&1 \end{pmatrix}. \\]

The covariance contrast can therefore be expressed as

\\[ \boxed{\Delta\_\rho=|\rho_1-\rho_2|.} \\]

This is equivalent, up to a constant, to the Frobenius distance between the two covariance structures:

\\[ \\|R_1-R_2\\|\_F =\sqrt{2}\\,|\rho_1-\rho_2|. \\]

There is no need to introduce a more sophisticated covariance distance for this particular simulation.

### **The limitation of the absolute contrast**

### **Same covariance contrast, different inference problems**

ρ₁ = -0.8, ρ₂ = 0

Δρ = 0.8 · CT1 wider along mean contrast

ρ₁ = 0, ρ₂ = 0.8

Δρ = 0.8 · CT1 wider along mean contrast

ρ₁ = -0.8, ρ₂ = 0.8

Δρ = 1.6 · CT1 wider along mean contrast

ρ₁ = 0.8, ρ₂ = -0.8

Δρ = 1.6 · CT1 narrower along mean contrast

CT1

CT2

Bulk mean

Schematic distributions at a fixed composition p₁ = 0.85. Equal covariance contrasts need not imply equal overlap or Fisher information.

For example, the configurations \\((\rho_1,\rho_2)=(-0.8,0.8)\\) and \\((0.8,-0.8)\\) have identical absolute covariance contrasts.

However, if CT1 represents 99% of the bulk, these two configurations produce very different bulk covariance matrices.

I would therefore plot:

| Aesthetic     | Variable                                           |
| ------------- | -------------------------------------------------- |
| X-axis        | \\(\lvert\rho_1-\rho_2\rvert\\)                    |
| Y-axis        | RMSE of estimated \\(p_1\\)                        |
| Colour        | Composition-weighted correlation \\(\bar\rho(p)\\) |
| Facet rows    | True cellular composition                          |
| Facet columns | Small and large centroid gaps                      |

Where

\\[ \bar\rho(p)=p_1\rho_1+p_2\rho_2. \\]

This additional colour dimension is important: it separates the effect of **covariance differentiation** from the effect of **the overall noise geometry**.

## **3. RMSE or Aitchison distance?**

For this particular simulation, I would strongly favour RMSE.

With two cellular populations,

\\[ p_2=1-p_1 \\]

and therefore

\\[ \widehat p_2-p_2=-(\widehat p_1-p_1). \\]

Consequently, a global RMSE averaged across both cellular proportions is exactly equal to the RMSE of \\(p_1\\).

The Aitchison distance, on the other hand, is

\\[ d_A(\widehat p,p) = \frac1{\sqrt2} \left| \log\frac{\widehat p_1}{\widehat p_2} - \log\frac{p_1}{p_2} \right|. \\]

It measures relative rather than absolute compositional error.

### **Absolute versus compositional estimation error**

True proportion

**0.85**

Estimated proportion

**0.90**

True composition

85%

15%

Estimated composition

90%

Absolute error

# **5.0 pp**

Aitchison distance

# **0.327**

The main problem is that your simulation frequently produces estimates on the simplex boundary, particularly for the small centroid gap. Aitchison distance is undefined when an estimated proportion equals zero, unless you introduce an arbitrary zero-replacement strategy.

**Recommendation:** retain RMSE as the principal metric, signed bias as a complementary metric, and Aitchison distance in the appendix with explicit treatment of zeros.

## **4. RMSE as a function of overlap**

This would be my second main performance plot.

You already calculate Gaussian overlap using `MixSim`, and the vignette already contains a `rmse_overlap_scatter` visualisation, which can be simplified by retaining only L-BFGS-B.

I would use:

- X-axis: Gaussian overlap \\(\bar\Omega\\).
- Y-axis: RMSE.
- Colour: covariance share of Fisher information \\(f\_{\mathrm{cov}}\\).
- Facets: cellular compositions and centroid gaps.

I prefer colouring by \\(f\_{\mathrm{cov}}\\) rather than by absolute correlation contrast because it connects distributional separation directly to the information available for deconvolution.

### **Why overlap alone is insufficient**

Overlap measures the difficulty of assigning an observation to one of the two component distributions. However, the deconvolution problem consists of estimating a continuous proportion from an aggregated bulk profile.

These are different statistical problems.

#### **Classification problem**

Overlap or Bayes classification error

#### **Deconvolution problem**

Likelihood geometry and Fisher information

Two scenarios with similar Gaussian overlap can have very different Fisher information for the underlying composition.

That is precisely the interesting phenomenon your simulation should highlight.

## **5. Should you use LDA or QDA?**

I would not use LDA and QDA directly as the principal descriptors. They are classification rules, not intrinsically scalar measures of deconvolution difficulty.

Nevertheless, they offer an interesting theoretical interpretation.

| Covariance setting                     | Optimal Gaussian classification rule      |
| -------------------------------------- | ----------------------------------------- |
| Identical covariance matrices          | LDA                                       |
| Identical diagonal covariance matrices | LDA with gene-specific weighting          |
| Different diagonal covariance matrices | QDA, without cross-gene interaction terms |
| Different full covariance matrices     | Full QDA                                  |

Note that a diagonal covariance matrix does not automatically imply a linear discriminant rule: differences in marginal variances alone can produce quadratic decision boundaries.

Since your Gaussian distributions are known, you could compute the theoretical Bayes misclassification probability directly, without training either an LDA or a QDA classifier.

However, your existing overlap measure already addresses much of this question.

I would instead use a measure directly related to the mean term of your deconvolution Fisher information.

## **6. The most important addition: Fisher information versus RMSE**

This is the plot I would prioritise over any LDA/QDA analysis.

Under the current R3 design, the effective covariance of the bulk profile on the per-cell scale is

\\[ V(p_1)=p_1R_1+(1-p_1)R_2. \\]

Define

\\[ d=\tilde{\boldsymbol\mu}\_{\cdot1} -\tilde{\boldsymbol\mu}\_{\cdot2}, \qquad \Delta_R=R_1-R_2. \\]

The expected Fisher information is

\\[ \boxed{ I(p_1)= \underbrace{d^\top V^{-1}d}\_{I\_{\mathrm{mean}}} + \underbrace{\frac12 \operatorname{tr} \left[(V^{-1}\Delta_R)^2\right]}\_{I\_{\mathrm{cov}}} } \\]

and the covariance share is

\\[ f\_{\mathrm{cov}}= \frac{I\_{\mathrm{cov}}} {I\_{\mathrm{mean}}+I\_{\mathrm{cov}}}. \\]

In your bivariate setting, these terms admit exceptionally simple closed forms.

Writing

\\[ \bar\rho=p_1\rho_1+(1-p_1)\rho_2 \\]

and assuming the mean difference is \\(d=(-\delta,\delta)^\top\\), we have

\\[ \boxed{ I\_{\mathrm{mean}} =\frac{2\delta^2}{1-\bar\rho} } \\]

and

\\[ \boxed{ I\_{\mathrm{cov}} = \frac{(\rho_1-\rho_2)^2}{2} \left[ \frac1{(1+\bar\rho)^2} + \frac1{(1-\bar\rho)^2} \right]. } \\]

This allows you to explain the entire simulation with only two quantities: the covariance contrast and the composition-weighted correlation.

### **Interactive analytical illustration**

## **Information geometry of the R3 simulation**

Correlation within CT1

**0.2**

Correlation within CT2

**-0.8**

True composition \\(p_1\\)

0.500.850.99

Centroid gap

Small (δ = 2)Large (δ = 20)

Component and bulk covariance ellipses (schematic mean separation).

Covariance contrast

## **1.00**

Mean information

## **8.42**

Cov. information

## **1.01**

89.3%

10.7%

Mean versus covariance share of expected Fisher information

CR standard deviation · mean only

# **0.345**

CR standard deviation · full model

# **0.326**

Relative theoretical SD reduction

# **5.5%**

Covariance information share

# **10.7%**

Exact analytical information for one Gaussian bulk under the current R3 scaling. The Cramér–Rao standard deviations are local bounds for regular unbiased estimation, not empirical RMSE.

### **The plot I recommend**

Plot empirical RMSE against the theoretical Cramér–Rao standard deviation

\\[ x=\frac1{\sqrt{I\_{\mathrm{mean}}+I\_{\mathrm{cov}}}}, \qquad y=\operatorname{RMSE}(\widehat p_1). \\]

Add a dashed identity line.

This would enable you to directly assess how well local information predicts actual estimation performance.

#### **Proposed theoretical versus empirical performance plot**

Illustrative layout, not benchmark data. Points below the identity line can arise because constrained estimates are biased and the ordinary unbiased Cramér–Rao bound does not apply directly.

In particular, this plot could reveal when the estimation error is primarily governed by the likelihood geometry, and when it is governed by the simplex boundary and finite-sample bias.

## **7. Coverage, bias and interval length**

I would definitely include confidence interval calibration in the main figure. But coverage and interval length should be treated as separate quantities.

| Quantity        | Ideal behaviour                          |
| --------------- | ---------------------------------------- |
| Signed bias     | Close to zero                            |
| RMSE            | Small                                    |
| Coverage        | Close to 95%                             |
| Interval length | Small while maintaining nominal coverage |

An interval spanning the entire simplex has excellent coverage but provides essentially no inferential precision.

### **Recommended inferential summary**

### **Confidence interval performance**

Proposed graphical arrangement

**A · Signed bias**

Systematic over- or underestimation

**B · Coverage**

Calibration against nominal 95%

**C · Mean interval width**

Actual inferential precision

Illustrative plots only. Use actual simulation results and distinguish the interval constructions using colours or shapes.

My preferred X-axis for these three quantities would be **total Fisher information**, rather than overlap.

Overlap is useful for describing distributional similarity, whereas absolute Fisher information is more directly connected to interval width.

For coverage, you could also colour the points by \\(f\_{\mathrm{cov}}\\) to assess whether the likelihood-ratio intervals remain calibrated when a larger share of the information originates from covariance.

For the main figure, I would retain LR inversion intervals. Comparisons against Wald, ILR-Wald and parametric bootstrap constructions could remain in the supplementary material.

## **8. Proposed final figure layout**

My preferred design would preserve your original Gaussian density illustrations at the top and completely revise the performance panels below.

### **Figure 2 — Bivariate single-cell simulation**

A · Generative distributions

(-0.8, -0.8)

(0, 0)

(-0.8, 0.8)

(0.8, 0.8)

B · RMSE vs covariance contrast

C · RMSE vs Gaussian overlap

D · Empirical vs theoretical error

E · Confidence interval width

F · Confidence interval coverage

G · Estimation bias

Conceptual figure mock-up, not actual simulation results. Panels can be faceted by composition and centroid separation.

For a more compact Bioinformatics main-text figure, I would retain panels A–E and move signed bias and coverage to a second figure or the supplementary material, depending on space.

## **9. R implementation**

You should be able to derive the new descriptors directly from your existing scenario configuration, without rerunning the benchmark.

```
library(dplyr)
library(ggplot2)

scenarios <- scenarios |>
  mutate(
    # Effective mean correlation
    rho_bar = p1_true * rho_1 +
      (1 - p1_true) * rho_2,

    # Difference between covariance structures
    covariance_contrast = abs(rho_1 - rho_2),

    # Mean separation (gene-expression units)
    delta = if_else(
      centroid_gap == "small", 2, 20
    ),

    # Expected Fisher information
    fisher_mean = 2 * delta^2 / (1 - rho_bar),

    fisher_cov = covariance_contrast^2 / 2 * (
      1 / (1 + rho_bar)^2 +
      1 / (1 - rho_bar)^2
    ),

    fisher_total = fisher_mean + fisher_cov,

    f_cov = fisher_cov / fisher_total,

    # Local theoretical standard deviations
    cr_sd_mean = 1 / sqrt(fisher_mean),
    cr_sd_full = 1 / sqrt(fisher_total),

    relative_cr_gain = 1 -
      cr_sd_full / cr_sd_mean
  )
```

For the overlap plot:

```
ggplot(
  results,
  aes(
    x = overlap_weighted,
    y = rmse,
    colour = f_cov
  )
) +
  geom_point(size = 1.8, alpha = 0.8) +
  facet_grid(composition ~ centroid_gap) +
  scale_colour_viridis_c(
    name = "Covariance information",
    labels = scales::label_percent()
  ) +
  labs(
    x = "Gaussian overlap",
    y = "RMSE of estimated proportions"
  ) +
  theme_decovart_facets()
```

For the theoretical versus empirical estimation error:

```
ggplot(
  results,
  aes(
    x = cr_sd_full,
    y = rmse,
    colour = f_cov
  )
) +
  geom_abline(
    intercept = 0,
    slope = 1,
    linetype = "dashed",
    colour = "grey50"
  ) +
  geom_point(size = 1.8, alpha = 0.8) +
  facet_grid(composition ~ centroid_gap) +
  scale_x_log10() +
  scale_y_log10() +
  scale_colour_viridis_c(
    labels = scales::label_percent()
  ) +
  labs(
    x = "Cramér–Rao standard deviation",
    y = "Empirical RMSE",
    colour = "Covariance information"
  ) +
  theme_decovart_facets()
```

The variable names in these snippets are illustrative and should be mapped to the actual benchmark object.

## **10. Final recommendation**

I would give the bivariate and multivariate simulations distinct scientific objectives.

|                             | Bivariate simulation — R3                        | Multivariate simulation — R2                         |
| --------------------------- | ------------------------------------------------ | ---------------------------------------------------- |
| Main objective              | Understand the likelihood geometry               | Demonstrate practical deconvolution performance      |
| Covariance structure        | Two interpretable correlation parameters         | Structured multivariate covariance matrices          |
| Main descriptors            | Overlap, covariance contrast, Fisher information | Directional Fisher information, covariance structure |
| Estimation method           | DeCovarT L-BFGS-B                                | DeCovarT and competing methods                       |
| Principal results           | Accuracy, bias, uncertainty, identifiability     | Accuracy and relative performance                    |
| Population-level comparison | Appendix                                         | Not necessary in the redesigned framework            |

The strongest narrative would be to progress from

**Covariance geometry → distributional overlap → Fisher information → estimation accuracy → confidence interval calibration.**

This makes the bivariate experiment a mechanistic justification of DeCovarT rather than another benchmark of competing algorithms.

One important caveat should remain in the manuscript: the current bivariate simulation uses \\(\Sigma\_{W,j}=nR_j\\), which cancels the effect of \\(n\\) on the per-cell bulk covariance. It is consequently an illustration of likelihood geometry, not a realistic experiment investigating the impact of increasing bulk cell counts.

**Verification:** I inspected the current GitHub QMD source because the rendered website was inaccessible through web retrieval. The analytical formulas above are derived from that source's covariance model. The proposed figures are schematic, the R code has not been executed against your benchmark object, and no new empirical results are claimed.
