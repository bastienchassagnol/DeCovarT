# Hierarchical four-type design with covariance-identified contrasts

Builds the means and per-cell covariances of four cell types organised
in two pairs (CT1, CT2) and (CT3, CT4). The tangent basis is made of the
balances of the partition {12\|34}, {1\|2}, {3\|4}: \\\boldsymbol
b_1=(1,-1,0,0)/\sqrt2\\, \\\boldsymbol b_2=(0,0,1,-1)/\sqrt2\\ and
\\\boldsymbol b_3=(1,1,-1,-1)/2\\.

Two gene involutions carry the covariance signal: \\\mathbf H_1\\ swaps
gene \\g\\ with gene \\g+G/2\\, \\\mathbf H_2\\ swaps the genes \\2m-1\\
and \\2m\\ within each half. They are symmetric, square to the identity,
commute and have \\\mathrm{tr}(\mathbf H_1\mathbf H_2)=0\\. The base
variance \\\mathbf D\\ is constant on each orbit
\\\\2m-1,2m,2m-1+G/2,2m+G/2\\\\ of the two involutions, so it commutes
with both. The EEV family is
\$\$\boldsymbol\Sigma\_{W,1\|2}=\kappa\mathbf D^{1/2}(\mathbf I\pm
\delta\mathbf H_1)\mathbf D^{1/2},\qquad
\boldsymbol\Sigma\_{W,3\|4}=\kappa\mathbf D^{1/2}(\mathbf I\pm
\delta\mathbf H_2)\mathbf D^{1/2}:\$\$ the four matrices have the same
spectrum \\\kappa d_k(1\pm\delta)\\, \\\boldsymbol S_W(\boldsymbol p_0)=
\kappa\mathbf D\\ at the barycentre, and the covariance information of
the single-cell law is \\G\delta^2\\ along \\\boldsymbol b_1\\ and
\\\boldsymbol b_2\\, zero along \\\boldsymbol b_3\\. The matched EEE
family gives every type the covariance \\\boldsymbol
S_W^{\mathrm{EEV}}(\boldsymbol p^\star)\\: the same bulk law at the
truth, with no covariance information.

The child means are \\\boldsymbol m_A\pm\boldsymbol d_1/\sqrt2\\ and
\\\boldsymbol m_B\pm\boldsymbol d_2/\sqrt2\\. The contrasts
\\\boldsymbol d_q\\ are scaled so that the mean information at \\n_0\\
cells and \\\boldsymbol p_0\\ gives the covariance share `f_target[q]`
along \\\boldsymbol b_q\\. The parents \\\boldsymbol m_A\\,
\\\boldsymbol m_B\\ are constant on the first and second half of the
genes, with a spread chosen so that the Pearson correlation of the two
child profiles of each pair is `rho_children`. Finally one constant is
added to every mean, large enough that a Gaussian cell is negative with
probability below `tail_probability` over a panel of `n_reference` cells
per type. The constant changes neither the covariances, nor the
information (the proportions sum to one), nor the Pearson correlations.

## Usage

``` r
hierarchical_eev_design(
  n_genes,
  delta = 0.85,
  kappa = 1,
  variance_range = c(1, 10),
  n0 = 1000,
  f_target = c(0.65, 0.15),
  rho_children = 0.99,
  family = c("EEV", "EEE"),
  p_true = NULL,
  tail_probability = 1e-06,
  n_reference = 500L
)
```

## Arguments

- n_genes:

  Number of genes \\G\\, a multiple of 4.

- delta:

  Mode strength \\\delta\in(0,1)\\.

- kappa:

  Per-cell variance scale \\\kappa\\.

- variance_range:

  Range of the base variances, log-spaced over the \\G/4\\ orbits.

- n0:

  Number of cells at which the shares are calibrated.

- f_target:

  Covariance shares along \\\boldsymbol b_1\\ and \\\boldsymbol b_2\\ at
  \\n_0\\ and \\\boldsymbol p_0\\.

- rho_children:

  Pearson correlation of the two child mean profiles.

- family:

  `"EEV"` or `"EEE"` (matched; needs `p_true`).

- p_true:

  True composition, for the matched EEE family.

- tail_probability, n_reference:

  Positivity target of the shift.

## Value

A list with `mu` (\\G\times4\\), `sigma` (\\G\times G\times4\\), `basis`
(\\4\times3\\), `involutions`, `base_variance`, `shift`, `parent_spread`
(one per pair), `information_mean` (target mean information along
\\\boldsymbol b_1\\, \\\boldsymbol b_2\\ at \\n_0\\), `information_cov`
(\\G\delta^2\\) and the input settings.

## See also

[`fisher_split()`](https://bastienchassagnol.github.io/DeCovarT/reference/fisher_split.md),
[`generate_gpcm_covariances()`](https://bastienchassagnol.github.io/DeCovarT/reference/generate_gpcm_covariances.md)

## Examples

``` r
d <- hierarchical_eev_design(16)
p0 <- rep(0.25, 4)
f <- fisher_split(p0, d$mu, d$sigma, "single_cell", n_cells = 1000,
  basis = d$basis)
round(diag(f$tangent$cov) / diag(f$tangent$total), 3)
#>   b1   b2   b3 
#> 0.65 0.15 0.00 
```
