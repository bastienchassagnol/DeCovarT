# Covariances with a target covariance share of the Fisher information

Fixed-mean-information construction for the single-cell law. With a base
covariance \\\boldsymbol S\\, symmetric modes \\\mathbf E_q\\ and
loadings \\\boldsymbol a_q\\ orthogonal to the anchor composition
(\\\boldsymbol p_0^{\top}\boldsymbol a_q=0\\),
\$\$\boldsymbol\Sigma\_{W,j}(t)=\boldsymbol S+t\sum_qa\_{jq}\mathbf
E_q\$\$ keeps \\\boldsymbol S_W(\boldsymbol p_0)=\boldsymbol S\\ for
every \\t\\. The tangent mean information at \\\boldsymbol p_0\\ is then
fixed, the tangent covariance information is \\t^2\\\\K\\, and the
covariance share \\f\_{\mathrm{cov}}=t^2K/(M+t^2K)\\ reaches a target
\\f^\star\\ at \$\$t^\star=\sqrt{f^\star M/\\(1-f^\star)K\\},\$\$ with
\\M\\ and \\K\\ the traces of the tangent mean information and of the
tangent covariance information at \\t=1\\. Every
\\\boldsymbol\Sigma\_{W,j}(t)\\ is positive definite for \\0\le
t\<t\_{\max}\\, \\t\_{\max}=\min_j\\-1/\lambda\_{\min}(\mathbf B_j)\\\\
over the \\\mathbf B_j=\sum_qa\_{jq}\boldsymbol S^{-1/2} \mathbf
E_q\boldsymbol S^{-1/2}\\ with a negative eigenvalue.

With the anchor \\\boldsymbol\Sigma\_{B,j}=\boldsymbol\Sigma\_{W,j}/
(np\_{0j})\\, the population covariance at \\\boldsymbol p_0\\ is also
\\\boldsymbol S/n\\ for every \\t\\.

## Usage

``` r
perturb_covariances_fcov(
  base,
  mean_signature_matrix,
  p0,
  modes = NULL,
  loadings = NULL,
  target,
  n_cells = 1,
  safety = 0.85,
  n_modes = length(p0) - 1L,
  seed = NULL
)
```

## Arguments

- base:

  Base covariance \\\boldsymbol S\\ (\\G\times G\\).

- mean_signature_matrix:

  Means (\\G\times J\\).

- p0:

  Anchor composition.

- modes:

  List of \\Q\\ symmetric \\G\times G\\ modes \\\mathbf E_q\\, or `NULL`
  to draw them
  ([`fcov_modes()`](https://bastienchassagnol.github.io/DeCovarT/reference/fcov_modes.md)).

- loadings:

  \\J\times Q\\ matrix \\\mathbf A\\, with \\\boldsymbol
  p_0^{\top}\mathbf A=\boldsymbol 0\\; `NULL` draws them.

- target:

  Target share \\f^\star\in\[0,1)\\.

- n_cells:

  Number of cells \\n\\ (enters \\M\\).

- safety:

  Fraction of \\t\_{\max}\\ beyond which the target is flagged as not
  admissible.

- n_modes:

  Number of modes drawn when `modes` is `NULL`.

- seed:

  Optional seed for the draws.

## Value

A list with `sigma` (\\G\times G\times J\\ at \\t^\star\\), `t`,
`t_max`, `admissible`, `f_cov` (achieved), `M`, `K`, `modes` and
`loadings`.

## See also

[`fisher_split()`](https://bastienchassagnol.github.io/DeCovarT/reference/fisher_split.md),
[`fcov_modes()`](https://bastienchassagnol.github.io/DeCovarT/reference/fcov_modes.md)

## Examples

``` r
mu <- generate_mean_signature_matrix(6, 3, seed = 1)
s <- diag(6)
out <- perturb_covariances_fcov(s, mu, rep(1, 3) / 3, target = 0.25,
  n_cells = 100, seed = 2)
c(out$f_cov, out$t, out$t_max)
#> [1]        NA 81.649658  1.814877
```
