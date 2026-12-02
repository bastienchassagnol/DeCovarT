# Describe a Gaussian-convolution simulation scenario

Summarises the generating law
\\\boldsymbol{y}\mid(\boldsymbol{\zeta},\boldsymbol{p})\sim
\mathcal{N}\_{G}(\boldsymbol{\mu}\boldsymbol{p}, \sum_j
p_j^2\boldsymbol{\Sigma}\_j)\\ at five layers: composition, mean
geometry, covariance / SPD diagnostics, network sparsity, and tangent
Fisher information (mean versus covariance split). MixSim BarOmega
(`mixsim_baromega`), MaxOmega (`mixsim_maxomega`, the largest pairwise
overlap) and average pairwise Hellinger of the component Gaussians are
kept in `descriptors` (Hellinger is the unweighted pairwise mean;
`hellinger_weighted` is optional). Jeffreys / symmetrised KL is returned
in `supplementary`. Mean-geometry columns include the highest pairwise
cosine and the mean Euclidean (CLD) gap.

## Usage

``` r
describe_simulation_scenario(
  true_theta,
  adjacency = NULL,
  active_tol = 1e-08,
  include_mixsim = TRUE,
  law = c("population", "single_cell"),
  n_cells = 1
)
```

## Arguments

- true_theta:

  List with `p`, `mu`, and `sigma` (and optionally `Theta` precision).
  Parsed by `.parse_true_theta()`.

- adjacency:

  Optional \\G\times G\times J\\ adjacency array, or a length-\\J\\ list
  of adjacencies, used for network density when supplied.

- active_tol:

  Threshold for counting an active simplex component.

- include_mixsim:

  Logical. If `TRUE` (default), compute MixSim BarOmega and MaxOmega in
  one overlap pass. Set `FALSE` to skip.

- law:

  Covariance law of the bulk: `"population"` (default),
  \\\sum_jp_j^2\boldsymbol\Sigma_j\\, or `"single_cell"`, \\\boldsymbol
  S_W(\boldsymbol p)/n\\, with `sigma` holding the per-cell covariances
  \\\boldsymbol\Sigma\_{W,j}\\. It sets \\\boldsymbol\Sigma(\boldsymbol
  p)\\ and the Fisher split
  ([`fisher_split()`](https://bastienchassagnol.github.io/DeCovarT/reference/fisher_split.md));
  the overlap and distance columns describe the component laws and do
  not depend on it.

- n_cells:

  Number of cells \\n\\ of the bulk (single-cell law).

## Value

A list with:

- `theta_true`: the convolution parameters `p`, `mu`, `sigma`;

- `descriptors`: one-row tibble of kept scenario statistics in six
  families (composition, mean geometry, SPD of
  \\\boldsymbol{\Sigma}(\boldsymbol{p})\\, tangent Fisher, network,
  component overlap). MixSim BarOmega uses
  [`compute_average_overlap()`](https://bastienchassagnol.github.io/DeCovarT/reference/compute_average_overlap.md)
  (Davies quadrature for \\G\<4\\, Sobol Monte Carlo otherwise). Average
  pairwise Hellinger and affine-invariant Riemannian distance of the
  \\\Sigma_j\\ are kept alongside. `hellinger_weighted` is optional. SPD
  columns include both \\\kappa\\\boldsymbol{\Sigma}(\boldsymbol{p})\\\\
  (`kappa_sigma_p`) and the reciprocal
  \\\lambda\_{\min}/\lambda\_{\max}\\ (`kappa_sigma_reciprocal`);

- `supplementary`: one-row tibble of Jeffreys / symmetrised KL, recorded
  but not treated as a primary score;

- `call`: the matched call
  ([`match.call()`](https://rdrr.io/r/base/match.call.html)).

## See also

[`run_simulation_benchmark()`](https://bastienchassagnol.github.io/DeCovarT/reference/run_simulation_benchmark.md),
[`expected_fisher_population()`](https://bastienchassagnol.github.io/DeCovarT/reference/expected_fisher_population.md),
[`compute_shannon_entropy()`](https://bastienchassagnol.github.io/DeCovarT/reference/compute_shannon_entropy.md),
[`composition_from_entropy()`](https://bastienchassagnol.github.io/DeCovarT/reference/composition_from_entropy.md),
[`helmert_basis()`](https://bastienchassagnol.github.io/DeCovarT/reference/helmert_basis.md),
[`compute_average_overlap()`](https://bastienchassagnol.github.io/DeCovarT/reference/compute_average_overlap.md),
[`compute_average_riemannian()`](https://bastienchassagnol.github.io/DeCovarT/reference/compute_average_riemannian.md)

## Examples

``` r
theta <- list(
  p = c(0.5, 0.5),
  mu = cbind(c(10, 0), c(0, 10)),
  sigma = array(c(diag(2), diag(2)), dim = c(2, 2, 2))
)
out <- describe_simulation_scenario(theta)
out$descriptors$h_star
#> [1] 1
out$call
#> describe_simulation_scenario(true_theta = theta)
```
