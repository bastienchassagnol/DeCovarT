# Run MEAD, RNA-Sieve and ReDeconv on a batch of scenarios

Runs the three second-generation competitors on a list of simulated
scenarios and returns one long table. Every method runs from its
authors' code, with gene selection and preprocessing filters switched
off (the scenarios are synthetic) and every other default kept. MEAD is
fitted in R with
[`deconvolute_mead()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_mead.md)-style
settings, RNA-Sieve and ReDeconv by the Python runners of `inst/python`
(see
[`deconvolute_rnasieve()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_rnasieve.md)
and
[`deconvolute_redeconv()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_redeconv.md)
for their models and for the use of `uv`). The scenarios are independent
fits.

## Usage

``` r
run_competitor_batch(
  scenarios,
  methods = .second_generation_methods,
  level = 0.95,
  python_dir = .competitor_python_dir(),
  workers = 1L
)
```

## Arguments

- scenarios:

  List of scenarios. Each is a list with `scenario_id`, `bulk` (genes x
  samples matrix, gene row names), `reference` (named list, one genes x
  cells matrix per cell type), `individual` (named list, the individual
  of each reference column), `mean_signature_matrix` (genes x types) and
  `Sigma` (genes x genes x types). The last two give the ReDeconv
  moments.

- methods:

  Subset of `c("MEAD", "RNA-Sieve", "ReDeconv")`.

- level:

  Confidence level of the intervals. Default `0.95`.

- python_dir:

  Directory of the uv project that holds the runners. Default:
  `inst/python` of the installed package.

- workers:

  Number of processes of the Python runners. MEAD follows the active
  [`future::plan()`](https://future.futureverse.org/reference/plan.html).

## Value

A tibble with `scenario_id`, `algorithm`, `replicate`, `celltype`,
`estimate`, `lower`, `upper`, `elapsed_sec` (scenario time divided by
its number of bulk samples) and `status`; RNA-Sieve rows add
`lower_fisher`, `upper_fisher`, `lower_godambe` and `upper_godambe`.

## Details

MEAD takes `R01` from `MEAD::get_R01(bulk, alpha = 0.1)` on the bulks of
the scenario and falls back to `R01 = NULL`, recording the route in
`status`. Its intervals come from
[`MEAD::get_ci()`](https://rdrr.io/pkg/MEAD/man/get_ci.html). Because
MEAD divides each reference cell by its total, its `estimate` is the
share of panel transcripts, which equals the cell fraction only when the
reference types have equal totals. RNA-Sieve additionally returns the
Fisher and Godambe intervals recomputed on all genes, because the
released interval collapses to `[0, 1]` when the averaged Hessian is
ill-conditioned.

## See also

[`deconvolute_mead()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_mead.md),
[`deconvolute_rnasieve()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_rnasieve.md),
[`deconvolute_redeconv()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_redeconv.md)

Other competitors:
[`deconvolute_bayesprism()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_bayesprism.md),
[`deconvolute_decals()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_decals.md),
[`deconvolute_demixsc()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_demixsc.md),
[`deconvolute_dwls()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_dwls.md),
[`deconvolute_mead()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_mead.md),
[`deconvolute_music()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_music.md),
[`deconvolute_redeconv()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_redeconv.md),
[`deconvolute_rnasieve()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_rnasieve.md),
[`deconvolute_scdc()`](https://bastienchassagnol.github.io/DeCovarT/reference/deconvolute_scdc.md)

## Examples

``` r
if (FALSE) { # \dontrun{
run_competitor_batch(scenarios, methods = "RNA-Sieve", workers = 2L)
} # }
```
