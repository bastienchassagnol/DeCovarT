

- [DeCovarT <a href="https://bastienchassagnol.github.io/DeCovarT/"><img src="man/figures/logo.png" alt="DeCovarT logo" align="right" height="139"/></a>](#decovart-)
  - [Overview](#overview)
    - [Sources of variability](#sources-of-variability)
    - [Seminar slides (iframe)](#seminar-slides-iframe)
  - [Pipeline Architecture](#pipeline-architecture)
    - [Interactive package structure](#interactive-package-structure)
    - [Built-in deconvolution algorithms](#built-in-deconvolution-algorithms)
    - [Links to the paper](#links-to-the-paper)
  - [Installation](#installation)
    - [Developer setup (pre-commit)](#developer-setup-pre-commit)
    - [Continuous integration](#continuous-integration)
  - [Documentation](#documentation)
  - [The generative model of DeCovarT](#the-generative-model-of-decovart)
  - [Compiling the LaTeX article](#compiling-the-latex-article)

<!-- README.md is generated from README.qmd. Do not edit README.md manually. -->

# DeCovarT <a href="https://bastienchassagnol.github.io/DeCovarT/"><img src="man/figures/logo.png" alt="DeCovarT logo" align="right" height="139"/></a>

<!-- badges: start -->

[![Project Status: Active](https://www.repostatus.org/badges/latest/active.svg)](https://www.repostatus.org/#active)
[![Lifecycle: stable](https://img.shields.io/badge/lifecycle-stable-brightgreen.svg)](https://lifecycle.r-lib.org/articles/stages.html#stable)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](https://opensource.org/licenses/MIT)
[![Devel version](https://img.shields.io/badge/devel%20version-2.7.0-blue.svg)](https://github.com/bastienchassagnol/DeCovarT)
[![R-CMD-check](https://github.com/bastienchassagnol/DeCovarT/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/bastienchassagnol/DeCovarT/actions/workflows/R-CMD-check.yaml)
[![Codecov test coverage](https://codecov.io/gh/bastienchassagnol/DeCovarT/graph/badge.svg)](https://app.codecov.io/gh/bastienchassagnol/DeCovarT)
[![Check README](https://github.com/bastienchassagnol/DeCovarT/actions/workflows/render-readme.yaml/badge.svg)](https://github.com/bastienchassagnol/DeCovarT/actions/workflows/render-readme.yaml)
<!-- badges: end -->

<p>

<img src="https://img.shields.io/badge/R-Statistical%20Computing-276DC3?style=flat-square&logo=r&logoColor=white" alt="R">
<img src="https://img.shields.io/badge/R-dplyr%20%7C%20purrr%20%7C%20tidyr-276DC3?style=flat-square&logo=r&logoColor=white" alt="tidyverse">
<img src="https://img.shields.io/badge/Optim-marqLevAlg%20%7C%20limSolve-0F766E?style=flat-square" alt="Optimisation">
<img src="https://img.shields.io/badge/Data-bulk%20RNA--seq-16A34A?style=flat-square" alt="Bulk RNA-seq">
</p>

## Overview

**DeCovarT** is an R package for bulk transcriptomic deconvolution that accounts
for gene–gene covariance in purified reference populations. Bulk observations
are modelled as Gaussian convolutions of cell-type means and covariances, with
cellular proportions recovered on the open simplex via an unconstrained
(additive logistic) parametrisation.

The main entry point is `deconvolute_ratios()`, which runs one or more solvers
in parallel and returns estimated proportions plus optional benchmark metrics.

### Sources of variability

Single-cell RNA expression varies between cells for technical reasons
(capture, amplification, sequencing depth) and biological ones (cell types and
states, bursty transcription, the cell cycle, cell size). DeCovarT models the
biological part that a bulk sample inherits from its cells: the mean and the
gene–gene covariance of each cell type.

<img src="man/figures/README-variability-sources.svg" data-fig-alt="Panel a shows three kinds of heterogeneous samples: discrete cell types, a spatial gradient of cells and a continuum of cell states. Panel b splits the variance of a measured count between cells into a technical part, drawn as a coefficient of variation falling with the mean count, and a biological part with four sources: cell types and states, transcription kinetics, the cell cycle and a cell size shared by all genes." alt="Sources of variability of single-cell RNA expression: (a) heterogeneous samples, (b) the law of total variance splits the variance between cells into a technical and a biological part. Our schematic; concepts after Kolodziejczyk et al. (2015) and Fang and Pachter (2025)." />

### Seminar slides (iframe)

Doctorants seminar overview (Quarto reveal.js). Prefer
[full screen](https://bastienchassagnol.github.io/DeCovarT/slides/index.html)
when presenting.

<iframe
  class="slides"
  src="https://bastienchassagnol.github.io/DeCovarT/slides/index.html"
  title="DeCovarT doctorants deconvolution slides"
  width="100%"
  height="520"
  style="border: 1px solid #ccc; border-radius: 4px;"
  allowfullscreen
></iframe>

## Pipeline Architecture

``` mermaid
%%{init: {"theme": "sandstone"}}%%
flowchart TD
    A["Bulk RNA-seq mixture<br/>Genes × Samples"] --> C["Gene intersection,<br/>optional scaling"]
    B["Cell-type reference<br/>Means μ_j + covariances Σ_j"] --> C

    C --> D["deconvolute_ratios()<br/>Parallel solvers"]

    D --> E["DeCovarT<br/>Covariance-aware MLE<br/>ALR + marqLevAlg"]
    D --> F["First-generation methods<br/>NNLS · QP · GLS · rlm · ν-SVR"]

    E --> G["Proportion estimates<br/>on the simplex"]
    F --> G

    G --> H["Optional benchmark metrics<br/>vs true ratios"]
    G --> I["Correlation heatmaps<br/>and visualisation"]

    H --> J["Comparative evaluation"]
    I --> J
```

The diagram above summarises the end-to-end workflow.

> This package combines **Gaussian mixture convolution modelling, simplex
> reparametrisation (ALR / soft-max), analytic likelihood derivatives, and
> classical linear deconvolution baselines** on bulk transcriptomic mixtures.
> Solver outputs remain method-specific; shared evaluation uses standardised
> proportion tables and optional ground-truth ratios from simulations.

### Interactive package structure

Three graphs, regenerated with
`Rscript scripts/visualisation/generate_package_network_functions.R`.
The [estimation and interval network](https://bastienchassagnol.github.io/DeCovarT/package_network/decovart_function_network_core.html)
is the Gaussian-convolution fit. The
[simulation and benchmark network](https://bastienchassagnol.github.io/DeCovarT/package_network/decovart_function_network_simulation.html)
is the scenario generator and the ADEMP summaries. The
[visualisation network](https://bastienchassagnol.github.io/DeCovarT/package_network/decovart_function_network_visualisation.html)
covers the Monte Carlo plots.

<div class="decovart-fullwidth">
<iframe
  class="package-network"
  src="package_network/decovart_function_network_core.html"
  title="DeCovarT estimation and interval call graph"
  width="100%"
  height="640"
  allowfullscreen
></iframe>
</div>
<div class="decovart-fullwidth">
<iframe
  class="package-network"
  src="package_network/decovart_function_network_simulation.html"
  title="DeCovarT simulation and benchmark call graph"
  width="100%"
  height="640"
  allowfullscreen
></iframe>
</div>
<div class="decovart-fullwidth">
<iframe
  class="package-network"
  src="package_network/decovart_function_network_visualisation.html"
  title="DeCovarT visualisation call graph"
  width="100%"
  height="640"
  allowfullscreen
></iframe>
</div>

### Built-in deconvolution algorithms

| Algorithm | Interface | Notes / upstream |
|:---|:---|:---|
| **DeCovarT** (Marquardt–Levenberg) | `deconvolute_ratios_Marquardt_Levenberg` | Covariance-aware MLE [![DeCovarT on GitHub](https://img.shields.io/badge/GitHub-181717.svg?logo=github&logoColor=white)](https://github.com/bastienchassagnol/DeCovarT) |
| Non-negative least squares | `deconvolute_ratios_nnls` | Lawson–Hanson NNLS [![nnls on GitHub](https://img.shields.io/badge/GitHub-181717.svg?logo=github&logoColor=white)](https://github.com/cran/nnls) |
| DeconRNASeq-style QP | `deconvolute_ratios_deconrnaseq` | Simplex QP via {limSolve} [![limSolve on GitHub](https://img.shields.io/badge/GitHub-181717.svg?logo=github&logoColor=white)](https://github.com/cran/limSolve) |
| Robust linear model (`rlm`) | `deconvolute_ratios_rlm` | ABIS / Monaco-style RLR [![MASS on GitHub](https://img.shields.io/badge/GitHub-181717.svg?logo=github&logoColor=white)](https://github.com/cran/MASS) |
| CIBERSORT-style $\nu$-SVR | `deconvolute_ratios_cibersort` | Linear-kernel SVR via {e1071} [![e1071 on GitHub](https://img.shields.io/badge/GitHub-181717.svg?logo=github&logoColor=white)](https://github.com/cran/e1071) |

All of the above ship with the package (no extra method packages required).

### Links to the paper

- [arXiv:2309.09557](https://arxiv.org/abs/2309.09557) (also on HAL)
- PDF: [arXiv PDF](https://arxiv.org/pdf/2309.09557)

## Installation

Once the package is on CRAN:

``` r
install.packages("DeCovarT")
```

Until then, install the development version from GitHub with
[{pak}](https://pak.r-lib.org/):

``` r
if (!requireNamespace("pak", quietly = TRUE)) {
  install.packages(
    "pak",
    repos = sprintf(
      "https://r-lib.github.io/p/pak/stable/%s/%s/%s",
      .Platform$pkgType,
      R.Version()$os,
      R.Version()$arch
    )
  )
}
pak::pkg_install("bastienchassagnol/DeCovarT")
```

Alternatively with `{remotes}`:

``` r
# install.packages("remotes")
remotes::install_github("bastienchassagnol/DeCovarT")
```

### Developer setup (pre-commit)

Contributors should install [pre-commit](https://pre-commit.com) hooks (Air
formatting, {lintr}, parsable R). From R:

``` r
# install.packages(c("precommit", "lintr"))
precommit::install_precommit()
precommit::use_precommit()
```

Or from the shell (after `pre-commit` is on `PATH`):

``` bash
pre-commit install
pre-commit run --all-files
```

Edit `README.qmd`, then regenerate GitHub Flavoured Markdown locally:

``` bash
quarto render README.qmd
git add README.qmd README.md
```

CI fails the pull request if committed `README.md` is stale relative to
`README.qmd` (see `.github/workflows/render-readme.yaml`). On `main`, the same
workflow can commit a fresh render when needed, following the
[quarto-ext render-readme](https://github.com/quarto-ext/.github/blob/main/.github/workflows/render-readme.yaml)
pattern.

See the
[contributor guide](https://github.com/bastienchassagnol/DeCovarT/blob/main/.github/CONTRIBUTING.MD)
for the full contributor guide.

### Continuous integration

GitHub Actions on this repository currently cover:

- **R-CMD-check** — `R CMD check` on push / pull requests
- **pre-commit** — the same local hooks on CI
- **render-readme** — Quarto GFM render; verify on PRs, commit on `main`
- **test-coverage** — Codecov reporting (commit message contains `test coverage`)
- **pkgdown** — documentation site on GitHub Pages
- **article generation** — optional `latexmk` build of `article/decovart.tex` when the
  commit message contains `article generation` (PDF artefact +
  `docs/article/main.pdf` on Pages)
- **R-hub** — optional Ubuntu + Windows checks (`workflow_dispatch`)
- **version update** — optional DESCRIPTION bumps from commit messages or manual dispatch

## Documentation

Package website: <https://bastienchassagnol.github.io/DeCovarT/>

**Vignettes**

- [How to build synthetic scenarios](https://bastienchassagnol.github.io/DeCovarT/articles/04-1-synthetic-scenarios.html)
- [R1-bivariate-single-cell](https://bastienchassagnol.github.io/DeCovarT/articles/R1-bivariate-single-cell.html)
- [R2-bivariate-population](https://bastienchassagnol.github.io/DeCovarT/articles/R2-bivariate-population.html)
- [R3-advanced-simulation](https://bastienchassagnol.github.io/DeCovarT/articles/R3-advanced-simulation.html)
- [R4-simbu-pseudobulk](https://bastienchassagnol.github.io/DeCovarT/articles/R4-simbu-pseudobulk.html)
- [Population references: generative model and optimisation](https://bastienchassagnol.github.io/DeCovarT/articles/01-1-population-generative-optimisation.html)
- [Population references: MLE properties and confidence intervals](https://bastienchassagnol.github.io/DeCovarT/articles/01-2-population-inference.html)
- [Single-cell references: reference moments and the profile fit](https://bastienchassagnol.github.io/DeCovarT/articles/02-1-single-cell-generative-optimisation.html)
- [Single-cell references: intervals and the REML calibration](https://bastienchassagnol.github.io/DeCovarT/articles/02-2-single-cell-inference.html)

In an R session, use `?DeCovarT::deconvolute_ratios` (or any other exported
function) for help pages.

**Troubleshooting and issues**

- Contributor guidance and common development pitfalls:
  [contributor guide](https://github.com/bastienchassagnol/DeCovarT/blob/main/.github/CONTRIBUTING.MD)
- Bug reports and feature requests:
  [GitHub issues](https://github.com/bastienchassagnol/DeCovarT/issues)

Pull requests are welcome.

## The generative model of DeCovarT

Constrained DeCovarT maps unconstrained coordinates
$\boldsymbol{\rho}_{i}\in\mathbb{R}^{J-1}$ to cellular proportions
$\boldsymbol{p}_{i}$ on the open simplex via a regularised soft-max
$\boldsymbol{\psi}$, then forms the bulk observation as a Gaussian convolution
of cell-type profiles
$\boldsymbol{x}_{j}\sim\mathcal{N}_{G}(\boldsymbol{\mu}_{j},\boldsymbol{\Sigma}_{j})$:

$$
\boldsymbol{y}_{i}\,|\,\cdot
\sim\mathcal{N}_{G}\!\Bigl(
  \boldsymbol{\mu}\boldsymbol{p}_{i},\;
  \sum_{j=1}^{J}p_{ji}^{2}\boldsymbol{\Sigma}_{j}
\Bigr).
$$

``` mermaid
%%{init: {
  "theme": "sandstone",
  "flowchart": { "curve": "basis" }
}}%%
flowchart TB
  subgraph plateJ["j = 1,...,J"]
    direction TB
    mu["μ_j"]
    Sj["Σ_j"]
    xj(("x_j"))
    mu --> xj
    Sj --> xj
  end

  subgraph plateI["i = 1,...,N"]
    direction TB
    rho(("ρ_i"))
    p["p_i = ψ(ρ_i)"]
    y(["y_i"])
    rho -->|"ψ soft-max"| p
    p -.-> y
  end

  xj -.->|"y_i = μ p_i"| y

  classDef param fill:#ffffff,stroke:#0f172a,stroke-width:1.5px;
  classDef latent fill:#ffffff,stroke:#0f172a,stroke-width:1.5px;
  classDef det fill:#ffffff,stroke:#0f172a,stroke-width:1.5px,stroke-dasharray:5 3;
  classDef obs fill:#cbd5e1,stroke:#0f172a,stroke-width:1.5px,stroke-dasharray:5 3;

  class mu,Sj param;
  class rho,xj latent;
  class p det;
  class y obs;
```

The diagram above shows the constrained graphical model.

Forward map
$\boldsymbol{\psi}:\boldsymbol{\rho}\mapsto\boldsymbol{p}$
($C^{2}$-diffeomorphism):

$$
p_{j}=\frac{e^{\rho_{j}}}{\sum_{k<J}e^{\rho_{k}}+1}\ (j<J),\qquad
p_{J}=\frac{1}{\sum_{k<J}e^{\rho_{k}}+1},\qquad
\boldsymbol{\psi}^{-1}(\boldsymbol{p})=\bigl(\ln(p_{j}/p_{J})\bigr)_{j<J}.
$$

## Compiling the LaTeX article

Source files: `article/decovart.tex` (Bioinformatics draft) and `article/decovart-appendix.tex` (supplementary information). Bibliography:
`article/decovart_library.bib` and `article/packages.bib`.
DAG panels in Fig.~DAG-model are drawn with [`tikz-bayesnet`](https://ctan.org/pkg/tikz-bayesnet).

**Published PDF:** the peer-reviewed / preprint PDF is on
[arXiv:2309.09557](https://arxiv.org/pdf/2309.09557). When a `main` commit
message contains `article generation`, CI also builds `article/decovart.tex`
and may publish `docs/article/main.pdf` on the pkgdown site.

From the repository root, generate `article/decovart.pdf` locally with:

``` sh
cd article
latexmk -pdf -f -interaction=nonstopmode -file-line-error -synctex=1 decovart.tex
```

<!-- ## Speed up computation with AutoZyme
&#10;[AutoZyme](https://autozyme.com/docs/users/usage-guide/) ships drop-in
accelerators for common scientific R packages (Seurat, WGCNA, and others in the
[patch catalog](https://autozyme.com/docs/users/patch-catalog/)). It is
installed locally but **off by default**
(`options(autozyme.disabled = TRUE)` → `AUTOZYME_DISABLED=1`).
&#10;```r
# List patches, enable, activate, then check what is bound to the fast path
options(autozyme.disabled = FALSE)
Sys.unsetenv("AUTOZYME_DISABLED")
library(autozyme)
autozyme::list_patches(installed = TRUE)
autozyme::activate(c("seurat", "wgcna"))
autozyme::inspect("seurat")
# Off again: Sys.setenv(AUTOZYME_DISABLED = "1")
``` -->
