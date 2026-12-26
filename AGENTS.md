# Package conventions (DeCovarT)

``` yaml
# read by agent-sync install-project
packs:
  - r-package-article
project_rules: copy
```

## Scope

No unrelated tasks (docs, commits, refactors) unless asked; new
non-trivial logic still gets one small test (`ponytail`), and exported
functions their smoke tests. British English in prose. Generic R,
Python, Quarto and writing guidance comes from the bundle rules.

## Repository layout

`R/` (package API, numeric prefixes `02_01_…`, keep the convention),
`scripts/` (one-off analyses), `tests/testthat/` (`R/foo.R` maps to
`test-foo.R`), `vignettes/` (Quarto), `inst/` (assets, `CITATION`, bib),
`article/` (LaTeX and TikZ manuscript), `data/` (`raw/` immutable, DVC
pointers only), `output/`, `docs/` (pkgdown build, gitignored).

## Package code and checks

- **Package code.** R only in `R/`; Python only in `scripts/`. `R/` and
  `NAMESPACE` stay ASCII. Document with roxygen2
  (`devtools::document()`); a documented function carries `@export`, and
  `@noRd` only on undocumented helpers.
- **Checks before a push** touching package code: `devtools::check()`
  and `pkgcheck::pkgcheck()`, warnings included; a local
  [`pkgdown::build_site()`](https://pkgdown.r-lib.org/reference/build_site.html)
  when exports, `_pkgdown.yml`, vignettes or docs workflows change.
- **Package checks go to Cursor; simulations stay in Claude Code.**
  [`pkgdown::build_site()`](https://pkgdown.r-lib.org/reference/build_site.html),
  `quarto render` (vignettes, article, slides), `devtools::document()`,
  `devtools::test()`, `devtools::check()` and `pkgcheck::pkgcheck()` are
  run by the Cursor native agent (Grok). Claude Code runs narrow checks
  (one test file with
  [`testthat::test_file()`](https://testthat.r-lib.org/reference/test_file.html),
  smoke runs, the verification ledger) and the long simulations
  themselves (`scripts/fig*.R`, `scripts/run_figure_benchmarks.sh`), as
  background bash jobs with a log under `logs/` and a monitor. A stage
  that includes simulations reaches its checkpoint only after its full
  runs have finished; Claude Code then hands over the exact
  package-check commands to run in Cursor.
- **pre-commit.** `pre-commit clean`, stage everything,
  `pre-commit run`, re-stage autofixes, commit. Autofix hooks fail once
  by design. No `--no-verify` unless asked. No hook needs R (the
  `precommit` R package was dropped on 26 December 2026): `air` refuses
  a file that does not parse, `devtools::check()` reports a package
  missing from `DESCRIPTION`, and
  [`usethis::use_tidy_description()`](https://usethis.r-lib.org/reference/tidyverse.html)
  sorts its fields by hand. A staged file is limited to 10 MB, `output/`
  and `article/figs/` excepted. `slides/_extensions/` is excluded from
  the whitespace hooks. The `article/` sources are checked too
  (generated figures, archived scripts and PDFs excluded); the
  `wrap-tex` hook fails when a top-level `article/*.tex` line over 80
  characters can be split, and
  `python3 scripts/dev/wrap_tex.py FILE.tex` fixes it.

## Figures

- **Diagrams (TikZ).** Sources stay in the vignette inside
  `::: {.content-hidden}`; the SVG is pre-compiled locally with
  `Rscript scripts/dev/compile_vignette_tikz.R` (needs LuaLaTeX with
  tikz-bayesnet, `gs`, `pdftocairo`) and committed under
  `vignettes/figures/tikz/` (preamble:
  `vignettes/figures/tikz/preamble.tex`). CI never compiles TikZ. If CI
  ever gets a TeX distribution (e.g. a cached TinyTeX with
  tikz-bayesnet), the pandoc-ext/diagram filter with `TIKZ_BIN` pointing
  at `scripts/dev/tikz-lualatex.sh` could compile the blocks at render
  time instead.
- **Plots.** Faceted `ggplot2` figures use
  [`theme_decovart_facets()`](https://bastienchassagnol.github.io/DeCovarT/reference/theme_decovart_facets.md).
  Confidence intervals use
  [`ggdist::geom_pointinterval()`](https://mjskay.github.io/ggdist/reference/geom_pointinterval.html)
  on precomputed bounds (`x`, `xmin`, `xmax`, `.width`); when two levels
  exist, show the 50% and 95% intervals nested (the 50% bar thicker),
  not `geom_errorbar()`. The three-dimensional `rgl` log-likelihood book
  (`loglik_rgl.pdf`) is reported only for the bivariate two-gene
  scenario (figure 2: J = 2 cell types, and never for more than J = 3).
  Scenarios with more cell types keep the two-dimensional log-likelihood
  surfaces and do not draw `rgl`.
- **Captions.** A caption says how the plot was made (design, scenario
  settings, axes, encodings, estimator, interval), never what it shows;
  findings go to Results or Discussion (`scientific-writing` rule). The
  article figures take their captions from `article/figure_captions.tex`
  (bold title, one sentence per panel) and their detailed legends from
  `article/figure_legends.tex`; `decovart.tex` and
  `decovart-appendix.tex` `\input` the captions, so each caption has one
  source. The detailed legends are printed in the SI
  (`decovart-appendix.tex`, appendix `app:figure-legends`), not at the
  end of `decovart.pdf`; `figure_legends.tex` refers to the main figures
  through `\legfigref`, which the SI defines.
- **Figure and appendix scripts.** File names start with the paper
  number. Historical NEWS lines, verification-ledger identifiers and git
  history keep the old stems.

| Figure or appendix | Package script | Output directory | Article compositor | Published PDF |
|----|----|----|----|----|
| Figure 1 | — | — | `article/scripts/fig01_pipeline.*` | `article/figs/fig01_pipeline.pdf` |
| Figure 2 | `scripts/fig02_bivariate_single_cell.R`, `scripts/fig02_bivariate_single_cell_summary_numbers.R` | `output/fig02_bivariate_single_cell/` | `article/scripts/fig02_bivariate_single_cell.R` | `article/figs/fig02_bivariate_single_cell.pdf` |
| Figure 3 | `scripts/fig03_simbu_prepare.R`, `scripts/fig03_simbu_pseudobulk.R` (functions in `scripts/fig03_simbu_functions.R`), `scripts/fig03_simbu_summary_numbers.R`, `scripts/check_fig03_simulation.R` | `output/fig03_simbu_pseudobulk/` | `article/scripts/fig03_simbu_pseudobulk.{R,tex}`, style in `article/scripts/fig03_simbu_style.R` | `article/figs/fig03_simbu_pseudobulk.pdf` |
| Figure 4 | `DeCovarT_reproducibility/scripts/04_*` | `output/fig04_suppinger/` | `article/scripts/fig04_suppinger.{R,tex}` | `article/figs/fig04_suppinger.pdf` |
| Appendix B3 | `scripts/B3_bivariate_population.R` | `output/B3_bivariate_population/` | — | — |
| Appendix C | `scripts/C_advanced_simulation.R` | `output/C_advanced_simulation/` | `article/scripts/C_advanced_simulation.R`, `article/scripts/C_advanced_simulation_appendix.R` | `article/figs/C_advanced_simulation.pdf`, `article/figs/C_advanced_simulation_appendix.pdf` |
| Appendix D | `scripts/D_simbu_sensitivity.R`, `scripts/D_simbu_sensitivity_summary_numbers.R` | `output/D_simbu_sensitivity/` | `article/scripts/D_simbu_sensitivity.{R,tex}` | `article/figs/D_simbu_sensitivity.pdf` |
| Appendix E | `DeCovarT_reproducibility/scripts/04_*`, `scripts/05_07_stats_arms_full_composition.R` and `scripts/07_*` | `output/fig04_suppinger/` | `article/scripts/figS_gastruloid.R`, `article/scripts/figS_gastruloid_appendix.tex`, `article/scripts/E_gene_selection_table.R`, `article/scripts/E_arm_comparison_table.R` | `article/figs/figS_gastruloid_appendix.pdf`, `article/figs/figS_gastruloid_reference/` |

- **Reproducible figures (Figures 2 to 4 and the appendix figures).**
  Each figure is stored in three layers, so that it can be redrawn from
  Git alone.

  1.  The global results of the figure, one or two RDS files tracked
      with DVC (`dvc add`, `dvc push`; remote `mmg_cluster`):
      `output/fig02_bivariate_single_cell/`,
      `output/fig03_simbu_pseudobulk/fig03_benchmark.rds`,
      `output/fig04_suppinger/fig04_inputs.rds`,
      `output/C_advanced_simulation/`,
      `output/D_simbu_sensitivity/D_benchmark.rds`.
  2.  The minimal tables that the panels draw,
      `article/figs/<figure>/data/<table>.csv` (CSV only, no RDS), with
      the compositor (`article/scripts/<figure>.{R,tex}`) and the SVG of
      each panel, all in Git. The header of each compositor lists its
      tables.
  3.  The published PDF and SVG, in Git.

  A compositor runs in two steps, both by default: `step=data` reads
  layer 1 and writes the tables, `step=draw` reads the tables only. One
  command per figure, from the repository root:

  ``` bash
  Rscript --no-save --no-restore article/scripts/<figure>.R step=draw
  cd article/scripts && latexmk -lualatex -outdir=../figs <figure>.tex && latexmk -c -outdir=../figs <figure>.tex
  ```

  Figure 4 and `figS_gastruloid.R` also need a clone of
  `DeCovarT_reproducibility` beside this repository (plotting functions
  and colour dictionaries, in Git there) and its `renv` library
  (`R_LIBS`, in the header of the script). After a new simulation:
  `dvc pull`, then `step=data,draw`, then the TeX. Helpers are in
  `article/scripts/panel_data.R`; names, order and colours of the
  methods in `article/scripts/fig03_simbu_style.R`, shared by Figures 3
  and 4 and Appendices C and D: change them there only.

  DVC from a laptop: the committed remote is a path of the cluster.
  Write the SSH address in `.dvc/config.local` (ignored by Git):
  `dvc remote modify --local mmg_cluster url ssh://<host>/<path of the remote>`.

  Logs (`logs/`) are never tracked. A PDF over the GitHub limit is kept
  as `<name>_large.pdf` in DVC, and a compressed `<name>.pdf` goes to
  Git after a visual check (`scripts/dev/compress_pdf.sh FILE.pdf`
  writes both). Compositors that write coloured labels with `marquee`
  need that package, and Inkscape 1.4 for the PDF of a panel.

## Manuscript

- **Papers (`article/`).** Bioinformatics Original Paper, Gene
  expression category. `article/decovart.tex` is the submitted
  manuscript, single-cell model only (at most 8,500 words for now,
  excluding figure captions and back matter, structured abstract of at
  most 250 words for Motivation and Results, Oxford class).
  `article/decovart-appendix.tex` is its supplementary information
  (sections lettered A to I, cited with the `SI-` prefix). The main text
  describes one solver, L-BFGS-B in closure coordinates (the package
  default); the ILR parametrisation of the fit and Newton–Raphson are in
  SI A4 and A6. Venue structure is the `bioinformatics-article` skill;
  phrase-level cleanup is deslop.
- **Method names in `\texttt`.** In the article body, abstract and
  captions (not the title, running head or keywords), every
  deconvolution method or tool is set in `\texttt`: DeCovarT, DWLS,
  SCDC, DeMixSC, BayesPrism, RNA-Sieve, ReDeconv, MEAD, DECALS,
  CIBERSORT, CIBERSORTx, SQUID, DeconRNASeq, BLADE, BLEND, MuSiC,
  Bisque, CellRank, AutoGeneS, MixSim, Scaden, DICEPro, Kassandra,
  SimBu, scDesign2, lute, CAFT, MuSiC2, the batch-correction tools
  ComBat and scVI, CardamomOT, the imputation tools kNN-smoothing,
  scImpute and ALRA, and R functions such as `lsei`. Estimators (OLS,
  WLS, GLS, NNLS) stay roman.
- **Two citation streams, never mixed.** Literature:
  `inst/REFERENCES.bib` and `article/decovart_library.bib`, two
  identical files that are the source of truth. An entry comes from a
  Zotero export or from metadata verified on the DOI (Crossref), the
  publisher, arXiv or the library record of an ISBN; it need not be in
  Zotero, and a fresh Zotero export never replaces the files. Check that
  the author, year and title of the DOI are those of the cited work.
  `scripts/dev/check_bibliography.sh --clean` (user-level
  `~/.local/share/curate_bibliography/check_bibliography.py --root .`)
  checks both files. Software: `packages.bib` from
  `Rscript ~/.local/share/curate_bibliography/generate_packages_bib.R --root .`,
  plus the entries of cited packages that are not installed (`emmeans`,
  `graphicalMCP`). Never invent citekeys, DOIs or BibTeX. The
  bibliography check stays local and is skipped on GitHub Actions.

## Terminology

### Omnibus test

Say “omnibus test” for the per-gene test of the cell-type effect in gene
selection, not “ANOVA” or “Welch”. The reference law is a detail of that
test: the one applied is a permutation test with Welch’s heteroscedastic
statistic, chosen over the asymptotic chi-square likelihood-ratio test,
a one-way ANOVA and a quasi-likelihood F test; name one-way ANOVA only
where a figure illustrates that specific test.

### Lexicon (article, vignettes, slides, roxygen documentation)

One term per concept, used everywhere in new prose.
`article/glossary.tex` defines each term and groups its synonyms; it is
printed as the Lexicon appendix of `decovart-appendix.pdf` (label
`app:lexicon`).

| Use | Not | Meaning |
|----|----|----|
| cell type (noun); cell-type (modifier: cell-type proportions) | cell population, subpopulation | a discrete, stable category of cells; the annotated category being deconvolved |
| cell state | — | a transient or condition-dependent configuration of a cell |
| basin (SI and vignettes only, not the main paper) | hidden state | the set of expression states from which the regulatory dynamics return to the same stable regime. Related to cell state: a cell state is the observed configuration of a cell, a basin the dynamical regime that can hold it there; a transient state (a phase of the cell cycle) needs no basin, and one cell type can hold several basins |
| archetype | — | an extreme profile of a continuum; cells are mixtures of archetypes |
| sample | specimen | the biological unit (one bulk library, one donor, one gastruloid pool) |
| bulk profile | bulk transcriptome, bulk analysis | the measured expression vector of one bulk sample |
| single-cell reference | single cells, reference population | the annotated scRNA-seq dataset |
| cell-type signature | reference profile, purified profile, signature matrix (for the mean alone) | the mean and the within-type covariance of one cell type, estimated from the single-cell reference |
| cell-type proportions; composition (the vector) | ratios, fractions, abundances | `p_j`, on the simplex |
| within-type covariance; gene–gene covariance | precision matrix, network (in the main paper) | `Sigma_W,j` |
| within-type correlation matrix | sample correlation (“sample” is a bulk sample) | `R_j`, with `Sigma_W,j = Delta_j^(1/2) R_j Delta_j^(1/2)` and `Delta_j` the diagonal of the variances |
| shrinkage covariance estimator; shrinkage intensity `lambda`; shrinkage target (the diagonal of the variances) | regularised covariance, regularisation level, shrinkage level, “the level the bulk samples support” | the Schäfer–Strimmer estimator (target D), `Delta_j^(1/2) {(1 - lambda) R_j + lambda I} Delta_j^(1/2)`; “regularisation” stays for penalised estimators (graphical lasso, ridge) |
| bulk-likelihood selection of `lambda`; “a form of unsupervised domain adaptation”, said once where leakage is discussed | alignment, data leakage, validation | `lambda` maximises the profile log-likelihood summed over the bulk samples of one condition; true compositions are never used, but the deconvolved bulks also tune `lambda`, so it is not independent validation |
| scale factors: mean scale factor `c_i`, covariance scale factor `phi_i`; “nuisance parameters, profiled out”, said once | technical scales, nuisance scales, scales, scaling terms, size factors | `c_i = a_i n_i`, `phi_i = a_i^2 n_i`: cell number and capture ratio of bulk sample `i` relative to the reference |
| profile log-likelihood; “profiled out” (the scale factors) | profile, profiling (alone) | sense 1: the log-likelihood of the composition after the nuisance scale factors `c_i`, `phi_i` are replaced by their closed-form maximisers given `p` (Methods, Step 2); exact, no numerical maximisation |
| profile likelihood-ratio interval (test inversion, or acceptance-region method, applied to the profile likelihood-ratio statistic) | profile-likelihood interval, likelihood-ratio interval, profile interval, profile CI (alone) | sense 2: the set of values `p_j^0` that a level-alpha likelihood-ratio test of `p_j = p_j^0` does not reject, the statistic being the profile likelihood ratio, re-maximised numerically over the other proportions and the scale factors (Methods, Step 4); coverage follows from the duality between tests and confidence regions (each confidence region is the acceptance region of a test, inverted). Give the full name once per document; “profile likelihood-ratio interval” afterwards. Never write “the profile” without its noun |
| isometric log-ratio (ILR) transformation, `rho = V^T log p`; ILR coordinates (`rho`); inverse ILR transformation, `p = softmax(V rho)`. Siblings: additive log-ratio (ALR) and centred log-ratio (CLR) transformations, additive logistic transformation (inverse ALR), closure coordinates (`w`, with `p = w / 1^T w`, for L-BFGS-B). Full name once per document, “ILR transformation” afterwards ([Egozcue et al. 2003](https://doi.org/10.1023/A:1023818214614)) | ILR chart, chart (of the simplex, or of any parameter), ILR map or mapping, inverse chart, log-ratio map, Helmert chart, ILR parametrisation, softmax chart, closure chart | a bijection between the open simplex and `R^(J-1)`, an isometry for the Aitchison distance. The inverse transformation is what enforces the simplex constraint: every `rho` gives positive proportions that sum to one, so the optimiser runs unconstrained in `rho`; a zero proportion lies at infinity, hence the restricted fits on faces. Coordinates of other parameters, such as `(w, a)` or `(p, c, phi)`, are a “parametrisation”. Code identifiers (`.population_chart_covariance()`) and cross-reference labels (`app:charts`, `#sec-chart-choice`) keep their old names |
| alignment (of the reference with a bulk sample) | calibration, harmonisation | a map that puts the reference moments on the bulk scale: sample-wise through `c_i`, `phi_i` in DeCovarT, gene-wise in Bisque |
| congruence (of the Fisher information), paired with the tangent space `T = {t : 1^T t = 0}` of the simplex | similarity transform, projection | `I_T = B^T I B` with `B` an orthonormal basis of `T`: the information restricted to `T`, inverted there (it equals the Moore–Penrose inverse of `P I P`, `P = B B^T`, ledger V66f); a projection maps a vector onto `T`, a congruence changes the coordinates of a quadratic form. A contrast has Cramér–Rao variance `d^T B (B^T I B)^-1 B^T d`, the same for every basis (V65l), the constrained Cramér–Rao bound of Stoica and Ng (1998); the Mahalanobis/covariance-derivative split survives it (V66c). `I_rho = J^T I_p J` is one such congruence; traces and trace ratios are invariant only when `J` is orthogonal up to scale |
| arm (of the gastruloid bulk design) | condition, treatment group, protocol (for the bulk groups) | one of the two Chir-pulse protocols of the Suppinger bulk RNA-seq: three gastruloid pools per arm and per time (48, 72 and 96 h) |
| control (Chir pulse at 48 h); early pulse (Chir pulse at 24 h). Full form wherever space allows; “control” and “early pulse” alone only where space is short (figure labels, table headers), after the full form has been given once in that document; Chir = CHIR99021, the Wnt agonist of the protocol, said once | standard Wnt, early Wnt, standard arm, early arm, standard-Wnt replicates | the two arms (GEO labels `CTL` and `Early`); Suppinger et al. write “control gastruloids” pulsed at 48 h and “gastruloids pulsed at 24 h”. Data values (`arm == "standard"`) and file names keep their old spelling |
| Mahalanobis term `I^Mah = n (mu d)^T S_W(p)^-1 (mu d)` | mean information, mean part, means, `I^mean` | the squared Mahalanobis separation of a contrast `d`, in the metric of the bulk covariance; frozen-covariance GLS uses only this term; returned as `fisher_split()$mean` |
| covariance-derivative term `I^cov = 1/2 tr[{S_W^-1 S_W(d)}^2]`; `f_cov`, its share of the information | covariance information, covariance part | the information carried by the change of the bulk covariance with the composition, that is by the differences between the within-type covariances |
| Lyapunov equation; Lyapunov dynamics (SI only) | — | near a stable regime, the covariance of the linearised dynamics follows `dSigma/dt = Xi Sigma + Sigma Xi^T + Upsilon` (V73a), with `Xi` the regulation (off the diagonal) and minus the net decay (on it), and `Upsilon` the intensity of the intrinsic noise. The Lyapunov equation is its stationary form, `Xi Sigma + Sigma Xi^T + Upsilon = 0`; the solution is unique when the regime is stable (V73c). It goes from the dynamics to the covariance, never back: opposite networks can share one covariance (V73b). Not a Lyapunov function or exponent (stability of trajectories). SI F1 |
| intrinsic, transmitted and extrinsic noise | — | the three biological sources of variation between cells of one type: the bursts of the gene itself, the fluctuations passed on by its regulators, and the factors shared by all genes (RNA content, cell cycle) (Pedraza and van Oudenaarden 2005). Technical noise (capture, sequencing) comes after and is named apart |
| nat | — | the unit of a natural-log quantity, here a log-likelihood ([Nat (unit)](https://en.wikipedia.org/wiki/Nat_(unit)); 1 nat = 1/ln 2 ≈ 1.443 bits). A log-likelihood 3 nats below its maximum means a likelihood e^-3 ≈ 0.05 times the maximum; the 95% likelihood-ratio interval keeps the values within 1.92 nats of the maximum (half of the chi-square 1 df quantile 3.84). Fisher information is a curvature, in nats per squared unit of the parameter, and 1/sqrt(I) is the Cramér–Rao SD |
| RNA expression (RNA gene expression where the gene matters) | gene expression, when a measured RNA level is meant | the abundance of the RNA molecules of a gene in a cell or a sample; “gene expression” stays only in the journal category and in fixed terms such as “gene–gene covariance” |
| cell population (for a sorted or purified population only) | — | the cells of one type isolated together, for example by fluorescence-activated cell sorting (FACS), to build a first-generation reference profile; elsewhere the paper says “cell type” |
| Wilson score interval | Wald interval of a coverage | the score-test inversion for a binomial proportion: bounds `{c + z^2/(2R) ± z sqrt(c(1-c)/R + z^2/(4R^2))} / (1 + z^2/R)` for a share `c` of `R` Monte Carlo replicates (V66d); stays in \[0, 1\] and keeps its level near 0.95, where Wald under-covers and Clopper–Pearson over-covers (Agresti and Coull 1998); the Monte Carlo error band of every estimated coverage |
| Zyskind–Kruskal condition | — | OLS equals GLS for every `y` iff `S X = X Q` (columns of `X` spanned by eigenvectors of `S`); for one function `g`: `S X (X^T X)^-1 g` in `col X` (Kruskal 1968; McAleer 1992; V66a–b). Holds exactly in the simple simulation (Figure 2: the mean difference is an eigenvector of every bulk covariance; V66g), so `lsei` equals GLS there; fails at the anchor of the advanced simulation (SI Appendix C) (relative residual 0.43–0.59, OLS/GLS variance 1.45–1.66), so no such claim is made there |
| Stein’s paradox, maximum-likelihood summary and the bias–variance trade-off (one entry, label `stein`) | — | the MLE of a Gaussian mean is dominated in three or more dimensions (Efron and Morris 1973); maximum likelihood is the best summary of the data, not always the best estimating procedure (Efron 1982); MSE = bias² + variance, minimised at an interior shrinkage intensity (V66e), the trade-off machine learning tunes by regularisation; the bias of the composition is non-monotone in `lambda` (V65k) |
| invariance of the MLE; identification by the simplex constraint | — | `g(theta_hat)` is the MLE of `g(theta)` (Zehna 1966): any bijective coordinates (ILR, ALR, closure) give the same composition; monotonicity is not needed, since a reparametrisation changes coordinates, not likelihood values. Without `1^T p = 1`, `(c, phi, p) -> (c/k, phi/k, k p)` leaves the law unchanged and the information is singular along `(-c, -phi, p)` (V66h): the model is partially identified, and the constraint identifies the scale factors (Luo et al. 2016; Aitchison and Silvey 1958) |
| envelope theorem; Schur complement; efficient information | — | the profile score is the partial score at the fitted scale factors; the profile Hessian is the Schur complement `H_pp - H_peta H_etaeta^-1 H_etap`, whose expected counterpart is the efficient information; inverting it carries the uncertainty of `c_i`, `phi_i` into the intervals (SI Theorem `thm:envelope`; V65h, V52d). User-supplied scale factors (`mean_scale`, `variance_scale`) are treated as known, so the intervals are narrower |
| attenuation (errors-in-variables bias) | — | noise in the reference means pulls the composition towards the share of each cell type among the reference cells, `C_1/(C_1+C_2)` for two types (V67c); Murphy–Topel corrects the variance only |
| simulation-based correction (of the reference uncertainty) | reference bootstrap (another function), propagation alone | redraw the reference moments, refit, add the variance of the refits and subtract their mean shift ([`propagate_reference_single_cell()`](https://bastienchassagnol.github.io/DeCovarT/reference/propagate_reference_single_cell.md), SI A10; after Di Mari and Kuha 2026, the bias step is ours); needs no cell number `n` |
| full-information maximum likelihood (FIML); cut posterior | joint fit (alone) | FIML maximises over signatures and composition at once, needs `n` (V67d); in a cut posterior the bulk does not inform the signatures |
| restricted maximum likelihood (REML) | Firth | REML corrects `phi_hat` for the `J` fitted mean parameters (`G - J`); Firth’s penalty `1/2 log det I` moves the estimate |
| batch (of gastruloids) | gastruloid, for a replicate | the Suppinger replicate: three independent batches of 96 pooled gastruloids per arm and time (bulk); one unlabelled pool per time for the single-cell reference, two batches (two cell lines) at 48 h |
| exclusive marker | perfect marker | a gene detected in one cell type only among the scored types; Gate 2 (the presence gate) removes it (SI D2). A gene missing from one type only is not an exclusive marker, although the same gate removes it |
| involution | — | a symmetric matrix `Pi` with `Pi^2 = I`; in the simulator, a permutation that swaps the genes two by two. Its eigenvalues are 1 and -1 in equal numbers, so `I + delta Pi` and `I - delta Pi` have the same spectrum: two sister cell types built on them differ only by the sign of their gene–gene correlations (SI C.1) |
| orbit | orbit for a trajectory or a cycle | the set of genes that the two commuting involutions exchange, here four genes; variances that are constant on every orbit keep the spectrum of the sister cell types equal (SI C.1) |
| simulation (a framework: the simple simulation of the main text, the `SimBu` pseudo-bulk simulation of Figure 3, and the advanced simulation of SI Appendix C); scenario (one configuration of its design parameters) | scenario for a whole simulation; experiment, toy model, setting | simulation = generator plus factorial design; scenario = one cell of that design |

The paper says “cell type” for all three of cell type, cell state and
archetype, after defining them once in the Introduction.
