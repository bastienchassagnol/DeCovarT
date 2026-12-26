# Hand-over: simulations and refits of 23–24 December 2026

Everything is on `main` in both repositories, pushed: DeCovarT `b150ccb` (first part
through pull request 35), DeCovarT_reproducibility `313b282`, whose `renv.lock` pins
DeCovarT to `a22d1fb` (the later commit only edits `AGENTS.md`). The same version
is in the renv library and in the user library. This note is not tracked by Git
(`logs/` is ignored): copy it by hand to the other computer.

The only markers left are the funders (article) and the misspecified law with
`scDesign2` (supplement G2), which you chose not to run.

## 1. Needs you

1. **Funders and grant numbers** in `article/decovart.tex`.
2. **`R-CMD-check` fails on `main`**, only because ten help pages lag behind the
   code; the tests pass on Ubuntu and Windows. Commit the uncommitted `man/`,
   `R/02_00_likelihood_core.R`, `R/04_05_benchmark_intervals.R` and `inst/WORDLIST`:
   in a scratch copy they remove the ten mismatches.
3. **`cleanup`** deletes `.codegraph` from the temporary copy made by `R CMD build`.
   It is executable now, but not yet committed.
4. **Machine** (needs `sudo` or your choice):
   - `sudo apt install inkscape`: Inkscape is broken since the upgrade to Ubuntu
     26.04; I used a private copy. `~/.local/bin/inkscape` (1.1.2, built for
     22.04) hides the system one: remove it once the package is installed.
   - `tlmgr update --self && tlmgr install arydshln subfloat listingsutf8`. With
     TeX Live 2026, `arydshln` 1.76 breaks `tabularx`; my test builds used a stub.
   - `libharfbuzz-dev` and `default-jdk` are missing, so some packages of
     `renv.lock` could not be built: I copied them from the user library.
   - `marquee` is not in the user library.
5. **The `pre-commit` workflow fails on pull requests** (it does not run on `main`),
   for two reasons older than this work: nine files are not formatted by `air`, and
   the runner lacks the R package `precommit`, which four hooks call.

## 2. Corrections to earlier results

| What | Effect |
| --- | --- |
| The bulk and the signatures were on two scales in `lsei`, WLS and GLS | refitted everywhere |
| `BayesPrism` returns shares of the RNA, not proportions of cells | converted, refitted |
| `deconvolute_single_cell()` stopped after 100 iterations | limit raised to 1,000, with a warning; converged fits are identical to the last bit |
| `deconvolute_single_cell()` returned the error code 52 in about 1% of the fits, at the right maximum | a second run checks the maximum; estimates unchanged |
| The nested gene panels of the ablation came from an older omnibus test | all methods refitted on the final panels |
| MEAD had run on "pseudo-individuals" cut from one pool of cells | removed from the gastruloids and from Appendix C; its rows remain in the tables of the book |
| Stored `lsei` fits of the omission benchmark were out of date | refitted |
| One sentence of the supplement gave the wrong direction for CP10K | corrected |
| "Every method at or below 0.037" was false for `DICEPro` (0.138) | corrected |
| Text rendered twice or condensed in the figures (Inkscape 1.4.3, `marquee`) | fixed in Figures 3, 4 and S6 |
| The arm comparison of the abstract and of the Results integrated the likelihood on fixed Gauss-Hermite nodes, off by up to 21 nats at 72 h | new script with a checked integral, on all the cell types (section 3) |
| `04_07_stats_reference_ilr.R` read the wrong covariance family for one control batch at 48 h | fixed; Figure 4k and SI panel b redrawn |

## 3. Limits to keep in mind

- **Local maxima.** With every atlas class as reference, the likelihood has
  several maxima, up to 747 nats apart. The fits were restarted until none
  improved. Figures 2 and 3, B3 and C, the matched reference and the nested
  splits are not affected. On the held-out patients, equal proportions missed the
  best maximum in 1 of 1,200 fits, the default start in 12: a better default.
- **Arm comparison.** The evidence is weaker than in the former text, above all at
  48 and 72 h, where the control batches are one pure cell type or close to it:
  three batches then cannot give a smaller P-value than the ones below.

  | Time | Former text | Now |
  | --- | --- | --- |
  | 48 h | χ² 58.4 on 2 df, P = 2 × 10⁻¹³ | χ² 6.6, P = 0.04; no interval |
  | 72 h | χ² 25.6 on 2 df, P = 3 × 10⁻⁶; ectopic pluripotency +17.1 points [16.4, 18.0] | χ² 10.8, P = 0.004; +17.1 [11.7, 20.7] |
  | 96 h | χ² 45.0 on 4 df, P = 4 × 10⁻⁹; ectopic pluripotency +55.2 points [51.8, 58.5] | χ² 37.5, P = 1 × 10⁻⁷; +51.0 [47.8, 54.2] |

  A test of equal mean compositions, another null hypothesis, gives P = 0.7, 0.05
  and 1 × 10⁻⁸.
- **Under-coverage at 250 cells** (0.83): the Gaussian law ignores the fourth
  moments of the counts.
- **With unseen patients**, `DeCovarT` loses its lead on the eight broad types
  (0.047 against 0.020 for `RNA-Sieve`); an intensity learnt on calibration
  patients brings it back to 0.020. Every method needs wider intervals.
- **Boundary test**: slightly above its 5% level when two cell types are absent.
- **At 96 h**, `DeMixSC` with the genes above 1% of the deviance (0.035) beats
  `DeCovarT` (0.040). The estimates of `DeCovarT` rest there on the covariances more
  than on the means.
- **Variable genes**: `DeCovarT` fails at 48 h (0.76), at a true maximum of its
  likelihood.
- **Gastruloid bulk**: 31 to 34% of the variance of the gene-wise ratio between
  bulk and reference follows transcript length, which no method here corrects.
- **Book, chapter 4 only**: 39 fits of the older atlas references had stopped at the
  former limit of iterations and were not refitted.

## 4. Choices you may want to change

- Figure 3 uses the 500 best-ranked genes that pass the omnibus test, and the grid
  of intensities goes down to 0.01, the value selected in the 18 scenarios.
- The cell-size factor was tested, not the gene length.
- The abstract was cut to 249 words by merging two of your sentences.
- `MuSiC` is no longer named in the Introduction, unlike what the article rule asks.
- Figure 2 still has slightly condensed coloured labels. The fix is one line:
  `save_svg()` of `article/scripts/panel_data.R` in its `save_panel()`.
- 131 lines of other vignettes still hold older `TODO-cite` markers.
- The GitHub archive of the package weighs 212 MB.

## 5. Reproducibility

- DVC: new remote folder `dvc-remotes/DeCovarT` on `mmg_cluster`. Figures 2, 3, 4,
  B3, C and D have their global RDS there; the two colorectal cohorts too.
- The arm comparison of the text: `scripts/05_07_stats_arms_full_composition.R`
  (reproducibility), then `article/scripts/E_arm_comparison_table.R` (this
  repository).
- Git: for each panel, its table (`article/figs/<figure>/data/`), its SVG and its
  script. The 11 figures were rebuilt from the tracked files alone in a clean copy.
- The largest Appendix C book is compressed in Git; the original is
  `p_hat_monte_carlo_raincloud_large.pdf` (DVC).
- Some folders share files by hard links: `output/fig02`, `fig05` and `fig07` are the
  former names of the present folders.

## 6. Entries added to the two `.bib` files

The article or the supplement cites all 26. They are deliberately absent from Zotero:
never replace a `.bib` file by a fresh export without adding them back.

- `brooksGlmmTMBBalancesSpeed2017`: glmmTMB Balances Speed and Flexibility Among Packages for Zero-inflated Generalized Linear Mixed Modeling (https://doi.org/10.32614/rj-2017-066)
- `lomasredondoDeepLearningBased2025`: Deep learning based deconvolution methods: A systematic review (https://doi.org/10.1016/j.csbj.2025.05.038)
- `laiDECIPHERIntegratesDisentangled2026`: DECIPHER integrates disentangled representation learning and prototype-based cell-type deconvolution across molecular modalities (https://doi.org/10.64898/2026.09.24.753940)
- `khatriDISSECTDeepSemisupervised2024`: DISSECT: deep semi-supervised consistency regularization for accurate cell type fraction and gene expression estimation (https://doi.org/10.1186/s13059-024-03251-5)
- `xiongDeSideUnifiedDeep2024`: DeSide: A unified deep learning approach for cellular deconvolution of tumor microenvironment (https://doi.org/10.1073/pnas.2407096121)
- `guoIDCFInterpretableDeconvolution2026`: iDCF: Interpretable deconvolution of cell fractions via biologically-informed deep learning using scRNA-seq data (https://doi.org/10.1371/journal.pcbi.1014727)
- `chenDeepAutoencoderInterpretable2022`: Deep autoencoder for interpretable tissue-adaptive deconvolution and cell-type-specific gene analysis (https://doi.org/10.1038/s41467-022-34550-9)
- `wangDeepDomainAdversarial2023`: Deep domain adversarial neural network for the deconvolution of cell type mixtures in tissue proteome profiling (https://doi.org/10.1038/s42256-023-00737-y)
- `malikBenchmarkingReferencebasedCellular2027`: Benchmarking reference-based cellular deconvolution algorithms to predict cell proportions (https://doi.org/10.1016/j.compbiolchem.2026.109370)
- `maugeCardamomOTMechanisticOptimal2026`: CardamomOT: A mechanistic optimal transport-based framework for gene regulatory network inference, trajectory reconstruction and generative modeling (https://doi.org/10.1371/journal.pcbi.1014838)
- `tangModellingCaptureEfficiency2023`: Modelling capture efficiency of single-cell RNA-sequencing data improves inference of transcriptome-wide burst kinetics (https://doi.org/10.1093/bioinformatics/btad395)
- `sukysCellcycleDependenceBursty2025`: Cell-cycle dependence of bursty gene expression: insights from fitting mechanistic models to single-cell RNA-seq data (https://doi.org/10.1093/nar/gkaf295)
- `lamannoRNAVelocitySingle2018`: RNA velocity of single cells (https://doi.org/10.1038/s41586-018-0414-6)
- `wangCategorizationAnalysis162026`: Categorization and analysis of 16 computational methods for estimating cell potency from single-cell RNA-seq data (https://doi.org/10.1016/j.cels.2026.101762)
- `teschendorffStatisticalMechanicsMeets2021`: Statistical mechanics meets single-cell biology (https://doi.org/10.1038/s41576-021-00341-z)
- `trapnellDynamicsRegulatorsCell2014`: The dynamics and regulators of cell fate decisions are revealed by pseudotemporal ordering of single cells (https://doi.org/10.1038/nbt.2859)
- `saelensComparisonSinglecellTrajectory2019`: A comparison of single-cell trajectory inference methods (https://doi.org/10.1038/s41587-019-0071-9)
- `daviesCancerTumorsMetazoa2011`: Cancer tumors as Metazoa 1.0: tapping genes of ancient ancestors (https://doi.org/10.1088/1478-3975/8/1/015001)
- `sunScDesign2TransparentSimulator2021`: scDesign2: a transparent simulator that generates high-fidelity single-cell gene expression count data with gene correlations captured (https://doi.org/10.1186/s13059-021-02367-2)
- `leeLineagedependentGeneExpression2020`: Lineage-dependent gene expression programs influence the immune landscape of colorectal cancer (https://doi.org/10.1038/s41588-020-0636-z)
- `madenLuteEstimatingCell2025`: lute: estimating the cell composition of heterogeneous tissue with varying cell sizes using gene expression (https://doi.org/10.1186/s12864-025-11508-x)
- `luTacklingCriticalIssues2025`: Tackling Critical Issues in scRNA-seq Data Normalization and Bulk RNA-seq Data Cell Type Deconvolution (https://doi.org/10.20944/preprints202504.0142.v2)
- `leeSingleCellRNA2020`: Single cell 3' RNA sequencing of 23 Korean colorectal cancer patients (https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE132465)
- `etliogluSingleCellRNA2020`: Single cell 3' RNA sequencing of 6 Belgian colorectal cancer patients (https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE144735)
- `phipsonGeneLengthDetection2017`: Gene length and detection bias in single cell RNA sequencing protocols (https://doi.org/10.12688/f1000research.11290.1)
- `oshlackTranscriptLengthBias2009`: Transcript length bias in RNA-seq data confounds systems biology (https://doi.org/10.1186/1745-6150-4-14)

## 8. Instructions for the local session (merge)

You are an LLM session on another computer. Its copy started before this work and
holds its own uncommitted or unpushed edits. `origin/main` is the reference. The
changes below are listed against commit `df1e233`.

### Order of work

1. Save the local edits: `git diff HEAD > ../local-edits.patch`, and list the
   unpushed commits: `git log origin/main..HEAD`.
2. `git fetch`, then read `git diff HEAD...origin/main -- article AGENTS.md`.
3. Merge into `main`; create no branch. Pull request 35 was squashed: never merge or
   rebase an old local `simbu-simulation` branch.
4. On a conflict, keep the remote text and numbers, then add back only the local
   sentences that still hold. Never resolve a whole file with the local version.
5. `dvc pull`, and reinstall the package (3.0.0, same number as before, new code).
6. Run the checks at the end of this section.

### Names that moved

| Supplement, before | Now |
| --- | --- |
| A, B, C | unchanged |
| (none) | **D: Figure 3, pseudo-bulk simulation** (D1 to D3) |
| D: gastruloids (D1 to D4) | E (E1 to E4) |
| E: count models (E1 to E3) | F (F1 to F3) |
| F: extended material (F1, F2) | G (G1, G2) |
| G: figure legends; H: lexicon | H; I |

- "Appendix D" and "Appendix E" exist before and after, with **different contents**.
  A letter typed by hand is wrong without any LaTeX error: use `\ref{SI-app:...}`.
- Labels renamed: `app:fig3` is `app:advanced`, `app:fig3-books` is
  `app:advanced-books`. `app:fig4` and `app:three-intervals` keep their names.
- Vignettes: the numbers R1 to R3 were permuted, so go by the full name.

| Vignette, before | Now |
| --- | --- |
| `R3-bivariate-single-cell` | `R1-bivariate-single-cell` |
| `R1-bivariate-toy` | `R2-bivariate-population` |
| `R2-advanced-simulation` | `R3-advanced-simulation` |
| (none) | `R4-simbu-pseudobulk` |

### Markers already resolved: do not add them back

Only two remain: the funders (article) and `scDesign2` (supplement G2). For the three
points raised by the local session:

| Local point | Decision |
| --- | --- |
| `[CHECK]` on the integration error (old D4, now E4) | Resolved: drop the marker and the old text. The comparison was refitted on all the cell types, with an error below 0.05 nats at each reported fit (`scripts/05_07_stats_arms_full_composition.R`, reproducibility repository). |
| `MEAD` and the barycentre (C2, figure legend) | Drop both edits: `MEAD` is no longer in the results of Appendix C, and the remote text makes no such claim. |
| Condition number at λ = 0.5 | The remote supplement gives no value. If you keep the local sentence, move it to E and use the exact values below, not 775 or 1,312. |

Condition number of \((1-\lambda)R+\lambda I\) at 96 h, λ = 0.5: caudal mesoderm 698,
gut 739, ectopic pluripotency 759, pre-somitic mesoderm 778, somite differentiation
front 1,319.5. Range at λ = 0.1: 6,278 to 11,867. At λ = 1: 1.

### Numbers that must not return

| Quantity | Obsolete | Current |
| --- | --- | --- |
| Ectopic pluripotency, 96 h, points | +55.2 [51.8, 58.5] | +51.0 [47.8, 54.2] |
| Same, 72 h | +17.1 [16.4, 18.0] | +17.1 [11.7, 20.7] |
| Omnibus χ² at 48, 72, 96 h | 58.4, 25.6, 45.0 | 6.6, 10.8, 37.5 |
| P at 48, 72, 96 h | 2 × 10⁻¹³, 3 × 10⁻⁶, 4 × 10⁻⁹ | 0.04, 0.004, 1 × 10⁻⁷ |
| Closest competitor at 96 h | `MEAD` 0.049 | `DeMixSC` 0.065 |
| `RNA-Sieve`, 96 h | 0.128 | 0.119 |
| `BayesPrism`, 96 h | 0.161 | 0.158 |

Local fits of `lsei`, WLS, GLS, `BayesPrism` and `RNA-Sieve` made before this work
are obsolete (section 2). Do not redraw a figure from them.

### Decisions to respect

- `MEAD` and `MuSiC` need several donors: they appear in Figure 3 and Appendix D only,
  never on pseudo-individuals. `DECALS` has estimates but no intervals.
- TCGA is dropped. Figure 3 uses GSE132465, and GSE144735 as external cohort.
- "The interval of the gut contains zero", never "the gut does not change".
- The main text has 8,496 words (limit 8,500) and the abstract 249 (limit 250): an
  added sentence needs a cut.
- Never edit generated files by hand (`tab_*.tex`, panel CSV and SVG): run their
  script in `article/scripts/`.
- Keep the 26 `.bib` entries of section 6.

### Checks after the merge

```bash
grep -nE '\\todo|\[CHECK' article/decovart.tex article/decovart-appendix.tex  # 2 expected
grep -nE '55\.2|58\.4|0\.049|pseudo-individual|app:fig3' article/*.tex
# 2 expected, in C4: why MEAD was removed
grep -nE 'Appendix~?[ ]?[A-I][0-9]?' article/*.tex   # expected: supplement lines 139-153 and 3979, figure_legends.tex line 2
git grep -nE 'R1-bivariate-toy|R2-advanced-simulation|R3-bivariate-single' -- ':!NEWS.md'  # 0 expected
bash scripts/dev/check_bibliography.sh --clean
```

Then build both documents twice, because each reads the other's `.aux` file. No
reference may be undefined:

```bash
cd article
for k in 1 2; do latexmk -pdf -g decovart-appendix.tex; latexmk -pdf -g decovart.tex; done
```
