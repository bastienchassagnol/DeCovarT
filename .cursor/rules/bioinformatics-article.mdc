---
description: Bioinformatics Original Paper venue and manuscript-folder conventions for article/ (decovart.tex, the SI, captions, LaTeX builds). Section order and abstract headings; deslop does the phrase-level pass.
globs: article/**
alwaysApply: false
paths:
  - "article/**"
---

# Bioinformatics Original Paper

`article/decovart.tex` is the manuscript submitted to Bioinformatics as an Original Paper in the Gene expression category (guidelines checked 12 December 2026). At most 8,500 words for now, excluding figure captions and back matter (the venue's guide is about 5,000 words and 7 pages). Order: Introduction, Methods (Notation first, Simulation design and Performance metrics last), Results, Discussion, then Code availability, Data availability, Author contributions, Funding, Conflicts of interest, Use of artificial intelligence and Acknowledgements. Abstract of at most 250 words for Motivation and Results, no citations, under Motivation, Results, Availability and Implementation, Contact, and Supplementary information. Keep DeCovarT in the title; the journal asks for the method name there. Keep the words tool, package, application and software out of the title.

The claim is a generative likelihood for the bulk profile and confidence intervals for the cell-type proportions. Methods named in the Introduction: the comparators of `DeCovarT_reproducibility/scripts/04_01_stats_deconvolution.R` (DWLS, SCDC, DeMixSC, BayesPrism, RNA-Sieve, ReDeconv, MEAD, DECALS, robust regression, NNLS), plus CIBERSORT, DeconRNASeq, BLADE, Scaden (as an example of deep-learning, non-constrained regression) and DICEPro (a reference that lacks a cell type); CIBERSORTx, SQUID and DeMixSC also appear in Methods as corrections of the gap between single-cell and bulk platforms. MuSiC is not named in the Introduction; it appears in Methods (Simulation design), in Figure 3 and in the Discussion; RCTD (spatial deconvolution) is not named; Bisque in System and methods and the Discussion only; Kassandra (a benchmark with matched flow cytometry) in the Discussion only; CAFT in a footnote of the Methods on zero proportions; SimBu as the pseudo-bulk simulator. No other method is named. No ADEMP mention in the article. Every method or tool name is in `\texttt` in the abstract and body (list in `AGENTS.md`); estimators stay roman. Outside the Introduction, each paragraph opens with a bold run-in summary of two to five words (`\textbf{...}`), as in MuSiC (Nat Commun 2019). Source lines stay within 80 characters.

Lexicon: cell type (cell-type as a modifier), sample (never specimen), bulk profile, single-cell reference, cell-type signature (mean and within-type covariance of one cell type), cell-type proportions (composition for the vector), within-type covariance, simulation (a framework) and scenario (one design configuration). Full table in `AGENTS.md`; the supplement glossary defines each term.

Model in `decovart.tex`: the single-cell model of vignettes 02-1 and 02-2 only. The bulk covariance is linear in the proportions, \(\phi_i\sum_j p_j\Sigma_{W,j}\), with both scales profiled out. Each within-type covariance is shrunk towards its diagonal (Schäfer--Strimmer target D), with the level chosen by the bulk profile likelihood. Do not mention the population-level quadratic model, the graphical lasso or the factor model there; the factor model is appendix material. One solver in the main text, L-BFGS-B in closure coordinates; the ILR parametrisation of the fit and Newton–Raphson are in Appendix A.

Original Papers must use real biological data; simulations complement it and cannot stand alone. The gastruloid bulk analysis (Figure 4) stays a result. Add a second real dataset with known composition (a mixture or matched flow cytometry) when one is available. Every comparison names the reference, the bulk data and the metric.

Software: the source is free at a stable URL at submission, and the submitted version and test data are archived (Zenodo, Software Heritage, or CRAN/Bioconductor) with a DOI. Give the URL, the licence and the archive DOI under Availability and Implementation. Document installation, every optional parameter and a test dataset in the vignettes. The Implementation section names the script in `article/scripts/` that reproduces each figure.

Data: the Data availability section gives each public dataset with its accession and the paper that produced it, and cites a `@misc` reference whose `howpublished` begins with `[dataset]` (repository, accession, URL; `oup-plain` prints neither `url` nor `doi`). Add those entries to both `article/decovart_library.bib` and `inst/REFERENCES.bib`; they need not be in Zotero (`AGENTS.md`).

Declarations: Author contributions use CRediT roles. Disclose LLM use in a section "Use of artificial intelligence" and in the cover letter; drafting text, figures or references from a prompt is not allowed. The submitting author gives an ORCID at submission.

Supplementary: one file holding all supplementary text, figures and tables, each cited from the main text. It cannot change after acceptance. Figure captions: a bold title and one sentence per panel saying how the plot was made, never what it shows, from `article/figure_captions.tex`; the detailed legends are in `article/figure_legends.tex`, printed as an appendix of the supplement (`decovart-appendix.tex`, before the Lexicon appendix built from `article/glossary.tex`). The paper and the supplement `\input` the same captions, so each caption has one source.

Submission build: the first submission may be the PDF from the LaTeX source, double-spaced, with line numbers and a 12 pt font; the revision must use the OUP template. Figures at 350 dpi (1200 dpi for line art), labels legible on screen. The cover letter lists related preprints, theses and papers by the authors and says how this manuscript differs.

`article/decovart-appendix.tex` is the supplementary information (Appendix A covers Figure 1 and the model, B Figure 2, C the advanced simulation, D Figure 3, E Figure 4, F the count models and covariance dynamics, G extended material, H the detailed figure legends and I the Lexicon), cited with the `SI-` prefix through `xr-hyper`. Do not edit `macros.tex`, the two `.bib` files, `figs/` or `scripts/` unless asked. Do not state the potency score as a result: it has not been computed.

After new prose, invoke the `deslop` skill. Deslop does not set the section order or the abstract headings.

## LaTeX build products

After `pdflatex` or `latexmk` succeeds, keep the `.tex` source and the `.pdf`.
Delete the intermediates in that directory before finishing. The set is
`.aux`, `.bbl`, `.blg`, `.fdb_latexmk`, `.fls`, `.log`, `.out`, `.toc`,
`.lof`, `.lot`, `.synctex`, `.synctex.gz`, and a `*.synctex(busy)` lock.
`latexmk -c` removes most of that set and leaves the PDF. If a `.bbl`
remains, delete it too. Do not delete the PDF,
the `.bib` files, or figure sources. These extensions are already listed in
`.gitignore`; deleting them is still required so the working tree stays clear.
