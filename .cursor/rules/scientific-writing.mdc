---
description: Scientific writing voice, structure, figures, integrity, and review
alwaysApply: true
---
# Scientific writing

Write as a careful methods reviewer would expect.

## Structure (adapt to venue)

- Abstract: problem → approach → principal result → interpretation; one
  paragraph unless the venue sets headings.
- Introduction: context → gap → aim → approach. Related work lives here: cite
  and connect studies, compare their limits, end on the gap. No separate
  related-work section unless the venue has one.
- Methods: population/data → design → procedure → tools → estimand/evaluation;
  detailed enough to repeat.
- Results: findings with uncertainty and display items; each analysis points
  to its Methods subsection.
- Discussion: interpret → prior work → limitations → implications and next
  tests.
- Conclusion: only where the venue has one; restate contribution; no new
  results.

| Venue | Abstract | Section order |
| --- | --- | --- |
| Nature Methods (Article, Brief Communication) | One paragraph, no references | Unheaded introduction, Results (subheadings), Discussion, Methods last; Data and Code availability; Reporting Summary; no Conclusion |
| Bioinformatics (Original Paper, Application Note) | Headed: Motivation, Results, Availability and implementation, Contact, Supplementary information | 1 Introduction, 2 Methods (or System and methods), 3 Results, 4 Discussion, optional Conclusion; Data availability; Application Notes state software availability |

Check **current** author instructions for word, display-item and reference
limits; do not copy limits from another project. Bioinformatics
([author guidelines](https://academic.oup.com/bioinformatics/pages/author-guidelines),
checked 2026-12): Original Paper up to 7 pages (about 5,000 words), Application
Note up to 4 pages (about 2,600 words); disclose AI use in Methods or
Acknowledgements. The Nature Methods row is unchecked (guidelines need a
sign-in); verify it at submission. Further reading: Whitesides,
[Writing a Paper](https://gmwgroup.harvard.edu/files/gmwgroup/files/895.pdf),
*Adv. Mater.* 2004. Map: `Config/.cursor/article-structure.svg`.

## Voice

- Concrete nouns and verbs; numbers, not *some, few, many, often, a lot*.
- One idea per sentence; most sentences under 30 words, length varied below.
- Active voice where clear.
- *this/these* takes a noun; no bare *it, this, they, their* pointing to an
  earlier sentence.
- One term per concept, identical in main text and supplement; agree spelling
  variants with co-authors (*dataset*/*data set*, hyphenated modifiers) and
  keep them.
- Cut adjectives that carry no measurable property; minimise acronyms.
- One English variant: the venue's, else British; never mixed.
- Link consecutive sentences with connectors that state their relation
  (however, therefore, in contrast, moreover, nonetheless, because, for
  example); a paragraph is an argument, not a list of independent sentences.
- Paraphrase sources in your own words and cite them, with the page (and the
  line when it helps) in a LaTeX comment or note next to the citation; never
  copy sentences from a source.

Avoid AI filler: `delve`, `leverage`, `robust framework`, `comprehensive suite`,
`seamless`, `cutting-edge`, empty `novel`. No stacked hedges. Define notation once.
No anthropomorphising models. No primacy (`first`, `only`) without evidence.
Label speculation.

## Figures

Each figure answers one question and is cited in the text; design and
captions follow `data-visualisation`.

Captions and legends say how each plot was made: the data or the
simulation design, the scenario settings (for example the within-type
correlation of each cell type and the composition), axes, encodings, the
estimator and the interval drawn. Findings and their interpretation ("the
error is lowest when ...", "X outperforms Y") belong in Results or
Discussion, not in the caption.

## Self-review

Prioritise few consequential issues: claims vs evidence, missing baselines, design–
model match, leakage, honest uncertainty, reproducibility, venue requirements.

Suggest canonical work or precise search strategies (see Integrity).

## Statistical reporting

SAMPL and domain guidance where applicable. Simulations: DGM, estimand, baselines,
versions, RNG, replications, Monte Carlo error, no hidden composites, reproducible
commands. Statistical software: rOpenSci stats guidance when relevant.

## Integrity

Never fabricate literature, citekeys, DOIs, quotations, data, p-values,
intervals, benchmarks or software behaviour. Distinguish published evidence,
this repo's results, assumptions and speculation. Surface weak baselines and
leakage rather than hiding them.

## LaTeX build products

After `pdflatex` or `latexmk` succeeds, keep the `.tex` source and the `.pdf`.
Delete the intermediates in that directory before finishing. The set is
`.aux`, `.bbl`, `.blg`, `.fdb_latexmk`, `.fls`, `.log`, `.out`, `.toc`,
`.lof`, `.lot`, `.synctex`, `.synctex.gz`, and a `*.synctex(busy)` lock.
`latexmk -c` removes most of that set and leaves the PDF. If a `.bbl`
remains, delete it too. Do not delete the PDF,
the `.bib` files, or figure sources. These extensions are already listed in
`.gitignore`; deleting them is still required so the working tree stays clear.

## Prose revision

For manuscripts (`.tex`, `.qmd`), responses to reviewers and package
documentation (vignettes, README, pkgdown articles), **invoke the `deslop`
skill** after substantive drafting or editing, rather than paraphrasing its
rules. Structure and venue limits stay here; phrase-level cleanup comes from
deslop. Leave maths, `\cite{}`, `\ref{}` and tables untouched unless asked.

Automated drafts of `.tex` articles come from the `paper-orchestra` skill
(Claude Code backend, project figures only); treat them as a first draft:
verify every citation and number, run the self-review above, then `deslop`.
