---
description: Sources, schematics, infographics and design principles for every scientific figure
alwaysApply: true
---
# Scientific figures

Each figure answers one question and is cited in the text
(`scientific-writing`). Data plots: `data-visualisation` rule and skill.
Probabilistic DAGs and plates: `graphical-models`. TikZ build steps:
`latex-scientific`.

## Where a figure comes from

Try these in order. Stop at the first one that works.

1. **Reuse a licensed image.** Search for a figure of the exact concept. Use
   only public domain or Creative Commons (CC BY or CC BY-SA). Prefer
   Wikimedia Commons, or an open-access paper that states the licence on the
   article. Skip paywalled journal figures and any image with no stated
   licence. For each candidate, give the page URL, the direct image URL, the
   licence, the author and a one-line attribution. Do not download anything
   until the user picks one.
2. **Trace raster to SVG (optional).** When a compositing panel is a raster
   (icon, diagram scan, illustration) and code redraw is impractical: flat
   logos → per-project **VTracer** (`scripts/unlimited-svg/bootstrap-trace.sh`)
   or Inkscape Trace Bitmap; harder layouts → semantic path from
   `code-knowledge/templates/unlimited-svg` (local GPU Unlimited-SVG → Claude
   multimodal prompt → HF Space, non-confidential only). Keep the source
   image, `method.txt`, and reviewed SVG under `assets/figures/<stem>/`.
   Never for data plots or measurement evidence.
3. **Draw it in code**, following the repository's figure scripts and seeds:
   - data plots: R (`ggplot2`) or OJS/D3 in Quarto (`data-visualisation`;
     SVG first, the PDF for LaTeX is made from the SVG);
   - schematics, pipelines, outlines: see the next section.
4. **Generate it, last resort, illustration only.** When neither works, the
   session's image generator may draw a decorative or conceptual
   illustration. Label it as generated in the caption and the alt text. Never
   generate data figures, micrographs, gels, structures, maps or anything
   presented as evidence, and never inside `paper-orchestra` runs.

## Schematics and pipelines

| Content | Tool |
| --- | --- |
| Pipeline or plate for a journal figure (LaTeX, or Quarto `{.tikz}`) | TikZ with the journal pairing in `latex-scientific` (TeX Gyre Heros + STIX Two Math); plates use the `graphical-models` preamble |
| Computational schema that exists only as a Quarto `{.tikz}` block | TikZ with the diagrams pairing in `latex-scientific` (TeX Gyre Heros + Fira Math) |
| Workflow, decision path or architecture without maths (Quarto, Markdown) | Mermaid (`quarto-presentations` rule) |
| Generative model, plates | `graphical-models` (`bayesnet`) |
| Curved outlines, traced shapes | `curve2e` (`latex-scientific`) |

- Write a brief before drawing: the components, what each arrow means, and
  the reading direction. One schematic per question.
- Arrows have one meaning per figure (data flow, dependency, or time); say
  which in the caption.
- Labels use the manuscript's notation and terms; define symbols once.
- Keep the source (`.tex`, Mermaid block) under git; the source is the
  figure.

## Infographics (posters, talks, summaries)

- Start from a sourced content brief: every number with its unit,
  denominator and source.
- Compose from real elements: ggplot2 panels, TikZ blocks, tables. No
  generated pictures of data.
- Check every value against its source after layout.
- Provide a text alternative (alt text or a data table) with the same facts.

## Design principles

- State the data, unit, replicate unit and estimator before choosing the
  encoding; show uncertainty with the interval that matches the estimand.
- Honest encodings: bars start at zero, area is not used for length, axes
  are not broken without a mark.
- No colour-only cues: add shape, label or position; check for colour-vision
  deficiency.
- Missing is distinct from zero.
- Inspect at final size (column width, slide, poster) before calling a
  figure done; fonts follow `latex-scientific` (TeX Gyre Heros + STIX Two Math;
  Fira Math only on a Quarto computational TikZ schema).
- Record every transform, exclusion and smoothing choice in the figure
  script or caption.
