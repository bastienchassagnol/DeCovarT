---
description: LaTeX research posters with tikzposter under LuaLaTeX — layout, content budget, figures, print checks
globs: "**/poster*.tex,**/posters/**"
alwaysApply: false
paths:
  - "**/poster*.tex"
  - "**/posters/**"
---
# LaTeX research posters

Adapted from the latex-posters guide of
[K-Dense-AI/scientific-agent-skills](https://github.com/K-Dense-AI/scientific-agent-skills).
Engine, fonts and figures follow `latex-scientific`; figure choices follow
`scientific-figures`.

## Class and engine

`tikzposter` under LuaLaTeX, with the `latex-scientific` journal pairing
(`\setsansfont{TeX Gyre Heros}`, STIX Two Math). Check the installation with
`kpsewhich tikzposter.cls`; install with `tlmgr install tikzposter qrcode`.

```latex
\documentclass[25pt, a0paper, portrait, margin=0mm, innermargin=15mm,
  blockverticalspace=15mm, colspace=15mm]{tikzposter}
\usetheme{Simple}
\usepackage{fontspec}
\usepackage{unicode-math}
\setmathfont{STIX Two Math}
\setsansfont{TeX Gyre Heros}
\renewcommand{\familydefault}{\sfdefault}
```

Confirm paper size and orientation in the venue's current instructions;
A0 portrait is a default, not a rule.

## Content budget

- One to three messages; the title states the main finding.
- 300 to 800 words and 3 to 5 figures, adjusted to the space.
- Two or three columns (`\begin{columns}\column{0.5}`); reading order top to
  bottom, left to right.
- Body text 24 to 36 pt at print size, titles larger; check by printing one
  A4 page at 25% scale (A0 to A4) and reading it at arm's length.
- Methods as a schematic (`scientific-figures`), results as figures with a
  one-line take-home message each, references short (numbered, small).
- A QR code (`qrcode`) to the preprint, code or data.

## Figures

- Vector PDF for plots and schematics: R figures as SVG then PDF
  (`data-visualisation`), TikZ through the SVG-first workflow.
- Composited raster→vector illustration panels: `scientific-figures` and
  per-project `scripts/unlimited-svg/` (trace or semantic redraw). Do not
  vectorise micrographs or other evidence photos without explicit reason and
  honest caption wording.
- Rasters (micrographs, photos): at least 300 PPI at placed size; check with
  `pdfimages -list`.
- `\includegraphics[width=0.85\linewidth]` as a start, not a maximum.

## Build and checks

```bash
lualatex -interaction=nonstopmode -halt-on-error poster.tex   # twice
pdfinfo poster.pdf          # one page, expected size in pts
pdffonts poster.pdf         # every font embedded
pdfimages -list poster.pdf  # raster resolution
pdftoppm -scale-to 2000 -singlefile -png poster.pdf preview
rg -n 'Overfull|Underfull|Warning|undefined' poster.log
```

- Look at the preview: a clean log does not rule out overlapping blocks.
- Confirm bleed, colour profile and file format with the printer.
- For digital sharing, add a text summary (title, findings, contact): a PDF
  poster is not tagged for screen readers.
