#!/usr/bin/env Rscript
# Supplementary table of the gene-selection ablation (Appendix E2 of
# article/decovart-appendix.tex): error of each method on the gastruloids with
# its own genes, the omnibus panel, the most variable genes, and two nested
# parts of the omnibus panel.
#
# Input: output/deconvolution/gene_selection/gene_selection_errors.csv of the
# DeCovarT_reproducibility repository (scripts/04_09_stats_gene_selection.R),
# copied to article/figs/figS_gastruloid_appendix/data so that the table can be
# written again from this repository alone.
#
# From the DeCovarT repository root:
#   Rscript --no-save --no-restore article/scripts/E_gene_selection_table.R

out_dir <- file.path("article", "figs", "figS_gastruloid_appendix")
copy <- file.path(out_dir, "data", "gene_selection_errors.csv")
source_file <- file.path(
  "..",
  "DeCovarT_reproducibility",
  "output",
  "deconvolution",
  "gene_selection",
  "gene_selection_errors.csv"
)
dir.create(dirname(copy), recursive = TRUE, showWarnings = FALSE)
if (file.exists(source_file)) {
  file.copy(source_file, copy, overwrite = TRUE)
}
errors <- utils::read.csv(copy, fileEncoding = "UTF-8")

# Name in the stored tables -> name in the article. DECALS and lsei share one
# estimator; the largest difference between their errors is checked below.
labels <- c(
  `DeCovarT shrinkage` = "\\texttt{DeCovarT}",
  `GLS (feasible)` = "GLS",
  `WLS (feasible)` = "WLS",
  `DeMixSC wNNLS` = "\\texttt{DeMixSC}",
  ReDeconv = "\\texttt{ReDeconv}",
  DWLS = "\\texttt{DWLS}",
  `RNA-Sieve` = "\\texttt{RNA-Sieve}",
  BayesPrism = "\\texttt{BayesPrism}",
  RLM = "Robust regression",
  CIBERSORT = "\\texttt{CIBERSORT}",
  `DICEPro (K + 1)` = "\\texttt{DICEPro}",
  SCDC = "\\texttt{SCDC}",
  NNLS = "NNLS",
  LSEI = "\\texttt{lsei}, \\texttt{DECALS}"
)
designs <- c("own", "welch", "hvg", "r2_01", "r2_05")
at <- function(method, design, time, column = "rmse") {
  x <- errors[[column]][
    errors$method == method & errors$design == design & errors$time == time
  ]
  if (length(x) == 1L) x else NA_real_
}
gap <- vapply(
  designs[-1L],
  function(d) abs(at("LSEI", d, "all") - at("DECALS", d, "all")),
  0
)
shared <- errors[errors$design != "own" & errors$time != "all", ]
panels <- tapply(
  shared$genes,
  paste(shared$design, shared$time),
  function(n) length(unique(n))
)
stopifnot(
  all(names(labels) %in% errors$method),
  max(gap, na.rm = TRUE) < 0.005,
  # One version of each panel for all the methods.
  panels == 1L
)

# One row per method; bold, the design of lowest error for that method.
cell <- function(x) {
  out <- ifelse(is.na(x), "--", sub("^0", "", sprintf("%.3f", x)))
  best <- which.min(x)
  out[best] <- sprintf("\\textbf{%s}", out[best])
  out
}
block <- function(time) {
  x <- outer(
    names(labels),
    designs,
    Vectorize(function(m, d) at(m, d, time))
  )
  t(apply(x, 1L, cell))
}
own_genes <- vapply(
  names(labels),
  function(m) {
    n <- vapply(
      c("48h", "72h", "96h"),
      function(tm) at(m, "own", tm, "genes"),
      0
    )
    if (anyNA(n)) {
      "--"
    } else {
      paste(format(n, big.mark = ",", trim = TRUE), collapse = " / ")
    }
  },
  ""
)
all_times <- block("all")
last <- block("96h")
rows <- vapply(
  order(vapply(names(labels), at, 0, design = "welch", time = "all")),
  function(i) {
    paste0(
      "    ",
      paste(
        c(labels[[i]], own_genes[[i]], all_times[i, ], last[i, ]),
        collapse = " & "
      ),
      "\\\\"
    )
  },
  ""
)
head_row <- "Own & Omnibus & Variable & \\(\\ge.01\\) & \\(\\ge.05\\)"
writeLines(
  c(
    "% Written by article/scripts/E_gene_selection_table.R; do not edit.",
    "\\begin{tabular}{@{}lr*{10}{r}@{}}",
    "    \\toprule",
    paste0(
      "    & Genes of the own selection & \\multicolumn{5}{c}{Mean of the ",
      "three times} & \\multicolumn{5}{c}{96\\,h}\\\\"
    ),
    "    \\cmidrule(lr){3-7}\\cmidrule(l){8-12}",
    sprintf("    Method & 48 / 72 / 96\\,h & %s & %s\\\\", head_row, head_row),
    "    \\midrule",
    rows,
    "    \\bottomrule",
    "\\end{tabular}"
  ),
  file.path(out_dir, "tab_gene_selection.tex")
)
