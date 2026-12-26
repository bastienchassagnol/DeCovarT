#!/usr/bin/env Rscript
# Supplementary table of the comparison of the two Chir-pulse arms (Appendix E4
# of article/decovart-appendix.tex): mean composition of each arm, change of
# each cell type with its 95% profile likelihood-ratio interval, and omnibus
# tests of two null hypotheses (equal mean ILR coordinates, equal mean
# composition), from the two-level logistic-normal model on all the cell types.
#
# Input: output/early_wnt_inference/full_composition/{omnibus,contrasts}_<time>_
# <seed>.csv of the DeCovarT_reproducibility repository
# (scripts/05_07_stats_arms_full_composition.R), gathered in
# article/figs/figS_gastruloid_appendix/data/arm_comparison_{omnibus,contrasts}.csv
# so that the table can be written again from this repository alone.
#
# From the DeCovarT repository root:
#   Rscript --no-save --no-restore article/scripts/E_arm_comparison_table.R

out_dir <- file.path("article", "figs", "figS_gastruloid_appendix")
source_dir <- file.path(
  "..",
  "DeCovarT_reproducibility",
  "output",
  "early_wnt_inference",
  "full_composition"
)
times <- c("48h", "72h", "96h")
gathered <- function(what) {
  copy <- file.path(out_dir, "data", paste0("arm_comparison_", what, ".csv"))
  files <- file.path(
    source_dir,
    paste0(what, "_", rep(times, each = 2L), "_", 1:2, ".csv")
  )
  if (all(file.exists(files))) {
    x <- do.call(rbind, lapply(files, utils::read.csv, fileEncoding = "UTF-8"))
    utils::write.csv(x, copy, row.names = FALSE, fileEncoding = "UTF-8")
  }
  utils::read.csv(copy, fileEncoding = "UTF-8")
}
omnibus <- gathered("omnibus")
changes <- gathered("contrasts")

# The two seeds change the quasi-random draws: they must give the same answer.
two <- merge(
  changes[changes$seed == 1L, ],
  changes[changes$seed == 2L, ],
  by = c("time", "cell_type")
)
gap <- abs(
  as.matrix(two[c("estimate.x", "lower.x", "upper.x")]) -
    as.matrix(two[c("estimate.y", "lower.y", "upper.y")])
)
stopifnot(max(gap[two$time != "48h", ], na.rm = TRUE) < 0.01)

omnibus <- omnibus[omnibus$seed == 1L, ]
changes <- changes[changes$seed == 1L, ]
# At 48 and 72 h the control batches are close to a pure cell type: the statistic
# of equal mean ILR coordinates is its limit for a very wide law of that arm
# (column `limit`; 6 log 3 at 48 h, check V72). No interval is drawn at 48 h.
percent <- function(x) {
  # A mean below 0.05% is printed as such, not as zero.
  ifelse(x < 5e-4, "\\(<\\)0.1", sprintf("%.1f", 100 * x))
}
signed <- function(x, format = "\\(%+.1f\\)") {
  points <- round(100 * x, 1L)
  ifelse(points == 0, "0.0", sprintf(format, points))
}
bound <- function(x) signed(x, "\\(%.1f\\)")
p_text <- function(p) {
  if (p >= 0.001) {
    return(sprintf("\\(P=%s\\)", signif(p, 1L)))
  }
  power <- floor(log10(p))
  sprintf("\\(P=%.0f\\times10^{%d}\\)", p / 10^power, power)
}
nulls <- c(
  ilr = "equal mean ILR coordinates",
  proportion = "equal mean composition"
)
rows <- unlist(lapply(times, function(tm) {
  x <- changes[changes$time == tm, ]
  x <- x[order(-x$control), ]
  tests <- vapply(
    names(nulls),
    function(null) {
      o <- omnibus[omnibus$time == tm & omnibus$null == null, ]
      sprintf(
        "    \\multicolumn{4}{@{}l}{%s%s: %s, %d df, %s}\\\\",
        if (null == "ilr") {
          paste0("\\textbf{", sub("h", "\\\\,h", tm), "} ")
        } else {
          "\\phantom{\\textbf{48\\,h} }"
        },
        nulls[[null]],
        sprintf("\\(\\chi^{2}=%.1f\\)", o$statistic),
        o$df,
        p_text(o$p_value)
      )
    },
    ""
  )
  c(
    if (tm != times[[1L]]) "    \\addlinespace",
    unname(tests),
    sprintf(
      "    %s & %s & %s & %s%s\\\\",
      sub("ï", "\\\\\"{\\\\i}", x$cell_type),
      percent(x$control),
      percent(x$early),
      signed(x$estimate),
      if (tm == "48h") {
        ""
      } else {
        sprintf(" (%s, %s)", bound(x$lower), bound(x$upper))
      }
    )
  )
}))
writeLines(
  c(
    "% Written by article/scripts/E_arm_comparison_table.R; do not edit.",
    paste0(
      "\\begin{tabular}{@{}l@{\\hspace{0.6em}}r@{\\hspace{0.6em}}r",
      "@{\\hspace{0.6em}}r@{}}"
    ),
    "    \\toprule",
    "    Cell type & Control & Early pulse & Change (95\\% interval)\\\\",
    "    \\midrule",
    rows,
    "    \\bottomrule",
    "\\end{tabular}"
  ),
  file.path(out_dir, "tab_arm_comparison.tex")
)
