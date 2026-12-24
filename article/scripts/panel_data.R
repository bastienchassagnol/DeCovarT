# Helpers of the figure compositors.

# Minimal data of a panel, tracked by Git beside its SVG (AGENTS.md, Figures):
# for each table that a ggplot (or a patchwork of ggplots) or one of its layers
# maps, the columns named in the mappings and the facets, as <dir>/<name>.csv,
# then <name>_2.csv, ... Figure 3 and the figure of Appendix D draw from their
# own tables and do not need it.
write_panel_data <- function(plot, name, dir) {
  # Names of an expression, with the strings of .data[["column"]].
  columns <- function(e) {
    if (is.call(e)) unlist(lapply(as.list(e), columns)) else as.character(e)
  }
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  tables <- lapply(c(plot$patches$plots, list(plot)), function(p) {
    quos <- c(
      p$mapping,
      unlist(lapply(p$layers, `[[`, "mapping"), recursive = FALSE),
      unlist(p$facet$params[c("facets", "rows", "cols")], recursive = FALSE)
    )
    used <- unlist(lapply(quos, function(q) columns(rlang::quo_squash(q))))
    mapped <- c(list(p$data), lapply(p$layers, `[[`, "data"))
    mapped <- Filter(function(d) is.data.frame(d) && nrow(d) > 0L, mapped)
    lapply(mapped, function(d) as.data.frame(d)[intersect(names(d), used)])
  })
  tables <- unique(Filter(ncol, unlist(tables, recursive = FALSE)))
  for (i in seq_along(tables)) {
    utils::write.csv(
      tables[[i]],
      file.path(dir, paste0(name, if (i > 1L) paste0("_", i), ".csv")),
      row.names = FALSE,
      fileEncoding = "UTF-8"
    )
  }
  invisible(tables)
}

# SVG of a panel. marquee writes glyph outlines, which FreeType fits to whole
# points: at 6 pt the letters come out too tall and unevenly spaced. The panel is
# therefore drawn 20 times larger, then shown at its size.
save_svg <- function(svg, plot, width_mm, height_mm, scale = 20) {
  ggplot2::ggsave(
    svg,
    plot,
    device = \(...) svglite::svglite(..., scaling = scale),
    width = scale * width_mm,
    height = scale * height_mm,
    units = "mm",
    bg = "transparent",
    limitsize = FALSE
  )
  lines <- readLines(svg, encoding = "UTF-8")
  root <- grep("<svg ", lines, fixed = TRUE)[[1L]]
  lines[[root]] <- sub(
    "width='[^']*' height='[^']*'",
    sprintf("width='%.3fmm' height='%.3fmm'", width_mm, height_mm),
    lines[[root]]
  )
  writeLines(lines, svg, useBytes = TRUE)
}
