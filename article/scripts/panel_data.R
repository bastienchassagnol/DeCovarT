# Helpers of the figure compositors (AGENTS.md, Figures).
#
# Every compositor runs in two steps, both by default (step=data,draw):
#   data  reads the global results of the figure (RDS, DVC) and writes the
#         tables of its panels, article/figs/<figure>/data/<table>.csv (Git)
#   draw  reads these tables only
# The caller defines `data_dir`, the folder of the tables.

arg_value <- function(name, default) {
  hit <- grep(paste0("^", name, "="), commandArgs(TRUE), value = TRUE)
  if (length(hit)) {
    strsplit(sub("^[^=]*=", "", hit[[1L]]), ",")[[1L]]
  } else {
    default
  }
}

# `digits` rounds the numeric columns of a long table, to keep it small.
write_table <- function(x, name, digits = NULL) {
  x <- as.data.frame(x)
  if (!is.null(digits)) {
    real <- vapply(x, is.double, NA)
    x[real] <- lapply(x[real], signif, digits = digits)
  }
  dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(
    x,
    file.path(data_dir, paste0(name, ".csv")),
    row.names = FALSE,
    fileEncoding = "UTF-8"
  )
}
read_table <- function(name) {
  utils::read.csv(
    file.path(data_dir, paste0(name, ".csv")),
    check.names = FALSE,
    fileEncoding = "UTF-8"
  )
}

# SVG of a panel. marquee writes glyph outlines, which FreeType fits to whole
# points: at 6 pt the letters come out too tall and unevenly spaced. The panel is
# therefore drawn 20 times larger, then shown at its size.
save_svg <- function(svg, plot, width_mm, height_mm, scale = 20) {
  ggplot2::ggsave(
    svg,
    plot,
    # The plotmath symbols otherwise follow the default font of the system.
    device = \(...) {
      svglite::svglite(
        ...,
        scaling = scale,
        system_fonts = list(symbol = "DejaVu Sans")
      )
    },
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

# SVG and PDF of a panel in `dir`. A second attempt: Inkscape sometimes exits
# early on a busy machine.
save_svg_pdf <- function(plot, name, width_mm, height_mm, dir) {
  svg <- file.path(dir, paste0("panel_", name, ".svg"))
  pdf <- sub("\\.svg$", ".pdf", svg)
  save_svg(svg, plot, width_mm, height_mm)
  inkscape <- Sys.which("inkscape")
  if (!nzchar(inkscape)) {
    stop("Inkscape is needed to turn ", svg, " into PDF.")
  }
  unlink(pdf)
  for (attempt in 1:2) {
    status <- system2(
      inkscape,
      c(
        shQuote(svg),
        "--export-type=pdf",
        paste0("--export-filename=", shQuote(pdf))
      ),
      stdout = FALSE,
      stderr = FALSE
    )
    if (status == 0L && file.exists(pdf)) {
      return(invisible(pdf))
    }
  }
  stop("Inkscape failed on ", svg)
}
