# Figure 7d of vignettes/R2-matched-core.qmd: absolute against relative
# Fisher information per cell type (a mosaic), from the design alone.
# Usage: Rscript scripts/fig07_information_mosaic.R [output/fig07]
#
# For type j the direction is d_j = e_j - 1/J (type j against the others).
# Bar width: the information along d_j, as a share of the panel total
# (absolute scale: the panel label gives the total trace). Bar height: the
# split of that information into its mean and covariance parts.
suppressMessages({
  library(DeCovarT)
  library(ggplot2)
})
args <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args)) args[[1]] else file.path("output", "fig07")
b <- readRDS(file.path(out_dir, "fig07_benchmark.rds"))
cfg <- b$config

per_type <- do.call(rbind, lapply(seq_len(nrow(cfg)), function(i) {
  th <- b$theta_true[[cfg$ID[[i]]]]
  single <- cfg$arm[[i]] == "single_cell"
  J <- length(th$p)
  do.call(rbind, lapply(seq_len(J), function(j) {
    d <- -rep(1 / J, J)
    d[[j]] <- d[[j]] + 1
    info <- fisher_split(
      as.numeric(th$p), th$mu, th$sigma,
      law = if (single) "single_cell" else "population",
      n_cells = if (single) th$n_cells else 1,
      direction = d
    )$direction_information
    data.frame(
      ID = cfg$ID[[i]], type = colnames(th$mu)[[j]],
      mean = info[["mean"]], cov = info[["cov"]]
    )
  }))
}))
per_type <- merge(per_type, cfg[c("ID", "cov_family", "arm", "n_cells", "proportions",
                                  "realisation", "f_target", "information_trace")])
per_type$column <- ifelse(
  per_type$arm == "population", "population",
  sprintf("single cell, n = %s", prettyNum(per_type$n_cells, big.mark = ","))
)
per_type$column <- factor(per_type$column, levels = c(
  sprintf("single cell, n = %s", prettyNum(c(100, 1000, 10000), big.mark = ",")),
  "population"
))
per_type$proportions <- factor(per_type$proportions,
  levels = c("balanced", "moderately unbalanced", "highly unbalanced"))

draw <- function(target, family = "EEV") {
  d <- per_type[per_type$realisation == 1L & per_type$cov_family == family &
    abs(per_type$f_target - target) < 1e-12, ]
  d$total <- d$mean + d$cov
  d <- d[order(d$column, d$proportions, d$type), ]
  key <- interaction(d$column, d$proportions, drop = TRUE)
  d$width <- ave(d$total, key, FUN = function(v) v / sum(v))
  d$xmax <- ave(d$width, key, FUN = cumsum)
  d$xmin <- d$xmax - d$width
  rects <- rbind(
    transform(d, part = "mean", ymin = 0, ymax = mean / total),
    transform(d, part = "covariance", ymin = mean / total, ymax = 1)
  )
  labels <- unique(d[c("column", "proportions", "information_trace")])
  ggplot(rects) +
    geom_rect(aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = part),
              colour = "white", linewidth = 0.6) +
    geom_text(data = d, aes(x = (xmin + xmax) / 2, y = 0.06,
                            label = sub("celltype_", "type ", type)),
              colour = "white", size = 3) +
    geom_text(data = labels,
              aes(x = 0.5, y = 1.06, label = paste("tr I =", prettyNum(signif(information_trace, 3), big.mark = ","))),
              size = 3, colour = "grey20") +
    facet_grid(rows = vars(proportions), cols = vars(column)) +
    scale_fill_manual(values = c(mean = "#1D4E89", covariance = "#D55E00"),
                      name = "Information from") +
    scale_x_continuous(labels = scales::label_percent(), breaks = c(0.25, 0.5, 0.75), expand = c(0, 0)) +
    scale_y_continuous(labels = scales::label_percent(), limits = c(0, 1.1),
                       breaks = seq(0, 1, 0.25), expand = c(0, 0)) +
    labs(x = "Share of the panel's information carried by each type (bar width)",
         y = "Split of a type's information",
         title = sprintf("%s: covariance information per cell type falls with n (target f* = %s)",
                         family, target)) +
    theme_decovart_facets() +
    theme(legend.position = "top")
}
targets <- sort(unique(cfg$f_target))
for (family in unique(cfg$cov_family)) {
  suffix <- if (identical(family, "EEV")) "" else paste0("_", tolower(family))
  for (target in targets) {
    ggsave(file.path(out_dir, sprintf("fig07d_information_mosaic%s_f%03d.svg", suffix,
                                      round(1000 * target))),
           draw(target, family), device = svglite::svglite, width = 11, height = 7.5)
  }
  main <- file.path(out_dir, sprintf("fig07d_information_mosaic%s.svg", suffix))
  ggsave(main, draw(max(targets), family), device = svglite::svglite, width = 11, height = 7.5)
  if (!grepl("smoke", out_dir)) {
    file.copy(main, file.path("vignettes", "figures", "fig07"), overwrite = TRUE)
  }
}
cat("Mosaic written to", out_dir, "\n")
