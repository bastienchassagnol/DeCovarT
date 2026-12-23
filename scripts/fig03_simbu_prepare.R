###############################################################################
###   FIGURE 3 - PSEUDO-BULK SIMULATION: REFERENCE CELLS AND GENE PANELS    ###
###############################################################################
#
# Run from the repository root:
#   OPENBLAS_CORETYPE=Haswell OPENBLAS_NUM_THREADS=1 \
#     Rscript scripts/fig03_simbu_prepare.R [cores=32]
#
# Input (GEO, raw UMI counts and author annotation, Lee et al. 2020):
#   data/raw/GSE132465  SMC cohort, 23 patients: main simulation
#   data/raw/GSE144735  KUL3 cohort, 6 patients: external cohort
# Output: output/fig03_simbu_pseudobulk/
#   cells_smc.rds, cells_kul3.rds   list(counts genes x cells, cells)
#   panel_broad.rds, panel_fine.rds omnibus test, one row per gene
#
# Cells: tumour samples of SMC; tumour and border samples of KUL3. The
# hierarchy (8 broad types, 16 fine types) is `hierarchy` below; labels
# outside it (unknown, mast, glia, gamma-delta T, Tfh, smooth muscle,
# lymphatic and proliferating cells) are left out.
# Genes: shared by the two cohorts, without mitochondrial genes. Gate and test
# are those of the gastruloid data (SI, gene selection): detected in at least
# 20 cells and in 2 cells of every type, then the permutation test with
# Welch's statistic, 2,000 permutations of the labels within patient, FDR 5%.
# The test functions are those of the reproducibility repository.

suppressPackageStartupMessages(library(Matrix))
arg_value <- function(name, default) {
  hit <- grep(paste0("^", name, "="), commandArgs(TRUE), value = TRUE)
  if (length(hit)) sub("^[^=]*=", "", hit[[1L]]) else default
}
cores <- as.integer(arg_value("cores", "32"))
repro <- arg_value("repro", "../DeCovarT_reproducibility")
for (f in c(
  "02_00_utils.R",
  "02_01_stats_quality_control.R",
  "02_02_stats_cross_cell.R"
)) {
  source(file.path(repro, "R", f))
}
out_dir <- "output/fig03_simbu_pseudobulk"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

hierarchy <- read.csv(
  text = "label,fine,broad
CMS1,Tumour,Tumour epithelial
CMS2,Tumour,Tumour epithelial
CMS3,Tumour,Tumour epithelial
CMS4,Tumour,Tumour epithelial
Stromal 1,Fibroblast,Fibroblast / mural
Stromal 2,Fibroblast,Fibroblast / mural
Stromal 3,Fibroblast,Fibroblast / mural
Myofibroblasts,Myofibroblast,Fibroblast / mural
Pericytes,Pericyte,Fibroblast / mural
Tip-like ECs,Tip-like EC,Endothelial
Stalk-like ECs,Stalk-like EC,Endothelial
SPP1+,SPP1+ macrophage,Myeloid
SPP1+A,SPP1+ macrophage,Myeloid
SPP1+B,SPP1+ macrophage,Myeloid
Pro-inflammatory,Pro-inflammatory,Myeloid
cDC,cDC,Myeloid
CD19+CD20+ B,B,B
IgA+ Plasma,Plasma,Plasma
IgG+ Plasma,Plasma,Plasma
CD4+ T cells,CD4+ T,CD4 T
Regulatory T cells,Regulatory T,CD4 T
T helper 17 cells,T helper 17,CD4 T
CD8+ T cells,CD8+ T,CD8 T / NK
NK cells,NK,CD8 T / NK",
  check.names = FALSE,
  stringsAsFactors = FALSE
)
fine_levels <- unique(hierarchy$fine)
broad_levels <- unique(hierarchy$broad)
stopifnot(length(fine_levels) == 16L, length(broad_levels) == 8L)

read_cohort <- function(dir, annotation, matrix, classes) {
  ann <- data.table::fread(file.path(dir, annotation), data.table = FALSE)
  ann <- ann[ann$Class %in% classes & ann$Cell_subtype %in% hierarchy$label, ]
  path <- file.path(dir, matrix)
  header <- strsplit(readLines(gzfile(path), n = 1L), "\t")[[1L]]
  missing <- setdiff(ann$Index, header)
  if (length(missing)) {
    stop(length(missing), " annotated cells are not in ", path)
  }
  x <- data.table::fread(
    path,
    select = c(header[[1L]], ann$Index),
    data.table = FALSE,
    nThread = 16L
  )
  genes <- x[[1L]]
  counts <- Matrix::Matrix(as.matrix(x[ann$Index]), sparse = TRUE)
  rownames(counts) <- genes
  stopifnot(
    !anyDuplicated(genes),
    all(counts@x == round(counts@x)),
    all(counts@x >= 0)
  )
  hit <- match(ann$Cell_subtype, hierarchy$label)
  cells <- data.frame(
    cell = ann$Index,
    patient = ann$Patient,
    class = ann$Class,
    label = ann$Cell_subtype,
    fine = factor(hierarchy$fine[hit], fine_levels),
    broad = factor(hierarchy$broad[hit], broad_levels),
    library_size = Matrix::colSums(counts)
  )
  list(counts = counts, cells = cells)
}

paths <- file.path(out_dir, c("cells_smc.rds", "cells_kul3.rds"))
if (!all(file.exists(paths))) {
  cohorts <- parallel::mclapply(
    1:2,
    function(k) {
      if (k == 1L) {
        read_cohort(
          "data/raw/GSE132465",
          "GSE132465_GEO_processed_CRC_10X_cell_annotation.txt.gz",
          "GSE132465_GEO_processed_CRC_10X_raw_UMI_count_matrix.txt.gz",
          "Tumor"
        )
      } else {
        read_cohort(
          "data/raw/GSE144735",
          "GSE144735_processed_KUL3_CRC_10X_annotation.txt.gz",
          "GSE144735_processed_KUL3_CRC_10X_raw_UMI_count_matrix.txt.gz",
          c("Tumor", "Border")
        )
      }
    },
    mc.cores = 2L,
    mc.preschedule = FALSE
  )
  bad <- vapply(cohorts, inherits, logical(1), "try-error")
  if (any(bad)) {
    stop(cohorts[[which(bad)[[1L]]]])
  }
  shared <- intersect(
    rownames(cohorts[[1L]]$counts),
    rownames(cohorts[[2L]]$counts)
  )
  shared <- shared[!grepl("^MT-", shared)]
  for (k in 1:2) {
    cohorts[[k]]$counts <- cohorts[[k]]$counts[shared, ]
    saveRDS(cohorts[[k]], paths[[k]])
    cat(
      "\n",
      basename(paths[[k]]),
      ":",
      length(shared),
      "shared genes,",
      ncol(cohorts[[k]]$counts),
      "cells\n"
    )
    print(table(cohorts[[k]]$cells$fine))
  }
}

smc <- readRDS(paths[[1L]])
size_factors <- smc$cells$library_size / mean(smc$cells$library_size)

# The gate, the fits and the test are gene by gene, and every block draws the
# same permutations (one seed), so the genes can be split across workers; the
# Benjamini-Hochberg step is applied after the blocks are bound.
omnibus_panel <- function(level, block = 200L) {
  type <- smc$cells[[level]]
  gate <- presence_gate(smc$counts, type)
  genes <- gate$gene[gate$pass]
  blocks <- split(genes, ceiling(seq_along(genes) / block))
  cat(
    "\n",
    level,
    ":",
    length(genes),
    "genes pass the gate,",
    length(blocks),
    "blocks\n"
  )
  res <- parallel::mclapply(
    blocks,
    function(g) {
      compare_type_effect_tests(
        smc$counts[g, , drop = FALSE],
        type,
        size_factors,
        n_perm = 2000L,
        seed = 20261223L,
        strata = smc$cells$patient,
        tests = "welch_perm"
      )
    },
    mc.cores = cores,
    mc.preschedule = FALSE
  )
  bad <- vapply(res, inherits, logical(1), "try-error")
  if (any(bad)) {
    stop(res[[which(bad)[[1L]]]])
  }
  out <- do.call(rbind, res)
  out$welch_perm_padj <- stats::p.adjust(out$welch_perm_pval, "BH")
  out$welch_perm_pass <- !is.na(out$welch_perm_padj) &
    out$welch_perm_padj <= 0.05
  rownames(out) <- NULL
  cat(level, ":", sum(out$welch_perm_pass), "genes pass the omnibus test\n")
  out
}
for (level in c("broad", "fine")) {
  file <- file.path(out_dir, paste0("panel_", level, ".rds"))
  if (!file.exists(file)) {
    t0 <- proc.time()[["elapsed"]]
    saveRDS(omnibus_panel(level), file)
    cat(level, "panel:", round(proc.time()[["elapsed"]] - t0), "s\n")
  }
}
