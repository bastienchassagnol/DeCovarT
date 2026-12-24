# Raw data (immutable)

Do not edit files in this folder. Both cohorts are tracked with DVC on the
shared remote (`mmg_cluster`). From the repository root:

```bash
dvc pull data/raw/GSE132465.dvc data/raw/GSE144735.dvc
```

They are the supplementary files of two GEO series, downloaded on 23 December
2026 and left compressed. Paper: Lee et al., Nature Genetics 2020,
<https://doi.org/10.1038/s41588-020-0636-z>.

| Folder | Cohort | Used for |
|---|---|---|
| `GSE132465/` | SMC, 23 patients with colorectal cancer | cells of Figure 3: tumour samples, 44,162 cells kept |
| `GSE144735/` | KUL3, 6 patients with colorectal cancer | second cohort of Appendix D: tumour and border samples, 12,996 cells kept |

Each folder holds two tab-separated files:

| File | Content |
|---|---|
| `*_raw_UMI_count_matrix.txt.gz` | raw UMI counts (10x 3′), one row per gene symbol, one column per cell |
| `*_annotation.txt.gz` | one row per cell: `Index` (barcode), `Patient`, `Class` (tumour, normal or border tissue), `Sample`, `Cell_type`, `Cell_subtype` |

`scripts/fig03_simbu_prepare.R` reads them, groups `Cell_subtype` into 16 fine
and 8 broad cell types, and lists the labels it leaves out.
