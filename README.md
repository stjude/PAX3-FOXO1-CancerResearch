# PAX3::FOXO1 computational analyses

Analysis scripts accompanying a manuscript submitted to *Cancer Research*
(citation, DOI and data accessions to be added).

## Repository contents

```
├── README.md
├── DISCLAIMER.md
├── scripts/
│   ├── DepMap_DEMETER2_PAX3_FOXO1.R
│   ├── DepMap_CRISPR_25Q3_PAX3_FOXO1.R
│   ├── TPM_ranked_GSEA.R
│   ├── GO_BP_myogenic_GSEA.R
│   └── scMultiome_RNA_ATAC.R
├── reference/README.md   # custom GRCh38 GTF entry for the mCherry-LTR / PAX3::FOXO1 construct
└── data/README.md        # input files and where to download them
```

Input data are not included. See `data/README.md` for download links and
`reference/README.md` for the custom annotation.

## Analyses

| Script | Purpose | Key inputs |
|---|---|---|
| `DepMap_DEMETER2_PAX3_FOXO1.R` | Rank cell lines by PAX3 / FOXO1 DEMETER2 RNAi dependency; highlight RMS lines. PDF, HTML, TSV outputs. | DEMETER2 subset CSV (columns `depmap_id`, `cell_line_display_name`, `lineage_2`, `PAX3`, `FOXO1`) |
| `DepMap_CRISPR_25Q3_PAX3_FOXO1.R` | Rank cell lines by PAX3 / FOXO1 Chronos CRISPR gene effect (DepMap Public 25Q3); highlight eight RMS lines. | `CRISPRGeneEffect_25Q3.csv` (or path as argument 1); 25Q2 metadata CSV for display names/lineage |
| `TPM_ranked_GSEA.R` | Preranked GSEA on mean TPM (upper half of genes, `scoreType = "pos"`) per condition, plus NES heatmap. Not differential-expression GSEA and not ssGSEA. | `data/TPM_matrix.txt`, `data/Hallmark_with_added_sets.gmt` |
| `GO_BP_myogenic_GSEA.R` | `gseGO` (GO BP) on DESeq2 log2FC for fast_deg vs no_deg; myogenic terms by keyword. | `data/DESeq2_Results.txt` (`Feature.ID`, `baseMean`, `log2FoldChange`) |
| `scMultiome_RNA_ATAC.R` | RNA + ATAC QC, CSS integration, WNN, cluster 6/14 subsetting and markers. Starts from a pre-merged Seurat object. | `seurat_multiome_object.rds`, custom GTF, ATAC fragment files |

Run each script from the repository root, e.g. `Rscript scripts/TPM_ranked_GSEA.R`, after
placing inputs as described. Several scripts expect inputs in the working directory; adjust
paths at the top of each script if you store data elsewhere.

### Notes on specific analyses
- **Chronos scores:** more negative = stronger dependency. The zero line is a reference, not a
  validated threshold. Plot x-limits are fixed and may hide out-of-range points.
- **25Q3 metadata:** the cell-line metadata file is from 25Q2 while scores are 25Q3; check ModelID
  matching.
- **GO BP:** confirm the DESeq2 contrast direction before interpreting positive NES as fast_deg.
- **scMultiome:** the script contains commented-out `saveRDS()` calls and later `readRDS()` calls on
  checkpoints (`seurat_multiome.rds`, `seurat_ATAC.rds`); these must exist from a prior run or be
  saved explicitly. Upstream FASTQ processing (Cell Ranger ARC) is not reproduced here; see
  `reference/README.md` for the custom reference.

## Software

Scripts are written for R (>= 4.3; the scMultiome analysis was run on R 4.4.1) with the packages
loaded at the top of each script (e.g. Seurat, Signac, clusterProfiler, ggplot2, dplyr).
Each script writes `sessionInfo()` output where applicable; exact package versions used for the
manuscript should be taken from those files. Cell Ranger ARC 2.0.2 was used for upstream
multiome counting.

## Disclaimer

See [DISCLAIMER.md](DISCLAIMER.md). The code is provided for research transparency and
reproducibility, without warranty, and is not intended for clinical or diagnostic use.

## License and citation

License: _to be selected after institutional review_ (see `LICENSE` once added).
Citation: _manuscript citation / DOI to be added._
