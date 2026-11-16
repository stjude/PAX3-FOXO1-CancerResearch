# Input data (not included)

| Script | Input | Source |
|---|---|---|
| `DepMap_DEMETER2_PAX3_FOXO1.R` | `RNAi_Achilles+DRIVE+Marcotte_DEMETER2_subsetted.csv` | DEMETER2 combined RNAi: https://depmap.org/R2-D2/ and https://doi.org/10.6084/m9.figshare.6025238 ; or DepMap Data Explorer export: https://depmap.org/portal/data_page/ |
| `DepMap_CRISPR_25Q3_PAX3_FOXO1.R` | `CRISPRGeneEffect_25Q3.csv` | DepMap Public 25Q3 -> CRISPR -> `CRISPRGeneEffect.csv`: https://depmap.org/portal/data_page/?tab=allData |
| same | `CRISPR_(DepMap_Public_25Q2+Score,_Chronos)_subsetted.csv` | Data Explorer export (25Q2): https://depmap.org/portal/data_explorer_2/ |
| `TPM_ranked_GSEA.R` | `TPM_matrix.txt`, `Hallmark_with_added_sets.gmt` | Study RNA-seq (accession TBD); MSigDB Hallmark: https://www.gsea-msigdb.org/gsea/msigdb |
| `GO_BP_myogenic_GSEA.R` | `DESeq2_Results.txt` | DESeq2 output of the study RNA-seq (accession TBD) |
| `scMultiome_RNA_ATAC.R` | `seurat_multiome_object.rds` | GEO GSEXXXXXX (see "Pre-merged object" below) |

## Pre-merged object (`seurat_multiome_object.rds`)
The processed, merged single-cell multiome Seurat object is deposited in GEO as processed single-cell data:
**GEO accession: GSEXXXXXX** (replace with the accession or submission reference; also cite it in the manuscript Data Availability statement).
Download it from the GEO series page and save it as `seurat_multiome_object.rds` in the working directory.

How it was built: `cellranger-arc count` per library against the custom reference (see `reference/README.md`),
then a merge of the per-sample RNA and ATAC data with a sample/batch metadata column and linked ATAC fragment files.
The script `scMultiome_RNA_ATAC.R` starts from this object and does not repeat those steps.
