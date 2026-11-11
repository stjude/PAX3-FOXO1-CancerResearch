# PAX3::FOXO1 computational analyses

**Analysis scripts accompanying a manuscript prepared for submission to *Cancer Research*.**

This repository contains annotated R and Bash scripts used for computational analyses related to PAX3::FOXO1 (P3F). The scripts retain the original analysis choices, library imports, and HPC environment comments; modifications were intentionally limited to annotations, input checks, selected output exports, and minor execution safeguards.

**Reproducibility status:** The scripts have **not** been validated by an end-to-end rerun using the original input datasets after these edits. Before using this repository as a final manuscript code archive, reproduce the reported figures and numerical results and document the exact software environment.

## Repository contents

```
PAX3-FOXO1-CancerResearch/
├── README.md
├── .gitignore
├── DepMap_DEMETER2_PAX3_FOXO1.R
├── dependency_score_ranking_25Q3_annotated_github.R
├── TPM_ranked_GSEA.R
├── GO_BP_myogenic_GSEA.R
├── scMultiome_RNA_ATAC.R
└── scMultiome_CellRangerARC_reference_count.sh
```

## Analyses and required inputs

### 1. DepMap DEMETER2 RNAi dependency (`DepMap_DEMETER2_PAX3_FOXO1.R`)

Ranks cell lines by **PAX3** and **FOXO1** DEMETER2 RNAi dependency scores, highlighting selected rhabdomyosarcoma cell lines. Lower (more negative) DEMETER2 scores indicate stronger inferred dependency. Produces PDF plots, interactive HTML plots, and ranked TSV tables.

- **Input:** `RNAi_Achilles+DRIVE+Marcotte_DEMETER2_subsetted.csv` in the working directory.
- **Required columns:** `depmap_id`, `cell_line_display_name`, `lineage_2`, `PAX3`, `FOXO1`.
- **Dependencies:** `ggrepel`, `ggplot2`, `dplyr`, `readr`, `tidyr`, `forcats`, `stringr`, `plotly`, `htmlwidgets`.
- **Environment comment in source:** `module load R/4.3.0` (verify availability on the target HPC).
- **Run:** `Rscript DepMap_DEMETER2_PAX3_FOXO1.R` from the directory containing the CSV.
- **Note:** Record the precise DepMap data release and the method used to create the subset input.

### 2. DepMap 25Q3 CRISPR Chronos gene-effect dependency (`dependency_score_ranking_25Q3_annotated_github.R`)

Ranks cell lines separately by **PAX3** and **FOXO1** Chronos CRISPR gene-effect scores from DepMap Public 25Q3, highlighting eight selected rhabdomyosarcoma cell lines (`CW9019`, `JR`, `RH28`, `RH4`, `RHJT`, `SCMCRM2`, `RH30`, `RH41`). More negative Chronos scores indicate stronger inferred gene dependency. Generates two ranked scatter plots as PDF files; the zero-score dashed line is a reference, **not** a validated dependency threshold.

- **Primary input:** `CRISPRGeneEffect_25Q3.csv` in the working directory, or an alternate gene-effect CSV path supplied as the first command-line argument. The first column contains DepMap ModelIDs; gene columns have headers such as `PAX3 (5077)` and are normalized to gene symbols in the script.
- **Metadata input:** `CRISPR_(DepMap_Public_25Q2+Score,_Chronos)_subsetted.csv` in the working directory, used for `depmap_id`, `cell_line_display_name`, and `lineage_2`. **This is a 25Q2 metadata source paired with 25Q3 scores**; verify ModelID matching and metadata accuracy before manuscript use.
- **Dependencies:** `ggrepel`, `ggplot2`, `dplyr`, `readr`, `tidyr`, `forcats`, `stringr`.
- **Environment comment in source:** `module load R/4.3.0` (verify availability on the target HPC).
- **Run:** `Rscript dependency_score_ranking_25Q3_annotated_github.R` or `Rscript dependency_score_ranking_25Q3_annotated_github.R /path/to/CRISPRGeneEffect_25Q3.csv` from the directory containing the metadata CSV.
- **Outputs:** `PAX3_dependency_highlighted_RMS_DepMap_Public_25Q3_<date>_swapped.pdf` and `FOXO1_dependency_highlighted_RMS_DepMap_Public_25Q3_<date>_swapped.pdf`.
- **Important:** The metadata CSV is read using a fixed column-layout assumption (`colClasses`); verify its schema. Plot x-axis limits are fixed at −2.5 to 1.5 and may omit out-of-range scores. The script does not export ranked tables or interactive HTML plots.

### 3. Expression-ranked RNA-seq GSEA (`TPM_ranked_GSEA.R`)

Computes the mean TPM across three replicates in each of four conditions (`fast_deg`, `no_deg`, `p53_ddp16`, `slow_deg`), ranks genes by mean TPM, retains the upper half of the ranking, and performs positive-score GSEA using `clusterProfiler::GSEA` and a supplied GMT file. Produces per-condition enrichment tables and NES plots, a combined summary, and a selected-pathway NES heatmap.

**This is TPM-expression-ranked preranked GSEA, not differential-expression-ranked GSEA and not single-sample GSEA (ssGSEA).** The original `scoreType = "pos"` and upper-half gene filter are retained.

- **Input TPM matrix:** `../_TPM.txt` relative to the analysis working directory.
- **Input gene sets:** `../../Hallmark_with_added_sets.gmt` relative to the analysis working directory.
- **Dependencies:** `dplyr`, `clusterProfiler`, `enrichplot`, `ggplot2`, `tidyr`, `pheatmap`, `ComplexHeatmap`, `circlize`.
- **Environment comments in source:** `module load R/4.3.0` and `module load gcc/12.2.0-rhel8` (confirm on the target HPC).
- **Run:** `Rscript TPM_ranked_GSEA.R` from the original analysis working directory, after checking relative paths.
- **Interpretation:** The heatmap uses a fixed NES color scale; values outside the plotted range are visually saturated. Verify that the four named DANIELLI pathways are present in the GMT and resulting tables.

### 4. GO Biological Process myogenic GSEA (`GO_BP_myogenic_GSEA.R`)

Uses DESeq2 log2 fold changes for the `fast_deg` versus `no_deg` comparison to rank genes for `clusterProfiler::gseGO` against human GO Biological Process annotations. By default, retains genes at or above the median `baseMean`, resolves duplicate symbols by the greatest absolute log2 fold change, and identifies myogenic GO terms by keyword matching on pathway descriptions. Produces ranked genes, GO enrichment tables, and myogenic pathway plots.

- **Input:** `DESeq2_Results.txt` in the working directory.
- **Required columns:** `Feature.ID`, `baseMean`, `log2FoldChange`; `Feature.ID` must contain gene symbols for the script's `keyType = "SYMBOL"` analysis.
- **Dependencies:** `clusterProfiler`, `org.Hs.eg.db`, `tidyverse`, `enrichplot`, `ggplot2`.
- **Run:** `Rscript GO_BP_myogenic_GSEA.R` from the directory containing the DESeq2 results.
- **Important:** Verify the DESeq2 contrast direction before interpreting positive log2FC or NES as enriched in `fast_deg`. Record the exact GO annotation and package versions.

### 5. Single-cell multiome RNA + ATAC (`scMultiome_RNA_ATAC.R`)

Processes a pre-merged Seurat multiome object for P3F and untreated samples. The script performs RNA and ATAC quality control, RNA dimensionality reduction, CSS batch integration, ATAC TF-IDF/LSI and CSS integration, weighted nearest-neighbor (WNN) integration, visualization, and selected cluster subsetting and marker analyses.

- **Primary inputs:** seurat_multiome_object.rds, a custom GRCh38 gene annotation GTF containing the mCherry-LTR sequence annotated as a PAX3::FOXO1 fusion gene, and sample-specific ATAC fragment files at the paths defined in sample_dirs.
- **Intermediate checkpoints:** `seurat_multiome.rds` and `seurat_ATAC.rds` are read later in the script. The annotated version includes limited fallback checkpoint saving; **confirm that saved objects correspond to the intended stage** before using the output for the manuscript. Existing checkpoint files can override newly computed in-memory objects.
- **Dependencies explicitly loaded:** `Seurat`, `Signac`, `dplyr`, `ggplot2`, `rtracklayer`, `glmGamPoi`, `patchwork`, `GenomicRanges`, `hdf5r`, `Matrix`, `mixtools`, `simspec`, `SeuratObject`, `presto` (and other packages/functions referenced in the script).
- **HPC environment comments in source:** `module load conda3/202311`; `conda activate seurat403`; `bsub -R "rusage[mem=150000]" -q large_mem Rscript scMultiome_RNA_ATAC.R`. The source also mentions R 4.4.1; verify the actual R and package versions used to generate manuscript results.
- **Before running:** Replace `gtf_path <- "work_gft_file"` with an existing GTF path; confirm `sample_dirs`, fragment associations, object metadata, and the working directory.
- **Note:** This script begins from an existing merged object; it does **not** reproduce upstream FASTQ processing or initial object generation.

### 6. Cell Ranger ARC custom reference and multiome counting (`scMultiome_CellRangerARC_reference_count.sh`)

Historical HPC Bash workflow for creating a custom GRCh38 reference with an mCherry-LTR contig and processing day-15 P3F and untreated single-cell RNA + ATAC libraries using Cell Ranger ARC 2.0.2. The script creates a FASTA contig and GTF entries, submits `cellranger-arc mkref`, then submits separate `cellranger-arc count` jobs for P3F and UT.

- **Inputs:** existing `GRCh38-2020-A-build` reference, `P3F_hg38.config`, `libraries_P3F.csv`, `libraries_UT.csv`, and the custom contig sequence embedded in the script.
- **Environment:** St. Jude HPC with LSF (`hpcf_interactive`, `bsub`), `conda3/202311`, `seurat403`, `macs2/2.1.1`, and `cellranger-arc/2.0.2` (historical settings; verify availability).
- **Outputs:** modified reference files and the ARC reference directory, followed by Cell Ranger ARC count output directories for P3F and UT.
- **Run:** review all paths and annotations, then execute individual sections in order on the designated HPC. `mkref` must finish successfully before the count jobs are submitted.
- **Critical checks:** the original code creates `hg38_test_mcherry_LTR` but later changes into `hg38_test_mcherry_UTR`; the transcript GTF score field contains `s.`; the GTF coordinates and FASTA length need validation; and the GTF append step is not safe to repeat. The original spelling `mcheeryLTR` is preserved for compatibility with historical filenames. The script has only been syntax-checked, not executed on HPC.
- **Publication note:** internal HPC paths are retained to minimize changes; review whether these should be redacted before making the repository public. No raw FASTQs, restricted inputs, or generated count outputs are included.

## Software and execution

These scripts were written for an HPC R environment. They do not share a single verified software environment. Use the environment comments in each script as historical guidance, **not** as a guarantee that a module is currently installed. Run each script from the directory expected by its relative input paths, or edit those paths locally before execution.

For every manuscript-relevant run, retain the script commit ID, input data release/version, reference annotation version, generated tables/figures, and the R `sessionInfo()` output. Record any required HPC module/conda environment details separately.

## Data availability and privacy

Input data and reference files are not included automatically in this repository. Provide public accession numbers, permitted download locations, or a data availability statement for each dataset when finalized. Do **not** upload protected research data, identifiable patient information, credentials, or institutionally restricted files. Review internal HPC paths and metadata before requesting public visibility.

## Publication and repository status

The repository is initially **private** under the St. Jude GitHub organization. Public release requires the institution's applicable review and ServiceNow process. This README does not assert that the code has been independently reproduced, that the repository is public, or that the manuscript has been accepted.

## License and citation

No open-source license is declared at this stage. Confirm institutional approval and the appropriate license before public release. Add the manuscript citation, DOI, and data accession numbers when available.
