# =============================================================================
# TPM-based preranked GSEA of RNA-seq samples
# Supplementary analysis code for manuscript submission to Cancer Research
# =============================================================================
# PURPOSE:
#   Average TPM across three replicates for each of four conditions, rank genes
#   by mean TPM, retain the upper 50% of ranked genes, and perform preranked
#   gene set enrichment using a user-supplied GMT collection.
#
# INPUTS (relative to the working directory specified below):
#   ../noDeg_fastDeg_slowDeg_p16_TPM.txt : tab-delimited TPM matrix, with Gene
#       column and replicate columns listed in sample_groups.
#   ../../Hallmark_57_with_added_sets_BTSEDITED.gmt : pathway gene sets.
#
# OUTPUTS:
#   TPM_singleGSEA_<condition>_gsea_results.txt
#   TPM_singleGSEA_<condition>_NES_p-adjust_plot.pdf
#   TPM_singleGSEA_combined_GSEA_summary.txt
#   TPM_singleGSEA_corePathways_NES_matrix.txt
#   TPM_singleGSEA_corePathways_NES_heatmap_08102026.pdf
#   TPM_singleGSEA_sessionInfo.txt : installed R/package versions
#
# ANALYTICAL NOTES:
#   This is preranked GSEA on mean TPM (not differential-expression GSEA and
#   not ssGSEA). The upper-half filter and scoreType="pos" are intentional,
#   matching the original analysis. The fixed heatmap range (0.9 to 1.5)
#   clips NES values outside that range; inspect the saved matrix when
#   interpreting the heatmap. No claims of independent replication are made.
#
# EXECUTION:
#   Run from the original analysis working directory, after loading the HPC
#   modules listed below, e.g. Rscript <this_script>.R
# =============================================================================

#setwd('work_dir')
#module load R/4.3.0
#module load gcc/12.2.0-rhel8
#########################GSEA enrichemnt###########
 #https://www.jianshu.com/p/bb7442bb8cad


  library(dplyr)
  library(clusterProfiler)
  library(enrichplot)
  library(ggplot2)
  library(tidyr)


run_single_sample_gsea <- function(input_file, output_prefix, gmt_file,
                                   use_expr_rank = TRUE) {
  # --- Load input ---
  if (!file.exists(input_file)) stop("Missing TPM matrix: ", input_file)
  if (!file.exists(gmt_file)) stop("Missing GMT file: ", gmt_file)
  df <- read.table(input_file, header = TRUE, sep = "\t", check.names = FALSE)
  
  # --- Average replicates ---
  sample_groups <- list(
    fast_deg   = c("fast_deg_r1", "fast_deg_r2", "fast_deg_r3"),
    no_deg     = c("no_deg_r1", "no_deg_r2", "no_deg_r3"),
    p53_ddp16  = c("p53_KO_ddP3F_no_DOX_p16_rep1",
                   "p53_KO_ddP3F_no_DOX_p16_rep2",
                   "p53_KO_ddP3F_no_DOX_p16_rep3"),
    slow_deg   = c("slow_deg_r1", "slow_deg_r2", "slow_deg_r3")
  )
  
  # Confirm required columns before calculating replicate means.
  required_cols <- c("Gene", unlist(sample_groups, use.names = FALSE))
  missing_cols <- setdiff(required_cols, colnames(df))
  if (length(missing_cols)) stop("Missing input columns: ", paste(missing_cols, collapse = ", "))
  # Gene IDs must be valid and unique for a named GSEA ranking vector.
  if (anyNA(df$Gene) || any(!nzchar(as.character(df$Gene))))
    stop("Gene column contains missing or empty identifiers")
  if (anyDuplicated(df$Gene)) stop("Duplicate Gene identifiers: resolve before GSEA")
  for (sample_col in unlist(sample_groups, use.names = FALSE)) {
    if (!is.numeric(df[[sample_col]]))
      stop("TPM column is not numeric: ", sample_col)
  }
  # Preserve original mean(..., na.rm=TRUE) replicate averaging.
  mean_df <- df %>% 
    rowwise() %>% 
    mutate(
      fast_deg   = mean(c_across(all_of(sample_groups$fast_deg)), na.rm = TRUE),
      no_deg     = mean(c_across(all_of(sample_groups$no_deg)), na.rm = TRUE),
      p53_ddp16  = mean(c_across(all_of(sample_groups$p53_ddp16)), na.rm = TRUE),
      slow_deg   = mean(c_across(all_of(sample_groups$slow_deg)), na.rm = TRUE)
    ) %>% 
    ungroup() %>%
    select(Gene, fast_deg, no_deg, p53_ddp16, slow_deg)
  
  # --- Load gene sets ---
  kegmt <- read.gmt(gmt_file)
  
  # Store results for summary
  all_results <- list()
  
  # --- Loop over each condition ---
  for (cond in c("fast_deg", "no_deg", "p53_ddp16", "slow_deg")) {
    message("Running GSEA for ", cond)
    
    cond_df <- mean_df %>%
      select(Gene, !!sym(cond)) %>%
      rename(expr = !!sym(cond)) %>%
      arrange(desc(expr))
    
    # Remove non-finite mean TPM values (e.g., all replicates missing).
    cond_df <- cond_df %>% filter(is.finite(expr))
    if (nrow(cond_df) < 2) stop("Too few ranked genes for condition: ", cond)
    if (use_expr_rank && any(cond_df$expr < 0))
      stop("Negative TPM encountered in condition: ", cond)
    # Keep top half; floor() avoids noninteger row indices.
    top_half <- cond_df[seq_len(floor(nrow(cond_df) / 2)), ]
    
    # Ranked list
    geneList <- top_half$expr
    names(geneList) <- top_half$Gene
    
    # Choose scoreType depending on ranking method
    score_type <- if (use_expr_rank) "pos" else "std"
    
    # Seed the fgsea permutation procedure for reproducible p-values.
    set.seed(2026)
    # Run GSEA; pvalueCutoff=1 retains all tested pathways in output.
    gsea_res <- GSEA(geneList,
                     TERM2GENE = kegmt,
                     eps = 0,
                     nPermSimple = 10000,
                     pvalueCutoff = 1,
                     minGSSize = 10,
                     scoreType = score_type)
    
    gsea_df <- as.data.frame(gsea_res)
    gsea_df$Condition <- cond
    
    # Save individual results
    out_file <- paste0(output_prefix, "_", cond, "_gsea_results.txt")
    write.table(gsea_df, out_file, sep = "\t", row.names = FALSE, quote = FALSE)
    
    # Save individual plots
   if (nrow(gsea_df) > 0) {
  # Force numeric
  gsea_df$p.adjust <- suppressWarnings(as.numeric(as.character(gsea_df$p.adjust)))
  gsea_df$color_fill <- ifelse(!is.na(gsea_df$p.adjust) & gsea_df$p.adjust <= 0.05,
                               gsea_df$p.adjust, NA_real_)  # ensure numeric NA
  
  pdf(paste0(output_prefix, "_", cond, "_NES_p-adjust_plot.pdf"), width = 8, height = 12)
  print(
    ggplot(gsea_df, aes(x = reorder(Description, NES), y = NES, fill = color_fill)) +
      geom_bar(stat = "identity") +
      scale_fill_gradient(
        name = "Adjusted p-value",
        low = "#de2d26", high = "#fc9272",
        na.value = "grey",
        limits = c(0, 0.05),
        guide = "colourbar"
      ) +
      labs(x = "Pathway", y = "Normalized Enrichment Score (NES)") +
      theme_minimal() +
      coord_flip() +
      theme(
        axis.text.x = element_text(size = 6),
        axis.title.x = element_text(size = 10),
        axis.title.y = element_text(size = 10)
      )
  )
  dev.off()
}

    
    all_results[[cond]] <- gsea_df
  }
  
  # --- Combine all conditions into one table ---
  # A pathway may be absent from one condition if it fails gene-set size filtering.
  combined <- bind_rows(all_results) %>%
    select(Description, NES, p.adjust, Condition) %>%
    pivot_wider(names_from = Condition, values_from = c(NES, p.adjust))
  
  write.table(combined,
              paste0(output_prefix, "_combined_GSEA_summary.txt"),
              sep = "\t", row.names = FALSE, quote = FALSE)
  
  message("Combined summary written to ", paste0(output_prefix, "_combined_GSEA_summary.txt"))
}

# ------------------------------
# Example usage:
#   use_expr_rank = TRUE  -> rank genes by TPM (all positive, "pos" scoring)
#   use_expr_rank = FALSE -> use signed values (e.g., log2FC)
# ------------------------------
run_single_sample_gsea(
  input_file = "../noDeg_fastDeg_slowDeg_p16_TPM.txt",
  output_prefix = "TPM_singleGSEA",
  #gmt_file = "../../Hallmark_56_with_added_sets_BTSEDITED.gmt",
  gmt_file = "../../Hallmark_57_with_added_sets_BTSEDITED.gmt",
  
  use_expr_rank = TRUE
)
###########################heatmap###################################

  library(dplyr)
  library(tidyr)
  library(pheatmap)

# ---- Parameters ----
# These four predefined signatures are selected by exact GMT pathway name.
# Missing pathways are retained as NA in the NES matrix; check output before
# interpreting any missing enrichment scores.
core_pathways <- c("DANIELLI_PROGENITOR",
                   "DANIELLI_DIFFERENTIATED",
                   "DANIELLI_NEURONAL",
                   "DANIELLI_PROLIFERATIVE"
                   #"Endothelial_Cells_Pangalao",
                   #"STENGEL_DIRECT_P3F_TARGETS",
                   #"REN_ALVEOLAR_RHABDOMYOSARCOMA_UP",
                   #"WHITFIELD_HIGH_RISK PLEKHG4B")

conditions <- c("fast_deg", "no_deg", "p53_ddp16", "slow_deg")
output_prefix <- "TPM_singleGSEA"

# ---- Read all results and collect NES ----
all_nes <- list()

for (cond in conditions) {
  infile <- paste0(output_prefix, "_", cond, "_gsea_results.txt")
  if (file.exists(infile)) {
    df <- read.table(infile, header = TRUE, sep = "\t", check.names = FALSE)
    
    df_sub <- df %>%
      filter(Description %in% core_pathways) %>%
      select(Description, NES)
    
    colnames(df_sub)[2] <- cond
    all_nes[[cond]] <- df_sub
  } else {
    warning("File not found: ", infile)
  }
}

# ---- Combine into one matrix ----
if (!length(all_nes)) stop("No per-condition GSEA result files were found")
if (!all(conditions %in% names(all_nes))) stop("Missing condition results: ", paste(setdiff(conditions, names(all_nes)), collapse=", "))
nes_matrix <- Reduce(function(x, y) full_join(x, y, by = "Description"), all_nes)

# Put pathways as rownames
rownames(nes_matrix) <- nes_matrix$Description
nes_matrix <- nes_matrix %>% select(-Description)

# Reorder rows as in core_pathways
nes_matrix <- nes_matrix[core_pathways, , drop = FALSE]

# ---- Save table ----
write.table(nes_matrix,
            paste0(output_prefix, "_corePathways_NES_matrix.txt"),
            sep = "\t", quote = FALSE)

# ---- Heatmap ----
# The following matrix assembly is repeated from the original script to
# preserve its execution flow and output naming.

# ---- Combine into one matrix ----
nes_matrix <- Reduce(function(x, y) full_join(x, y, by = "Description"), all_nes)

rownames(nes_matrix) <- nes_matrix$Description
nes_matrix <- nes_matrix %>% select(-Description)
nes_matrix <- nes_matrix[core_pathways, , drop = FALSE]

# Rename columns
colnames(nes_matrix) <- c("fast-deg", "no-deg", "ddp16", "slow-deg")

# Reorder columns
nes_matrix <- nes_matrix[, c("no-deg", "slow-deg", "fast-deg", "ddp16")]

# ---- Heatmap ----
outfile <- paste0(output_prefix, "_corePathways_NES_heatmap.pdf")

library(ComplexHeatmap)
library(circlize)

mat <- as.matrix(nes_matrix)

col_fun <- colorRamp2(c(0, 0.5, 1, 1.5, 2),
                      c("white", "#FCA5A5", "#FB4C4C", "#E50000", "#9B0000"))


#pdf("TPM_singleGSEA_corePathways_NES_heatmap_03192026.pdf", width = 6, height = 4)
pdf("TPM_singleGSEA_corePathways_NES_heatmap_08102026.pdf", width = 6, height = 4)
# Original fixed color scale retained for consistency with manuscript plots.
# Values outside these bounds are visually saturated (not shown proportionally).
breaks <- seq(0.9, 1.5, length.out = 101)

pheatmap(as.matrix(nes_matrix),
         cluster_rows = FALSE,
         cluster_cols = FALSE,
         display_numbers = FALSE,
         color = colorRampPalette(c("white", "red"))(100),
         breaks = breaks,
         main = "NES of Selected Pathways",
         legend = TRUE,
         legend_breaks = c(0.9, 1.2, 1.5),
         legend_labels = c("0.9", "1.2", "1.5"))




dev.off()

# Record R version, attached packages, and loaded package versions for review.
writeLines(capture.output(sessionInfo()), "TPM_singleGSEA_sessionInfo.txt")
