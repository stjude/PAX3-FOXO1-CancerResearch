# =============================================================================
# GO Biological Process GSEA: myogenic programs in fast-deg versus no-deg
# Journal code supplement | Original analysis retained with added documentation
# =============================================================================
# INPUT: DESeq2 tab-delimited results containing Feature.ID, baseMean, and
#        log2FoldChange; Feature.ID is expected to contain human gene symbols.
# COMPARISON: fast_deg vs no_deg. Positive log2FC/NES is interpreted as fast_deg;
#             verify that this matches the DESeq2 contrast used upstream.
# FILTER: retain genes with baseMean >= median(baseMean), if enabled.
# RANK: decreasing log2FoldChange; for duplicate symbols retain the row with
#       the largest absolute log2FoldChange (original selection rule).
# GSEA: clusterProfiler::gseGO, human GO Biological Process, BH correction;
#       all GO results retained (pvalueCutoff=1), then myogenic terms selected
#       by case-insensitive keyword matching of GO descriptions.
# OUTPUTS: ranked genes, complete and myogenic GO results, NES bar plots,
#          significant-pathway plot (displayed), and top-12 bubble plots.
# EXECUTION: run from a directory containing the named DESeq2 input file.
# REPRODUCIBILITY: retain the exact GO annotation database/package versions.
# NOTE: No biological thresholds or plot aesthetics have been changed.
# =============================================================================

library(clusterProfiler)
library(org.Hs.eg.db)
library(tidyverse)
library(enrichplot)
library(ggplot2)

# Fixed seed for reproducible stochastic GSEA calculations, where applicable.
set.seed(1234)

run_myogenic_go_gsea <- function(
    input_file,
    output_prefix,
    base_mean_filter = TRUE
) {

  # -----------------------------
  # 1. Read DESeq2 results
  # -----------------------------
  if (!file.exists(input_file)) stop("Missing DESeq2 results: ", input_file)
  df <- read.table(
    input_file,
    header = TRUE,
    sep = "\t",
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  # Check the input schema before selecting or ranking genes.
  required_cols <- c("Feature.ID", "baseMean", "log2FoldChange")
  if (!all(required_cols %in% names(df))) {
    stop("Missing DESeq2 columns: ",
         paste(setdiff(required_cols, names(df)), collapse = ", "))
  }

  # Remove featureCounts summary rows such as __no_feature
  df <- df %>%
    filter(!grepl("^__", Feature.ID)) %>%
    transmute(
      SYMBOL = Feature.ID,
      baseMean = as.numeric(baseMean),
      log2FoldChange = as.numeric(log2FoldChange)
    ) %>%
    filter(
      !is.na(SYMBOL),
      SYMBOL != "",
      !is.na(log2FoldChange),
      is.finite(log2FoldChange)
    )

  # All subsequent enrichment statistics depend on this input gene universe.
  if (nrow(df) == 0L) stop("No valid genes after initial filtering.")

  # Optional: retain genes in the upper 50% by baseMean
  if (base_mean_filter) {
    base_mean_cutoff <- median(
      df$baseMean,
      na.rm = TRUE
    )

    df <- df %>%
      filter(
        !is.na(baseMean),
        baseMean >= base_mean_cutoff
      )
  }

  # -----------------------------
  # 2. Handle duplicated symbols
  # -----------------------------
  # Keep the entry with the largest absolute log2FC
  gene_df <- df %>%
    group_by(SYMBOL) %>%
    slice_max(
      order_by = abs(log2FoldChange),
      n = 1,
      with_ties = FALSE
    ) %>%
    ungroup() %>%
    arrange(desc(log2FoldChange))

  geneList <- gene_df$log2FoldChange
  names(geneList) <- gene_df$SYMBOL
  geneList <- sort(geneList, decreasing = TRUE)

  # Retain the exact ranked gene universe for independent reproduction.
  if (length(geneList) == 0L) stop("No genes remain for GO GSEA.")

  # Save the ranked gene list used for GSEA
  write.table(
    gene_df,
    paste0(output_prefix, "_ranked_gene_list.txt"),
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
  )

  # -----------------------------
  # 3. Run GO Biological Process GSEA
  # -----------------------------
  go_gsea <- gseGO(
    geneList = geneList,
    OrgDb = org.Hs.eg.db,
    keyType = "SYMBOL",
    ont = "BP",
    minGSSize = 10,
    maxGSSize = 500,
    pvalueCutoff = 1,
    pAdjustMethod = "BH",
    eps = 0,
    by = "fgsea",
    verbose = TRUE
  )

  go_df <- as.data.frame(go_gsea)

  write.table(
    go_df,
    paste0(output_prefix, "_all_GO_BP_GSEA_results.txt"),
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
  )

  # These are ALL tested GO BP terms; keyword selection is descriptive and
  # is not itself a separate multiple-testing correction.

  # -----------------------------
  # 4. Extract myogenic GO terms
  # -----------------------------
  myogenic_keywords <- paste(
    c(
      "myogen",
      "muscle",
      "myoblast",
      "myotube",
      "myofibril",
      "sarcomer",
      "skeletal muscle",
      "striated muscle",
      "muscle cell",
      "muscle tissue",
      "muscle organ",
      "muscle structure",
      "muscle contraction",
      "actomyosin",
      "neuromuscular"
    ),
    collapse = "|"
  )

  myogenic_go_df <- go_df %>%
    filter(
      str_detect(
        Description,
        regex(myogenic_keywords, ignore_case = TRUE)
      )
    ) %>%
    arrange(NES)

  write.table(
    myogenic_go_df,
    paste0(output_prefix, "_myogenic_GO_GSEA_results.txt"),
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
  )

  if (nrow(myogenic_go_df) == 0) {
    message("No myogenic GO terms were identified.")
    return(
      list(
        all_GO = go_df,
        myogenic_GO = myogenic_go_df,
        GSEA_object = go_gsea
      )
    )
  }

  # -----------------------------
  # 5. Plot myogenic GO terms
  # -----------------------------
  myogenic_go_df <- myogenic_go_df %>%
    mutate(
      Significance = ifelse(
        p.adjust <= 0.05,
        "-log10 adjusted p-value",
        "Not significant"
      ),
      plot_fill = ifelse(
        p.adjust <= 0.05,
        -log10(pmax(p.adjust, 1e-300)),
        NA_real_
      ),
      Direction = ifelse(
        NES > 0,
        "Fast degradation",
        "No degradation"
      )
    )

  pathway_order <- myogenic_go_df %>%
    arrange(NES) %>%
    pull(Description)

  myogenic_go_df$Description <- factor(
    myogenic_go_df$Description,
    levels = pathway_order
  )

  myogenic_plot <- ggplot(
    myogenic_go_df,
    aes(
      x = Description,
      y = NES,
      fill = plot_fill
    )
  ) +
    geom_col(
      color = "black",
      linewidth = 0.25
    ) +
    geom_hline(
      yintercept = 0,
      linetype = "dashed",
      color = "black"
    ) +
    coord_flip() +
    scale_fill_gradient(
      name = expression(-log[10]("adjusted p-value")),
      low = "#fc9272",
      high = "#99000d",
      na.value = "grey75"
    ) +
    labs(
      title = "GSEA of Myogenic Gene Ontology Terms",
      subtitle = paste(
        "Positive NES: enriched in fast_deg;",
        "Negative NES: enriched in no_deg"
      ),
      x = "Gene Ontology Biological Process",
      y = "Normalized Enrichment Score (NES)"
    ) +
    theme_classic(base_size = 11) +
    theme(
      axis.text.y = element_text(size = 8),
      plot.title = element_text(face = "bold"),
      plot.subtitle = element_text(size = 9),
      legend.position = "right"
    )

  ggsave(
    paste0(output_prefix, "_myogenic_GO_NES_plot.pdf"),
    plot = myogenic_plot,
    width = 10,
    height = max(6, 0.28 * nrow(myogenic_go_df))
  )

  ggsave(
    paste0(output_prefix, "_myogenic_GO_NES_plot.png"),
    plot = myogenic_plot,
    width = 10,
    height = max(6, 0.28 * nrow(myogenic_go_df)),
    dpi = 300
  )

  return(
    list(
      all_GO = go_df,
      myogenic_GO = myogenic_go_df,
      GSEA_object = go_gsea,
      plot = myogenic_plot
    )
  )
}


# Run analysis
myogenic_gsea_results <- run_myogenic_go_gsea(
  input_file = "DESeq2_Results_fast_deg_vs_no_deg_2025-09-17.txt",
  output_prefix = "fast_deg_vs_no_deg_myogenic_GO_08062026",
  base_mean_filter = TRUE
)
#######################################################################

library(tidyverse)
library(ggplot2)

# The following sections use the output from the analysis above; keep the
# output_prefix and filenames synchronized if you change the comparison.

# Read existing myogenic GSEA results
gsea_df <- read.delim(
  "fast_deg_vs_no_deg_myogenic_GO_08062026_myogenic_GO_GSEA_results.txt",
  header = TRUE,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

# Keep significant pathways only
significant_df <- gsea_df %>%
  mutate(
    NES = as.numeric(NES),
    p.adjust = as.numeric(p.adjust),
    plot_fill = -log10(pmax(p.adjust, 1e-300)),
    Direction = ifelse(
      NES > 0,
      "Fast degradation",
      "No degradation"
    )
  ) %>%
  filter(
    !is.na(p.adjust),
    p.adjust <= 0.05
  ) %>%
  arrange(NES)

# Print significant results
print(
  significant_df %>%
    select(
      ID,
      Description,
      NES,
      p.adjust,
      Direction
    )
)

if (nrow(significant_df) > 0) {

  # Preserve NES ordering
  significant_df$Description <- factor(
    significant_df$Description,
    levels = significant_df$Description
  )

  significant_plot <- ggplot(
    significant_df,
    aes(
      x = Description,
      y = NES,
      fill = plot_fill
    )
  ) +
    geom_col(
      width = 0.75,
      color = "black",
      linewidth = 0.25
    ) +
    geom_hline(
      yintercept = 0,
      linetype = "dashed",
      linewidth = 0.5,
      color = "black"
    ) +
    coord_flip() +
    scale_fill_gradient(
      name = expression(-log[10]("adjusted p-value")),
      low = "#fc9272",
      high = "#99000d"
    ) +
    labs(
      title = "Significant Myogenic Gene Ontology Terms",
      subtitle = paste(
        "Adjusted p-value ≤ 0.05;",
        "positive NES: fast_deg;",
        "negative NES: no_deg"
      ),
      x = "Gene Ontology Biological Process",
      y = "Normalized Enrichment Score (NES)"
    ) +
    theme_classic(base_size = 11) +
    theme(
      axis.text.y = element_text(size = 8),
      plot.title = element_text(
        face = "bold",
        hjust = 0.5
      ),
      plot.subtitle = element_text(
        size = 9,
        hjust = 0.5
      ),
      legend.position = "right"
    )

  print(significant_plot)

  plot_height <- max(
    5,
    0.35 * nrow(significant_df)
  )

  #ggsave(
  #  "fast_deg_vs_no_deg_myogenic_GO_08062026_significant_pathways.pdf",
  #  plot = significant_plot,
  #  width = 10,
  #  height = plot_height
  #)

  #ggsave(
  #  "fast_deg_vs_no_deg_myogenic_GO_08062026_significant_pathways.png",
  #  plot = significant_plot,
  #  width = 10,
  #  height = plot_height,
  #  dpi = 300
  #)

} else {
  message(
    "No myogenic pathways have p.adjust <= 0.05."
  )
}

############################################################################################################################################################################################################################################################################################################


# ============================================================
# Top 12 significant pathways - Bubble plot
# Size = absolute NES
# Color = adjusted p-value
# ============================================================

# Select up to 12 FDR-significant terms with the largest absolute NES.
# This is a descriptive figure subset, not a new statistical test.

top12_df <- significant_df %>%
  mutate(
    abs_NES = abs(NES),
    log10_padj = -log10(pmax(p.adjust, 1e-300))
  ) %>%
  arrange(desc(abs_NES)) %>%
  slice_head(n = 12) %>%
  arrange(NES)

# Order pathways by NES
top12_df$Description <- factor(
  top12_df$Description,
  levels = top12_df$Description
)


# ============================================================
# Bubble plot
# ============================================================

if (nrow(top12_df) > 0) {

top12_bubble_plot <- ggplot(
  top12_df,
  aes(
    x = NES,
    y = Description
  )
) +

  geom_point(
    aes(
      size = abs_NES,
      color = log10_padj
    ),
    alpha = 0.9
  ) +

  # Color = statistical significance
  scale_color_gradient(
    low = "#FEE0D2",
    high = "#B30000",
    name = expression(-log[10]("adjusted p-value"))
  ) +

  # Circle size = absolute NES
  scale_size_continuous(
    name = "|NES|",
    range = c(4, 11)
  ) +

  # Extra space to prevent circles from being clipped
  scale_x_continuous(
    expand = expansion(mult = c(0.10, 0.10))
  ) +

  labs(
    title = "Top 12 Myogenic Gene Ontology Terms",
    x = "Normalized Enrichment Score (NES)",
    y = NULL
  ) +

  theme_classic(base_size = 12) +

  theme(
    axis.text.y = element_text(
      size = 10,
      color = "black"
    ),

    axis.text.x = element_text(
      size = 10,
      color = "black"
    ),

    axis.title.x = element_text(
      size = 11,
      margin = margin(t = 8)
    ),

    axis.line = element_line(
      linewidth = 0.6,
      color = "black"
    ),

    axis.ticks = element_line(
      linewidth = 0.5,
      color = "black"
    ),

    plot.title = element_text(
      face = "bold",
      size = 14,
      hjust = 0.5,
      margin = margin(b = 15)
    ),

    legend.position = "right",

    legend.title = element_text(
      size = 10
    ),

    legend.text = element_text(
      size = 9
    ),

    plot.margin = margin(
      t = 15,
      r = 20,
      b = 10,
      l = 10
    )
  )

print(top12_bubble_plot)


# ============================================================
# Save
# ============================================================

ggsave(
  "fast_deg_vs_no_deg_myogenic_GO_08062026_top12_bubble.pdf",
  plot = top12_bubble_plot,
  width = 9,
  height = 6
)


} else {
  message("No significant myogenic pathways: skipping top-12 bubble plot.")
}

# Record software versions used for manuscript reproducibility.
writeLines(capture.output(sessionInfo()),
           "fast_deg_vs_no_deg_myogenic_GO_08062026_sessionInfo.txt")
