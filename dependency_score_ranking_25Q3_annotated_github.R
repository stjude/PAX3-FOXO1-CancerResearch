# =============================================================================
# PAX3 and FOXO1 dependency ranking in DepMap 25Q3
# =============================================================================
# Purpose:
#   Rank cell lines by PAX3 or FOXO1 Chronos gene-effect score and highlight
#   selected rhabdomyosarcoma (RMS) cell lines in separate PDF scatter plots.
#
# Inputs (expected in the working directory unless otherwise specified):
#   1. CRISPRGeneEffect_25Q3.csv: DepMap 25Q3 Chronos gene-effect matrix.
#      An alternative input path may be supplied as the first command argument.
#   2. CRISPR_(DepMap_Public_25Q2+Score,_Chronos)_subsetted.csv:
#      Older 25Q2 file used ONLY for cell-line display names and lineage.
#      Verify that ModelIDs and metadata are appropriate for the 25Q3 dataset.
#
# Outputs:
#   PAX3_dependency_highlighted_RMS_DepMap_Public_25Q3_<date>_swapped.pdf
#   FOXO1_dependency_highlighted_RMS_DepMap_Public_25Q3_<date>_swapped.pdf
#
# Run:
#   Rscript dependacy_score_ranking_25Q3_11112026_geneeffect.R [gene_effect.csv]
#
# Dependencies: ggrepel, ggplot2, dplyr, readr, tidyr, forcats, stringr
# Notes:
#   More negative Chronos scores indicate stronger gene dependency.
#   Ranks are assigned in ascending score order (rank 1 = most negative).
#   The blue dashed line denotes a score of zero, not a validated cutoff.
#   The fixed x-axis limits (-2.5 to 1.5) can omit out-of-range points.
# =============================================================================

# Environment-specific example: module load R/4.3.0

library(ggrepel)
library(ggplot2)
library(dplyr)
library(readr)
library(tidyr)
library(forcats)
library(stringr)
# Load the full gene-effect matrix; retain original gene symbols (no name repair).
# 25Q3 raw DepMap file: first column = ModelID (ACH-xxxx), genes named "PAX3 (5077)"
# Values are Chronos gene effect scores (more negative = more dependent)
args <- commandArgs(trailingOnly = TRUE)
infile <- if (length(args) >= 1) args[1] else "CRISPRGeneEffect_25Q3.csv"   # 25Q3 Chronos gene effect
metafile <- "CRISPR_(DepMap_Public_25Q2+Score,_Chronos)_subsetted.csv"  # 25Q2 annotation source
data <- read.csv(infile, check.names = FALSE)
colnames(data)[1] <- "depmap_id"
colnames(data) <- sub(" \\([0-9]+\\)$", "", colnames(data))   # "PAX3 (5077)" -> "PAX3"
stopifnot("PAX3" %in% colnames(data), "FOXO1" %in% colnames(data))

# Cell-line names / lineage are absent from the raw matrix; use 25Q3 annotations.
# The fixed colClasses vector assumes the original subsetted CSV column layout.
# Check the file schema before replacing this metadata input.
meta <- read.csv(metafile,
                 colClasses = c(rep("character", 7), rep("NULL", 17916))) %>%
  select(depmap_id, cell_line_display_name, lineage_2)
data <- left_join(data, meta, by = "depmap_id") %>%
  mutate(cell_line_display_name = coalesce(cell_line_display_name, depmap_id),
         lineage_2 = coalesce(lineage_2, "Unknown"))

# Selected RMS lines are matched by display name (not ModelID).
highlight_cells <- c("CW9019", "JR", "RH28", "RH4", "RHJT", "SCMCRM2", "RH30","RH41")

# PAX3: rank all cell lines from most negative to most positive score.
# NA values, if present, are ordered last by arrange().
pax3_df <- data %>%
  select(depmap_id, cell_line_display_name, lineage_2, PAX3) %>%
  mutate(
    highlight = if_else(cell_line_display_name %in% highlight_cells, "RMS", "Other")
  ) %>%
  arrange(PAX3) %>%
  mutate(rank = row_number())

# -----------------------------
# Plot with score on x-axis and rank on y-axis
# -----------------------------
p <- ggplot() +
  # Background (all other cell lines)
  geom_point(data = filter(pax3_df, highlight == "Other"),
             aes(x = PAX3, y = rank),
             color = "gray", alpha = 0.6, size = 2.5) +

  # Highlight RMS cell lines
  geom_point(data = filter(pax3_df, highlight == "RMS"),
             aes(x = PAX3, y = rank),
             color = "red", size = 2.5) +

  # Add labels for highlighted RMS lines
  geom_text_repel(data = filter(pax3_df, highlight == "RMS"),
                  aes(x = PAX3, y = rank, label = cell_line_display_name),
                  size = 3, max.overlaps = 15) +

  # Zero-effect reference line (not a dependency threshold)
  geom_vline(xintercept = 0, linetype = "dashed", color = "blue", linewidth = 0.6) +

  labs(
    title = "PAX3 Dependency Score (Chronos, 25Q3)",
    subtitle = "Highlighted RMS cell lines: CW9019, JR, RH28, RH4, RHJT, SCMCRM2, RH30,RH41",
    x = "Chronos PAX3 Score",
    y = "Cell Line Rank (by PAX3 dependency)"
  ) +
  theme_minimal() +
  xlim(-2.5, 1.5)+  # Keep original plotting range; points outside are dropped
  theme(
    panel.grid = element_blank(),
    axis.line = element_line(color = "black"),
    axis.ticks = element_line(color = "black")
  )
# Reverse rank axis so rank 1 (strongest dependency) appears at the top.
p <- p + scale_y_reverse()
# -----------------------------
# Export an 8 x 8 inch PDF to the current working directory
# -----------------------------
ggsave(
  filename = paste0("PAX3_dependency_highlighted_RMS_DepMap_Public_25Q3_", Sys.Date(), "_swapped.pdf"),
  plot = p,
  width = 8,
  height = 8
)


# =============================================================================
# FOXO1: repeat the same ranking and visualization for FOXO1.
# =============================================================================

FOXO1_df <- data %>%
  select(depmap_id, cell_line_display_name, lineage_2, FOXO1) %>%
  mutate(
    highlight = if_else(cell_line_display_name %in% highlight_cells, "RMS", "Other")
  ) %>%
  arrange(FOXO1) %>%
  mutate(rank = row_number())

# -----------------------------
# Plot with score on x-axis and rank on y-axis
# -----------------------------
p <- ggplot() +
  # Background (all other cell lines)
  geom_point(data = filter(FOXO1_df, highlight == "Other"),
             aes(x = FOXO1, y = rank),
             color = "gray", alpha = 0.6, size = 2.5) +

  # Highlight RMS cell lines
  geom_point(data = filter(FOXO1_df, highlight == "RMS"),
             aes(x = FOXO1, y = rank),
             color = "red", size = 2.5) +

  # Add labels for highlighted RMS lines
  geom_text_repel(data = filter(FOXO1_df, highlight == "RMS"),
                  aes(x = FOXO1, y = rank, label = cell_line_display_name),
                  size = 3, max.overlaps = 15) +

  # Zero-effect reference line (not a dependency threshold)
  geom_vline(xintercept = 0, linetype = "dashed", color = "blue", linewidth = 0.6) +

  labs(
    title = "FOXO1 Dependency Score (Chronos, 25Q3)",
    subtitle = "Highlighted RMS cell lines: CW9019, JR, RH28, RH4, RHJT, SCMCRM2, RH30,RH41",
    x = "Chronos FOXO1 Score",
    y = "Cell Line Rank (by FOXO1 dependency)"
  ) +
  theme_minimal() +
  xlim(-2.5, 1.5)+  # Keep original plotting range; points outside are dropped
  theme(
    panel.grid = element_blank(),
    axis.line = element_line(color = "black"),
    axis.ticks = element_line(color = "black")
  )
# Reverse rank axis so rank 1 (strongest dependency) appears at the top.
p <- p + scale_y_reverse()
# -----------------------------
# Export an 8 x 8 inch PDF to the current working directory
# -----------------------------
ggsave(
  filename = paste0("FOXO1_dependency_highlighted_RMS_DepMap_Public_25Q3_", Sys.Date(), "_swapped.pdf"),
  plot = p,
  width = 8,
  height = 8
)

