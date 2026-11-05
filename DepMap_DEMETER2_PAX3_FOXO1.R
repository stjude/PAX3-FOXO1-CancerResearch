# =============================================================================
# PAX3 and FOXO1 RNAi dependency rankings in DepMap cell lines
# Supplementary analysis script for manuscript reproducibility
# =============================================================================
# PURPOSE
#   Rank cell lines by DEMETER2 RNAi dependency scores for PAX3 and FOXO1,
#   highlighting the specified rhabdomyosarcoma (RMS) cell lines.
#
# INPUT (expected in the working directory)
#   RNAi_Achilles+DRIVE+Marcotte_DEMETER2_subsetted.csv
#   Required columns: depmap_id, cell_line_display_name, lineage_2, PAX3, FOXO1
#   The source data release and preprocessing should be documented separately
#   in the manuscript Methods / data availability statement.
#
# OUTPUT
#   One PDF ranking plot and one interactive HTML plot per gene.
#   Output names retain the original DepMap_Public_25Q2 designation.
#
# EXECUTION
#   On the analysis cluster, load the R module below, set the working
#   directory to the folder containing the CSV, then run this script.
#   Rscript dependacy_score_ranking_25Q2_09082026_journal_annotated.R
#
# INTERPRETATION
#   More negative DEMETER2 scores indicate stronger inferred dependency.
#   Rank 1 corresponds to the lowest score; the rank axis is reversed.
#   The dashed x = 0 line is a reference line, not a significance cutoff.
#   Fixed x limits (-2 to 1.5) are retained from the original figures;
#   points outside these limits are not displayed in the figures.
# =============================================================================

# module load R/4.3.0

library(ggrepel)
library(ggplot2)
library(dplyr)
library(readr)
library(tidyr)
library(forcats)
library(stringr)
library(plotly)   # for interactive plots
library(htmlwidgets)
# Fix the random seed for reproducible ggrepel label placement.
set.seed(2026)

# Read the full CSV. No normalization or transformation is applied here.
input_csv <- "RNAi_Achilles+DRIVE+Marcotte_DEMETER2_subsetted.csv"
if (!file.exists(input_csv)) stop("Missing input file: ", input_csv)
data <- read.csv(input_csv)
# Fail early if the input is missing any columns used by the analysis.
required_columns <- c("depmap_id", "cell_line_display_name", "lineage_2", "PAX3", "FOXO1")
stopifnot(all(required_columns %in% colnames(data)))
# Scores must be numeric for ordering and plotting.
stopifnot(is.numeric(data$PAX3), is.numeric(data$FOXO1))

# The original analysis ranks all rows, including any rows with missing scores.
# Verify that there are no missing scores before generating rank plots.
stopifnot(!anyNA(data$PAX3), !anyNA(data$FOXO1))
# Cell lines highlighted in red. All remaining lines are shown in grey.
highlight_cells <- c("CW9019", "JR", "RH28", "RH4", "RHJT", "SCMCRM2", "RH30","RH41")

# =============================================================================
# PAX3: sort DEMETER2 scores in ascending order and assign sequential ranks.
# =============================================================================
# Note: arrange(PAX3) places the lowest (strongest dependency) score first.
pax3_df <- data %>%
  select(depmap_id, cell_line_display_name, lineage_2, PAX3) %>%
  mutate(
    highlight = if_else(cell_line_display_name %in% highlight_cells, "RMS", "Other")
  ) %>%
  arrange(PAX3) %>%
  mutate(rank = row_number())

# -----------------------------
# Plot with axes swapped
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

  # Dashed zero reference line (not a statistical significance threshold)
  geom_vline(xintercept = 0, linetype = "dashed", color = "blue", linewidth = 0.6) +

  labs(
    title = "PAX3 RNAi_dependency Score (DEMETER2)",
    subtitle = "Highlighted RMS cell lines: CW9019, JR, RH28, RH4, RHJT, SCMCRM2, RH30,RH41",
    x = "DEMETER2 PAX3 RNAi dependency score",
    y = "Cell Line Rank (by PAX3 RNAi_dependency)"
  ) +
  theme_minimal() +
  xlim(-2, 1.5)+
  theme(
    panel.grid = element_blank(),
    axis.line = element_line(color = "black"),
    axis.ticks = element_line(color = "black")
  )
p <- p + scale_y_reverse()
# -----------------------------
# Save vector PDF for publication-quality figure reproduction
# -----------------------------
ggsave(
  filename = paste0("PAX3_RNAi_dependency_highlighted_RMS_DepMap_Public_25Q2_", Sys.Date(), "_swapped.pdf"),
  plot = p,
  width = 8,
  height = 8
)

# -----------------------------
# Interactive Plotly version (retained for exploratory review)
# -----------------------------
p_interactive <- ggplot(pax3_df, aes(x = PAX3, y = rank,
                                     text = paste0(
                                       "Cell line: ", cell_line_display_name,
                                       "<br>Lineage: ", lineage_2,
                                       "<br>PAX3 Score: ", round(PAX3, 3),
                                       "<br>Rank: ", rank
                                     ))) +
  geom_point(aes(color = highlight), size = 2.5, alpha = 0.8) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "blue") +
  scale_color_manual(values = c("Other" = "gray", "RMS" = "red")) +
  labs(
    title = "Interactive PAX3 RNAi_dependency (DEMETER2)",
    x = "DEMETER2 PAX3 RNAi dependency score",
    y = "Cell Line Rank"
  ) +
  xlim(-2, 1.5)+
  theme_minimal()
p_interactive <- p_interactive + scale_y_reverse()
# Convert to interactive
p_interactive <- ggplotly(p_interactive, tooltip = "text")

# Save interactive HTML
htmlwidgets::saveWidget(p_interactive,
                        file = paste0("PAX3_RNAi_dependency_highlighted_RMS_DepMap_Public_25Q2_", Sys.Date(), "_interactive.html"))

# =============================================================================
# FOXO1: repeat the identical ranking and visualization workflow.
# =============================================================================

FOXO1_df <- data %>%
  select(depmap_id, cell_line_display_name, lineage_2, FOXO1) %>%
  mutate(
    highlight = if_else(cell_line_display_name %in% highlight_cells, "RMS", "Other")
  ) %>%
  arrange(FOXO1) %>%
  mutate(rank = row_number())

# -----------------------------
# Plot with axes swapped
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

  # Dashed zero reference line (not a statistical significance threshold)
  geom_vline(xintercept = 0, linetype = "dashed", color = "blue", linewidth = 0.6) +

  labs(
    title = "FOXO1 RNAi_dependency Score (DEMETER2)",
    subtitle = "Highlighted RMS cell lines: CW9019, JR, RH28, RH4, RHJT, SCMCRM2, RH30,RH41",
    x = "DEMETER2 FOXO1 RNAi dependency score",
    y = "Cell Line Rank (by FOXO1 RNAi_dependency)"
  ) +
  theme_minimal() +
  xlim(-2, 1.5)+
  theme(
    panel.grid = element_blank(),
    axis.line = element_line(color = "black"),
    axis.ticks = element_line(color = "black")
  )
p <- p + scale_y_reverse()
# -----------------------------
# Save vector PDF for publication-quality figure reproduction
# -----------------------------
ggsave(
  filename = paste0("FOXO1_RNAi_dependency_highlighted_RMS_DepMap_Public_25Q2_", Sys.Date(), "_swapped.pdf"),
  plot = p,
  width = 8,
  height = 8
)

# -----------------------------
# Interactive Plotly version (retained for exploratory review)
# -----------------------------
p_interactive <- ggplot(FOXO1_df, aes(x = FOXO1, y = rank,
                                     text = paste0(
                                       "Cell line: ", cell_line_display_name,
                                       "<br>Lineage: ", lineage_2,
                                       "<br>FOXO1 Score: ", round(FOXO1, 3),
                                       "<br>Rank: ", rank
                                     ))) +
  geom_point(aes(color = highlight), size = 2.5, alpha = 0.8) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "blue") +
  scale_color_manual(values = c("Other" = "gray", "RMS" = "red")) +
  labs(
    title = "Interactive FOXO1 RNAi_dependency (DEMETER2)",
    x = "DEMETER2 FOXO1 RNAi dependency score",
    y = "Cell Line Rank"
  ) +
  xlim(-2, 1.5)+
  theme_minimal()
p_interactive <- p_interactive + scale_y_reverse()
# Convert to interactive
p_interactive <- ggplotly(p_interactive, tooltip = "text")

# Save interactive HTML
htmlwidgets::saveWidget(p_interactive,
                        file = paste0("FOXO1_RNAi_dependency_highlighted_RMS_DepMap_Public_25Q2_", Sys.Date(), "_interactive.html"))

# =============================================================================
# Reproducibility record: save R and package versions used for this run.
# This does not alter the plots or the underlying ranking analysis.
# =============================================================================
writeLines(capture.output(sessionInfo()), "DepMap_DEMETER2_sessionInfo.txt")

# Numerical rankings accompanying the PDF/HTML figures (no analysis changes).
write.table(pax3_df, "PAX3_DEMETER2_ranked_cell_lines.tsv", sep="\t", quote=FALSE, row.names=FALSE)
write.table(FOXO1_df, "FOXO1_DEMETER2_ranked_cell_lines.tsv", sep="\t", quote=FALSE, row.names=FALSE)
