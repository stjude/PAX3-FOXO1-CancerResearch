# =============================================================================
# Single-cell multiome (RNA + ATAC) analysis of P3F and untreated samples
# Journal code supplement | Original workflow retained with annotations
# =============================================================================
# HPC ENVIRONMENT (original commands preserved below):
#   module load conda3/202311
#   conda activate seurat403
#   bsub -R "rusage[mem=150000]" -q large_mem Rscript <script.R>
# NOTE: The original script also refers to R/4.4.1. Record the actual R and
#       package versions from the environment in which figures were generated.
# INPUTS:
#   - GRCh38 gene annotation GTF at gtf_path
#   - merged Seurat multiome RDS, and several intermediate RDS checkpoints
#   - fragment files referenced by sample_dirs (verify relative paths)
# WORKFLOW:
#   1. Import gene annotation and merged multiome Seurat object
#   2. Calculate RNA/ATAC QC metrics and filter cells
#   3. RNA normalization, PCA/UMAP and CSS batch integration
#   4. ATAC TF-IDF, LSI and CSS batch integration
#   5. Weighted nearest-neighbor (WNN) integration and visualization
#   6. WNN cluster 6/14 subsetting, reclustering and marker analysis
#   7. Export figures and tabular marker results
# IMPORTANT: The original code contains commented-out saveRDS() calls and
# subsequent readRDS() calls for those files. These checkpoints must already
# exist from a prior run, or be explicitly saved before a complete fresh run.
# Original thresholds, reductions, libraries, labels and plot aesthetics are
# preserved. Comments mark potential reproducibility issues for verification.
# =============================================================================

#module load conda3/202311
#conda activate seurat403
#!/usr/bin/env Rscript
#bsub -R "rusage[mem=150000]" -q large_mem Rscript merge_scMultiome_analysis_standard_03312025.R

# Load required libraries
###https://github.com/quadbio/scMultiome_analysis_vignette/blob/main/Tutorial.md ####https://www.cell.com/cell/fulltext/S0092-8674(25)00387-3
#!/usr/bin/env Rscript
#R/4.4.1
# Load required libraries
library(Seurat)
library(Signac)
library(dplyr)
library(ggplot2)
library(rtracklayer)
library(glmGamPoi)
library(patchwork)
library(GenomicRanges)
library(hdf5r)
library(Matrix)
library(mixtools)
library(simspec)
library(SeuratObject)  
# Set the random seed before stochastic dimensionality reduction/clustering.
# Results can still depend on Seurat, UMAP and numerical library versions.
set.seed(1234)

# ============================
# 1. Load and Process GTF File
# ============================
gtf_path <- "work_gft_file"  # Adjust this to the path of your GTF file, the file name need to be end with '.gtf'
# Input annotation must be available on the HPC filesystem.
if (!file.exists(gtf_path)) stop("Missing gene annotation GTF: ", gtf_path)

gtf_data <- rtracklayer::import(gtf_path)
library(GenomicRanges)
gene_annotations <- subset(gtf_data, type == "gene")

# Example of creating a simpler dataframe with gene ID and gene name
library(dplyr)
annotations <- GRanges(
  seqnames = seqnames(gene_annotations),
  ranges = ranges(gene_annotations),
  strand = strand(gene_annotations),
  gene_id = mcols(gene_annotations)$gene_id,
  gene_name = mcols(gene_annotations)$gene_name
)
summary(annotations)
head(annotations)
###start  from########seurat_multiome_object_merged_04232025.rds
# Print completion message
#message("Analysis completed successfully. Merged object saved to seurat_multiome_object_merged_03312025.rds")

                                            
####Quality control##                                            
#     VlnPlot(seurat,
#        features = c("nFeature_RNA",
#                     "percent.mt",
#                     "nFeature_ATAC",
#                     "nucleosome_signal"),
 #       ncol = 5,
#        pt.size = 0)     
                                  
#set the cutoffs for each metric to exclude the outlier cells.       

# This is a pre-merged input; sample-level Cell Ranger preprocessing and the
# initial merge are not performed in this script.

seurat_obj <- readRDS("seurat_multiome_object.rds")

# Quick check: is it a Seurat object?
class(seurat_obj)
Assays(seurat_obj)
head(rownames(seurat_obj[["RNA"]]))
head(rownames(seurat_obj[["ATAC"]])) 
Fragments(seurat_obj[["ATAC"]])
Annotation(seurat_obj[["ATAC"]]) <- annotations
Annotation(seurat_obj[["ATAC"]])

seurat <- seurat_obj  

#######Reassign Fragments by Sample After Merging##

# Set ATAC as the default assay
DefaultAssay(seurat) <- "ATAC"

# These are sample-relative paths; confirm the working directory and the
# existence of fragments before running ATAC QC. The frags vector below is
# constructed but is not explicitly reassigned to the Seurat object here.

sample_dirs = c(
    Day0 = "Day0_mcherryLTR_no_ERCC_10times/outs",
    Day5 = "Day5_mcherryLTR_no_ERCC_10times/outs",
    Day7P3F = "Day7_P3F_mcherryLTR_no_ERCC_10times/outs",
    Day7UT = "Day7_UT_mcherryLTR_no_ERCC_10times/outs",
    Day9P3F = "Day9_P3F_mcherryLTR_no_ERCC_10times/outs",
    Day9UT = "Day9_UT_mcherryLTR_no_ERCC_10times/outs",
    Day11P3F = "Day11_P3F_mcherryLTR_no_ERCC_10times/outs",
    Day11UT = "Day11_UT_mcherryLTR_no_ERCC_10times/outs",
    Day15P3F = "P3F_15d_P3F_mcherryLTR_no_ERCC_10times/outs",
    Day15UT = "UT_15d_mcherryLTR_no_ERCC_10times/outs"
  )
# Reconstruct named list of fragment file paths
frags <- setNames(
  file.path(sample_dirs, "atac_fragments.tsv.gz"),
  names(sample_dirs)
)

# Loop through each sample and assign fragments to matching cells

seurat <- NucleosomeSignal(seurat)
#seurat <- TSSEnrichment(seurat)
seurat[["percent.mt"]] <- PercentageFeatureSet(seurat, pattern = "^MT-")   
 
#########################QC####################################

seurat <- PercentageFeatureSet(seurat, pattern = "^MT-", col.name = "percent.mt", assay = "RNA")
seurat <- NucleosomeSignal(seurat, assay = "ATAC")
seurat <- TSSEnrichment(seurat, assay = "ATAC")

pdf(file = paste0("QC_ALL_merged_P3F_UT_volin_plots_", Sys.Date(), ".pdf"), width = 12, height = 8)

VlnPlot(seurat,
        features = c("nFeature_RNA",
                     "percent.mt",
                     "nFeature_ATAC",
                     "TSS.enrichment",
                     "nucleosome_signal"),
        ncol = 5,
        pt.size = 0)

dev.off()

####filter################                     
# ORIGINAL QC FILTERS (strict inequalities):
# RNA features: 300 < nFeature_RNA < 10000; mitochondrial fraction < 30%;
# ATAC features: 1000 < nFeature_ATAC < 40000;
# nucleosome signal < 7. TSS.enrichment filtering is disabled in original.

seurat <- subset(seurat,
  subset = nFeature_RNA > 300 &
    nFeature_RNA < 10000 &
    percent.mt < 30 &
    nFeature_ATAC > 1000 &
    nFeature_ATAC < 40000 &
    #TSS.enrichment > 1 &
    nucleosome_signal < 7
)
#############################################

my_colors <- c(
  "Day0"      = "#00441b",
  "Day5"      = "#74c476",
  
  "Day7P3F"   = "#FFE4E1",  # 
  "Day7UT"    = "#9ecae1",  # blue
  
  "Day9P3F"   = "#FA8072",  # orange-pink
  "Day9UT"    = "#4292c6",  # sky blue
  
  "Day11P3F"  = "#A52A2A",  # purple
  "Day11UT"   = "#08519c",  # 
  
  "Day15P3F"  = "#FF0000",  # red
  "Day15UT"   = "#08306b"   # 
)

#####################Bi-modal integrative analysis of the RNA-ATAC scMultiome data######################
library(simspec)

#######################################################
#Analysis on the RNA assay##########

DefaultAssay(seurat) <- "RNA"

Layers(seurat[["RNA"]])
seurat[["RNA"]] <- JoinLayers(seurat[["RNA"]])


seurat <- NormalizeData(seurat) %>%
  FindVariableFeatures(nfeatures = 3000) %>%
  CellCycleScoring(s.features = cc.genes.updated.2019$s.genes,
                   g2m.features = cc.genes.updated.2019$g2m.genes) %>%
  ScaleData() %>%
  RunPCA(npcs = 50) %>%
  RunUMAP(dims = 1:20, reduction.name = "umap_rna", reduction.key = "UMAPRNA_")
####################figures#########################################
library(ggplot2)
library(patchwork)

# Start PDF
pdf(file = paste0("Feature_RNAseq_Plots_ALL_merged_P3F_UT_filtered_", Sys.Date(), ".pdf"), width = 12, height = 14)

# Plot 1: DimPlot with custom colors
p1 <- DimPlot(seurat,
              group.by = "orig.ident",
              reduction = "umap_rna",
              cols = my_colors,
              label = TRUE, repel = TRUE) & NoAxes()

# Plot 2: Loop over each gene to apply consistent scaling + red
genes <- c("mcheeryLTR","PRDM12","POU4F1","MYOD1","PITX3","PAX5","EBF3","PAX3","FOXO1")

gene_plots <- lapply(genes, function(g) {
  FeaturePlot(seurat, features = g, reduction = "umap_rna", order = TRUE,
              min.cutoff = 0, max.cutoff = 3) +
    scale_color_gradientn(colors = c("lightgrey", "#FF0000")) +
    ggtitle(g) +
    NoLegend() + 
    NoAxes()
})

# Combine all plots
final_plot <- p1 / wrap_plots(gene_plots, ncol = 3)

# Print to PDF
print(final_plot)

# Close PDF
dev.off()


######################batch effect normalization######################
library(simspec)
# CSS: cluster similarity spectrum; orig.ident is the batch/sample label.
# Retain cluster_resolution and reduction names for manuscript consistency.

seurat <- cluster_sim_spectrum(seurat,
                               label_tag = "orig.ident",
                               cluster_resolution = 0.6,
                               reduction.name = "css_rna",
                               reduction.key = "CSSRNA_")


css_embed <- Embeddings(seurat, "css_rna")                             
seurat <- subset(seurat, cells = rownames(css_embed)[complete.cases(css_embed)])

seurat <- RunUMAP(seurat,
                  reduction = "css_rna",
                  dims = 1:ncol(Embeddings(seurat,"css_rna")),
                  reduction.name = "umap_css_rna",
                  reduction.key = "UMAPCSSRNA_")
pdf(file=paste('Feature_RNAseq_Plots_ALL_merged_P3F_UT_norm_Batch_Effect_filtered_', Sys.Date(), '.pdf', sep=""),width = 12, height = 14)

#p1 <- DimPlot(seurat, group.by = "orig.ident", reduction = "umap_css_rna") & NoAxes()
#p1 <- DimPlot(seurat,
#              group.by = "orig.ident",
#              reduction = "umap_css_rna",
#              cols = my_colors,
#              label = TRUE, repel = TRUE) & NoAxes()

#p2 <- FeaturePlot(seurat,
#                  c("mcheeryLTR","PRDM12","POU4F1","MYOD1","PITX3","PAX5","EBF3","PAX3","FOXO1"),
#                  reduction = "umap_css_rna") & NoAxes() & NoLegend()
#p1 | p2          

p1 <- DimPlot(seurat,
              group.by = "orig.ident",
              reduction = "umap_css_rna",
              cols = my_colors,
              label = TRUE, repel = TRUE) & NoAxes()

# Plot 2: Loop over each gene to apply consistent scaling + red
g <- c("mcheeryLTR","PRDM12","POU4F1","MYOD1","PITX3","PAX5","EBF3","PAX3","FOXO1")

gene_plots <- lapply(genes, function(g) {
  FeaturePlot(seurat, features = g, reduction = "umap_css_rna", order = TRUE,
              min.cutoff = 0, max.cutoff = 3) +
    scale_color_gradientn(colors = c("lightgrey", "#FF0000")) +
    ggtitle(g) +
    #NoLegend() + ###add scale bar
    NoAxes()
})

# Combine all plots
final_plot <- p1 / wrap_plots(gene_plots, ncol = 3)

# Print to PDF
print(final_plot)                                                                       
dev.off()

#########################

seurat <- FindNeighbors(seurat,
                        reduction = "css_rna",
                        dims = 1:ncol(Embeddings(seurat,"css_rna"))) %>%
  FindClusters(resolution = 0.2)

DE_cl_rna <- presto::wilcoxauc(seurat, "RNA_snn_res.0.2")
top_markers <- DE_cl_rna %>%
  filter(logFC > log(1.2) &
         auc > 0.7 &
         padj < 0.01 &
         pct_in - pct_out > 30 &
         pct_out < 30) %>%
  group_by(group) %>%
  top_n(1, wt = auc)

pdf(file=paste('Feature_RNAseq_Plots_ALL_merged_P3F_UT_norm_Batch_Effect_cluster_filtered_', Sys.Date(), '.pdf', sep=""),width = 12, height = 14)

p1 <- DimPlot(seurat,
              group.by="RNA_snn_res.0.2",
              #cols = my_colors,
              reduction="umap_css_rna", label=T) & NoAxes() & NoLegend()
p1
p2 <- FeaturePlot(seurat,
                  features = unique(top_markers$feature),
                  reduction="umap_css_rna",
                  order = T,
                  ncol=3) & NoAxes() & NoLegend()
                  

p2

genes <- c("mcheeryLTR","PRDM12","POU4F1","MYOD1","PITX3","PAX5","EBF3","PAX3","FOXO1")

p3 <- FeaturePlot(seurat,
                  c("mcheeryLTR","PRDM12","POU4F1","MYOD1","PITX3","PAX5","EBF3","PAX3","FOXO1"),
                  reduction = "umap_css_rna",order = TRUE,
              min.cutoff = 0, max.cutoff = 3) +
                  scale_color_gradientn(colors = c("lightgrey", "#FF0000")) +
   				   ggtitle(genes) +
                   NoAxes() +
                   NoLegend()
final_plot <- p1 / wrap_plots(p3, ncol = 3)                  

print(final_plot)  

dev.off()


#saveRDS(seurat, file = "seurat_multiome.rds") ####save seurat object in case###
###################################################                                         
#Analysis on the ATAC assay##########                                   
#Analysis on the ATAC assay##########   
# CHECKPOINT DEPENDENCY: the preceding saveRDS() command is commented out.
# Ensure this exact intermediate file exists or uncomment the matching save.

if (!file.exists("seurat_multiome.rds")) {
  # Minimal fresh-run fallback: save the current Seurat object at this checkpoint.
  saveRDS(seurat, file = "seurat_multiome.rds")
}
seurat_obj <- readRDS("seurat_multiome.rds")

# Quick check: is it a Seurat object?
class(seurat_obj)
Assays(seurat_obj)
head(rownames(seurat_obj[["RNA"]]))
head(rownames(seurat_obj[["ATAC"]])) 
seurat <- seurat_obj  
#######################################################################

DefaultAssay(seurat) <- "ATAC"
seurat <- FindTopFeatures(seurat, min.cutoff = 50)
seurat <- RunTFIDF(seurat, method = 1) ## Normalization
seurat <- RunSVD(seurat, n = 50) ###Linear dimension reduction

##Non-linear dimension reduction with UMAP for visualization

library(simspec)
seurat <- cluster_sim_spectrum(seurat,
                               label_tag = "orig.ident",
                               use_dr = "lsi",
                               dims_use = 2:30,
                               cluster_resolution = 0.6,
                               reduction.name = "css_atac",
                               reduction.key = "CSSATAC_")
                               
seurat <- RunUMAP(seurat,
                  reduction = "css_atac",
                  dims = 1:ncol(Embeddings(seurat,"css_atac")),
                  reduction.name = "umap_css_atac",
                  reduction.key = "UMAPCSSATAC_")
my_colors <- c(
  "Day0"      = "#00441b",
  "Day5"      = "#74c476",
  
  "Day7P3F"   = "#FFE4E1",  # 
  "Day7UT"    = "#9ecae1",  # blue
  
  "Day9P3F"   = "#FA8072",  # orange-pink
  "Day9UT"    = "#4292c6",  # sky blue
  
  "Day11P3F"  = "#A52A2A",  # purple
  "Day11UT"   = "#08519c",  # 
  
  "Day15P3F"  = "#FF0000",  # red
  "Day15UT"   = "#08306b"   # 
)
pdf(file=paste('Feature_Plots_ALL_merged_P3F_UT_ATAC_cluster_genes_expression_filtered_', Sys.Date(), '.pdf', sep=""),width = 14, height = 16)
g <- c("mcheeryLTR","PRDM12","POU4F1","MYOD1","PITX3","PAX5","EBF3","PAX3","FOXO1","DMRTA2")
###visualize and compare the results with RNA####
DefaultAssay(seurat) <- "RNA"
Reduce("|", lapply(c("umap_css_atac"), function(dr){
  p1 <- DimPlot(seurat,
                group.by = "orig.ident",
                cols = my_colors, label = TRUE, repel = TRUE,
                reduction = dr) & NoAxes()
                
  p2 <- FeaturePlot(seurat,
                    features = g,
                    reduction = dr, min.cutoff = 0, max.cutoff = 3)+
                    scale_color_gradientn(colors = c("lightgrey", "#FF0000")) +
    				ggtitle(g)+
                    NoAxes() +
                    NoLegend()
  p1 / p2
}))

dev.off()


###################
######Bi-modal integrative analysis of the RNA-ATAC scMultiome data#############################
# WNN integrates CSS RNA and CSS ATAC embeddings; the original full
# dimensionality of each CSS embedding is used here.

seurat <- FindMultiModalNeighbors(seurat,
                                  reduction.list = list("css_rna", "css_atac"),
                                  dims.list = list(1:ncol(Embeddings(seurat,"css_rna")),
                                                   1:ncol(Embeddings(seurat,"css_atac"))),
                                  modality.weight.name = c("RNA.weight","ATAC.weight"),
                                  verbose = TRUE)


# Run WNN-UMAP and clustering
seurat <- RunUMAP(seurat, 
                 nn.name = "weighted.nn",
                 reduction.name = "wnn.umap",  # Explicit name for WNN UMAP
                 reduction.key = "wnnUMAP_")  # Set unique key

seurat <- FindClusters(seurat, 
                      graph.name = "wsnn",
                      resolution = 0.3,
                      algorithm = 1)  # Use Louvain algorithm

# Generate plots with proper WNN visualization
my_colors <- c(
  "Day0"      = "#00441b",
  "Day5"      = "#74c476",
  
  "Day7P3F"   = "#FFE4E1",  # 
  "Day7UT"    = "#9ecae1",  # blue
  
  "Day9P3F"   = "#FA8072",  # orange-pink
  "Day9UT"    = "#4292c6",  # sky blue
  
  "Day11P3F"  = "#A52A2A",  # purple
  "Day11UT"   = "#08519c",  # 
  
  "Day15P3F"  = "#FF0000",  # red
  "Day15UT"   = "#08306b"   # 
)

# Base plots
p1 <- DimPlot(seurat, 
              group.by = "orig.ident", 
              cols = my_colors, 
              label = TRUE, 
              repel = TRUE,
              reduction = "wnn.umap", 
              shuffle = TRUE) + 
  NoAxes() +
  ggtitle("Sample Origin")

p2 <- DimPlot(seurat, 
              group.by = "wsnn_res.0.3",
              reduction = "wnn.umap",
              label = TRUE,
              repel = TRUE) +  
  NoAxes() +
  ggtitle("WNN Clusters (res=0.3)")

p3 <- FeaturePlot(seurat,
                  features = c("mcheeryLTR","PRDM12","POU4F1","MYOD1","PITX3","PAX5","EBF3","PAX3","FOXO1"),
                  reduction = "wnn.umap",
                  blend = FALSE,
                  order = TRUE,
                  combine = FALSE,
                  cols = c("lightgrey", "#FF0000"),
                  min.cutoff = 0,
                  max.cutoff = 3) %>% 
  lapply(function(x) x + NoAxes() + NoLegend()) %>% 
  patchwork::wrap_plots(ncol = 5)

# Add a new plot: highlight clusters 6 and 14, grey the rest
highlight_clusters <- c(6, 14)
all_clusters <- sort(unique(Idents(seurat)))
highlight_colors <- setNames(
  rep("#bdbdbd", length(all_clusters)),
  all_clusters
)
highlight_colors[as.character(highlight_clusters)] <- c("#e31a1c", "#1f78b4")  # Bright red and blue

p4 <- DimPlot(seurat, 
              group.by = "wsnn_res.0.3", 
              reduction = "wnn.umap", 
              cols = highlight_colors,
              label = FALSE, 
              repel = TRUE) + 
  NoAxes() + 
  ggtitle("Highlight: Clusters 6 & 14")

# Combine everything
combined_plot <- (p1 | p2 | p4) / p3 +
  patchwork::plot_annotation(title = "WNN Analysis of Multiome Data")

# Save as PDF
ggsave(filename = paste0("WNN_Bi-modal_RNA-ATAC_scMultiome_Analysis_ALL_merged_filtered_res_03_", Sys.Date(), ".pdf"),
       plot = combined_plot,
       width = 28, height = 18, units = "in")

##################count cells in each cluster####

Idents(seurat) <- "wsnn_res.0.3"

# Count cells in each cluster
cluster_counts <- table(Idents(seurat))
cluster_counts
# Convert to a sorted data frame
cluster_counts_df <- as.data.frame(cluster_counts)
colnames(cluster_counts_df) <- c("Cluster", "Cell_Count")
cluster_counts_df <- cluster_counts_df[order(as.numeric(as.character(cluster_counts_df$Cluster))), ]
print(cluster_counts_df)



###################################################
#library(ggspatial)
# Create the feature plot with gray-to-red gradient (0-3 range)
#p <- FeaturePlot(seurat,
#                features = c("mcheeryLTR","PRDM12","POU4F1","MYOD1","PITX3","PAX5","EBF3","PAX3","FOXO1"),
#                reduction = "wnn.umap",
#                cols = c("grey", "red"),  # Color scheme
#                min.cutoff = 0,          # Minimum value
#                max.cutoff = 3,          # Maximum value
#                order = TRUE) +           # Plot expressing cells on top
#  NoAxes() +
#  NoLegend()

# Add scale bar (adjust parameters as needed)
#p <- p + 
#  annotation_scale(
#    location = "br",          # Position: bottom-right
#    pad_x = unit(0.2, "cm"),  # Padding from edge
#    pad_y = unit(0.5, "cm"),  # Padding from bottom
#    style = "bar",            # Bar style
#    width_hint = 0.2          # Relative width of the bar
#  )

# Display plot
#print(p)


##############save seurat object############################################
#saveRDS(seurat, file = "seurat_multiome.rds")

#################################################################
######################figure generation###########################################
#################################################################
# CHECKPOINT DEPENDENCY: the preceding final saveRDS() is commented out.
# This read resumes from a separately generated/previously saved object.

seurat_obj <- readRDS("seurat_multiome.rds")

# Quick check: is it a Seurat object?
class(seurat_obj)
Assays(seurat_obj)
#head(rownames(seurat_obj[["RNA"]]))
#head(rownames(seurat_obj[["ATAC"]])) 
seurat <- seurat_obj  


####################################################
my_colors <- c(
  "Day0"      = "#00441b",
  "Day5"      = "#74c476",
  
  "Day7P3F"   = "#FFE4E1",  # 
  "Day7UT"    = "#9ecae1",  # blue
  
  "Day9P3F"   = "#FA8072",  # orange-pink
  "Day9UT"    = "#4292c6",  # sky blue
  
  "Day11P3F"  = "#A52A2A",  # purple
  "Day11UT"   = "#08519c",  # 
  
  "Day15P3F"  = "#FF0000",  # red
  "Day15UT"   = "#08306b"   # 
)
g <- c("mcheeryLTR","PRDM12","POU4F1","MYOD1","PITX3","PAX5","EBF3","PAX3","FOXO1")

# Set Day0 to its assigned color, and everything else to "#bdbdbd"
library(ggplot2)

# Define the groups you want to highlight
highlight_days <- c("Day0", "Day5", "Day7P3F", "Day9P3F", "Day11P3F", "Day15P3F")

# Grab all groups from orig.ident
all_groups <- levels(seurat$orig.ident)

# Loop through each group and plot
for (day in highlight_days) {
  
  # Define colors: all gray, except highlight
  highlight_colors <- setNames(rep("#bdbdbd", length(all_groups)), all_groups)
  highlight_colors[day] <- my_colors[day]
  
  # Separate cells
  highlight_cells <- colnames(seurat)[seurat$orig.ident == day]
  background_cells <- setdiff(Cells(seurat), highlight_cells)
  
  # Get UMAP coordinates
  umap <- Embeddings(seurat, "wnn.umap")
  bg_df <- as.data.frame(umap[background_cells, ])
  hl_df <- as.data.frame(umap[highlight_cells, ])
  colnames(bg_df) <- colnames(hl_df) <- c("UMAP_1", "UMAP_2")
  
  # Create plot
  p <- ggplot() +
    geom_point(data = bg_df, aes(x = UMAP_1, y = UMAP_2),
               color = "gray80", alpha = 0.25, size = 0.8) +
    geom_point(data = hl_df, aes(x = UMAP_1, y = UMAP_2),
               color = my_colors[day], size = 1.4, alpha = 1) +
    theme_void() +
    ggtitle(paste0(day, " Highlighted")) +
    theme(plot.title = element_text(hjust = 0.5))
  
  # Save
  pdf(file = paste0("WNN_Bi-modal_RNA-ATAC_scMultiome_Analysis_ALL_merged_Highlighted_", day, "_filtered_", Sys.Date(), ".pdf"),
      width = 14, height = 16)
  print(p)
  dev.off()
}

##############################highlight as same color#######################################
##############################highlight as same color#######################################
# Plot###################day0##########################
my_colors <- c(
  "Day0"      = "#fb8072",
  "Day5"      = "#fb8072",
  "Day7P3F"   = "#fb8072",  # 
  "Day9P3F"   = "#fb8072",  # 
  "Day11P3F"  = "#fb8072",  # 
  "Day15P3F"  = "#fb8072"  #
)

# Ensure orig.ident is a factor
seurat$orig.ident <- factor(seurat$orig.ident)
all_groups <- levels(seurat$orig.ident)

# Build color vector: grey for all, salmon for Day0
highlight_colors <- setNames(rep("#bdbdbd", length(all_groups)), all_groups)
highlight_colors["Day0"] <- "#fb8072"  # Salmon tone

# Plot
pdf(file = paste0("WNN_Bi-modal_RNA-ATAC_scMultiome_Analysis_ALL_merged_Highlighted_same_color_Day0_filtered_", Sys.Date(), ".pdf"),
    width = 14, height = 16)

p1 <- DimPlot(seurat, 
              group.by = "orig.ident", 
              reduction = "wnn.umap", 
              cols = highlight_colors, 
              label = TRUE, repel = TRUE, 
              shuffle = TRUE) + 
  NoAxes() +
  ggtitle("Day0 Highlighted in Salmon")

print(p1)
dev.off()
#####day5###
highlight_colors <- setNames(rep("#bdbdbd", length(all_groups)), all_groups)
highlight_colors["Day5"] <- "#fb8072"

# Plot
pdf(file = paste0("WNN_Bi-modal_RNA-ATAC_scMultiome_Analysis_ALL_merged_Highlighted_same_color_Day5_filtered_", Sys.Date(), ".pdf"),
    width = 14, height = 16)

p1 <- DimPlot(seurat, 
              group.by = "orig.ident", 
              reduction = "wnn.umap", 
              cols =  highlight_colors, 
              label = TRUE, repel = TRUE, 
              shuffle = TRUE) + 
  NoAxes() +
  ggtitle("Day5 Highlighted in Salmon")

print(p1)
dev.off()
#####
#####day7P3F###
highlight_colors <- setNames(rep("#bdbdbd", length(all_groups)), all_groups)
highlight_colors["Day7P3F"] <-"#fb8072"

# Plot
pdf(file = paste0("WNN_Bi-modal_RNA-ATAC_scMultiome_Analysis_ALL_merged_Highlighted_same_color_Day7P3F_filtered_", Sys.Date(), ".pdf"),
    width = 14, height = 16)

p1 <- DimPlot(seurat, 
              group.by = "orig.ident", 
              reduction = "wnn.umap", 
              cols = highlight_colors,  
              label = TRUE, repel = TRUE, 
              shuffle = TRUE) + 
  NoAxes() +
  ggtitle("Day7P3F Highlighted in Salmon")

print(p1)

dev.off()

#####day9P3F###
highlight_colors <- setNames(rep("#bdbdbd", length(all_groups)), all_groups)
highlight_colors["Day9P3F"] <- "#fb8072"

# Plot
pdf(file = paste0("WNN_Bi-modal_RNA-ATAC_scMultiome_Analysis_ALL_merged_Highlighted_same_color_Day9P3F_", Sys.Date(), ".pdf"),
    width = 14, height = 16)

p1 <- DimPlot(seurat, 
              group.by = "orig.ident", 
              reduction = "wnn.umap", 
              cols = highlight_colors,  
              label = TRUE, repel = TRUE, 
              shuffle = TRUE) + 
  NoAxes() +
  ggtitle("Day9P3F Highlighted in Salmon")

print(p1)

dev.off()

#####day11P3F###
highlight_colors <- setNames(rep("#bdbdbd", length(all_groups)), all_groups)
highlight_colors["Day11P3F"] <- "#fb8072"

# Plot
pdf(file = paste0("WNN_Bi-modal_RNA-ATAC_scMultiome_Analysis_ALL_merged_Highlighted_same_color_Day11P3F_filtered_", Sys.Date(), ".pdf"),
    width = 14, height = 16)

p1 <- DimPlot(seurat, 
              group.by = "orig.ident", 
              reduction = "wnn.umap", 
              cols = highlight_colors, 
              label = TRUE, repel = TRUE, 
              shuffle = TRUE) + 
  NoAxes() +
  ggtitle("Day11P3F Highlighted in Salmon")

print(p1)

dev.off()

#####day15P3F###
highlight_colors <- setNames(rep("#bdbdbd", length(all_groups)), all_groups)
highlight_colors["Day15P3F"] <- "#fb8072"

# Plot
pdf(file = paste0("WNN_Bi-modal_RNA-ATAC_scMultiome_Analysis_ALL_merged_Highlighted_same_color_Day15P3F_filtered_", Sys.Date(), ".pdf"),
    width = 14, height = 16)

p1 <- DimPlot(seurat, 
              group.by = "orig.ident", 
              reduction = "wnn.umap", 
              cols = highlight_colors, 
              label = TRUE, repel = TRUE, 
              shuffle = TRUE) + 
  NoAxes() +
  ggtitle("Day15P3F Highlighted in Salmon")

print(p1)

dev.off()


###############################re-cluster WNN cluster4 #####05-29-2025#########################################

seurat_obj <- readRDS("seurat_multiome.rds")

# Quick check: is it a Seurat object?
class(seurat_obj)
Assays(seurat_obj)
#head(rownames(seurat_obj[["RNA"]]))
#head(rownames(seurat_obj[["ATAC"]])) 
seurat <- seurat_obj  

Reductions(seurat)
# 1. Subset only cluster 4 cells from wsnn_res.0.2
# Original analysis targets WNN clusters 6 and 14 from resolution 0.3.
# These cluster IDs are dataset-specific and must match the saved object.

cluster6 <- subset(seurat, subset = wsnn_res.0.3 == 6)
cluster14 <- subset(seurat, subset = wsnn_res.0.3 == 14)



# Merge into one object
merged_subclusters <- merge(cluster6, y = cluster14, project = "Cluster6_14")
merged_subclusters$subcluster <- Idents(merged_subclusters)
# Normalize, scale, and find variable genes
merged_subclusters <- NormalizeData(merged_subclusters)
merged_subclusters <- FindVariableFeatures(merged_subclusters)
merged_subclusters <- ScaleData(merged_subclusters)
merged_subclusters <- RunPCA(merged_subclusters, verbose = FALSE)

# Visualize elbow to choose # of PCs 
#ElbowPlot(merged_subclusters)

# Find neighbors and clusters (resolution can be tweaked)
merged_subclusters <- FindNeighbors(merged_subclusters, dims = 1:20)
merged_subclusters <- FindClusters(merged_subclusters, resolution = 0.3)

# Run UMAP (you can switch to RunTSNE if you’re feeling edgy)
merged_subclusters <- RunUMAP(merged_subclusters, dims = 1:20)


merged_subclusters$subcluster <- Idents(merged_subclusters) ##Save cluster IDs as a subcluster identity
##UMAP by Subcluster
p1 <- DimPlot(merged_subclusters, reduction = "umap", group.by = "subcluster", label = TRUE, repel = TRUE) +
  ggtitle("Reclustering of WNN Clusters 6 + 14") +
  theme_minimal()

ggsave(filename = paste0("WNN_Cluster6_14_Reclustering_UMAP_", Sys.Date(), ".pdf"), plot = p1, width = 8, height = 6)

###UMAP by Original Sample Identity

merged_subclusters$subcluster <- Idents(merged_subclusters)
p1 <- DimPlot(merged_subclusters, reduction = "umap", group.by = "wsnn_res.0.3", label = TRUE, repel = TRUE) +
  ggtitle("Reclustering of WNN Clusters 6 + 14") +
  theme_minimal()

ggsave(filename = paste0("WNN_Cluster6_14_Reclustering_UMAP_primer_clsuter_trakcing_", Sys.Date(),".pdf"), plot = p1, width = 8, height = 6)
###Gene Expression FeaturePlots

genes_of_interest <- c("mcheeryLTR","PRDM12","POU4F1","MYOD1","PITX3","PAX5","EBF3","PAX3","FOXO1")

for (gene in genes_of_interest) {
  # Get UMAP and gene expression
  umap_df <- as.data.frame(Embeddings(merged_subclusters, "umap"))
  expr_vals <- FetchData(merged_subclusters, vars = gene)
  plot_df <- cbind(umap_df, Expression = expr_vals[[gene]])
  colnames(plot_df)[1:2] <- c("UMAP_1", "UMAP_2")
  
  # Order so low expression is plotted first, high last
  plot_df <- plot_df[order(plot_df$Expression), ]

  # Plot: low = gray, high = red
  p <- ggplot(plot_df, aes(x = UMAP_1, y = UMAP_2, color = Expression)) +
    geom_point(size = 1.2) +
    scale_color_gradient(low = "gray80", high = "red") +
    ggtitle(paste("Gene Expression:", gene)) +
    theme_void() +
    theme(plot.title = element_text(hjust = 0.5))

  ggsave(filename = paste0("WNN_Cluster6_14_", gene, "_FeaturePlot_", Sys.Date(), ".pdf"),
         plot = p, width = 7, height = 6)
}

####Marker Gene Discovery

merged_subclusters <- JoinLayers(merged_subclusters)

# Then do DE
markers_6_14 <- FindAllMarkers(merged_subclusters,
                               assay = "RNA",
                               only.pos = TRUE,
                               min.pct = 0.25,
                               logfc.threshold = 0.25)

write.table(markers_6_14,
            file = paste0("Markers_WNN_Cluster6_14_RNAonly_", Sys.Date(), ".txt"),
            sep = "\t", row.names = FALSE, quote = FALSE)

# Peek at results
head(markers_6_14)


#######################Cell type gene/peak marker identification and visualization of the chromatin accessibility profiles#################
library(presto)

DefaultAssay(merged_subclusters) <- "RNA"
DE_ct <- wilcoxauc(merged_subclusters, "subcluster", seurat_assay = "RNA")
top_markers_ct <- DE_ct %>%
  filter(abs(logFC) > log(1.2) &
         padj < 0.01 &
         auc > 0.65 &
         pct_in - pct_out > 30 &
         pct_out < 20) %>%
  group_by(group) %>%
  top_n(10, wt = auc)

top_markers_ct



write.table(top_markers_ct,
            file = paste0("top_markers_merged_subclusters_Cluster6_14_RNAonly_", Sys.Date(), ".txt"),
            sep = "\t", row.names = FALSE, quote = FALSE)

######################################################
#saveRDS(merged_subclusters, file = "seurat_ATAC.rds")


# CHECKPOINT DEPENDENCY: the preceding saveRDS() for this reclustered
# object is commented out; the file must already exist to continue.

if (!file.exists("seurat_ATAC.rds")) {
  # Minimal fresh-run fallback for the cluster 6/14 subcluster checkpoint.
  saveRDS(merged_subclusters, file = "seurat_ATAC.rds")
}
seurat_obj <- readRDS("seurat_ATAC.rds")

# Quick check: is it a Seurat object?
class(seurat_obj)
Assays(seurat_obj)
#head(rownames(seurat_obj[["RNA"]]))
#head(rownames(seurat_obj[["ATAC"]])) 
seurat <- seurat_obj  

Reductions(seurat)


my_colors <- c(
  "Day0"      = "#00441b",
  "Day5"      = "#74c476",
  
  "Day7P3F"   = "#FFE4E1",  # 
  "Day7UT"    = "#9ecae1",  # blue
  
  "Day9P3F"   = "#FA8072",  # orange-pink
  "Day9UT"    = "#4292c6",  # sky blue
  
  "Day11P3F"  = "#A52A2A",  # purple
  "Day11UT"   = "#08519c",  # 
  
  "Day15P3F"  = "#FF0000",  # red
  "Day15UT"   = "#08306b"   # 
)
g <- c("mcheeryLTR","PRDM12","POU4F1","MYOD1","PITX3","PAX5","EBF3","PAX3","FOXO1")

# Set Day0 to its assigned color, and everything else to "#bdbdbd"
library(ggplot2)

# Define the groups you want to highlight
highlight_days <- c("Day0", "Day5", "Day7P3F", "Day9P3F", "Day11P3F", "Day15P3F")

# Grab all groups from orig.ident
all_groups <- levels(seurat$orig.ident)

# Loop through each group and plot
for (day in highlight_days) {
  
  # Define colors: all gray, except highlight
  highlight_colors <- setNames(rep("#bdbdbd", length(all_groups)), all_groups)
  highlight_colors[day] <- my_colors[day]
  
  # Separate cells
  highlight_cells <- colnames(seurat)[seurat$orig.ident == day]
  background_cells <- setdiff(Cells(seurat), highlight_cells)
  
  # Get UMAP coordinates
  umap <- Embeddings(seurat, "umap")
  bg_df <- as.data.frame(umap[background_cells, ])
  hl_df <- as.data.frame(umap[highlight_cells, ])
  colnames(bg_df) <- colnames(hl_df) <- c("UMAP_1", "UMAP_2")
  
  # Create plot
  p <- ggplot() +
    geom_point(data = bg_df, aes(x = UMAP_1, y = UMAP_2),
               color = "gray80", alpha = 0.6, size = 0.8) +
    geom_point(data = hl_df, aes(x = UMAP_1, y = UMAP_2),
               color = my_colors[day], size = 1.4, alpha = 1) +
    theme_void() +
    ggtitle(paste0(day, " Highlighted")) +
    theme(plot.title = element_text(hjust = 0.5))
  
  # Save
  pdf(file = paste0("WNN_Bi-modal_RNA-ATAC_scMultiome_Analysis_ALL_merged_Highlighted_", day, "_filtered_ONLY_cluster6_14_", Sys.Date(), ".pdf"),
      width = 14, height = 16)
  print(p)
  dev.off()
}

# Reproducibility metadata for the environment in which the script was run.
writeLines(capture.output(sessionInfo()),
           "merge_scMultiome_analysis_sessionInfo.txt")
