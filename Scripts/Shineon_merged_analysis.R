#############################################################################################
############################################################################################
### Hemangiosarcoma Early Detection Test: Merged sample analysis
### Samples: see README.md
### Author: Grace Walker
### Date: March 18, 2026
#############################################################################################
#############################################################################################

#############################################################################################
# Debugging: 
# sample_id <- 'DHSA_q1016'
#############################################################################################

# Load libraries
library(optparse) # for parsing input
library(ggplot2) # for plotting
library(tidyverse) # for data manipulation
library(Seurat) # for Seurat processing
library(patchwork) # for plotting
library(scales)
library(clustree) # for clustering
library(celldex) # for reference datasets
library(SingleR) # for automated annotation
library(scran) # for normalization
library(EnhancedVolcano) # for dge visualization
library(ggpubr) # for boxplots
library(dittoSeq) # for dittobar plots
library(clusterProfiler) # for GO analysis
library(biomaRt) # for gene symbol conversions
library(enrichplot) # for pathway results visualizations
library(pheatmap) # for metacell heatmap
library(infercnv) # for cnv detection
library(scibet)
library(msigdbr)

# Params
options(future.globals.maxSize = 4 * 1024^3)  # Set to 4 GB
gc() # free up memory

# ------------------------------------------------------
# Set paths
# ------------------------------------------------------
projDir <- getwd()
objDir <- "Objects/"
resDir <- 'Figures/ISLB/'

# ------------------------------------------------------
# Read in processed data
# ------------------------------------------------------
# Read in sample list
samples <- readLines(paste0(projDir, '/inputs/samples.txt'))

# Set named color vector
custom_palette <- c('#8dd3c7', '#fb8072', '#bebada', '#fdb462', '#596bc7', '#bbe473', '#bc80bd', '#a3ceee', '#73b064', '#fccde5', '#c0511d', '#ffe954')
names(custom_palette) <- samples  

# Read in samples
objects <- c()
for (sample in samples) {
  s1 <- readRDS(paste0(objDir, sample, ".rds"))
  objects[[sample]] <- s1
}

# ------------------------------------------------------
# Or read in rds objects
# ------------------------------------------------------

# Flow cells only
s1.flow <- readRDS(glue::glue('{objDir}merged_flow_unintegrated.rds'))

# Flow cells, including Q4
s1.flow <- readRDS(glue::glue('{objDir}merged_flow_Q3Q4_filtered_processed.rds'))

# All sampled integrated
s1.merged <- readRDS(glue::glue('{objDir}merged_integrated.rds'))

#############################################################################################
# First looking only at merged flow cytometry cells
#############################################################################################
resDir <- paste0("/Figures/Aggregate_flow")

# Merge samples into single object
s1.flow <- merge(objects[[1]], y = objects[2:3], 
                add.cell.ids = names(objects[1:3]), project="Flow")

# ------------------------------------------------------
# Normalization & Clustering
# ------------------------------------------------------

# Create sub resDir
sub_resDir <- paste0(resDir,'/Clustering')
if (!dir.exists(sub_resDir)) {
  dir.create(sub_resDir, recursive=TRUE)
}
setwd(paste0(resDir, '/Clustering'))

### First pass: Analysis on unintegrated dataset
s1.flow.merged <- JoinLayers(s1.flow)

# Log normalization
s1.flow.merged <- NormalizeData(s1.flow.merged)

# Variable Features
s1.flow.merged <- FindVariableFeatures(s1.flow.merged, selection.method = "vst", nfeatures = 2000)

# Plot
top10 <- head(VariableFeatures(s1.flow.merged), 10)
plot1 <- VariableFeaturePlot(s1.flow.merged)
plot2 <- LabelPoints(plot = plot1, points = top10, repel = TRUE)
plot1+plot2
ggsave('top_variable_features.png', plot=plot1 + plot2, width = 10, height = 5, dpi=400)

# Scale
s1.flow.merged <- ScaleData(s1.flow.merged)

# PCA
s1.flow.merged <- RunPCA(s1.flow.merged)

# Elbow plot
ElbowPlot(s1.flow.merged, ndims = 20) # Elbow plot
ggsave('elbow_plot.png', width = 6, height = 5, dpi=400)

# Neighbors
s1.flow.merged <- FindNeighbors(s1.flow.merged, dims = 1:15)

# UMAP
s1.merged <- RunUMAP(s1.merged, dims = 1:15) # only do this once

# Clustering
dir.create('umaps')
setwd('umaps')

resolutions = c(0.05, 0.06, 0.07, 0.08, 0.09, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7)
for (res in resolutions){
  # Cluster
  s1.flow <- FindClusters(s1.flow, resolution=res, cluster.name=paste0('res',res)) # Setting smallest resolution
  # Plot UMAP
  dir.create('umaps')
  DimPlot(s1.flow, group.by = paste0('res',res), alpha = 0.7)
  ggsave(paste0('res', res, '.png'), width = 6, height = 5, dpi=400)
}


# Save progress
message("Clustering finished. Saving progress...")
saveRDS(s1.flow, paste0(objDir,'merged_flow_unintegrated.rds'))
message("Clustered object saved.")


# ------------------------------------------------------
# QC Plots -- Post Clustering
# ------------------------------------------------------
message("Generating QC plots after clustering...")
setwd(resDir)

FeaturePlot(s1.flow.merged, features='nFeature_RNA')
ggsave(paste('umap_nFeature.png', sep=""), width = 6, height = 5, dpi=400)

FeaturePlot(s1.flow.merged, features='nCount_RNA')
ggsave(paste('umap_nCount.png', sep=""), width = 6, height = 5, dpi=400)

FeaturePlot(s1.flow.merged, features='percent.mt')
ggsave(paste('umap_mt.png', sep=""), width = 6, height = 5, dpi=400)

# Plotting only Q1 / Q3 cells
DimPlot(s1.flow, group.by = "orig.ident", cols=custom_palette) + ggtitle('By Quadrant Sample')
ggsave(paste('umap_by_sample.png', sep=""), width = 6, height = 5, dpi=400)


# ------------------------------------------------------
# Marker Gene Plots
# ------------------------------------------------------
dir.create(paste0(resDir, '/Marker_genes'))
setwd(paste0(resDir, '/Marker_genes'))

# -----------------------------------------------------------
# Fixing plotting function to prevent error if gene not there
plot_features_safe <- function(obj, features, filename) {
  # Keep only genes present in the object
  valid_features <- features[features %in% rownames(obj)]
  # Warn if some are missing
  missing <- setdiff(features, valid_features)
  if (length(missing) > 0) {
    message("Missing genes: ", paste(missing, collapse = ", "))
  }
  # Skip if no valid genes
  if (length(valid_features) == 0) {
    message("No valid genes found. Skipping: ", filename)
    return(NULL)
  }
  # -----------------------------------------------------------
  
  # Plot and save
  p <- FeaturePlot(obj, features = valid_features)
  ggsave(filename, plot = p, width = 10, height = 5, dpi = 400)
}
# -----------------------------------------------------------

bcell_markers <- c('CD79A', 'CD79B', 'PAX5', 'CD19')
plot_features_safe(s1.flow.merged, bcell_markers, "umap_bcell_markers.png")

tcell_markers <- c('CD3E', 'CD3D', 'CD4', 'CD8A')
plot_features_safe(s1.flow.merged, tcell_markers, "umap_tcell_markers.png")

myeloid <- c('CD163', 'CD68', 'S100A8', 'CSF1R')
plot_features_safe(s1.flow.merged, myeloid, "umap_myeloid_markers.png")

prolif <- c('MKI67', 'TOP2A', 'CENPF','BUB1')
plot_features_safe(s1.flow.merged, prolif, "umap_prolif_markers.png")

stem <- c('CD34', 'CD117', 'SOX2', 'POU5F1')
plot_features_safe(s1.flow.merged, stem, "umap_stem_markers.png")

endo <- c('PECAM1', 'CD44')
plot_features_safe(s1.flow.merged, endo, "umap_endo_markers.png")

erythro <- c('CD71', 'CD36', 'CD235A', 'CD44', 'KLF1')
plot_features_safe(s1.flow.merged, erythro, "umap_erythro_markers.png")

# -----------------------------------------------------------
# SingleR annotations
# -----------------------------------------------------------
setwd(resDir)

DimPlot(s1.flow.merged, group.by='blue_raw') + ggtitle("Blue Encode Annotations")
ggsave(filename = paste0("umap_blue_endcode.png"),width = 6,height = 5, dpi=400)

DimPlot(s1.flow.merged, group.by='immgen_raw') + ggtitle("Immgen Annotations")
ggsave(filename = paste0("umap_immgen.png"),width = 6,height = 5, dpi=400)

DimPlot(s1.flow.merged, group.by='hpca_main_raw') + ggtitle("HPCA Annotations")
ggsave(filename = paste0("umap_hpca_main.png"),width = 6,height = 5, dpi=400)

# -----------------------------------------------------------
# Histograms of cell type predictions
# -----------------------------------------------------------
samples.use <- c("DHSA_q1016", "DHSA_q1019", "DHSA_q3016")
meta <- s1.flow@meta.data
meta.sub <- meta[meta$orig.ident %in% samples.use, ]

# Blue Encode
for (s in samples.use) {
  meta.sub <- meta[meta$orig.ident == s, ]
  p <- ggplot(meta.sub, aes(x = blue_pruned)) +
    geom_bar(aes(y = after_stat(prop), group = 1)) +
    ylab("Proportion") +
    xlab("Predicted Cell Types (Blue Encode)") +
    ggtitle(s) +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    scale_x_discrete(drop = FALSE)
  ggsave(filename = paste0("histogram_blue_", s, ".png"),plot = p,width = 5,height = 5, dpi=400)
}

# Immgen
for (s in samples.use) {
  meta.sub <- meta[meta$orig.ident == s, ]
  p <- ggplot(meta.sub, aes(x = immgen_pruned)) +
    geom_bar(aes(y = after_stat(prop), group = 1)) +
    ylab("Proportion") +
    xlab("Predicted Cell Types (Immgen)") +
    ggtitle(s) +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    scale_x_discrete(drop = FALSE)
  ggsave(filename = paste0("histogram_immgen_", s, ".png"),plot = p,width = 5,height = 5, dpi=400)
}

# ALL Q-CELLS COMBINED
# Blue encode
ggplot(meta, aes(x = blue_pruned)) +
  geom_bar(aes(y = after_stat(prop), group = 1)) +
  ylab("Proportion") +
  xlab("Predicted Cell Types (Blue Encode)") +
  ggtitle('All quadrant cells') +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  scale_x_discrete(drop = FALSE)
ggsave(filename = paste0("histogram_all_cells_blue.png"),width = 5,height = 5, dpi=400)


# Immgen
ggplot(meta, aes(x = immgen_pruned)) +
  geom_bar(aes(y = after_stat(prop), group = 1)) +
  ylab("Proportion") +
  xlab("Predicted Cell Types (Immgen)") +
  ggtitle('All quadrant cells') +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  scale_x_discrete(drop = FALSE)
ggsave(filename = paste0("histogram_all_cells_immgen.png"),width = 7,height = 5, dpi=400)


# ------------------------------------------------------
# Calculating Cluster DEGs, for:
## These will be exported to Marissa's LLM annotation tool
## Input for pathway analysis
## Used to supplemental manual cell type annotation
# ------------------------------------------------------
setwd('Figures/Aggregate_flow/DEGs/')

### DEGs by sample
# Set Idents
Idents(s1.flow) <- 'orig.ident'

# Calculate DEGs
sample_degs <- FindAllMarkers(s1.flow, only.pos=TRUE)

# Sort
sample_degs_sorted <- sample_degs %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 0.6, p_val_adj < 0.05) %>%
  arrange(desc(avg_log2FC), .by_group = TRUE)
# Get top 10
sample_degs_top10 <- sample_degs_sorted %>%
  slice_max(order_by = avg_log2FC, n = 10) %>%
  ungroup()

# Plot as a heatmap
expr_matrix <- GetAssayData(s1.flow, slot = "data")[sample_degs_top10$gene]

# Optional: order cells by cluster for grouping
cell_clusters <- s1.flow$orig.ident  # or your cluster column
cell_order <- order(cell_clusters)
expr_matrix <- expr_matrix[, cell_order]

# Create annotation for clusters
annotation_col <- data.frame(Cluster = cell_clusters[cell_order])
rownames(annotation_col) <- colnames(expr_matrix)

# Plot heatmap
pheatmap(
  expr_matrix,
  cluster_rows = TRUE,            # cluster genes
  cluster_cols = FALSE,           # keep cells in cluster order
  annotation_col = annotation_col,
  scale = "row",                  # normalize rows (genes) for visualization
  show_rownames = TRUE,
  show_colnames = FALSE,
  fontsize_row = 8
)

DoHeatmap(s1.flow, features = sample_degs_top10$gene)


# Save
write.table(sample_degs_sorted, file='sample_degs_sorted.tsv', quote=FALSE, sep='/t', row.names=FALSE)


### DEGs by cluster (res 0.5, 3 clusters)


### DEGs by cluster (res0.7, 4 clusters)


# ------------------------------------------------------
# DHSA_q3016 cells were predicted as endothelial by SciBet, but Erythrocytes / Basophils / Eosinophils by SingleR (Blue Encode & Immgen respectively)

# SciBet reference types: Astrocytes; B cell; DC; Endothelial; Epithelial; FGC; GABAergic neurons; H9 cells; HEK and 3T3 mix; HSCs; ILC; Macrophage; Mast; Microglia; Monocyte; Muscle; NK; Pancreatic islets; Plasma B; 
# Skeletal Muscle Myoblasts; Soma; T cell; embryonic stem cells; epithelial cells; foreskin fibroblast cells; hepatocytes; interneurons; neural progenitor cell; oligodendrocyte progenitor cell; preimplantation blastomere;

# SingleR is a much less robust reference
# These cells have very low nFeature and nCount values

resDir <- 'Figures/Aggregate_flow/Marker_genes/'
# (1a) Plot HBB, HBA1, HBA2 and other erythro marker genes

rownames(s1.flow)[grepl('HBB', rownames(s1.flow), ignore.case = TRUE)]
rownames(s1.flow)[grepl('HBA', rownames(s1.flow), ignore.case = TRUE)]

# None of these genes are even present in the dataset

# (1b) Plot endothelial markers (PECAM1, VWF, KDR)

genes_to_plot <- c('PECAM1', 'KDR')
for (gene in genes_to_plot) {
  p <- FeaturePlot(s1.flow, features=gene, shape.by='orig.ident', pt.size=1.9) # No expr, other genes not present
  p + scale_shape_manual(values = c(16, 4, 17))
  ggsave(glue::glue('{resDir}{gene}.png'), plot=p, dpi=400, height=5, width=6)
}

# (1c) Plot baso/eosino markers (CLC, PRG2, TPSAB1, MS4A2, CD123)
gene <- 'MS4A2'
p <- FeaturePlot(s1.flow, features=gene, shape.by='orig.ident', pt.size=1.9) # No expr, other genes not present
p + scale_shape_manual(values = c(16, 4, 17))
ggsave(glue::glue('{resDir}{gene}.png'), plot=p, dpi=400, height=5, width=6)


# (2) Plot raw nFeature / UMI distributions for these cells

resDir <- 'Figures/Aggregate_flow/'
VlnPlot(s1.flow, features = "nFeature_RNA", group.by = "orig.ident", cols = custom_palette,
        pt.size = 0) + geom_boxplot(width = 0.3) +
  ggtitle('nFeature (RNA)') +
  labs(fill = "Sample", x=NULL) +
  theme(legend.key.height = unit(0.7, "cm"))
ggsave(glue::glue('{resDir}violin_nFeature.png'), dpi=400, height=5, width=6)

VlnPlot(s1.flow, features = "nCount_RNA", group.by = "orig.ident", cols = custom_palette,
        pt.size = 0) + geom_boxplot(width = 0.3) +
  ggtitle('nCount (UMI)') +
  labs(fill = "Sample", x=NULL) +
  theme(legend.key.height = unit(0.7, "cm"))
ggsave(glue::glue('{resDir}violin_nCount.png'), dpi=400, height=5, width=6)


# (3) Calculate top differentially expressed genes, compared to q1019 and q1016 cells



# (4) Check prediction scores of erythrocyte cells in SingleR prediction - are the correlations low?

# Read in DHSA_q3016 object
DHSA_q3016 <- readRDS('Objects/DHSA_q3016.rds')
# Repeat for other quadrant cells
DHSA_q1016 <- readRDS('Objects/DHSA_q1016.rds')
DHSA_q1019 <- readRDS('Objects/DHSA_q1019.rds')


# Rerun SingleR

# Convert seurat object to sce object
integrated_sce <- as.SingleCellExperiment(DHSA_q3016)
integrated_sce <- as.SingleCellExperiment(DHSA_q1016)
integrated_sce <- as.SingleCellExperiment(DHSA_q1019)

# Ensure log normalized counts
integrated_sce <- logNormCounts(integrated_sce)

## Convert mouse gene names to uppercase
rownames(ref3) <- toupper(rownames(ref3))

# Subset to common genes
common2 <- intersect(rownames(integrated_sce),rownames(ref2)) 
common3 <- intersect(rownames(integrated_sce),rownames(ref3))

# Check common genes
length(common2)
length(common3)

# Subset
integrated_sce2 <- integrated_sce[common2,]
integrated_sce3 <- integrated_sce[common3,]


# Run SingleR with different reference datasets -- outputs dataframes
blue_results <- SingleR(test=integrated_sce2, ref=ref2, labels=ref2$label.main, assay.type.ref = "logcounts")
immgen_results <- SingleR(test=integrated_sce3, ref=ref3, labels=ref3$label.main, assay.type.ref = "logcounts")

# Compare to ensure results are the same
plotScoreHeatmap(blue_results)

# Plot Delta distributions
plotDeltaDistribution(blue_results, ncol = 3)
ggsave('Figures/DHSA_q3016/SingleR/delta_distributions_encode.png', dpi=400, height=6, width=7)
ggsave('Figures/DHSA_q1016/SingleR/delta_distributions_encode.png', dpi=400, height=6, width=7)
ggsave('Figures/DHSA_q1019/SingleR/delta_distributions_encode.png', dpi=400, height=6, width=7)


plotDeltaDistribution(immgen_results, ncol = 3)
ggsave('Figures/DHSA_q3016/SingleR/delta_distributions_immgen.png', dpi=400, height=6, width=7)
ggsave('Figures/DHSA_q1016/SingleR/delta_distributions_immgen.png', dpi=400, height=6, width=7)
ggsave('Figures/DHSA_q1019/SingleR/delta_distributions_immgen.png', dpi=400, height=6, width=7)


# (5) Run label transfer with a better reference?

# -----------------------------------------------------


#############################################################################################
# All samples in aggregate
#############################################################################################
resDir <- paste0("/projects/standard/modianoj/shared/walk1195/shineon/Figures/Aggregate")

# Merge samples into single object
s1.merged <- merge(objects[[1]], y = objects[2:length(objects)], 
                 add.cell.ids = names(objects), project="ShineOn")

# ------------------------------------------------------
# Normalization & Clustering
# ------------------------------------------------------
# Create sub resDir
sub_resDir <- paste0(resDir,'/Clustering')
if (!dir.exists(sub_resDir)) {
  dir.create(sub_resDir, recursive=TRUE)
}
setwd(paste0(resDir, '/Clustering'))

### First pass: Analysis on unintegrated dataset
s1.merged <- JoinLayers(s1)

# Log normalization
s1.merged <- NormalizeData(s1.merged)

# Variable Features
s1.merged <- FindVariableFeatures(s1.merged, selection.method = "vst", nfeatures = 3000)

# Plot
top10 <- head(VariableFeatures(s1.merged), 10)
plot1 <- VariableFeaturePlot(s1.merged)
plot2 <- LabelPoints(plot = plot1, points = top10, repel = TRUE)
plot1+plot2
ggsave('top_variable_features.png', plot=plot1 + plot2, width = 10, height = 5, dpi=400)

# Scale
s1.merged <- ScaleData(s1.merged)

# PCA
s1.merged <- RunPCA(s1.merged)

# Elbow plot
ElbowPlot(s1.merged, ndims = 40) # Elbow plot
ggsave('elbow_plot.png', width = 6, height = 5, dpi=400)

# Neighbors & UMAP 
pc_iterations <- c(15,20,25,30)
for (n_pcs in pc_iterations) {
  # Neighbors
  s1.merged <- FindNeighbors(s1.merged, dims = 1:n_pcs)
  # UMAP
  s1.merged <- RunUMAP(s1.merged, dims = 1:n_pcs) # only do this once
  # Plot
  FeaturePlot(s1.merged, reduction = "umap", features = 'nFeature_RNA', alpha = 0.7) + ggtitle(glue::glue('{n_pcs} PCs'))
  ggsave(paste0(n_pcs,'_pcs.png'), width = 6, height = 5, dpi=400)
}

# Using 25 pcs as baseline
s1.merged <- FindNeighbors(s1.merged, dims = 1:25)
s1.merged <- RunUMAP(s1.merged, dims = 1:25) # only do this once

# Clustering
resolutions = c(0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.07, 0.08, 0.09, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5)
for (res in resolutions){
  # Cluster
  s1.merged <- FindClusters(s1.merged, resolution=res, cluster.name=paste0('res',res)) # Setting smallest resolution
  # Plot UMAP
  dir.create('umaps')
  DimPlot(s1.merged, reduction = "umap", group.by = paste0('res',res), alpha = 0.7)
  ggsave(paste0('umaps/clusters_', res, '.png'), width = 6, height = 5, dpi=400)
}

# Clustree to choose resolution
clusterings <- s1.merged@meta.data
clustree(clusterings, prefix = "res")
ggsave(paste('clustree_diagram.png', sep=""), width = 7, height = 10, dpi=400)



# Save progress
message("Clustering finished. Saving progress...")
saveRDS(s1.merged, paste0(objDir,'merged_unintegrated.rds'))
message("Clustered object saved.")

# ------------------------------------------------------
# QC Plots -- Post Clustering
# ------------------------------------------------------
message("Generating QC plots after clustering...")
setwd(resDir)

FeaturePlot(s1.merged, features='nFeature_RNA')
ggsave(paste('umap_nFeature.png', sep=""), width = 6, height = 5, dpi=400)

FeaturePlot(s1.merged, features='nCount_RNA')
ggsave(paste('umap_nCount.png', sep=""), width = 6, height = 5, dpi=400)

FeaturePlot(s1.merged, features='percent.mt')
ggsave(paste('umap_mt.png', sep=""), width = 6, height = 5, dpi=400)

DimPlot(s1.merged, group.by='orig.ident', cols=custom_palette, order=rev(samples), pt.size=0.001) + ggtitle('By Sample')
ggsave(paste('umap_by_sample.png', sep=""), width = 6, height = 5, dpi=400)

DimPlot(s1.merged, group.by='orig.ident', cols=custom_palette, order=rev(samples), split.by='orig.ident', ncol=4)
ggsave(paste('umap_by_sample_split.png', sep=""), width = 10, height = 8, dpi=400)

# Plotting only Q1 / Q3 cells
samples.use <- c("DHSA_q1016", "DHSA_q1019", "DHSA_q3016")
cells.use <- WhichCells(s1.merged, expression = orig.ident %in% samples.use)
DimPlot(s1.merged, group.by = "orig.ident", cells = cells.use, cols = "Set3", order=samples.use, alpha=0.3)
ggsave(paste('umap_q3_q1_cells_different_colors.png', sep=""), width = 6, height = 5, dpi=400)

DimPlot(s1.merged, group.by='orig.ident', cols='Set3', order=samples)
ggsave(paste('umap_by_sample_reversed.png', sep=""), width = 6, height = 5, dpi=400)

# ------------------------------------------------------
#  Marker Gene Plots
# ------------------------------------------------------
dir.create(paste0(resDir, '/Marker_genes'))
setwd(paste0(resDir, '/Marker_genes'))

# -----------------------------------------------------------
plot_features_safe <- function(obj, features, filename) {
  # Keep only genes present in the object
  valid_features <- features[features %in% rownames(obj)]
  # Warn if some are missing
  missing <- setdiff(features, valid_features)
  if (length(missing) > 0) {
    message("Missing genes: ", paste(missing, collapse = ", "))
  }
  # Skip if no valid genes
  if (length(valid_features) == 0) {
    message("No valid genes found. Skipping: ", filename)
    return(NULL)
  }
  # -----------------------------------------------------------
  
  # Plot and save
  p <- FeaturePlot(obj, features = valid_features)
  ggsave(filename, plot = p, width = 6, height = 5, dpi = 400)
}
# -----------------------------------------------------------

bcell_markers <- c('CD79A', 'CD79B', 'PAX5', 'CD19')
plot_features_safe(s1.merged, bcell_markers, "umap_bcell_markers.png")

tcell_markers <- c('CD3E', 'CD3D', 'CD4', 'CD8A')
plot_features_safe(s1.merged, tcell_markers, "umap_tcell_markers.png")

myeloid <- c('CD163', 'CD68', 'S100A8', 'CSF1R')
plot_features_safe(s1.merged, myeloid, "umap_myeloid_markers.png")

prolif <- c('MKI67', 'TOP2A', 'CENPF','BUB1')
plot_features_safe(s1.merged, prolif, "umap_prolif_markers.png")

stem <- c('CD34', 'CD117', 'SOX2', 'POU5F1')
plot_features_safe(s1.merged, stem, "umap_stem_markers.png")

# SingleR annotations
DimPlot(s1.merged, group.by='blue_raw')
DimPlot(s1.merged, group.by='immgen_raw')

# Plot histograms of cell type preds for each dataset -- blue encode
samples.use <- c("DHSA_q1016", "DHSA_q1019", "DHSA_q3016")
meta <- s1.merged@meta.data
meta.sub <- meta[meta$orig.ident %in% samples.use, ]

# Blue Encode
for (s in samples.use) {
  meta.sub <- meta[meta$orig.ident == s, ]
  p <- ggplot(meta.sub, aes(x = blue_raw)) +
    geom_bar(aes(y = after_stat(prop), group = 1)) +
    ylab("Proportion") +
    ggtitle(s) +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    scale_x_discrete(drop = FALSE)
  ggsave(filename = paste0("histogram_celltype_blue_", s, ".png"),plot = p,width = 5,height = 5, dpi=400)
}

# Immgen
for (s in samples.use) {
  meta.sub <- meta[meta$orig.ident == s, ]
  p <- ggplot(meta.sub, aes(x = immgen_raw)) +
    geom_bar(aes(y = after_stat(prop), group = 1)) +
    ylab("Proportion") +
    ggtitle(s) +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    scale_x_discrete(drop = FALSE)
  ggsave(filename = paste0("histogram_celltype_immgen_", s, ".png"),plot = p,width = 5,height = 5, dpi=400)
}

# ------------------------------------------------------
# Marker plots, split by sample
# ------------------------------------------------------
s1.merged <- readRDS(paste0(objDir,'merged_unintegrated.rds'))

genes_to_plot <- c('VIM', 'CD34', 'ITGB3', 'PECAM1', 'CD4', 'CD8A')

p <- FeaturePlot(s1.merged, features="PECAM1", split.by="orig.ident", slot="data",
                 pt.size=.1, alpha=0.7)
p + plot_layout(ncol=4, nrow=3)





#############################################################################################
# All samples, trying out not joining layers to see what happens
#############################################################################################
resDir <- 'Figures/Aggregate_integrated/'

# Merge samples into single object
s1.merged.unjoined <- merge(objects[[1]], y = objects[2:length(objects)], 
                   add.cell.ids = names(objects), project="ShineOn")

# ------------------------------------------------------
# Normalization & Clustering
# ------------------------------------------------------
# Create sub resDir
sub_resDir <- paste0(resDir,'/Clustering')
if (!dir.exists(sub_resDir)) {
  dir.create(sub_resDir, recursive=TRUE)
}
setwd(paste0(resDir, '/Clustering'))

# Log normalization
s1.merged.unjoined <- NormalizeData(s1.merged.unjoined)

# Variable Features
s1.merged.unjoined <- FindVariableFeatures(s1.merged.unjoined, selection.method = "vst", nfeatures = 3000)


# Scale
s1.merged.unjoined <- ScaleData(s1.merged.unjoined)

# PCA
s1.merged.unjoined <- RunPCA(s1.merged.unjoined)

# Elbow plot
ElbowPlot(s1.merged.unjoined, ndims = 40) # Elbow plot
ggsave('elbow_plot.png', width = 6, height = 5, dpi=400)

# Using 25 pcs as baseline
s1.merged.unjoined <- FindNeighbors(s1.merged.unjoined, dims = 1:25)
s1.merged.unjoined <- RunUMAP(s1.merged.unjoined, dims = 1:25) # only do this once

# Clustering
resolutions = c(0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.07, 0.08, 0.09, 0.1)
for (res in resolutions){
  # Cluster
  s1.merged.unjoined <- FindClusters(s1.merged.unjoined, resolution=res, cluster.name=paste0('res',res)) # Setting smallest resolution
  # Plot UMAP
  #dir.create('umaps')
  DimPlot(s1.merged.unjoined, reduction = "umap", group.by = paste0('res',res), alpha = 0.7)
  #ggsave(paste0('umaps/clusters_', res, '.png'), width = 6, height = 5, dpi=400)
}

# Save progress
message("Clustering finished. Saving progress...")
saveRDS(s1.merged, paste0(objDir,'merged_unintegrated.rds'))
message("Clustered object saved.")

# ------------------------------------------------------
# QC Plots -- Post Clustering
# ------------------------------------------------------
resDir <- 
setwd(resDir)

FeaturePlot(s1.merged.unjoined, features='nFeature_RNA')
ggsave(paste('umap_nFeature.png', sep=""), width = 6, height = 5, dpi=400)

FeaturePlot(s1.merged.unjoined, features='nCount_RNA')
ggsave(paste('umap_nCount.png', sep=""), width = 6, height = 5, dpi=400)

FeaturePlot(s1.merged.unjoined, features='percent.mt')
ggsave(paste('umap_mt.png', sep=""), width = 6, height = 5, dpi=400)

DimPlot(s1.merged.unjoined, group.by='orig.ident', cols=custom_palette, order=rev(samples), pt.size=0.001) + ggtitle('By Sample')
ggsave(paste('umap_by_sample.png', sep=""), width = 6, height = 5, dpi=400)

DimPlot(s1.merged.unjoined, group.by='orig.ident', cols=custom_palette, order=rev(samples), split.by='orig.ident', ncol=4)
ggsave(paste('umap_by_sample_split.png', sep=""), width = 10, height = 8, dpi=400)

# Plotting only Q1 / Q3 cells
samples.use <- c("DHSA_q1016", "DHSA_q1019", "DHSA_q3016")
cells.use <- WhichCells(s1.merged, expression = orig.ident %in% samples.use)
DimPlot(s1.merged, group.by = "orig.ident", cells = cells.use, cols = "Set3", order=samples.use, alpha=0.3)
ggsave(paste('umap_q3_q1_cells_different_colors.png', sep=""), width = 6, height = 5, dpi=400)

DimPlot(s1.merged, group.by='orig.ident', cols='Set3', order=samples)
ggsave(paste('umap_by_sample_reversed.png', sep=""), width = 6, height = 5, dpi=400)

# ------------------------------------------------------
#  Marker Gene Plots
# ------------------------------------------------------
dir.create(paste0(resDir, '/Marker_genes'))
setwd(paste0(resDir, '/Marker_genes'))

# -----------------------------------------------------------
plot_features_safe <- function(obj, features, filename) {
  # Keep only genes present in the object
  valid_features <- features[features %in% rownames(obj)]
  # Warn if some are missing
  missing <- setdiff(features, valid_features)
  if (length(missing) > 0) {
    message("Missing genes: ", paste(missing, collapse = ", "))
  }
  # Skip if no valid genes
  if (length(valid_features) == 0) {
    message("No valid genes found. Skipping: ", filename)
    return(NULL)
  }
  # -----------------------------------------------------------
  
  # Plot and save
  p <- FeaturePlot(obj, features = valid_features)
  ggsave(filename, plot = p, width = 6, height = 5, dpi = 400)
}
# -----------------------------------------------------------

bcell_markers <- c('CD79A', 'CD79B', 'PAX5', 'CD19')
plot_features_safe(s1.merged.unjoined, bcell_markers, "umap_bcell_markers.png")

tcell_markers <- c('CD3E', 'CD3D', 'CD4', 'CD8A')
plot_features_safe(s1.merged.unjoined, tcell_markers, "umap_tcell_markers.png")

myeloid <- c('CD163', 'CD68', 'S100A8', 'CSF1R')
plot_features_safe(s1.merged.unjoined, myeloid, "umap_myeloid_markers.png")

prolif <- c('MKI67', 'TOP2A', 'CENPF','BUB1')
plot_features_safe(s1.merged.unjoined, prolif, "umap_prolif_markers.png")

stem <- c('CD34', 'CD117', 'SOX2', 'POU5F1')
plot_features_safe(s1.merged.unjoined, stem, "umap_stem_markers.png")

# SingleR annotations
DimPlot(s1.merged, group.by='blue_raw')
ggsave(filename = paste0("umap_blue_encode.png"), width = 10, height = 8, dpi=400)

DimPlot(s1.merged, group.by='immgen_raw')
ggsave(filename = paste0("umap_immgen.png"), width = 6, height = 5, dpi=400)

# Plot histograms of cell type preds for each dataset -- blue encode
samples.use <- c("DHSA_q1016", "DHSA_q1019", "DHSA_q3016")
meta <- s1.merged@meta.data
meta.sub <- meta[meta$orig.ident %in% samples.use, ]

# Blue Encode
for (s in samples.use) {
  meta.sub <- meta[meta$orig.ident == s, ]
  p <- ggplot(meta.sub, aes(x = blue_raw)) +
    geom_bar(aes(y = after_stat(prop), group = 1)) +
    ylab("Proportion") +
    ggtitle(s) +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    scale_x_discrete(drop = FALSE)
  ggsave(filename = paste0("histogram_celltype_blue_", s, ".png"),plot = p,width = 5,height = 5, dpi=400)
}

# Immgen
for (s in samples.use) {
  meta.sub <- meta[meta$orig.ident == s, ]
  p <- ggplot(meta.sub, aes(x = immgen_raw)) +
    geom_bar(aes(y = after_stat(prop), group = 1)) +
    ylab("Proportion") +
    ggtitle(s) +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    scale_x_discrete(drop = FALSE)
  ggsave(filename = paste0("histogram_celltype_immgen_", s, ".png"),plot = p,width = 5,height = 5, dpi=400)
}

# ------------------------------------------------------
# Marker plots, split by sample
# ------------------------------------------------------
s1.merged <- readRDS(paste0(objDir,'merged_unintegrated.rds'))

genes_to_plot <- c('VIM', 'CD34', 'ITGB3', 'PECAM1', 'CD4', 'CD8A')

p <- FeaturePlot(s1.merged, features="PECAM1", split.by="orig.ident", slot="data",
                 pt.size=.1, alpha=0.7)
p + plot_layout(ncol=4, nrow=3)



#############################################################################################
# All samples integrated
#############################################################################################
resDir <- paste0("/Figures/Aggregate_integrated")

# Merge samples into single object
s1.merged.integrated <- merge(objects[[1]], y = objects[2:length(objects)], 
                            add.cell.ids = names(objects), project="ShineOn")

# Or read in object
s1.merged <- readRDS('Objects/merged_integrated.rds')

# ------------------------------------------------------
# Normalization & Clustering
# ------------------------------------------------------
# Create sub resDir
sub_resDir <- paste0(resDir,'/Clustering')
if (!dir.exists(sub_resDir)) {
  dir.create(sub_resDir, recursive=TRUE)
}
setwd(paste0(resDir, '/Clustering'))

# Split data
s1.merged[["RNA"]] <- split(s1.merged[["RNA"]], f = s1.merged$orig.ident)

# Run integration
s1.merged <- IntegrateLayers(object = s1.merged, method = HarmonyIntegration, orig.reduction = "pca", new.reduction = "harmony")

# Rejoin layers after integration
s1.merged[["RNA"]] <- JoinLayers(s1.merged[["RNA"]])

# Neighbors
s1.merged <- FindNeighbors(s1.merged, reduction = "harmony", dims = 1:25)

# UMAP
s1.merged <- RunUMAP(s1.merged, reduction = "harmony", dims = 1:25, reduction.name = 'umap.harmony')

# Clustering -- skipping for now
# dir.create('umaps')
resolutions = c(0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.07, 0.08, 0.09, 0.1, 0.2, 0.3,  0.4,  0.5)
for (res in resolutions){
  # Cluster
  s1.merged <- FindClusters(s1.merged, resolution=res, cluster.name=paste0('res',res)) # Setting smallest resolution
  # Plot UMAP
  DimPlot(s1.merged, reduction = "umap.harmony", group.by = paste0('res',res), alpha = 0.7)
  ggsave(paste0('umaps/clusters_', res, '.png'), width = 6, height = 5, dpi=400)
}

clusters <- as.character(s1.merged$res0.06)
celltype_vec <- cell_types[clusters]

# Some very crude probable cell type assignments:
# Using res 0.06
cell_types <- list(
  "0" = "Neutrophils",
  "1" = "T cells",
  "2" = "Monocytes",
  "3" = "B cells",
  "4" = "NK cells",
  "5" = "Neutrophils/monocytes",
  "6" = "Unknown",
  "7" = "DCs", 
  "8" = "DCs",
  "9" = "Eosinophils",
  "10" = "Unknown", 
  "11" = "Unknown")

s1.merged$cell_type <- cell_types[(s1.merged$res0.06)]

clusters <- as.character(s1$res0.06)

# Save progress
saveRDS(s1.merged, paste0(objDir,'merged_integrated.rds'))

# ------------------------------------------------------
# QC Plots -- Post Clustering
# ------------------------------------------------------
message("Generating QC plots after clustering...")
setwd(resDir)

FeaturePlot(s1.merged, features='nFeature_RNA', reduction = 'umap.harmony')
ggsave(paste('umap_nFeature_harmony.png'), width = 6, height = 5, dpi=400)

FeaturePlot(s1.merged, features='nCount_RNA', reduction = 'umap.harmony')
ggsave(paste('umap_nCount_harmony.png'), width = 6, height = 5, dpi=400)

FeaturePlot(s1.merged, features='percent.mt', reduction = 'umap.harmony')
ggsave(paste('umap_mt_harmony.png'), width = 6, height = 5, dpi=400)


# By sample
DimPlot(s1.merged, group.by='orig.ident', reduction = 'umap.harmony', cols=custom_palette, order=samples, pt.size=0.00001) + ggtitle('By Sample')
ggsave(paste('umap_by_sample_harmony.png'), width = 6, height = 5, dpi=400)

DimPlot(s1.merged, group.by='orig.ident', reduction = 'umap.harmony', cols=custom_palette, order=rev(samples), split.by='orig.ident', ncol=4)
ggsave(paste('umap_by_sample_split_harmony.png', sep=""), width = 10, height = 8, dpi=400)


# ------------------------------------------------------
#  Marker Gene Plots
# ------------------------------------------------------
dir.create(paste0(resDir, '/Marker_genes'))
setwd(paste0(resDir, '/Marker_genes'))

# -----------------------------------------------------------
plot_features_safe <- function(obj, features, filename) {
  # Keep only genes present in the object
  valid_features <- features[features %in% rownames(obj)]
  # Warn if some are missing
  missing <- setdiff(features, valid_features)
  if (length(missing) > 0) {
    message("Missing genes: ", paste(missing, collapse = ", "))
  }
  # Skip if no valid genes
  if (length(valid_features) == 0) {
    message("No valid genes found. Skipping: ", filename)
    return(NULL)
  }
  # -----------------------------------------------------------
  
  # Plot and save
  p <- FeaturePlot(obj, features = valid_features, reduction = 'umap.harmony')
  ggsave(filename, plot = p, width = 6, height = 5, dpi = 400)
}
# -----------------------------------------------------------

bcell_markers <- c('CD79A', 'CD79B', 'PAX5', 'CD19')
plot_features_safe(s1.merged, bcell_markers, "umap_bcell_markers_harmony.png")

tcell_markers <- c('CD3E', 'CD3D', 'CD4', 'CD8A')
plot_features_safe(s1.merged, tcell_markers, "umap_tcell_markers_harmony.png")

myeloid <- c('CD163', 'CD68', 'S100A8', 'CSF1R')
plot_features_safe(s1.merged, myeloid, "umap_myeloid_markers_harmony.png")

prolif <- c('MKI67', 'TOP2A', 'CENPF','BUB1')
plot_features_safe(s1.merged, prolif, "umap_prolif_markers_harmony.png")

stem <- c('CD34', 'CD117', 'SOX2', 'POU5F1')
plot_features_safe(s1.merged, stem, "umap_stem_markers_harmony.png")

# SingleR annotations
DimPlot(s1.merged, group.by='blue_raw', reduction = 'umap.harmony')
ggsave(filename = paste0("umap_blue_encode_harmony.png"), width = 10, height = 8, dpi=400)

DimPlot(s1.merged, group.by='immgen_raw', reduction = 'umap.harmony')
ggsave(filename = paste0("umap_immgen_harmony.png"), width = 6, height = 5, dpi=400)

### Redoing plots with updated colors ###
# Immgen
immgen_colors <- c("#1B9E77", "#D95F02", "#7570B3", "#E7298A", "#66A61E", "#E6AB02", "#A6761D", "#17BECF",
               "#A6CEE3", "#1F78B4", "#B2DF8A", "#33A02C", "#FB9A99", "#FF7F00", "#FDBF6F", "#E31A1C",
               "#CAB2D6", "#6A3D9A", "#FFFF99", "#B15928")
DimPlot(s1.merged, group.by='immgen_raw', reduction = 'umap.harmony', cols = immgen_colors) +
  labs(x = 'UMAP1', y = 'UMAP2') + ggtitle('Immgen Cell Types')
ggsave(filename = paste0("umap_immgen_harmony.png"), width = 6, height = 5, dpi=400)


# Blue encode
blue_colors <- c("#1B9E77", "#D95F02", "#7570B3", "#E7298A", "#66A61E", "#E6AB02", "#A6761D", "#17BECF",
               "#A6CEE3", "#1F78B4", "#B2DF8A", "#33A02C", "#FB9A99", "#FF7F00", "#FDBF6F", "#E31A1C",
               "#CAB2D6", "#6A3D9A", "#FFFF99", "#B15928", "#BC80BD", "#8DD3C7")
DimPlot(s1.merged, group.by='blue_raw', reduction = 'umap.harmony', cols = blue_colors) +
  labs(x = 'UMAP1', y = 'UMAP2') + ggtitle('Blue Encode Cell Types')
ggsave(filename = paste0("umap_blue_encode_harmony.png"), width = 10, height = 8, dpi=400)


# Plot histograms of cell type preds for each dataset -- blue encode
samples.use <- c("DHSA_q1016", "DHSA_q1019", "DHSA_q3016")
meta <- s1.merged@meta.data
meta.sub <- meta[meta$orig.ident %in% samples.use, ]

# Blue Encode
for (s in samples.use) {
  meta.sub <- meta[meta$orig.ident == s, ]
  p <- ggplot(meta.sub, aes(x = blue_raw)) +
    geom_bar(aes(y = after_stat(prop), group = 1)) +
    ylab("Proportion") +
    ggtitle(s) +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    scale_x_discrete(drop = FALSE)
  ggsave(filename = paste0("histogram_celltype_blue_", s, ".png"),plot = p,width = 5,height = 5, dpi=400)
}

# Immgen
for (s in samples.use) {
  meta.sub <- meta[meta$orig.ident == s, ]
  p <- ggplot(meta.sub, aes(x = immgen_raw)) +
    geom_bar(aes(y = after_stat(prop), group = 1)) +
    ylab("Proportion") +
    ggtitle(s) +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    scale_x_discrete(drop = FALSE)
  ggsave(filename = paste0("histogram_celltype_immgen_", s, ".png"),plot = p,width = 5,height = 5, dpi=400)
}

# ------------------------------------------------------
# Marker plots, split by sample
# ------------------------------------------------------

genes_to_plot <- c('VIM', 'CD34', 'ITGB3', 'PECAM1', 'CD4', 'CD8A')

for (gene in genes_to_plot) {
  df <- FetchData(s1.merged, vars = c(gene, "orig.ident", "umapharmony_1", "umapharmony_2"), slot='data')
  ggplot(df, aes(umapharmony_1, umapharmony_2, color = .data[[gene]])) +
    geom_point(size = 0.2) +
    facet_wrap(~orig.ident) +
    theme_classic() +
    labs(x='UMAP1', y='UMAP2') +
    scale_color_gradient(low = "grey90",high = "red3") +
    theme(strip.text =  element_text(face = "bold", size = 8), legend.title = element_text(face = "bold", size=12))
  ggsave(glue::glue('{resDir}Marker_genes/{gene}_by_sample.png'), dpi=400, height=6, width=7)
}


# What about together
for (gene in genes_to_plot) {
  FeaturePlot(s1.merged, features=gene) + labs(color='log2', x='UMAP1', y='UMAP2')
  ggsave(glue::glue('{resDir}Marker_genes/{gene}.png'), dpi=400, height=5, width=6)
}


# ------------------------------------------------------
# Plot barplots of:
    # Sample contributions to each SingleR cell group
    # Cell group contributions to each sample

# Immgen
# Get proportions
prop_df <- s1.merged@meta.data %>%
  group_by(orig.ident, immgen_pruned) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(orig.ident) %>%
  mutate(prop = n / sum(n))
# Manually order
prop_df$orig.ident <- factor(prop_df$orig.ident, levels = samples)

# Plot
my_colors <- c("#1B9E77", "#D95F02", "#7570B3", "#E7298A", "#66A61E", "#E6AB02", "#A6761D", "#17BECF",
  "#A6CEE3", "#1F78B4", "#B2DF8A", "#33A02C", "#FB9A99", "#FF7F00", "#FDBF6F", "#E31A1C",
  "#CAB2D6", "#6A3D9A", "#FFFF99", "#B15928")

ggplot(prop_df, aes(x = orig.ident, y = prop, fill = immgen_pruned)) +
  geom_bar(stat = "identity", position = "fill") +
  scale_fill_manual(values = my_colors) +
  ylab("Proportion") +
  xlab("Sample") +
  theme_classic(base_size=13) +
  labs(fill = 'Immgen Cell Type') +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.title = element_text(face = "bold"))
ggsave(glue::glue('{resDir}barplot_celltypes_by_sample_immgen.png'), dpi=400, width=9, height=6)

# Blue encode
# Get proportions
prop_df <- s1.merged@meta.data %>%
  group_by(orig.ident, blue_pruned) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(orig.ident) %>%
  mutate(prop = n / sum(n))
# Manually order
prop_df$orig.ident <- factor(prop_df$orig.ident, levels = samples)

# Plot
blue_cols <- c("#1B9E77", "#D95F02", "#7570B3", "#E7298A", "#66A61E", "#E6AB02", "#A6761D", "#17BECF",
               "#A6CEE3", "#1F78B4", "#B2DF8A", "#33A02C", "#FB9A99", "#FF7F00", "#FDBF6F", "#E31A1C",
               "#CAB2D6", "#6A3D9A", "#FFFF99", "#B15928", "#BC80BD", "#8DD3C7")

ggplot(prop_df, aes(x = orig.ident, y = prop, fill = blue_pruned)) +
  geom_bar(stat = "identity", position = "fill") +
  scale_fill_manual(values = blue_cols) +
  ylab("Proportion") +
  xlab("Sample") +
  theme_classic(base_size=13) +
  labs(fill = 'Blue Encode Cell Type') +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.title = element_text(face = "bold"))
ggsave(glue::glue('{resDir}barplot_celltypes_by_sample_encode.png'), dpi=400, width=9, height=6)


##################################################################
# Expression of oncogenes
##################################################################

FeaturePlot(s1.flow, features='PTEN')
FeaturePlot(s1.flow, features='TP53')
FeaturePlot(s1.flow, features='KIT')

VlnPlot(s1.merged, features='PTEN', group.by='orig.ident', pt.size = 0) + geom_boxplot(width = 0.3)
VlnPlot(s1.merged, features='KIT', group.by='orig.ident', pt.size = 0) + geom_boxplot(width = 0.3)
VlnPlot(s1.merged, features='TP53', group.by='orig.ident', pt.size = 0) + geom_boxplot(width = 0.3)


##################################################################
# Running SingleR with the SciBet reference
##################################################################

# Load pre-trained scibet model
model <- readr::read_csv("~/Resources/major_human_cell_types.csv")
model <- pro.core(model)

# Load seurat object that will become the query dataset
samples <- c('DHSA_q1016', 'DHSA_q1019', 'DHSA_q3016')
samples <- c('DHSA_q1019', 'DHSA_q3016')

# Repeat for remaining samples
samples <- c("DHSA_2101_Q3Q4", "DHSA_2101_WT", "DHSA_2102_Q4", "DHSA_2102_WT", "DHSA_2104",
             "DOS_2101", "WBC_01", "WBC_02", "WBC_03")

# Run SciBet
objects <- list() 
metadata <- list()
for (sample in samples) {
  
  # Read in data
  s1 <- readRDS(glue::glue('{objDir}{sample}.rds'))
  
  # Extract expr matrix
  expr <- GetAssayData(object = s1, slot = "data")
  expr <- as_tibble(t(as.matrix(expr)))
  query <- as.data.frame(expr)
  
  # Run model prediction first without subsetting
  prd <- LoadModel(model)
  label <- prd(query)
  
  # Now subset to matching genes
  model_genes <- rownames(model)
  common_genes <- intersect(colnames(query), model_genes)
  query.subset <- query[, common_genes]
  
  # Rerun model prediction
  label_subset <- prd(query.subset)
  
  # Update seurat metadata with labels
  s1$scibet <- label
  s1$scibet2 <- label_subset
  
  # Append to objects list
  objects[[sample]] <- s1
  
  # Save RDS
  saveRDS(s1, glue::glue('{objDir}{sample}.rds'))
  
  # Store meta
  meta <- s1@meta.data[, c("scibet", "scibet2")]
  
  rownames(meta) <- paste0(sample, '_', rownames(meta))
  
  metadata[[sample]] <- meta
}

# Load merged flow cells
s1.flow <- readRDS(glue::glue('{objDir}merged_flow_unintegrated.rds'))
s1.merged <- readRDS(glue::glue('{objDir}merged_integrated.rds'))


# Update merged object with scibet metadata
## Get unique lists first
# q1016_meta <- objects[["DHSA_q1016"]]@meta.data[, c("scibet", "scibet2")]
# q1019_meta <- objects[["DHSA_q1019"]]@meta.data[, c("scibet", "scibet2")]
# q3016_meta <- objects[["DHSA_q3016"]]@meta.data[, c("scibet", "scibet2")]
# 
# # Update rownames
# rownames(q1016_meta) <- paste0("DHSA_q1016_", rownames(q1016_meta))
# rownames(q1019_meta) <- paste0("DHSA_q1019_", rownames(q1019_meta))
# rownames(q3016_meta) <- paste0("DHSA_q3016_", rownames(q3016_meta))
# 
# # Merge
# meta_combined <- rbind(q1016_meta, q1019_meta, q3016_meta)
names(metadata) <- NULL
meta_remaining <- do.call(rbind, metadata)

meta_all <- rbind(meta_remaining, meta_combined)

# Update Seurat obj
s1.flow <- AddMetaData(s1.flow, metadata=meta_combined)

s1.merged <- AddMetaData(s1.merged, metadata=meta_all)

#### Visualizations ####
### Flow cells
setwd('Figures/Aggregate_flow/')

# UMAPs
DimPlot(s1.flow, group.by='scibet') + ggtitle('SciBet Annotations')
ggsave('umap_scibet.png', dpi=400, height=5, width=7)

DimPlot(s1.flow, group.by='scibet2') + ggtitle('SciBet Annotations')
ggsave('umap_scibet2.png', dpi=400, height=5, width=7)

# Histograms
samples.use <- c("DHSA_q1016", "DHSA_q1019", "DHSA_q3016")
meta <- s1.flow@meta.data
meta.sub <- meta[meta$orig.ident %in% samples.use, ]

# Blue Encode
for (s in samples.use) {
  meta.sub <- meta[meta$orig.ident == s, ]
  p <- ggplot(meta.sub, aes(x = scibet)) +
    geom_bar(aes(y = after_stat(prop), group = 1)) +
    ylab("Proportion") +
    ggtitle(s) +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    scale_x_discrete(drop = FALSE)
  ggsave(filename = paste0("histogram_celltype_scibet_", s, ".png"),plot = p,width = 5,height = 5, dpi=400)
}

# Immgen
for (s in samples.use) {
  meta.sub <- meta[meta$orig.ident == s, ]
  p <- ggplot(meta.sub, aes(x = scibet2)) +
    geom_bar(aes(y = after_stat(prop), group = 1)) +
    ylab("Proportion") +
    ggtitle(s) +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    scale_x_discrete(drop = FALSE)
  ggsave(filename = paste0("histogram_celltype_scibet2_", s, ".png"),plot = p,width = 5,height = 5, dpi=400)
}


### All samples
setwd('Figures/Aggregate_integrated/')

# UMAP
DimPlot(s1.merged, group.by='scibet', reduction='umap.harmony', cols=my_colors) + ggtitle('SciBet Annotations')
ggsave('umap_scibet.png', dpi=400, height=8, width=10)

# Barplot
# Get proportions
prop_df <- s1.merged@meta.data %>%
  group_by(orig.ident, scibet) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(orig.ident) %>%
  mutate(prop = n / sum(n))
# Manually order
prop_df$orig.ident <- factor(prop_df$orig.ident, levels = samples)

# Plot
my_colors <- c("#1B9E77", "#D95F02", "#7570B3", "#E7298A", "#66A61E", "#E6AB02", "#A6761D", "#17BECF",
               "#A6CEE3", "#1F78B4", "#B2DF8A", "#33A02C", "#FB9A99", "#FF7F00", "#FDBF6F", "#E31A1C",
               "#CAB2D6", "#6A3D9A", "#FFFF99", "#B15928", "#BC80BD", "#8DD3C7", "#006400")


ggplot(prop_df, aes(x = orig.ident, y = prop, fill = scibet)) +
  geom_bar(stat = "identity", position = "fill") +
  scale_fill_manual(values = my_colors) +
  ylab("Proportion") +
  xlab("Sample") +
  theme_classic(base_size=13) +
  labs(fill = 'SciBet Cell Type') +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.title = element_text(face = "bold"))
ggsave(glue::glue('barplot_celltypes_by_sample_scibet.png'), dpi=400, width=10, height=6)


##################################################################
# Plotting ITGAV and ITGB3
##################################################################
resDir <- 'Figures/Aggregate_flow/Marker_genes/'
setwd(resDir)

# Flow samples
# ITGB3
VlnPlot(s1.flow, features='ITGB3', group.by='orig.ident', cols = custom_palette)
ggsave('ITGB3.png', dpi=400, height=5, width=6)

# ITGAV
VlnPlot(s1.flow, features='ITGAV', group.by='orig.ident', cols = custom_palette)
ggsave('ITGAV.png', dpi=400, height=5, width=6)

# All samples
resDir <- 'Aggregate_integrated/Marker_genes/'
setwd(resDir)

VlnPlot(s1.merged, features='ITGB3', group.by='orig.ident', cols = custom_palette) +
  labs(x='Sample', y='Expression Level (log2)') +
  theme(axis.text = element_text(size=10))
ggsave('ITGB3_violin.png', dpi=400, height=7, width=9)

VlnPlot(s1.merged, features='ITGAV', group.by='orig.ident', cols = custom_palette) +
  labs(x='Sample', y='Expression Level (log2)') +
  theme(axis.text = element_text(size=10))
ggsave('ITGAV_violin.png', dpi=400, height=7, width=9)

### Expression of both

# UMAP
FeaturePlot(s1.flow, features = c("ITGB3", "ITGAV"), blend = TRUE)
ggsave('integrin_coexpression_umaps.png', dpi=400, height=7, width=15)

# Dotplot
DotPlot(s1.flow, features = c("ITGB3", "ITGAV"), group.by = 'orig.ident')
ggsave('integrin_coexpression_dotplot.png', dpi=400, height=7, width=8)

# Barplot showing proportion of cells expressing both
df <- FetchData(s1.flow, vars =  c("ITGB3", "ITGAV", "orig.ident"))
df$double_pos <- df$ITGB3 > 0 & df$ITGAV > 0
prop_df <- df %>%
  group_by(orig.ident) %>%
  summarise(percent_double = mean(double_pos) * 100)

ggplot(prop_df, aes(x = reorder(orig.ident, percent_double),
                    y = percent_double, fill=orig.ident)) +
  scale_fill_manual(values = custom_palette, name='Sample') +
  geom_col(color = "black") +
  labs(
    x = "Cell type",
    y = "% double-positive cells",
    title = "ITGB3/ITGAV Co-Expression"
  ) +
  theme_classic()
ggsave('integrin_coexpression_barplot.png', dpi=400, height=7, width=8)

##################################################################
# Functional enrichment / pathway analysis of Q3 cells
##################################################################
dir.create('pathway_analysis')
setwd('pathway_analysis')
### ORA

# Read in list of DEGs and filter by logFC and p-val

# Filter DEGs by DHSA_q3016
q3_degs <- sample_degs_sorted %>%
  filter(cluster == "DHSA_q3016")

# Check ngenes
### 474 genes - can proceed with ORA
nrow(q3_degs)

# Convert gene IDs to ENTREZ
library("org.Cf.eg.db")

# Upregulated genes
q3_upregulated_genes <- q3_degs$gene
entrez_genes_up <- bitr(q3_upregulated_genes, fromType="SYMBOL", toType="ENTREZID", OrgDb="org.Cf.eg.db")

# Background genes
universe_genes <- bitr(rownames(s1.flow), fromType="SYMBOL", toType="ENTREZID", OrgDb="org.Cf.eg.db")

# MSigDB C8
msig_c8 <- msigdbr(species = "Canis lupus familiaris", category = "C8")
msig_c8 <- msig_c8 %>%
  dplyr::select(gs_name, gene_symbol)


# Run KEGG
results_kegg <-  enrichKEGG(gene = entrez_genes_up$ENTREZID, 
                                         universe = universe_genes$ENTREZID, 
                                         minGSSize = 5, 
                                         pvalueCutoff = 0.05, 
                                         organism = 'cfa')
# Run GO
results_go <-  enrichGO(gene = entrez_genes_up$ENTREZID,
                                     universe = universe_genes$ENTREZID, 
                                     ont='ALL',
                                     minGSSize = 5, 
                                     pvalueCutoff = 0.05, 
                                     OrgDb = 'org.Cf.eg.db')

# Run MSigDB C8 - cell types
results_c8 <- enricher(gene = entrez_genes_up$SYMBOL,
                       minGSSize = 5, 
                       pvalueCutoff = 0.05, 
                       TERM2GENE = msig_c8)
 
# MSigDB C8 - what happens when we filter out the fetal types?
msig_c8_filtered <- msig_c8 %>%
  filter(!grepl("FETAL", gs_name, ignore.case = TRUE))

results_c8_filtered <- enricher(gene = entrez_genes_up$SYMBOL,
                       minGSSize = 5, 
                       pvalueCutoff = 0.05, 
                       TERM2GENE = msig_c8_filtered)

# Plot results
# KEGG
p <- dotplot(results_kegg, showCategory = 20) + ggtitle('Upregulated KEGG Pathways')
ggsave("upreg_kegg_dotplot.png", plot = p, width = 8, height = 8, dpi=400)

# GO
p <- dotplot(results_go, showCategory = 20) + ggtitle('Upregulated GO Pathways')
ggsave("upreg_go_dotplot.png", plot = p, width = 8, height = 8, dpi=400)

# C8
p <- dotplot(results_c8, showCategory = 20) + ggtitle('Upregulated C8 Pathways (Cell Types)')
ggsave("upreg_c8_dotplot.png", plot = p, width = 8, height = 9, dpi=400)

# C8 (no fetal)
p <- dotplot(results_c8_filtered, showCategory = 20) + ggtitle('Upregulated C8 Pathways (Cell Types, Filtered)')
ggsave("upreg_c8_filtered_dotplot.png", plot = p, width = 8, height = 9, dpi=400)


### GSEA

# (1) Rank all genes
  # Rank by -log(pval) x direction of fold change

# (2) Inspect gene set enrichment


##################################################################
# Reprocessing with only flow cytometry samples (n=5)
##################################################################
resDir <- 'Aggregate_flow_5/07.23.26/'
setwd(resDir)

DHSA_2101_Q3Q4 <- readRDS(glue::glue('{objDir}DHSA_2101_Q3Q4.rds'))
DHSA_2102_Q4 <- readRDS(glue::glue('{objDir}DHSA_2102_Q4.rds'))

# Merge with seurat obj
s1.flow.5 <- merge(x = s1.flow, y = list(DHSA_2101_Q3Q4, DHSA_2102_Q4))
# Join layers
s1.flow.5 <- JoinLayers(s1.flow.5, assay='RNA')

# Remove normalized counts
s1.flow.5[["RNA"]]@layers$data <- NULL
s1.flow.5[["RNA"]]@layers$scale.data <- NULL




# Log normalization
s1.flow.5 <- NormalizeData(s1.flow.5)

# Variable Features
s1.flow.5 <- FindVariableFeatures(s1.flow.5, selection.method = "vst", nfeatures = 3000)

# Plot
top10 <- head(VariableFeatures(s1.flow.5), 10)
plot1 <- VariableFeaturePlot(s1.flow.5)
plot2 <- LabelPoints(plot = plot1, points = top10, repel = TRUE)
plot1+plot2
ggsave('top_variable_features.png', plot=plot1 + plot2, width = 10, height = 5, dpi=400)

# Scale
s1.flow.5 <- ScaleData(s1.flow.5)

# PCA
s1.flow.5 <- RunPCA(s1.flow.5)

# Elbow plot
ElbowPlot(s1.flow.5, ndims = 30) # Elbow plot
ggsave('elbow_plot.png', width = 6, height = 5, dpi=400)

# Neighbors
s1.flow.5 <- FindNeighbors(s1.flow.5, dims = 1:20)
# UMAP
s1.flow.5 <- RunUMAP(s1.flow.5, dims = 1:20) # only do this once

# Inspect umap
FeaturePlot(s1.flow.5, features='nFeature_RNA')
ggsave(paste0('nFeature_RNA.png'), width = 6, height = 5, dpi=400)

# Split by sample
FeaturePlot(s1.flow.5, features='nFeature_RNA', split.by = 'orig.ident', ncol=2)
ggsave(paste0('nFeature_RNA_by_sample.png'), width = 10, height = 5, dpi=400)

# MT
FeaturePlot(s1.flow.5, features='percent.mt')
ggsave(paste('umap_mt.png', sep=""), width = 6, height = 5, dpi=400)

FeaturePlot(s1.flow.5, features='nCount_RNA')
ggsave(paste0('nCount_RNA.png'), width = 6, height = 5, dpi=400)

### Before we cluster, I want to inspect seq depth and do some more rigorous QC


# QC plots
Idents(s1.flow.5) <- s1.flow.5$orig.ident
VlnPlot(s1.flow.5, features = c("nFeature_RNA", "nCount_RNA","percent.mt"), layer="counts",
        ncol = 3, cols = custom_palette, pt.size = 0)
ggsave(paste0('violin_plots.png'), dpi=400, width=10, height=6)

# Scatter plots
plot1 <- FeatureScatter(s1.flow.5, feature1 = "percent.mt", feature2 = "nFeature_RNA", cols = custom_palette, pt.size = 0.3) + ggtitle('MT expression x nFeature_RNA') + guides(colour = guide_legend(override.aes = list(size = 3)))
plot2 <- FeatureScatter(s1.flow.5, feature1 = "nCount_RNA", feature2 = "nFeature_RNA", cols = custom_palette, pt.size = 0.3) + ggtitle('nCount_RNA x nFeature_RNA') + guides(colour = guide_legend(override.aes = list(size = 3)))
scatter_plots <- plot1 + plot2
scatter_plots
ggsave(paste0('scatter_plots.png'), plot=scatter_plots, dpi=400, width=12, height=6)

# Density plots
# Thresholds
feature_min = 350
count_min = 500
mt_threshold = 20
#mt_threshold = 20
# Plot
p1 <- s1.flow.5@meta.data %>% 
  ggplot(aes(color=orig.ident, x=nFeature_RNA, fill= orig.ident)) + 
  geom_density(alpha = 0.2) +
  theme_classic() + 
  scale_fill_manual(values = custom_palette) +
  scale_color_manual(values = custom_palette) +
  scale_x_log10() + 
  geom_vline(xintercept = feature_min,color="red",linetype="dotted") +
  theme(plot.title = element_text(hjust=0.5, face="bold")) +
  theme(legend.position = "none") +
  ggtitle("nFeature")
p2 <- s1.flow.5@meta.data %>% 
  ggplot(aes(color=orig.ident, x=nCount_RNA, fill= orig.ident)) + 
  geom_density(alpha = 0.2) + 
  theme_classic() + 
  scale_fill_manual(values = custom_palette) +
  scale_color_manual(values = custom_palette) +
  scale_x_log10() + 
  geom_vline(xintercept = count_min,color="red",linetype="dotted") +
  theme(plot.title = element_text(hjust=0.5, face="bold")) +
  theme(legend.position = "none") +
  ggtitle("nCount")
p3 <-s1.flow.5@meta.data %>% 
  ggplot(aes(color=orig.ident, x=percent.mt,fill=orig.ident)) + 
  geom_density(alpha = 0.2) + 
  theme_classic() +
  scale_fill_manual(values = custom_palette) +
  scale_color_manual(values = custom_palette) +
  scale_x_log10(labels = label_comma()) + 
  geom_vline(xintercept = mt_threshold,color="red",linetype="dotted") +
  theme(plot.title = element_text(hjust=0.5, face="bold")) +
  ggtitle("% MT")# +
  guides(color = guide_legend(title = "Sample"), 
         fill = guide_legend(title = "Sample"))
p1 + p2 + p3

density_plots <- p1 + p2 + p3
ggsave(paste0('density_plots.png'), plot=density_plots, dpi=400, width=15, height=6)

#### Based on these plots, we're going to perform some very light filtering

# Get pre-filter count
prefilter_count = length(Cells(s1.flow.5))

# Filter
s1.flow.5@meta.data$keep <- with(s1.flow.5@meta.data, ifelse(nFeature_RNA > feature_min & nCount_RNA > count_min & percent.mt < mt_threshold, TRUE, FALSE))
s1.flow.5.filtered <- subset(s1.flow.5, subset = keep == TRUE)
postfilter_count = length(Cells(s1.flow.5.filtered))

# Count
total = prefilter_count - postfilter_count
print(paste("Cells removed:", total))

# Print which datasets cells were removed from???


#### Now, going back in and reprocessing
# Remove normalized counts
s1.flow.5.filtered[["RNA"]]@layers$data <- NULL
s1.flow.5.filtered[["RNA"]]@layers$scale.data <- NULL

# Log normalization
s1.flow.5.filtered <- NormalizeData(s1.flow.5.filtered)

# Variable Features
s1.flow.5.filtered <- FindVariableFeatures(s1.flow.5.filtered, selection.method = "vst", nfeatures = 3000)

# Plot
top10 <- head(VariableFeatures(s1.flow.5), 10)
plot1 <- VariableFeaturePlot(s1.flow.5)
plot2 <- LabelPoints(plot = plot1, points = top10, repel = TRUE)
plot1+plot2
ggsave('top_variable_features_filtered.png', plot=plot1 + plot2, width = 10, height = 5, dpi=400)

# Scale
s1.flow.5.filtered <- ScaleData(s1.flow.5.filtered)

# PCA
s1.flow.5.filtered <- RunPCA(s1.flow.5.filtered)

# Elbow plot
ElbowPlot(s1.flow.5.filtered, ndims = 30) # Elbow plot
ggsave('elbow_plot_filtered.png', width = 6, height = 5, dpi=400)

# Neighbors
s1.flow.5.filtered <- FindNeighbors(s1.flow.5.filtered, dims = 1:20)
# UMAP
s1.flow.5.filtered <- RunUMAP(s1.flow.5.filtered, dims = 1:20) # only do this once

# Inspect umap
FeaturePlot(s1.flow.5.filtered, features='nFeature_RNA')
ggsave(paste0('nFeature_RNA_filtered.png'), width = 6, height = 5, dpi=400)

# Split by sample
FeaturePlot(s1.flow.5, features='nFeature_RNA', split.by = 'orig.ident', ncol=2)
ggsave(paste0('nFeature_RNA_by_sample_filtered.png'), width = 10, height = 5, dpi=400)

# MT
FeaturePlot(s1.flow.5, features='percent.mt')
ggsave(paste('umap_mt_filtered.png', sep=""), width = 6, height = 5, dpi=400)

FeaturePlot(s1.flow.5, features='nCount_RNA')
ggsave(paste0('nCount_RNA_filtered.png'), width = 6, height = 5, dpi=400)


# Clustering
setwd('umaps')
# Cluster at various res
resolutions = c(0.05, 0.06, 0.07, 0.08, 0.09, 0.1, 0.2, 0.3, 0.4, 0.5)
for (res in resolutions){
  # Cluster
  s1.flow <- FindClusters(s1.flow, resolution=res, cluster.name=paste0('res',res)) # Setting smallest resolution
  # Plot UMAP
  DimPlot(s1.flow, group.by = paste0('res',res), alpha = 0.7)
  ggsave(paste0('res', res, '.png'), width = 6, height = 5, dpi=400)
}

# Save progress
saveRDS(s1.flow.5, paste0('/projects/standard/modianoj/shared/walk1195/shineon/Objects/merged_flow_Q3Q4_processed.rds'))
saveRDS(s1.flow.5, paste0('/projects/standard/modianoj/shared/walk1195/shineon/Objects/merged_flow_Q3Q4_filtered_processed.rds'))



##################################################################
# Inspecting platelet markers for Q3
##################################################################

# Platelet markers
FeaturePlot(s1.flow, features=c('PPBP', 'GP9', 'TUBB1', 'GNG11')) # CXCL7 (PPBP), CD42A (GP9)

Idents(s1.flow) <- s1.flow$hpca_fine_raw
plat <- subset(s1.flow, subset = hpca_fine_pruned == "Platelets")
VlnPlot(plat, c("nFeature_RNA","nCount_RNA","percent.mt"), pt.size = 0.1)


# General markers

Idents(s1.flow) <- s1.flow$orig.ident
DotPlot(s1.flow, features = c("PTPRC","CD34","KIT","PECAM1","CD68","ITGA2B", 'ITGB3', "PPBP", 'GP9', 'TUBB1')) + RotatedAxis()

### Nicer dotplot ###
feats <- c("PTPRC","CD34","KIT","PECAM1","CD68","ITGAV","ITGB3","PPBP","GP9","TUBB1", 'CCL14', 'TREM2')
feats <- intersect(feats, rownames(s1.flow))   # ITGB3 may be named differently in the dog annotation
highlight <- c("CD34","KIT","ITGAV","ITGB3")

p <- DotPlot(s1.flow, features = feats, group.by = "orig.ident") + RotatedAxis()

# Axis label order must match the order ggplot draws them
x_lvls <- levels(factor(p$data$features.plot))
y_lvls <- levels(factor(p$data$id))

x_cols <- ifelse(x_lvls %in% highlight, "red", "black")
y_cols <- custom_palette[y_lvls]   # works if `cols` is a named vector (names = orig.ident values)

p + scale_color_viridis_c(option = "viridis", name = "Avg. expression") +
  labs(x = "Genes", y = NULL) +
  theme(
    axis.text.x  = element_text(size = 14, colour = x_cols, face = ifelse(x_lvls %in% highlight, "bold", "plain")),
    axis.text.y  = element_text(size = 15, colour = y_cols, face = "bold"),
    axis.title.x = element_text(size = 16),
    axis.title.y = element_blank())
ggsave(paste0(resDir, 'dotplot_marker_genes.png'), dpi=400, height=7, width=8)


##################################################################
# General find markers
##################################################################

markers <- FindAllMarkers(s1.flow, group.by = 'orig.ident', only.pos = T)

# Filter
top10 <- markers %>%
  filter(avg_log2FC > 1) %>%
  group_by(cluster) %>%
  slice_max(order_by = avg_log2FC, n = 10)


# Now find markers based on clusters
markers.cluster <- FindAllMarkers(s1.flow, group.by = 'res0.1', only.pos = T)

# Filter
top10.cluster <- markers.cluster %>%
  filter(avg_log2FC > 1) %>%
  group_by(cluster) %>%
  slice_max(order_by = avg_log2FC, n = 10)


### Plot top markers as a heatmap
clusters <- as.character(s1.flow$res0.1[match(cells, colnames(s1.flow))])
ord <- order(clusters)
mat <- mat[, ord]
clusters <- clusters[ord]

cluster_cols <- setNames(rand_color(length(unique(clusters))), unique(clusters))

ha <- HeatmapAnnotation(
  Cluster = clusters,
  col = list(Cluster = cluster_cols)
)

Heatmap(mat, name = "Expression", top_annotation = ha,
        show_column_names = FALSE, show_row_names = TRUE,
        cluster_rows = F, cluster_columns = FALSE,
        column_split = clusters)

### Expression of both

mat <- GetAssayData(s1.flow, assay = "RNA", layer = "data")[
  c('EZH2', 'FGFR1', 'VEGFC', 'NRG1'), ]

mat <- GetAssayData(s1.flow, assay = "RNA", layer = "data")[
  c("ITGAV", "ITGB3"), ]

# Order cells by cell type
cells <- rownames(s1.flow@meta.data)[order(s1.flow$orig.ident)]
mat <- as.matrix(mat[, cells])

ann <- data.frame(orig.ident = s1.flow$orig.ident[match(cells, colnames(s1.flow))],
                  row.names = cells)

custom_palette2 <- list(orig.ident = c(
  DHSA_q1016 = "#8dd3c7",
  DHSA_q1019 = "#fb8072",
  DHSA_q3016 = "#bebada"))

png(paste0(resDir,"integrin_heatmap.png"), width = 3000, height = 2000, res = 400)
pheatmap(mat, cluster_rows = F, cluster_cols = F,
         show_colnames = FALSE, scale = "row",
         annotation_col = ann,
         annotation_colors = custom_palette2,
         fontsize_row = 12,
         color = colorRampPalette(c("blue", "white", "red"))(100))
dev.off()

# # Barplot showing proportion of cells expressing both
# df <- FetchData(s1.flow, vars =  c("ITGB3", "ITGAV", "orig.ident"))
# df$double_pos <- df$ITGB3 > 0 & df$ITGAV > 0
# prop_df <- df %>%
#   group_by(orig.ident) %>%
#   summarise(percent_double = mean(double_pos) * 100)
# 
# ggplot(prop_df, aes(x = reorder(orig.ident, percent_double),
#                     y = percent_double, fill=orig.ident)) +
#   scale_fill_manual(values = custom_palette, name='Sample') +
#   geom_col(color = "black") +
#   labs(
#     x = "Cell type",
#     y = "% double-positive cells",
#     title = "ITGB3/ITGAV Co-Expression"
#   ) +
#   theme_classic()
# ggsave('integrin_coexpression_barplot.png', dpi=400, height=7, width=8)


##################################################################
# UMAP of ITGB3/ITGAV expression
##################################################################


#### We want to answer the question of if these cells have a normal/stable genome, or if it's very dysregulated
#### We can do this by running CNV prediction, setting the DHSA_q1016 cells as the reference (from the same dog / experiment as DHSA_q3016)
#### We're pretty certain these cells are majority HSCs or B cells, so it's okay to set them as the reference

# Print sessionInfo
sessionInfo()









