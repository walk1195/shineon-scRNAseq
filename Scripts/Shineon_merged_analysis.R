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

# Params
options(future.globals.maxSize = 4 * 1024^3)  # Set to 4 GB
gc() # free up memory

# ------------------------------------------------------
# Set paths
# ------------------------------------------------------
projDir <- paste0("/projects/standard/modianoj/shared/walk1195/shineon/")
objDir <- paste0("/projects/standard/modianoj/shared/walk1195/shineon/Objects/")

# ------------------------------------------------------
# Read in processed data
# ------------------------------------------------------
# Read in sample list
samples <- readLines(paste0(projDir, 'samples.txt'))

# Set named color vector
custom_palette <- c('#8dd3c7', '#fb8072', '#bebada', '#fdb462', '#596bc7', '#bbe473', '#bc80bd', '#a3ceee', '#73b064', '#fccde5', '#c0511d', '#ffe954')
names(custom_palette) <- samples  

# Read in samples
objects <- c()
for (sample in samples) {
  s1 <- readRDS(paste0(objDir, sample, ".rds"))
  objects[[sample]] <- s1
}

#############################################################################################
# First looking only at merged flow cytometry cells
#############################################################################################
resDir <- paste0("/projects/standard/modianoj/shared/walk1195/shineon/Figures/Aggregate_flow")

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
resolutions = c(0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.07, 0.08, 0.09, 0.1)
for (res in resolutions){
  # Cluster
  s1.flow.merged <- FindClusters(s1.flow.merged, resolution=res, cluster.name=paste0('res',res)) # Setting smallest resolution
  # Plot UMAP
  dir.create('umaps')
  DimPlot(s1.flow.merged, reduction = "umap", group.by = paste0('res',res), alpha = 0.7)
  ggsave(paste0('umaps/clusters_', res, '.png'), width = 6, height = 5, dpi=400)
}

# Clustree to choose resolution
clusterings <- s1.flow.merged@meta.data
clustree(clusterings, prefix = "res")
ggsave(paste('clustree_diagram.png', sep=""), width = 7, height = 10, dpi=400)

# Save progress
message("Clustering finished. Saving progress...")
saveRDS(s1.flow.merged, paste0(objDir,'merged_flow_unintegrated.rds'))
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
DimPlot(s1.flow.merged, group.by = "orig.ident", cols=custom_palette) + ggtitle('By Quadrant Sample')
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
resDir <- paste0("/projects/standard/modianoj/shared/walk1195/shineon/Figures/Aggregate_integrated")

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
resDir <- paste0("/projects/standard/modianoj/shared/walk1195/shineon/Figures/Aggregate_integrated")

# Merge samples into single object
s1.merged.integrated <- merge(objects[[1]], y = objects[2:length(objects)], 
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
# resolutions = c(0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.07, 0.08, 0.09, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5)
# for (res in resolutions){
#   # Cluster
#   s1.merged <- FindClusters(s1.merged, resolution=res, cluster.name=paste0('res',res)) # Setting smallest resolution
#   # Plot UMAP
#   dir.create('umaps')
#   DimPlot(s1.merged, reduction = "umap", group.by = paste0('res',res), alpha = 0.7)
#   ggsave(paste0('umaps/clusters_', res, '.png'), width = 6, height = 5, dpi=400)
# }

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
############## IN PROGRESS ############## 
s1.merged <- readRDS(paste0(objDir,'merged_unintegrated.rds'))

genes_to_plot <- c('VIM', 'CD34', 'ITGB3', 'PECAM1', 'CD4', 'CD8A')

for (gene in genes_to_plot){
p <- FeaturePlot(s1.merged, features="CD34", split.by="orig.ident", slot="data", reduction='umap.harmony',
                 pt.size=.1, alpha=0.7, label=F)
# Move feature label to top as a title, fix legend position
# Remap the subtitle/tag to title across all panels
p_fixed <- p & theme(
  plot.title = element_text(hjust = 0.5, face = "bold", size=10),
  legend.position = "right",
  legend.justification = c(0.5, 0.5))

p_fixed + plot_layout(ncol=4, nrow=3, guides="collect") &
  theme(legend.position = "right", legend.justification = c(0.5, 0.5))
ggsave(filename = paste0(gene,"_by_sample.png"),width = 10,height = 10, dpi=400)
}


