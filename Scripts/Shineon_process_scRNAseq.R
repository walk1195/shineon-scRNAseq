#############################################################################################
############################################################################################
### Hemangiosarcoma Early Detection Test: scRNAseq QC, Normalization, Annotation
### Samples: see README.md
### Author: Grace Walker
### Date: March 17, 2026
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
# Get sample IDs and metadata
# ------------------------------------------------------
option_list = list(make_option(c("-s","--sampleID"),
                               type="character",
                               default=NULL,
                               help="Simplified Sample ID (e.g. DHSA_2104)",
                               metavar="character"),
                   make_option(c("-p","--projectID"),
                               type="character",
                               default=NULL,
                               help="Modiano Project ID (e.g. Project_053)",
                               metavar="character"),
                   make_option(c("-t","--type"),
                               type="character",
                               default=NULL,
                               help="type of sample single-cell data is from (e.g. whole-tumor, PBMC, flow)",
                               metavar="character"),
                   make_option(c("-d","--dx"),
                               type="character",
                               default=NULL,
                               help="diagnosis (e.g. spleen hemangiosarcoma, osteosarcoma, healthy)",
                               metavar="character"))

opt_parser = OptionParser(option_list=option_list);
opt = parse_args(opt_parser);
sample_id <- opt$sampleID
proj_id <- opt$projectID
type <- opt$type
diagnosis <- opt$dx

# ------------------------------------------------------
# Set paths
# ------------------------------------------------------
projDir <- paste0("/projects/standard/modianoj/shared/walk1195/shineon/")
dataDir <- paste0("/projects/standard/modianoj/shared/walk1195/shineon/Cellranger_Out/")
objDir <- paste0("/projects/standard/modianoj/shared/walk1195/shineon/Objects/")
resDir <- paste0("/projects/standard/modianoj/shared/walk1195/shineon/Figures/",sample_id)

# Make res dir
if (!dir.exists(resDir)) {
  dir.create(resDir)
}

# ------------------------------------------------------
# Prep object
# ------------------------------------------------------
s1 <- readRDS(paste0(objDir, sample_id, ".rds"))

# Add metadata
s1$type <- type
s1$project_id <- proj_id
s1$dx <- diagnosis

########################################################################
#           Normalization & Clustering
########################################################################
# Create sub resDir
sub_resDir <- paste0(resDir,'/Clustering')
if (!dir.exists(sub_resDir)) {
  dir.create(sub_resDir, recursive=TRUE)
}
setwd(paste0(resDir, '/Clustering'))

# Log normalization
s1 <- NormalizeData(s1, normalization.method = "LogNormalize", scale.factor = 10000)
# Variable Features
s1 <- FindVariableFeatures(s1, selection.method = "vst", nfeatures = 3000)
# Plot
top10 <- head(VariableFeatures(s1), 10)
plot1 <- VariableFeaturePlot(s1)
plot2 <- LabelPoints(plot = plot1, points = top10, repel = TRUE)
ggsave('top_variable_features.png', plot=plot1 + plot2, width = 10, height = 5, dpi=400)

# Scale
s1 <- ScaleData(s1)

### PCA, UMAP, & clustering

# If 50 or fewer cells...
if (ncol(s1) <= 300) {
  s1 <- RunPCA(s1, npcs = 15)
  
  # Elbow plot
  ElbowPlot(s1, ndims = 15) # Elbow plot
  ggsave('elbow_plot.png', width = 6, height = 5, dpi=400)
  
  # Neighbors
  s1 <- FindNeighbors(s1, dims = 1:15)
  # UMAP
  s1 <- RunUMAP(s1, dims = 1:15) # only do this once

  # Clustering
  resolutions = c(0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.07, 0.08, 0.09, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5)
  for (res in resolutions){
    # Cluster
    s1 <- FindClusters(s1, resolution=res, cluster.name=paste0('res',res)) # Setting smallest resolution
    # Plot UMAP
    dir.create('umaps')
    DimPlot(s1, reduction = "umap", group.by = paste0('res',res), alpha = 0.7)
    ggsave(paste0('umaps/clusters_', res, '.png'), width = 6, height = 5, dpi=400)
  }
  
  # Clustree to choose resolution
  clusterings <- s1@meta.data
  clustree(clusterings, prefix = "res")
  ggsave(paste('clustree_diagram.png', sep=""), width = 7, height = 9, dpi=400)
  
  # If more than 50 cells...
} else {
  s1 <- RunPCA(s1)
  
  # Elbow plot
  ElbowPlot(s1, ndims = 40) # Elbow plot
  ggsave('elbow_plot.png', width = 6, height = 5, dpi=400)
  
  
  pc_iterations <- c(15,20,25,30)
  for (n_pcs in pc_iterations) {
    # Neighbors
    s1 <- FindNeighbors(s1, dims = 1:n_pcs)
    # UMAP
    s1 <- RunUMAP(s1, dims = 1:n_pcs) # only do this once
    # Plot
    DimPlot(s1, reduction = "umap", group.by = 'nFeature_RNA', alpha = 0.7) + ggtitle(glue::glue('{n_pcs} PCs'))
    ggsave(paste0(n_pcs,'_pcs.png'), width = 6, height = 5, dpi=400)
  }
  
  # Using 25 pcs as baseline
  s1 <- FindNeighbors(s1, dims = 1:25)
  s1 <- RunUMAP(s1, dims = 1:25) # only do this once
  
  # Clustering
  resolutions = c(0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.07, 0.08, 0.09, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5)
  for (res in resolutions){
    # Cluster
    s1 <- FindClusters(s1, resolution=res, cluster.name=paste0('res',res)) # Setting smallest resolution
    # Plot UMAP
    dir.create('umaps')
    DimPlot(s1, reduction = "umap", group.by = paste0('res',res), alpha = 0.7)
    ggsave(paste0('umaps/clusters_', res, '.png'), width = 6, height = 5, dpi=400)
  }
  
  # Clustree to choose resolution
  clusterings <- s1@meta.data
  clustree(clusterings, prefix = "res")
  ggsave(paste('clustree_diagram.png', sep=""), width = 7, height = 9, dpi=400)
  
}


# Save progress
message("Clustering finished. Saving progress...")
saveRDS(s1, paste0(objDir, sample_id, '.rds'))
message("Clustered object saved.")


########################################################################
#           QC Plots -- Post Clustering
########################################################################
message("Generating QC plots after clustering...")

setwd(resDir)

FeaturePlot(s1, features='nFeature_RNA')
ggsave(paste('umap_nFeature.png', sep=""), width = 6, height = 5, dpi=400)

FeaturePlot(s1, features='nCount_RNA')
ggsave(paste('umap_nCount.png', sep=""), width = 6, height = 5, dpi=400)

FeaturePlot(s1, features='percent.mt')
ggsave(paste('umap_mt.png', sep=""), width = 6, height = 5, dpi=400)



########################################################################
#           Marker Gene Plots -- Post Clustering
########################################################################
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

bcell_markers <- c('CD79A', 'CD79B', 'PAX5', 'CD19')
plot_features_safe(s1, bcell_markers, "umap_bcell_markers.png")

tcell_markers <- c('CD3E', 'CD3D', 'CD4', 'CD8A')
plot_features_safe(s1, tcell_markers, "umap_tcell_markers.png")

myeloid <- c('CD163', 'CD68', 'S100A8', 'CSF1R')
plot_features_safe(s1, myeloid, "umap_myeloid_markers.png")

prolif <- c('MKI67', 'TOP2A', 'CENPF','BUB1')
plot_features_safe(s1, prolif, "umap_prolif_markers.png")

########################################################################
#           SingleR Automated Annotation
########################################################################
dir.create(paste0(resDir, '/SingleR'), recursive=TRUE)
setwd(paste0(resDir, '/SingleR'))

message('Running SingleR Automated Annotation...')

# Import reference datasets
ref1 <- celldex::HumanPrimaryCellAtlasData() # Human primary scRNAseq atlas 
ref2 <- celldex::BlueprintEncodeData() # Human bulk RNAseq
ref3 <- celldex::ImmGenData() # Mouse immune bulk RNAseq


# Convert seurat object to sce object
integrated_sce <- as.SingleCellExperiment(s1)
# Ensure log normalized counts
integrated_sce <- logNormCounts(integrated_sce)

## Convert mouse gene names to uppercase
rownames(ref3) <- toupper(rownames(ref3))

# Subset to common genes
common1 <- intersect(rownames(integrated_sce),rownames(ref1))
common2 <- intersect(rownames(integrated_sce),rownames(ref2)) 
common3 <- intersect(rownames(integrated_sce),rownames(ref3))

# Check common genes
length(common1) 
length(common2)
length(common3)

# Subset
integrated_sce1 <- integrated_sce[common1,]
integrated_sce2 <- integrated_sce[common2,]
integrated_sce3 <- integrated_sce[common3,]


# Run SingleR with different reference datasets -- outputs dataframes
hpca_results_main <- SingleR(test=integrated_sce1, ref=ref1, labels=ref1$label.main, assay.type.ref = "logcounts")
hpca_results_fine <- SingleR(test=integrated_sce1, ref=ref1, labels=ref1$label.fine, assay.type.ref = "logcounts")
blue_results <- SingleR(test=integrated_sce2, ref=ref2, labels=ref2$label.main, assay.type.ref = "logcounts")
immgen_results <- SingleR(test=integrated_sce3, ref=ref3, labels=ref3$label.main, assay.type.ref = "logcounts")

# Save results as csv
write.table(hpca_results_main, paste0("SingleR_Results_HPCA_Main.tsv"), sep = "\t", quote = FALSE)
write.table(hpca_results_fine, paste0("SingleR_Results_HPCA_Fine.tsv"), sep = "\t", quote = FALSE)
write.table(blue_results, paste0("SingleR_Results_BlueEncode.tsv"), sep = "\t", quote = FALSE)
write.table(immgen_results, paste0("SingleR_Results_ImmGen.tsv"), sep = "\t", quote = FALSE)


### Plotting Results ###
# Plot score heatmaps
png(paste0("SingleR_Heatmap_CellAssignmentScores_HPCA_Main.png"),height=2600,width=4000,res=400)
plotScoreHeatmap(hpca_results_main)
dev.off()

png(paste0("SingleR_Heatmap_CellAssignmentScores_HPCA_Fine.png"),height=2600,width=5000, res=400)
plotScoreHeatmap(hpca_results_fine)
dev.off()

png(paste0("SingleR_Heatmap_CellAssignmentScores_BlueEncode.png"),height=2600,width=4000, res=400)
plotScoreHeatmap(blue_results)
dev.off()

png(paste0("SingleR_Heatmap_CellAssignmentScores_ImmGen.png"),height=2600,width=4000, res=400)
plotScoreHeatmap(immgen_results)
dev.off()


### Merge results with object ###
s1 <- AddMetaData(s1, hpca_results_main$labels, col.name = 'hpca_main_raw')
s1 <- AddMetaData(s1, hpca_results_main$pruned.labels, col.name = 'hpca_main_pruned')

s1 <- AddMetaData(s1, hpca_results_fine$labels, col.name = 'hpca_fine_raw')
s1 <- AddMetaData(s1, hpca_results_fine$pruned.labels, col.name = 'hpca_fine_pruned')

s1 <- AddMetaData(s1, blue_results$labels, col.name = 'blue_raw')
s1 <- AddMetaData(s1, blue_results$pruned.labels, col.name = 'blue_pruned')

s1 <- AddMetaData(s1, immgen_results$labels, col.name = 'immgen_raw')
s1 <- AddMetaData(s1, immgen_results$pruned.labels, col.name = 'immgen_pruned')


# Plot - HPCA main
Idents(s1) <- s1@meta.data$hpca_main_pruned
DimPlot(s1, label = F , repel = T, label.size = 3) + ggtitle('HPCA Main Annotations')
ggsave(paste0('hpca_main_umap.png'), height=6, width=9, dpi=400) 

# Plot - HPCA fine
Idents(s1) <- s1@meta.data$hpca_fine_pruned
DimPlot(s1, label = F , repel = T, label.size = 3) + ggtitle('HPCA Fine Annotations')
ggsave(paste0('hpca_fine_umap.png'), height=6, width=20, dpi=400) 

# Plot - BlueEncode
Idents(s1) <- "blue_pruned"
DimPlot(s1, reduction='umap') + ggtitle('BlueEncode Annotations')
ggsave(paste0('blueencode_umap.png'), height=7, width=8, dpi=400)

# Plot - ImmGen
Idents(s1) <- "immgen_pruned"
DimPlot(s1, reduction='umap') + ggtitle('ImmGen Annotations')
ggsave(paste0('immgen_umap.png'), height=5, width=8, dpi=400)

# Save progress
message("SingleR annotation finished. Saving progress...")
saveRDS(s1, paste0(objDir, sample_id, '.rds'))
message("Annotated object saved.")


