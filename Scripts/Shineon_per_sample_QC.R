############################################################################################
### Hemangiosarcoma Early Detection Test: Individual sample QC & filtering
### Samples: see README.md
### Author: Grace Walker
### Date: March 17, 2026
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

# Set paths
projDir <- paste0("/projects/standard/modianoj/shared/walk1195/shineon/")
dataDir <- paste0("/projects/standard/modianoj/shared/walk1195/shineon/Cellranger_Out/")
objDir <- paste0("/projects/standard/modianoj/shared/walk1195/shineon/Objects/")
resDir <- paste0("/projects/standard/modianoj/shared/walk1195/shineon/Figures/")

samples <- readLines(paste0(projDir, 'cellranger_ids.txt'))

# ------------------------------------------------------
# Generate Seurat objects
# ------------------------------------------------------

# Simplifying sample IDs
new_sample_ids <- c('DHSA_q1016', 'DHSA_q1019', 'DHSA_q3016', 'DHSA_2101_Q3Q4', 'DHSA_2101_WT', 'DHSA_2102_Q4', 'DHSA_2102_WT',
                    'DHSA_2104', 'DOS_2101', 'WBC_01', 'WBC_02', 'WBC_03')

objects <- c()
for (i in 1:length(samples)) {
  umgc_id <- paste0('cellranger_', samples[[i]])
  fullDir <- paste0(dataDir, umgc_id, '/outs/filtered_feature_bc_matrix/')
  counts <- Read10X(data.dir = fullDir)
  sample_id <- new_sample_ids[i]
  s1 <- CreateSeuratObject(counts = counts, project = sample_id, min.cells = 3, min.features = 200)
  s1$umgc_id <- umgc_id
  objects[[sample_id]] <- s1
}

########################################################################
#           Individual Sample QC
########################################################################

for (i in 1:length(objects)) {
  # Get object
  s1 <- objects[[i]]
  sample_id <- names(objects)[i]
  
  # Set curr res dir
  curr_dir <- paste0(resDir,sample_id,'/Preprocessing/')
  # Create subdir
  dir.create(curr_dir, recursive=TRUE)
  setwd(curr_dir)
  
  # Calculate percent mt
  s1[["percent.mt"]] <- PercentageFeatureSet(s1, pattern = "^MT-")
  
  # QC plots
  VlnPlot(s1, features = c("nFeature_RNA", "nCount_RNA","percent.mt"), layer="counts", ncol = 3)
  ggsave(paste0(curr_dir,'violin_plots.png'), dpi=400, width=10, height=6)
  
  # Scatter plots
  plot1 <- FeatureScatter(s1, feature1 = "percent.mt", feature2 = "nFeature_RNA") + ggtitle('MT expression x nFeature_RNA')
  plot2 <- FeatureScatter(s1, feature1 = "nCount_RNA", feature2 = "nFeature_RNA") + ggtitle('nCount_RNA x nFeature_RNA')
  scatter_plots <- plot1 + plot2
  ggsave(paste0(curr_dir,'scatter_plots.png'), plot=scatter_plots, dpi=400, width=12, height=6)
  
  # Density plots
  # Thresholds
  feature_min = 600
  count_min = 1000
  mt_threshold = 15
  #mt_threshold = 20
  # Plot
  p1 <- s1@meta.data %>% 
    ggplot(aes(color=orig.ident, x=nFeature_RNA, fill= orig.ident)) + 
    geom_density(alpha = 0.2) + 
    theme_classic() + 
    scale_x_log10() + 
    geom_vline(xintercept = feature_min,color="red",linetype="dotted") +
    theme(plot.title = element_text(hjust=0.5, face="bold")) +
    theme(legend.position = "none") +
    ggtitle("nFeature")
  p2 <- s1@meta.data %>% 
    ggplot(aes(color=orig.ident, x=nCount_RNA, fill= orig.ident)) + 
    geom_density(alpha = 0.2) + 
    theme_classic() + 
    scale_x_log10() + 
    geom_vline(xintercept = count_min,color="red",linetype="dotted") +
    theme(plot.title = element_text(hjust=0.5, face="bold")) +
    theme(legend.position = "none") +
    ggtitle("nCount")
  p3 <-s1@meta.data %>% 
    ggplot(aes(x=percent.mt,fill=orig.ident)) + 
    geom_density(alpha = 0.2) + 
    theme_classic() +
    scale_x_log10(labels = label_comma()) + 
    geom_vline(xintercept = mt_threshold,color="red",linetype="dotted") +
    theme(plot.title = element_text(hjust=0.5, face="bold")) +
    ggtitle("MT Count Density Across Samples") +
    guides(color = guide_legend(title = "Sample"), 
           fill = guide_legend(title = "Sample"))
  density_plots <- p1 + p2 + p3
  ggsave(paste0(curr_dir,'density_plots.png'), plot=density_plots, dpi=400, width=15, height=6)
}


########################################################################
#          Aggregate plots - pre QC
########################################################################

### Cells per sample
cell_counts <- sapply(objects, ncol)
# Convert to data frame
df <- data.frame(sample_id = names(cell_counts), cell_count = as.numeric(cell_counts))
# Order
df$sample_id <- factor(df$sample_id, levels = new_sample_ids)
# Plot
ggplot(df, aes(x = sample_id, y = cell_count, fill = sample_id)) +
  geom_bar(stat = "identity", color = 'black') +
  scale_fill_brewer(palette = "Set3") +
 # scale_fill_manual(values = scales::hue_pal()(length(unique(df$sample_id)))) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1,size=10),
        plot.title = element_text(face = "bold"),
        axis.title = element_text(face = "bold", size=12)) +
  labs(title = "# Cells per Sample", x = "Sample", y = "Total Cell Count")
ggsave(paste0(resDir,'Aggregate/cell_counts_per_sample.png'), dpi=400, width=8, height=6)


########################################################################
#          Cell filtering per dataset
########################################################################

# ------------------------------------------------------
### QC Thresholds set on a sample by sample basis, with a focus on being more permissive

## DHSA_q1016, DHSA_q1019, and DHSA_q3016 : no filtered due to already low cell counts
## DHSA_2101_Q3Q4, DHSA_2101_WT, DHSA_2102_Q4, DHSA_2102_WT, DHSA_2104: removed cells expressing < 300 features and/or >25% MT
## DOS_2104 : 
## WBCs :
  # WBC_01: <600 feature, <1000 counts
  # WBC_02: <400 feature, <500 counts
  # WBC_03: <350 feature, <400 counts

# ------------------------------------------------------

### Performing light filtering on each dataset individually

# Grab object
s1 <- objects$DOS_2101

# Set thresholds
feature_min <- 300
mt_threshold <- 25

# Recompute MT expression
s1[["percent.mt"]] <- PercentageFeatureSet(s1, pattern = "^MT-")

# Filter
prefilter_count = length(Cells(s1))
### Select one of the following thresholds to apply (variable based on dataset) :
# With count threshold
#s1@meta.data$keep <- with(s1@meta.data, ifelse(nFeature_RNA > feature_min & nCount_RNA > count_min & percent.mt < mt_threshold, TRUE, FALSE))
# With no count threshold
#s1@meta.data$keep <- with(s1@meta.data, ifelse(nFeature_RNA > feature_min & percent.mt < mt_threshold, TRUE, FALSE))
# With only MT threshold
s1@meta.data$keep <- with(s1@meta.data, ifelse(percent.mt < mt_threshold, TRUE, FALSE))
s1 <- subset(s1, subset = keep == TRUE)
postfilter_count = length(Cells(s1))

# Count
total = prefilter_count - postfilter_count
print(paste("Cells removed:", total))

# Save object
sample_id <- as.vector(unique(s1$orig.ident))
saveRDS(s1, paste0(objDir, sample_id, '.rds'))


### Save unfiltered Q1/Q3 objects as well

# Grab object
s1 <- objects$DHSA_q3016
s1[["percent.mt"]] <- PercentageFeatureSet(s1, pattern = "^MT-")


# Save object
sample_id <- as.vector(unique(s1$orig.ident))
saveRDS(s1, paste0(objDir, sample_id, '.rds'))


