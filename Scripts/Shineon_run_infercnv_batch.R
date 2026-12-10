############################################################################################################
# Run InferCNV detection for CNV detection - batch script
############################################################################################################

# The following environment set up is required to enable successful import of inferCNV :

   # module load R/4.4.0-openblas-rocky8
   # module load JAGS/4.3.0-gcc7.2.0

# This is called in the batch script

############################################################################################################

# Load libs
library(tidyverse) # dplyr and ggplot
library(Seurat) # for seurat analysis
library(patchwork) # for plotting orientation
library(ggplot2) # for visualization
library(scales) # for plotting
library(presto) # for faster FindMarkers 
library(dittoSeq) # for dittoplot
library(infercnv) # for cnv detection
library(optparse) # for batching samples

# Params
options(future.globals.maxSize = 4 * 1024^3)  # Set to 4 GB
gc() # free up memory

options(scipen = 100) # ensure no scientific notation, required for inferCNV
options("preferRaster" = FALSE) # no raster for plotting heatmaps

############################################################################################################

#### Set file paths
objDir <- "/projects/standard/modianoj/shared/walk1195/shineon/Objects/"
outDir <- "/scratch.global/walk1195/shineon/Infercnv3/"

# Create output dir and set as wd
dir.create(file.path(outDir), showWarnings = FALSE) # Suppress warning if dir already exists
setwd(outDir)

#### Read in large seurat object
#s1 <- readRDS(paste0(objDir, 'merged_flow_Q3Q4_filtered_processed.rds')) # with D49

s1 <- readRDS(paste0(objDir, 'merged_flow_unintegrated.rds')) # with D49

############################################################################################################

#### Downsample DHSA_2101_Q3Q4, but make sure we retain Q3 cells
#set.seed(123)
#keep_q3 <- WhichCells(s1, expression = orig.ident == "DHSA_2101_Q3Q4" & quadrant == "q3")
#other <- WhichCells(s1, expression = orig.ident == "DHSA_2101_Q3Q4" & quadrant != "q3")
#s1 <- subset(
#  s1,
#  cells = c(
#    WhichCells(s1, expression = orig.ident != "DHSA_2101_Q3Q4"),
#    keep_q3,
#    sample(other, 1000 - length(keep_q3))))

#### Create object

### Get annotations
# 1) sample only
# annotations <- data.frame(sample=s1$orig.ident)

# 2) cell type + sample
    # col1=cell_names, col2=cell_type labels
Idents(s1) <- s1$blue_raw
annotations <- data.frame(cell_type = Idents(s1), sample = s1$orig.ident)
annotations$infercnv_group <- ifelse(annotations$cell_type == "B-cells", "B-cells", annotations$sample)
annotations <- annotations[, !(colnames(annotations) %in% c("cell_type", "sample")), drop=F] # Clean up

# Extract raw expr data
exp.rawdata <- GetAssayData(s1, assay = "RNA", layer = "counts")

# First grab list of all chrs
gene_positions <- read.table("/projects/standard/modianoj/shared/walk1195/orbit/hank/Infercnv/Scripts/gene_positions.txt", sep='\t')
chrs <- unique(gene_positions$V2)

# Subset to only chrs we care about
chrs_to_exclude <- chrs[grepl('chrUn_*',chrs)]

### Run 1: Setting 'normal' cells as B cells
options(scipen = 100) # ensure no scientific notation, required for inferCNV
options("preferRaster" = FALSE) # no raster for plotting heatmaps

print('Generating infercnv object .....')
infercnv_obj = CreateInfercnvObject(raw_counts_matrix=exp.rawdata, # Raw counts
                                    annotations_file=annotations, # Cell type annotations
                                    delim="\t",
                                    gene_order_file="/projects/standard/modianoj/shared/walk1195/orbit/hank/Infercnv/Scripts/gene_positions.txt", # Gene positions
                                    #ref_group_names="DHSA_q1016",
                                    #ref_group_names="B-cells",
                                    ref_group_names="DHSA_q1016",
                                    min_max_counts_per_cell = c(50, +Inf), # lowering from default 100 to 50
                                    chr_exclude = chrs_to_exclude) # Customized chr list excluding certain chrs


#### Run infercnv 
message('Running infercnv ......')

### On the cutoff parameter:
# The cutoff value determines which genes will be used for the infercnv analysis.
# Genes with a mean number of counts across cells will be excluded.
# For smart-seq (full-length transcript sequencing, typically using cell plate assays rather than droplets), a value of 1 works well.
# For 10x (and potentially other 3'-end sequencing and droplet assays, where the count matrix tends to be more sparse), a value of 0.1 is found to generally work well.

# Read in infercnv obj
#infercnv_obj = readRDS(paste0(outDir,'preliminary.infercnv_obj'))


infercnv_obj = infercnv::run(infercnv_obj,
                             cutoff=0.1, # Recommended for 10x Genomics data
                             out_dir=outDir, # set output dir
                             cluster_by_groups=TRUE, # clustering by cell types
                             denoise=TRUE,
                             HMM=TRUE,
                             BayesMaxPNormal=0.3, # More stringent posterior threshold
                             num_threads=128, # Optimize computational load
                             leiden_resolution=0.0001, # Only for rerunning the subclustering
                            # up_to_step=15
                             ) 
message(glue::glue('InferCNV complete. Results folder can be found at ', outDir))


### Results:

# infercnv.preliminary.png : the preliminary inferCNV view (prior to denoising or HMM prediction)
# infercnv.png : the final heatmap generated by inferCNV with denoising methods applied.
# infercnv.references.txt : the 'normal' cell matrix data values.
# infercnv.observations.txt : the tumor cell matrix data values
# infercnv.observation_groupings.txt : group memberships for the tumor cells as clustered.
# infercnv.observations_dendrogram.txt : the newick formatted dendrogram for the tumor cells that matches the heatmap.


##### Update seurat obj with inferCNV results
s1 <- add_to_seurat(seurat_obj = s1,
                           infercnv_output_path = outDir)

# Save subsetted object with cnv details
#obj_name = 'merged_flow_unintegrated_cnv.rds'
#saveRDS(s1, paste0(outDir, obj_name))


message('InferCNV complete.')


