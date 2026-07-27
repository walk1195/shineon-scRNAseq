#############################################################################################
############################################################################################
### ShineOn: Functional Enrichment & Pathway Analysis of Q3 Cells
### Samples: see README.md
### Author: Grace Walker
### Date: April 22, 2026
#############################################################################################
#############################################################################################

# Set up environment
# -------------------------------------------------------------------------------------------

# Load libs
library(Seurat) # For seurat objects
library(SingleCellExperiment) # For sce objects
library(tidyverse) # Data manipulation & visualization
library(UCell) # For gene set scoring
library(msigdbr) # For gene sets

# Params
options(future.globals.maxSize = 4 * 1024^3)  # Set to 4 GB
gc() # free up memory

# Set dirs
projDir <- getwd()
objDir <- "Objects/"

# Read in data
s1.flow <- readRDS(glue::glue('{objDir}merged_flow_unintegrated.rds'))

# -------------------------------------------------------------------------------------------

#############################################################################################
# Get GSEA gene sets of interest
#############################################################################################
hallmark <- msigdbr(species = "Homo sapiens", category = 'H')
ontology <- msigdbr(species = "Homo sapiens", category = 'C5')
onco <- msigdbr(species = "Homo sapiens", category = 'C6')

hallmark_gs <- split(hallmark$gene_symbol, hallmark$gs_name)
ontology_gs <- split(ontology$gene_symbol, ontology$gs_name)
onco_gs <- split(onco$gene_symbol, onco$gs_name)


# Score cells
## Return as seurat object
# H (Hallmark)
s1.flow.hallmark <- AddModuleScore_UCell(s1.flow, features=hallmark_gs, name=NULL)
# C5 (Gene ontology)
s1.flow.onto <- AddModuleScore_UCell(s1.flow, features=ontology_gs, name=NULL)
# C6 (Oncology)
s1.flow.onco <- AddModuleScore_UCell(s1.flow, features=onco_gs, name=NULL)


# Checking how many genes are present in dataset
ontology_representation <- sapply(ontology_gs, function(gs) {
  mean(gs %in% rownames(s1.flow))})

#############################################################################################
# Visualize results
#############################################################################################

FeaturePlot(s1.flow.hallmark, features = names(hallmark_gs)[1:2]) &
  theme(aspect.ratio = 1,
        axis.ticks = element_blank(),
        axis.text = element_blank(),
        axis.title = element_blank())

FeaturePlot(s1.flow.onto, features = names(ontology_gs)[1:2]) &
  theme(aspect.ratio = 1,
        axis.ticks = element_blank(),
        axis.text = element_blank(),
        axis.title = element_blank())






