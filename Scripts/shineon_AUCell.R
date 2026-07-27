#############################################################################################
############################################################################################
### Hemangiosarcoma Early Detection Test: Running AUCell on Flow Sorted Datasets
### Samples: see README.md
### Author: Grace Walker
### Date: July 24, 2026
#############################################################################################

# We want to run AUCell on the flow sorted cells to see if we can determine enrichment of any pathways or gene sigs
### The following code is adapted from ALSF tutorial

#############################################################################################

# -------------------------------------------------------------------------------------------
# Debugging: 
# sample_id <- 'DHSA_q1016'
# -------------------------------------------------------------------------------------------

# Load libs
library(AUCell)
library(tidyverse) # for data manipulation
library(Seurat) # for Seurat processing
library(GSEABase) # for gene sets
library(msigdbr) # for gene sets


# Load functions
source(fs::path("Scripts/utils/", "aucell_functions.R")) # Going to have to go find the functions script, loads plot_recovery_curve() function

# -------------------------------------------------------------------------------------------
# Set paths
# -------------------------------------------------------------------------------------------
projDir <- getwd()
objDir <- "Objects/"
outDir <- "Figures/Aggregate_flow_5/07.23.26/aucell/"

# -------------------------------------------------------------------------------------------
# Read in data
# -------------------------------------------------------------------------------------------

s1 <- readRDS(paste0(objDir,'merged_flow_Q3Q4_filtered_processed.rds'))

#############################################################################################

# First, we need to think critically about which gene sets we are interested in testing enrichment for
# Let's take a moment to scan MSigDB / literature.......

# Ultimately we want to test for endothelial, myeloid, lymphoid, platelet, mesenchymal, angiogenic, proliferative, and progenitor sigs

gene_sets_of_interest <- c(endo = "GOBP_ENDOTHELIAL_CELL_DEVELOPMENT", # C5
                           myeloid = "MA_MYELOID_DIFFERENTIATION_UP", # C2
                           platelet = "GNATENKO_PLATELET_SIGNATURE",
                           integrin = "GOBP_INTEGRIN_MEDIATED_SIGNALING_PATHWAY") # C5

# Grab from msigdb
c5 <- msigdbr(species = "Canis lupus familiaris",category = "C5",subcategory = "GO:BP")
c2 <- msigdbr(species = "Canis lupus familiaris",category = "C2")
msig <- bind_rows(c5,c2)

# Create a geneset collection 
gene_set_collection <- gene_sets_of_interest |>
  purrr::map(
    \(gene_set_name) {
      msig |>
        dplyr::filter(gs_name == gene_set_name) |>
        dplyr::pull(gene_symbol) |>
        unique() |>
        GeneSet(
          setName = gene_set_name,
          geneIdType = SymbolIdentifier()
        )
    }
  ) |>
  GeneSetCollection()

# Need counts matrix in sparse format
counts <- GetAssayData(s1, assay = "RNA",layer = "counts")

# Print counts before
for (set in names(gene_set_collection)) {
  print(paste0('No. genes in ', set, ': ', length(geneIds(gene_set_collection[[set]]))))
}

# Before we build rankings, lets make sure there are no genes in geneSets that aren't in our matrix
gene_set_collection <- subsetGeneSets(gene_set_collection, rownames(counts))

# Print counts after
for (set in names(gene_set_collection)) {
  print(paste0('No. genes in ', set, ': ', length(geneIds(gene_set_collection[[set]]))))
}

# Reproducibility
set.seed(107)

# Build cell rankings
cell_rankings <- AUCell_buildRankings(counts, plotStats = TRUE, verbose = TRUE)
# ggsave(file=glue::glue('{outDir}aucell_genes_histogram.png'), plot=p,dpi=400, height=5, width=6) -- doesn't work, need another method for saving

### A note about MaxRank (adapted from ALSF tutorial):
# The `AUCell` authors recommend making sure most cells have at least the number of genes we will use as the max rank to calculate the AUC
    # The AUC max rank value tells `AUCell` the cutoff in the gene rankings to use for calculating AUC
    # If we picked a max rank HIGHER than the no. of genes detected in most cells, the non-detected genes that are randomly ordered would play an outsized role in our AUC values

# Inspect different max rank values
# Default (5%)
nrow(cell_rankings) * 0.05 # 833.5
# 1%
nrow(cell_rankings) * 0.01 # 166.7 - makes more sense

# Round and save as max rank
aucMaxRank <- ceiling(nrow(cell_rankings) * 0.01)


# Testing a recovery curve plot
cell_barcodes <- rownames(s1@meta.data[s1$orig.ident == "DHSA_q3016", ]) # grabbing q3 cells

plot_recovery_curve(cell_rankings,
                    gene_set_collection,
                    gene_set_name = "GOBP_ENDOTHELIAL_CELL_DEVELOPMENT",
                    barcode = "DHSA_q3016_TTCGCTGTCTGGCCTT-1_1",
                    auc_max_rank = aucMaxRank)  # 1% threshold

cell_auc <- AUCell_calcAUC(
  geneSets = gene_set_collection,
  rankings = cell_rankings,
  aucMaxRank = aucMaxRank)

# Convert to df
# Extract AUC
auc_df <- cell_auc@assays@data$AUC |>
  # Transpose
  t() |>
  # Convert to data frame
  as.data.frame() |>
  # Make the barcodes a column
  tibble::rownames_to_column("barcodes") 

# Look at first few rows
head(auc_df)

# Explore thresholds
auc_assignments <- AUCell_exploreThresholds(cell_auc, plotHist = TRUE, assign = TRUE)


# Now create a df to plot results
auc_plotting_df <- auc_df |>
  tidyr::pivot_longer(!barcodes,
                      names_to = "gene_set",
                      values_to = "auc") |>
  dplyr::mutate(
    # Create a new logical column called assigned
    assigned = dplyr::case_when(
      # endo
      gene_set == gene_sets_of_interest[["endo"]] & 
        barcodes %in% auc_assignments[[gene_sets_of_interest[["endo"]]]]$assignment ~ TRUE,
      # myeloid
      gene_set == gene_sets_of_interest[["myeloid"]] & 
        barcodes %in% auc_assignments[[gene_sets_of_interest[["myeloid"]]]]$assignment ~ TRUE,
      # platelet
      gene_set == gene_sets_of_interest[["platelet"]] & 
        barcodes %in% auc_assignments[[gene_sets_of_interest[["platelet"]]]]$assignment ~ TRUE,
      # integrin
      gene_set == gene_sets_of_interest[["integrin"]] & 
        barcodes %in% auc_assignments[[gene_sets_of_interest[["integrin"]]]]$assignment ~ TRUE,
      # Otherwise, set to FALSE
      .default = FALSE
    )
  )

# Inspect results
auc_plotting_df

# Create separate df to draw vertical lines of thresholds
auc_threshold_df <- data.frame(
  gene_set = gene_sets_of_interest,
  # Grab thresholds associated with each gene set from assignements object
  threshold = c(auc_assignments[[gene_sets_of_interest["endo"]]]$aucThr$selected, 
                auc_assignments[[gene_sets_of_interest["myeloid"]]]$aucThr$selected,
                auc_assignments[[gene_sets_of_interest["platelet"]]]$aucThr$selected,
                auc_assignments[[gene_sets_of_interest["integrin"]]]$aucThr$selected))
auc_threshold_df



### Density plot
auc_plotting_df |>
  ggplot2::ggplot(
    ggplot2::aes(
      x = auc,  # AUC values
      color = assigned,  # Group by assignment
      fill = assigned,   # Group by assignment
    )
  ) +
  ggplot2::geom_density(alpha = 0.2) +
  # Draw a vertical dotted line showing the threshold for each gene set
  ggplot2::geom_vline(data = auc_threshold_df,
                      mapping = ggplot2::aes(xintercept = threshold),
                      lty = 2) +
  # Plot each gene set in its own facet
  ggplot2::facet_grid(cols = ggplot2::vars(gene_set)) +
  # Use a built-in theme
  ggplot2::theme_bw()


# Save results
auc_plotting_df |> 
  readr::write_tsv(output_file)

# Rename cols for plotting
auc_df <- auc_df |>
  # Use shorter names
  dplyr::rename(#endo_auc = gene_sets_of_interest[["endo"]],
                #myeloid_auc = gene_sets_of_interest[["myeloid"]],
                #platelet_auc = gene_sets_of_interest[["platelet"]],
                integrin_auc = gene_sets_of_interest[["integrin"]],)

# Add back to seurat obj
s1 <- AddMetaData(
  object = s1,
  metadata = auc_df
)

# Plot UMAP
FeaturePlot(s1, features='platelet_auc')
FeaturePlot(s1, features='endo_auc')
FeaturePlot(s1, features='myeloid_auc')
FeaturePlot(s1, features='integrin_auc')


