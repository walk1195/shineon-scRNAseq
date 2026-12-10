### Rerunning scibet over flow sorted quadrant cells ###

# Load pre-trained scibet model
model <- readr::read_csv("~/Resources/major_human_cell_types.csv")
model <- pro.core(model)

# Load seurat object that will become the query dataset
samples <- c('DHSA_q1016', 'DHSA_q1019', 'DHSA_q3016')

# Run SciBet
s1 <- s1.flow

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
  
# Store meta
meta <- s1@meta.data[, c("scibet", "scibet2")]

DimPlot(s1, group.by='scibet2') + ggtitle('SciBet Annotations')

# Histograms
samples <- c("DHSA_q1016", "DHSA_q1019", "DHSA_q3016")


scibet_cols <- c("#1B9E77", "#D95F02", "#7570B3", "#E7298A", "#66A61E", "#E6AB02", "#A6761D", "#17BECF",
               "#A6CEE3", "#1F78B4", "#B2DF8A", "#33A02C", "#FB9A99", "#FF7F00", "#FDBF6F", "#E31A1C",
               "#CAB2D6", "#6A3D9A", "#FFFF99", "#B15928", "#BC80BD", "#8DD3C7", "#006400")


all_types <- names(prd(query[1, , drop = FALSE]))

for (s in samples) {
  meta.sub <- meta[meta$orig.ident == s, ]
  p <- ggplot(meta.sub, aes(x = scibet)) +
    geom_bar(aes(y = after_stat(prop), group = 1),
             fill = custom_palette[s], color = "black") +
    ylab("Proportion") +
    ggtitle(s) +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    scale_x_discrete(drop = FALSE)
  
  ggsave(filename = paste0(resDir, "scibet_histogram", s, ".png"),
         plot = p, width = 6, height = 5, dpi = 400)
}

all_types <- colnames(model)

for (s in samples) {
  meta.sub <- meta[meta$orig.ident == s, ]
  meta.sub$scibet <- factor(meta.sub$scibet, levels = all_types)
  
  p <- ggplot(meta.sub, aes(x = scibet)) +
    geom_bar(aes(y = after_stat(prop), group = 1),
             fill = custom_palette[s], color = "black") +
    ylab("Proportion") +
    ggtitle(s) +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          title=element_text(face='bold')) +
    scale_x_discrete(drop = FALSE)
  
  ggsave(filename = paste0(resDir, "scibet_histogram_all_", s, ".png"),
         plot = p, width = 7, height = 5, dpi = 400)
}


### Prediction confidence
scores <- prd(query, result = "table")

# Inspect output
dim(scores)
head(scores)

scores <- as.matrix(scores)

top2 <- t(apply(scores, 1, function(x) sort(x, decreasing = TRUE)[1:2]))

confidence <- data.frame(
  cell = rownames(scores),
  predicted = colnames(scores)[max.col(scores)],
  top_score = top2[, 1],
  second_score = top2[, 2],
  margin = top2[, 1] - top2[, 2]
)

summary(confidence$margin)

s <- "DHSA_q1016"  # choose sample
cells <- rownames(s1@meta.data)[s1$orig.ident == s]
conf.sub <- confidence[confidence$cell %in% cells, ]

summary(conf.sub$margin)
