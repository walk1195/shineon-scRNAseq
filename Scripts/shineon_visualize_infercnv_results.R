
out_dir <- '/scratch.global/walk1195/shineon/Infercnv3/'

s1.flow <- readRDS(glue::glue('{objDir}merged_flow_Q3Q4_filtered_processed.rds'))

# Read in obj
obj  <- readRDS(file.path("/scratch.global/walk1195/shineon/Infercnv3/run.final.infercnv_obj"))
expr <- obj@expr.data
gord <- obj@gene_order # rownames = genes; columns chr, start, stop
meta <- s1.flow@meta.data # grab meta
neutral <- 1 # center of  denoised values

cells <- intersect(colnames(expr), rownames(meta))
ct    <- meta[cells, "infercnv_group"]
grp_mean <- sapply(split(cells, ct), function(cc) rowMeans(expr[, cc, drop = FALSE]))

chr_levels <- unique(gord$chr)
gene_df <- as.data.frame(grp_mean) |>
  mutate(gene = rownames(grp_mean), chr = gord[gene, "chr"],
         start = gord[gene, "start"], stop = gord[gene, "stop"]) |>
  pivot_longer(-c(gene, chr, start, stop), names_to = "orig.ident", values_to = "expr") |>
  mutate(chr = factor(chr, levels = chr_levels), dev = abs(expr - neutral))

f_reg <- list.files(out_dir, pattern = "pred_cnv_regions.dat$", full.names = TRUE)
f_reg
# [1] "/scratch.global/walk1195/infercnv_results_0.5/PreTx//17_HMM_predHMMi6.leiden.hmm_mode-subclusters.pred_cnv_regions.dat"                   
# [2] "/scratch.global/walk1195/infercnv_results_0.5/PreTx//HMM_CNV_predictions.HMMi6.leiden.hmm_mode-subclusters.Pnorm_0.5.pred_cnv_regions.dat"

f_reg <- list.files(out_dir, pattern = "Pnorm_0.3.*pred_cnv_regions.dat$", full.names = TRUE)[1]
f_grp <- list.files(out_dir, pattern = "cell_groupings$",       full.names = TRUE)[1]
reg <- read.table(f_reg, header = TRUE, sep = "\t")
grp <- read.table(f_grp, header = TRUE, sep = "\t")   # check head(grp): should map subcluster -> cell
grp$orig.ident <- meta[grp$cell, "orig.ident"]
n_ct <- table(grp$orig.ident)

neutral_state <- if (max(reg$state) > 3) 3 else 2     # i6 -> 3, i3 -> 2

chr_k  <- gord["KLF2", "chr"]
klf2   <- gord["KLF2", "start"]

events <- reg |> filter(state != neutral_state) |>
  inner_join(grp, by = "cell_group_name", relationship = "many-to-many") |>
  group_by(chr, start, end, state, orig.ident) |>
  summarise(n_cells = n_distinct(cell), .groups = "drop") |>
  mutate(frac = n_cells / as.numeric(n_ct[orig.ident]),
         size_mb = (end - start) / 1e6,
         type = ifelse(state < neutral_state, "Loss", "Gain"),
         label = sprintf("%s:%.1f-%.1f Mb", chr, start / 1e6, end / 1e6),
         has_KLF2 = chr == chr_k & start <= klf2 & end >= klf2)


# Top events per cell type AND direction (grabbing gains and losses)
#min_frac <- 0.10   # event must be present in at least 10% of the cell type
events <- events |> # Filter out X and Y events
  filter(!grepl("^chr(X|Y)", chr))
# 
top_events <- events |> group_by(orig.ident, type) |>
  slice_max(frac * size_mb, n = 5, with_ties = FALSE) |> ungroup()


# -------- Chromosome wide plots -------- 
umap_colors <- custom_palette

# Drop X and Y 
auto <- paste0("chr", 1:38)
chr_len <- gord |> filter(chr %in% auto) |> group_by(chr) |> summarise(len = max(stop))

# Set common theme
#######################################
lab_chr <- function(x) sub("chr", "", x)
common <- list(
  ggh4x::facet_grid2(
    orig.ident ~ chr, scales = "free_x", space = "free_x", labeller = labeller(chr = lab_chr),
    strip = ggh4x::strip_themed(
      background_y = ggh4x::elem_list_rect(
        fill = custom_palette,
        colour = "black"))),
  scale_x_continuous(expand = c(0, 0)),
  theme_classic(),
  theme(panel.spacing.x = unit(0.1, "lines"),
        panel.border = element_rect(color = "grey70", fill = NA, linewidth = 0.3),
        axis.title = element_text(size = 13),
        axis.text.y = element_text(size = 10),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        strip.text.x = element_text(size = 8, angle=90),
        strip.text.y = element_text(size = 7, face = "bold"),
        axis.line.x = element_blank()))


# Get KLF2 marker location
klf2_df <- expand.grid(orig.ident = unique(events$orig.ident), chr = chr_k, stringsAsFactors = FALSE)
klf2_df$x <- klf2 / 1e6

bin <- 0.5   # Mb
bins <- chr_len |> rowwise() |>
  mutate(mid = list(seq(bin / 2, len / 1e6, by = bin))) |> tidyr::unnest(mid)
#######################################


# (2) Mean modified expression profiles
#bcell_types <- c("DHSA_q1019", "DHSA_q3016", "DHSA_2101_Q3Q4", "DHSA_2102_Q4")
bcell_types <- c('DHSA_q1016', "DHSA_q1019", "DHSA_q3016", 'B-cells')
bcell_types <- c('DHSA_q1016', "DHSA_q1019", "DHSA_q3016")

thr <- neutral    # red above, blue below; use median(expr) if you prefer

# Data: B cell types only, ordered along each chromosome
# prof <- gene_df |>
#   filter(chr %in% auto, cell_type %in% bcell_types) |>
#   mutate(chr = factor(chr, levels = auto),
#          cell_type = factor(cell_type, levels = bcell_types),
#          pos = start / 1e6) |>
#   arrange(cell_type, chr, pos) |>
#   mutate(up = pmax(expr, thr), down = pmin(expr, thr))
#call_frac <- 0.10   # a call must be carried by at least this fraction of the cell type; raise to be stricter
call_frac <- 0
prof <- gene_df |>
  filter(chr %in% auto, orig.ident %in% bcell_types) |>
  mutate(chr = factor(chr, levels = auto),
         orig.ident = factor(orig.ident, levels = bcell_types),
         pos = start / 1e6) |>
  arrange(orig.ident, chr, pos)

# Mark each gene that falls inside a denoised HMM call
prof$call <- NA_character_
calls <- events |> filter(frac >= call_frac)
for (i in seq_len(nrow(calls))) {
  idx <- as.character(prof$orig.ident) == calls$orig.ident[i] &
    as.character(prof$chr) == calls$chr[i] &
    prof$start >= calls$start[i] & prof$start <= calls$end[i]
  prof$call[idx] <- calls$type[i]
}

# Color only inside calls, in the direction of the call
prof <- prof |>
  mutate(up   = ifelse(call %in% "Gain" & expr > thr, expr, thr),
         down = ifelse(call %in% "Loss" & expr < thr, expr, thr))


hl <- events |>
  filter(has_KLF2, frac >= call_frac, orig.ident %in% bcell_types) |>
  mutate(chr = factor(chr, levels = auto),
         orig.ident = factor(orig.ident, levels = bcell_types),
         xmin = start / 1e6, xmax = end / 1e6,
         ymin = ifelse(type == "Gain", thr, -Inf),   # gain: neutral line up
         ymax = ifelse(type == "Gain", Inf, thr))    # loss: neutral line down

hl |> dplyr::select(orig.ident, type, label, frac)   # shows what will be boxed

# Symmetric y range around neutral, so the neutral line sits at the middle of each panel
ylim_d <- ceiling(max(abs(prof$expr - thr), na.rm = TRUE) * 100) / 100

klf2_df <- expand.grid(orig.ident = factor(bcell_types, levels = bcell_types),
                       chr = factor(chr_k, levels = auto))
klf2_df$x <- klf2 / 1e6

chr_myc <- gord["MYC", "chr"]
myc     <- gord["MYC", "start"]

myc_df <- expand.grid(orig.ident = factor(bcell_types, levels = bcell_types),
                      chr = factor(chr_myc, levels = auto))
myc_df$x <- myc / 1e6

ggplot(prof, aes(pos)) +
  # Gains cover the top half of the panel, losses the bottom half
  #geom_rect(data = hl, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
  #          inherit.aes = FALSE, fill = "gold", alpha = 0.35, color = "goldenrod3", linewidth = 0.3) +
  geom_hline(yintercept = thr, linetype = "dashed", color = "grey50", linewidth = 0.3) +
  geom_ribbon(aes(ymin = thr, ymax = up),   fill = "firebrick", color = NA) +
  geom_ribbon(aes(ymin = down, ymax = thr), fill = "royalblue", color = NA) +
  geom_line(aes(y = expr), linewidth = 0.25, color = "black") +
  # geom_vline(data = myc_df, aes(xintercept = x), color = "black", linetype = "dashed", linewidth = 0.4) +
  #geom_vline(data = klf2_df, aes(xintercept = x), color = "black", linetype = "dashed", linewidth = 0.4) +
  facet_grid(orig.ident ~ chr, scales = "free_x", space = "free_x",
             labeller = labeller(chr = lab_chr, orig.ident = label_wrap_gen(12))) +
  labs(x = "Chromosome", y = "Modified relative expression") +
  theme_classic() + common
ggsave(paste0(resDir, 'CNV_heatmap_all_quadrants_denoised.png'), dpi=400, height=5, width=12)
ggsave(paste0(resDir, 'CNV_heatmap_q3_q1_refbcell_denoised.png'), dpi=400, height=5, width=12)
ggsave(paste0(resDir, 'CNV_heatmap_q3_q1_querybcell_denoised.png'), dpi=400, height=5, width=12)

### Identifying which genes are within chr 16 gains
# 1. Gain calls on chr16 in DHSA_q3016
gains16 <- events |>
  filter(orig.ident == "DHSA_q3016", chr == "chr16", type == "Gain") |>
  rename(ev_start = start, ev_end = end)

gains16 |> arrange(ev_start) |> dplyr::select(chr, ev_start, ev_end, state, n_cells, frac, size_mb)

# 2. Genes on chr16 that overlap any gain region
genes16 <- gord |>
  tibble::rownames_to_column("gene") |>
  filter(chr == "chr16")

gene_gain <- genes16 |>
  inner_join(gains16, by = join_by(chr, overlaps(start, stop, ev_start, ev_end)))

# 3. One row per gene (a gene can hit several overlapping calls)
gain_genes <- gene_gain |>
  group_by(gene, chr, start, stop) |>
  summarise(n_calls  = n(),
            max_state = max(state),
            max_frac  = max(frac),
            .groups = "drop") |>
  left_join(
    gene_df |> filter(orig.ident == "DHSA_q3016") |> dplyr::select(gene, expr),
    by = "gene") |>
  arrange(start)

# Save list
write_tsv(gain_genes, paste0(resDir,"gain_genes.tsv"))


### Most interesting genes:
    # EZH2 (1.58 Mb)
          # Best known cancer gene in the interval and it sits in the strongest part of the signal (~1.14)
          # It is a recurrent gain/overexpression target in many tumors
          # Has been linked to endothelial gene regulation and angiogenesis
          # Druggable (tazemetostat)
    # FGFR1 (27.77 Mb) and its neighbors NSD3, KAT6A, ASH2L, ADAM9, TACC1, EIF4EBP1
          # 8p11 amplicon implicated in several human cancers
          # FGF/FGFR1 signaling is central to endothelial biology, so FGFR1 is plausible for a vascular tumor
          # KAT6A and NSD3 are also actively pursued as drug targets
          # The caveat is that this block sits at a moderate ~1.065-1.075.
    # VEGFC (53.9 Mb)
          # Pro-angiogenic and lymphangiogenic ligand
          # In the weak trough (~1.02) so least well supported by the inferCNV signal
    # NRG1 (32.4-33.6 Mb)
          # Ligand for ERBB3/ERBB4, giving a possible autocrine growth loop. 
          # It’s a large gene that is also a common fusion partner, so a gain is a less clean mechanism than a mutation.

# FeaturePlot(s1.flow, features=c('EZH2', 'FGFR1', 'VEGFC', 'NRG1'))

# pb <- AggregateExpression(s1.flow, assays = "RNA", group.by = "orig.ident")$RNA
# colnames(pb) <- gsub("-", "_", colnames(pb))   # AggregateExpression swaps _ for -
# 
# # CPM-normalize each pseudobulk
# cpm <- sweep(pb, 2, colSums(pb), "/") * 1e6
# 
# # Keep genes with decent expression in at least one of the two samples
# keep <- rowSums(pb[, c("DHSA_q3016", "DHSA_q1016")]) >= 20
# lfc <- log2((cpm[, "DHSA_q3016"] + 1) / (cpm[, "DHSA_q1016"] + 1))
# lfc <- lfc[keep]
# 
# gene_chr <- setNames(gord$chr, rownames(gord))
# auto <- paste0("chr", 1:38)
# 
# df <- data.frame(gene = names(lfc), lfc = lfc) |>
#   mutate(chr = gene_chr[gene],
#          group = case_when(
#            gene %in% gain_genes$gene ~ "chr16 gain",
#            chr %in% setdiff(auto, "chr16") ~ "other autosomes",
#            TRUE ~ NA_character_)) |>
#   filter(!is.na(group))
# 
# # Center on the global median so library-size differences drop out
# df$lfc_c <- df$lfc - median(df$lfc)
# 
# boxplot(lfc_c ~ group, df, ylab = "log2(q3016/q1016), median-centered")
# abline(h = 0, lty = 2)
# wilcox.test(lfc_c ~ group, df)
# tapply(df$lfc_c, df$group, median)
# 
# # Per-chromosome view: is chr16 an outlier, or one of many?
# boxplot(lfc_c ~ factor(chr, levels = auto), df[df$chr %in% auto, ], las = 2)
# abline(h = 0, lty = 2)

chr16_gain <- gain_genes$gene

s1.flow <- AddModuleScore(s1.flow, features = list(chr16_gain), name = "chr16_gain_module_score")
s1.flow$chr16_gain_module_score <- s1.flow$chr16_gain_module_score1
s1.flow$chr16_gain_module_score1 <- NULL

FeaturePlot(s1.flow, features='chr16_gain_module_score') + ggtitle('Chr16 Gain Module Score Expression')
ggsave(paste0(resDir, 'feature_plot_chr16_module_score.png'), dpi=400, height=7, width=8)


VlnPlot(s1.flow, features='chr16_gain_module_score', group.by = 'orig.ident', cols=custom_palette) +
  ggtitle('Chr16 Gain Module Score Expression') +
  labs(x='Sample')
ggsave(paste0(resDir, 'violin_plot_chr16_module_score.png'), dpi=400, height=7, width=8)



