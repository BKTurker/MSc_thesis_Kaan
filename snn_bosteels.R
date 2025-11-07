# 1. Load packages 
library(nichenetr) # Core of Sigma-NicheNet
library(tidyverse) # Data manipulation
library(Seurat) # Handles scRNA-seq object
library(ggplot2)
library(cowplot)
library(igraph)
library(DiagrammeR)
library(DiagrammeRsvg)
library(rsvg)
library(magrittr)
library(scales)

# 2. Set file paths
data.dir <- "./data" # Folder with network/model files
seurat.path <- "./NN_test_DC1_chol/GSE228544_seuratObj_paper_dietSAM2and3_WT_subset_2023.rds"
geneset.path <- "./NN_test_DC1_chol/geneset_homeo_DC1.txt" # File with genes important in cDC1s
results.dir <- "./results" # Folder to save outputs

# 3. Load data
seuratObj <- readRDS(seurat.path)
Idents(seuratObj) <- "final_annotation2021" # Set cluster labels
receiver <- "Late mature cDC1s" # Focus cell type

# Define receiver expressed genes and gene set of interest
expressed_genes_receiver <- get_expressed_genes(receiver, seuratObj, pct = 0.10) # Get genes expressed in receiver cells
geneset_oi <- read_tsv(geneset.path, col_names = "gene") %>%
  pull(gene) %>% intersect(rownames(seuratObj))

# 4. Load SigmaNicheNet model files
lr_network <- readRDS(file.path(data.dir, "lr_network_metalinks_mouseNNv2.rds")) # Ligand-receptor pairs
lt_matrix <- readRDS(file.path(data.dir, "lt_matrix_metalinks_mouseNNv2.rds")) # Ligand-target gene matrix
gr_network <- readRDS(file.path(data.dir, "gr_network_metalinks_mouseNNv2.rds"))
sig_network <- readRDS(file.path(data.dir, "sig_network_metalinks_mouseNNv2.rds"))
weighted_networks <- readRDS(file.path(data.dir, "wn_metalinks_mouseNNv2_hubcorrected.rds"))
ligand_tf_matrix <- readRDS(file.path(data.dir, "ltf_matrix_metalinks_mouseNNv2.rds")) %>% t()

# 5. Contextualization based on tissue
metalinksv1 <- read_csv(file.path(data.dir, "metalinks_data.csv")) # Contains info on which metabolites are found in which tissues
context_ligands <- metalinksv1 %>%
  filter(str_detect(`Tissue Location`, "Spleen|All Tissues")) %>%
  pull(MetName) %>% unique()

# 6. Filter networks 
receptors <- lr_network$to %>% unique()
expressed_receptors <- intersect(receptors, expressed_genes_receiver)

lr_network_expressed <- lr_network %>%
  filter(to %in% expressed_receptors & from %in% context_ligands) # Ligand-receptor pairs relevant to spleen and expressed
potential_ligands <- unique(lr_network_expressed$from) # Unique ligands from this filtered network

# 7. Predict ligand activities
ligand_activities <- predict_ligand_activities(
  geneset = geneset_oi,
  background_expressed_genes = expressed_genes_receiver,
  ligand_target_matrix = lt_matrix,
  potential_ligands = potential_ligands
) %>% arrange(desc(aupr_corrected))
# Core prediction function. Ranks ligands based on how well they could explain the geneset in receiver cells

write_csv(ligand_activities, file.path(results.dir, "ligand_activities.csv"))

# 8. Plot ligand activity distribution 
p_hist_lig_activity <- ggplot(ligand_activities, aes(x = pearson)) +
  geom_histogram(color = "black", fill = "darkorange") +
  geom_vline(aes(xintercept = min(top_n(ligand_activities, 20, pearson)$pearson)), 
             color = "red", linetype = "dashed", size = 1) +
  labs(x = "Ligand Activity (Pearson Correlation)", y = "# Ligands") +
  theme_classic() # Histogram of ligand activities, pearson correlation between predicted vs observed response
ggsave(file.path(results.dir, "ligand_activity_histogram.png"), p_hist_lig_activity, dpi = 300)

# 9. Visualize ligand-target links 
best_ligands <- ligand_activities %>% top_n(20, pearson) %>% pull(test_ligand) # Top 20 ligands ranked by pearson

# Get predicted links between these ligands and geneset
ligand_target_links_df <- map_dfr(best_ligands, get_weighted_ligand_target_links,
                                  geneset = geneset_oi, ligand_target_matrix = lt_matrix, n = 250)

ligand_target_matrix_vis <- prepare_ligand_target_visualization(ligand_target_links_df, lt_matrix, cutoff = 0.25)
order_ligands <- intersect(best_ligands, colnames(ligand_target_matrix_vis)) %>% rev()
order_targets <- ligand_target_links_df$target %>% unique()

vis_ligand_target <- ligand_target_matrix_vis[order_targets, order_ligands] %>% t()
rownames(vis_ligand_target)[rownames(vis_ligand_target) == "CL(...)"] <- "CL"

p_ligand_target_network <- vis_ligand_target %>%
  make_heatmap_ggplot("Top DC1 Ligands (Spleen)", "Homeostatic Signature Genes", color = "purple",
                      legend_position = "top", x_axis_position = "top", legend_title = "Reg. Potential") +
  scale_fill_gradient2(low = "white", high = "purple", breaks = c(0, 0.02, 0.04)) +
  theme(axis.text.x = element_text(face = "italic"))
ggsave(file.path(results.dir, "ligand_target_heatmap.png"), p_ligand_target_network, dpi = 300)
# Plot: ligands (rows) vs targets (columns)

# 10. Visualize ligand-receptor heatmap 
lr_top <- lr_network %>% filter(from %in% best_ligands, to %in% expressed_receptors) %>% distinct(from, to)
lr_weights <- weighted_networks$lr_sig %>% filter(from %in% best_ligands, to %in% lr_top$to) # weights from network model

lr_matrix <- lr_weights %>% spread(from, weight, fill = 0) %>%
  column_to_rownames("to") %>% as.matrix() # Build matrix for hetmap

# Clustering
clust_receptors <- hclust(dist(lr_matrix, method = "binary"), method = "ward.D2")
clust_ligands <- hclust(dist(t(lr_matrix), method = "binary"), method = "ward.D2")

vis_lr <- lr_matrix[clust_receptors$labels[clust_receptors$order],
                    clust_ligands$labels[clust_ligands$order]]

p_lr_heatmap <- vis_lr %>% t() %>%
  make_heatmap_ggplot("Top Ligands", "Expressed Receptors", color = "mediumvioletred",
                      legend_title = "Interaction Potential", x_axis_position = "top") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(file.path(results.dir, "ligand_receptor_heatmap.png"), p_lr_heatmap, dpi = 300)

# 11. Signaling path graph (Example: Cholesterol)
ligands_oi <- "Cholesterol"
targets_oi <- c("Cyp51", "Fdft1", "Fdps")

signaling_graph <- get_ligand_signaling_path(
  ligands_all = ligands_oi,
  targets_all = targets_oi,
  weighted_networks = weighted_networks,
  ligand_tf_matrix = ligand_tf_matrix,
  top_n_regulators = 4,
  minmax_scaling = TRUE
) # Get signaling path: Cholesterol -> TFs -> target genes

graph <- diagrammer_format_signaling_graph(signaling_graph, ligands_all = ligands_oi,
                                           targets_all = targets_oi, sig_color = "indianred", gr_color = "steelblue")

# Export as SVG
svg_out <- export_svg(render_graph(graph, layout = "tree"))
writeLines(svg_out, file.path(results.dir, "signaling_graph_cholesterol.svg"))

# --------------------
str(lr_network)
if (!requireNamespace("org.Mm.eg.db", quietly = TRUE)) {
  BiocManager::install("org.Mm.eg.db")       
}
library(org.Mm.eg.db)
library(AnnotationDbi)

gpcr_list <- AnnotationDbi::select(
  org.Mm.eg.db,
  keys     = "GO:0004930",
  keytype  = "GO",          # by GO term
  columns  = "SYMBOL"       
) %>% pull(SYMBOL) %>% unique()
receptors_in_model   <- lr_network$to %>% unique()
gpcr_receptors_model <- intersect(receptors_in_model, gpcr_list)

length(gpcr_receptors_model)   # how many GPCRs are present?
head(gpcr_receptors_model)     # preview
