# SigmaNicheNet analysis: Bosteels cholesterol/cDC1 benchmark

# This script applies a supervisor-provided SigmaNicheNet workflow to the Bosteels et al. cDC1 maturation dataset.
# It was used in the MSc thesis "SigmaNicheNet: Modeling metabolite-mediated cell-cell communication" to evaluate whether SigmaNicheNet prioritizes cholesterol from the late-mature cDC1 homeostatic maturation signature.
# The script was not developed as a general SigmaNicheNet package.
# It is provided here for reproducibility of the thesis analysis.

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

if (!dir.exists(results.dir)) {
  dir.create(results.dir, recursive = TRUE)
}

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

# 7. Predict ligand activities ----
ligand_activities <- predict_ligand_activities(
  geneset = geneset_oi,
  background_expressed_genes = expressed_genes_receiver,
  ligand_target_matrix = lt_matrix,
  potential_ligands = potential_ligands
) %>%
  dplyr::arrange(dplyr::desc(aupr_corrected)) %>%
  dplyr::mutate(
    rank = dplyr::row_number(),
    pearson_90th = stats::quantile(pearson, 0.90, na.rm = TRUE),
    pass_pearson90 = pearson >= pearson_90th
  )

write_csv(ligand_activities, file.path(results.dir, "ligand_activities.csv"))

# Find cholesterol rank among all tested candidate metabolites ----

cholesterol_result <- ligand_activities %>%
  dplyr::filter(test_ligand == "Cholesterol") %>%
  dplyr::select(
    rank,
    test_ligand,
    aupr_corrected,
    pearson,
    pearson_90th,
    pass_pearson90
  )

cholesterol_result

chol_rank <- cholesterol_result$rank
n_candidates <- nrow(ligand_activities)

cat(
  "Cholesterol ranked",
  chol_rank,
  "out of",
  n_candidates,
  "candidate metabolites retained after spleen contextualisation and receiver-receptor filtering.\n"
)

# 8. Plot ligand activity distribution 
p_hist_lig_activity <- ggplot(ligand_activities, aes(x = pearson)) +
  geom_histogram(color = "black", fill = "darkorange") +
  geom_vline(aes(xintercept = min(top_n(ligand_activities, 20, pearson)$pearson)), 
             color = "red", linetype = "dashed", size = 1) +
  labs(x = "Ligand Activity (Pearson Correlation)", y = "# Ligands") +
  theme_classic() # Histogram of ligand activities, pearson correlation between predicted vs observed response
ggsave(file.path(results.dir, "ligand_activity_histogram.png"), p_hist_lig_activity, dpi = 300)

# 9. Visualize ligand-target links 
top20_ligands_df <- ligand_activities %>%
  dplyr::slice_head(n = 20)

short_ligand_name <- function(x) {
  dplyr::case_when(
    stringr::str_detect(x, "^CL\\(") ~ "CL",
    x == "17a-Ethynylestradiol" ~ "17a-EE2",
    TRUE ~ x
  )
}

top20_ligands_df <- top20_ligands_df %>%
  dplyr::mutate(
    ligand_display = short_ligand_name(test_ligand),
    ligand_display = dplyr::if_else(
      test_ligand == "Cholesterol",
      paste(rank, ligand_display, "(ground truth)"),
      paste(rank, ligand_display)
    )
  )

best_ligands <- top20_ligands_df$test_ligand

# Get predicted links between these ligands and geneset
ligand_target_links_df <- map_dfr(best_ligands, get_weighted_ligand_target_links,
                                  geneset = geneset_oi, ligand_target_matrix = lt_matrix, n = 250)

ligand_target_matrix_vis <- prepare_ligand_target_visualization(ligand_target_links_df, lt_matrix, cutoff = 0.25)
order_ligands <- intersect(best_ligands, colnames(ligand_target_matrix_vis)) %>% rev()
order_targets <- ligand_target_links_df$target %>% unique()

vis_ligand_target <- ligand_target_matrix_vis[order_targets, order_ligands] %>% t()
rownames(vis_ligand_target)[rownames(vis_ligand_target) == "CL(...)"] <- "CL"

p_ligand_target_network <- vis_ligand_target %>%
  make_heatmap_ggplot("Top 20 SigmaNicheNet metabolites", "Homeostatic cDC1 maturation genes", color = "purple",
                      legend_position = "top", x_axis_position = "top", legend_title = "Reg. Potential") +
  scale_fill_gradient2(low = "white", high = "purple", breaks = c(0, 0.02, 0.04)) +
  theme(axis.text.x = element_text(face = "italic"))
ggsave(file.path(results.dir, "ligand_target_heatmap.png"), p_ligand_target_network, dpi = 300)
# Plot: ligands (rows) vs targets (columns)

# 10. Visualize ligand-receptor heatmap ----

lr_top <- lr_network %>%
  dplyr::filter(from %in% best_ligands, to %in% expressed_receptors) %>%
  dplyr::distinct(from, to)

lr_weights <- weighted_networks$lr_sig %>%
  dplyr::semi_join(lr_top, by = c("from", "to")) %>%
  dplyr::select(from, to, weight)

lr_matrix <- lr_weights %>%
  tidyr::pivot_wider(
    names_from = from,
    values_from = weight,
    values_fill = 0
  ) %>%
  tibble::column_to_rownames("to") %>%
  as.matrix()

# keep only ligands that are actually present in the matrix
best_ligands_present <- best_ligands[best_ligands %in% colnames(lr_matrix)]

# cluster receptors only
receptor_order <- if (nrow(lr_matrix) > 1) {
  rownames(lr_matrix)[hclust(dist(lr_matrix, method = "binary"), method = "ward.D2")$order]
} else {
  rownames(lr_matrix)
}

# DO NOT cluster ligands: keep SigmaNicheNet rank order
vis_lr <- lr_matrix[receptor_order, best_ligands_present, drop = FALSE]

# transpose so ligands are rows and receptors are columns
plot_mat <- t(vis_lr)

# match labels in the same rank order
display_labels <- top20_ligands_df %>%
  dplyr::filter(test_ligand %in% rownames(plot_mat)) %>%
  dplyr::arrange(match(test_ligand, rownames(plot_mat))) %>%
  dplyr::pull(ligand_display)

rownames(plot_mat) <- display_labels

# position of horizontal cutoff line
cutoff_rows <- top20_ligands_df %>%
  dplyr::filter(test_ligand %in% best_ligands_present) %>%
  dplyr::pull(pass_pearson90)

line_position <- NULL
if (any(cutoff_rows)) {
  last_cutoff_row <- max(which(cutoff_rows))
  if (last_cutoff_row < nrow(plot_mat)) {
    line_position <- last_cutoff_row + 0.5
  }
}

p_lr_heatmap <- plot_mat %>%
  make_heatmap_ggplot(
    "Top 20 SigmaNicheNet ligands",
    "Expressed receptors/sensors",
    color = "mediumvioletred",
    legend_title = "Interaction potential",
    x_axis_position = "top"
  ) +
  theme(
    axis.text.x = element_text(
      angle = 90,
      hjust = 0,
      vjust = 0.5,
      size = 6,
      face = "italic"
    ),
    axis.text.y = element_text(size = 8),
    axis.title.x = element_text(size = 10),
    axis.title.y = element_text(size = 10),
    plot.margin = margin(t = 25, r = 10, b = 10, l = 10)
  )

if (!is.null(line_position)) {
  p_lr_heatmap <- p_lr_heatmap +
    geom_hline(yintercept = line_position, colour = "black", linewidth = 0.4)
}

plot_width <- max(12, ncol(plot_mat) * 0.25 + 4)
plot_height <- max(7, nrow(plot_mat) * 0.35 + 2)

ggsave(
  file.path(results.dir, "ligand_receptor_heatmap_ranked.png"),
  p_lr_heatmap,
  width = plot_width,
  height = plot_height,
  units = "in",
  dpi = 400,
  bg = "white",
  limitsize = FALSE
)

ggsave(
  file.path(results.dir, "ligand_receptor_heatmap_ranked.pdf"),
  p_lr_heatmap,
  width = plot_width,
  height = plot_height,
  units = "in",
  bg = "white",
  limitsize = FALSE
)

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
# Optional check: GPCR receptors present in the SigmaNicheNet LR prior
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
