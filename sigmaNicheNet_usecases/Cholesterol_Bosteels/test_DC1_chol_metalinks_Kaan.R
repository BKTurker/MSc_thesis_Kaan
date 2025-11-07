library(nichenetr)
library(tidyverse)
library(RColorBrewer)
library(cowplot)
library(ggpubr)
library(circlize)
library(dplyr)
library(rJava)
library(rcdk)
library(depict)
library(magrittr)
library(Seurat)
library(magick)
library(DiagrammeR)
library(rsvg)
library(DiagrammeRsvg)
library(xml2)
library(igraph)
library(svglite)
library(scales)

data.dir <- "C:/Users/marliesbr/Desktop/projects/metaNN/data"
lr_network_file <- "lr_network_metalinks_mouseNNv2.rds" 
lr_network <- readRDS(file.path(data.dir,lr_network_file))
lt_file <- "lt_matrix_metalinks_mouseNNv2.rds"
ligand_target_matrix <- readRDS(file.path(data.dir, lt_file))



seuratObj <- readRDS("C:/Users/marliesbr/Desktop/projects/metaNN/use_cases_mNN/NN_test_DC1_chol/GSE228544_seuratObj_paper_dietSAM2and3_WT_subset_2023.rds")
seuratObj@meta.data %>% head()
seuratObj@meta.data$final_annotation2021 %>% table() 
Idents(object = seuratObj) <- "final_annotation2021"
DimPlot(seuratObj, reduction = "SCT_umap", group.by = "final_annotation2021") 

receiver <- "Late mature cDC1s"
expressed_genes_receiver <- get_expressed_genes(receiver, seuratObj, pct = 0.10)
background_expressed_genes <- expressed_genes_receiver %>% .[. %in% rownames(ligand_target_matrix)] 
geneset_oi <- readr::read_tsv("C:/Users/marliesbr/Desktop/projects/metaNN/use_cases_mNN/NN_test_DC1_chol/geneset_homeo_DC1.txt", col_names = "gene") %>% pull(gene) %>% .[. %in% rownames(ligand_target_matrix)]

ligands <- lr_network %>% pull(from) %>% unique() #currently no way to filter metabolite ligands based on gene expression data so we just consider all of them
receptors <- lr_network %>% pull(to) %>% unique()
expressed_receptors <- intersect(receptors,expressed_genes_receiver)

lr_network_expressed <- lr_network %>% filter(to %in% expressed_receptors) 
head(lr_network_expressed)

potential_ligands <- lr_network_expressed %>% pull(from) %>% unique()
head(potential_ligands)

ligand_activities <- predict_ligand_activities(geneset = geneset_oi, background_expressed_genes = background_expressed_genes, ligand_target_matrix = ligand_target_matrix, potential_ligands = potential_ligands)

ligand_activities <- ligand_activities %>% arrange(-aupr_corrected) 
index <- which(ligand_activities$test_ligand == "Cholesterol") #ranked 2nd based on pearson, 110 auroc, 2 aupr_corrected
index <- which(lr_network$from == 'Cholesterol') 
index <- which(lr_network_expressed$from == 'Cholesterol')

best_upstream_ligands <- ligand_activities %>% top_n(20, pearson) %>% arrange(-pearson) %>% pull(test_ligand)
head(best_upstream_ligands)



p_hist_lig_activity = ggplot(ligand_activities, aes(x=pearson)) + 
  geom_histogram(color="black", fill="darkorange")  + 
  # geom_density(alpha=.1, fill="orange") +
  geom_vline(aes(xintercept=min(ligand_activities %>% top_n(20, pearson) %>% pull(pearson))), color="red", linetype="dashed", size=1) + 
  labs(x="ligand activity (PCC)", y = "# ligands") +
  theme_classic()
p_hist_lig_activity


active_ligand_target_links_df <- best_upstream_ligands %>% lapply(get_weighted_ligand_target_links,geneset = geneset_oi, ligand_target_matrix = ligand_target_matrix, n = 250) %>% bind_rows()


nrow(active_ligand_target_links_df)


active_ligand_target_links <- prepare_ligand_target_visualization(ligand_target_df = active_ligand_target_links_df, ligand_target_matrix = ligand_target_matrix, cutoff = 0.25)

nrow(active_ligand_target_links_df)
head(active_ligand_target_links_df)

order_ligands <- intersect(best_upstream_ligands, colnames(active_ligand_target_links)) %>% rev()
order_targets <- active_ligand_target_links_df$target %>% unique()
vis_ligand_target <- active_ligand_target_links[order_targets,order_ligands] %>% t()

p_ligand_target_network <- vis_ligand_target %>% make_heatmap_ggplot("Prioritized DC1-ligands","homeostatic signature genes in late mature DC1 cells", color = "purple",legend_position = "top", x_axis_position = "top",legend_title = "Regulatory potential") + scale_fill_gradient2(low = "whitesmoke",  high = "purple", breaks = c(0,0.1, 0.2)) + theme(axis.text.x = element_text(face = "italic"))

p_ligand_target_network
ggsave(filename = 'regpotplot_HR.png', path = 'C:/Users/marliesbr/Desktop/projects/metaNN/metalinks_upgrade/usecases/cholesterol_SJ/results/', device='png', dpi=700)



#get weighted_networks for mouse genes

sig_file <- "sig_network_metalinks_mouseNNv2.rds"
gr_file <- "gr_network_metalinks_mouseNNv2.rds"
sig_network <- readRDS(file.path(data.dir,sig_file))
gr_network <- readRDS(file.path(data.dir,gr_file))

source_weights_df = source_weights_df %>% bind_rows(tibble(source = "metalinks",weight = 1)) 

wn_file <- 'wn_metalinks_mouseNNv2_hubcorrected.rds'
weighted_networks <- readRDS(file.path(data.dir,wn_file))

# get the ligand-receptor network of the top-ranked ligands

lr_network_top <- lr_network %>% filter(from %in% best_upstream_ligands & to %in% expressed_receptors) %>% distinct(from,to)
best_upstream_receptors <- lr_network_top %>% pull(to) %>% unique()

# get the weights of the ligand-receptor interactions as used in the NicheNet model
lr_network_top_df <- weighted_networks$lr_sig %>% filter(from %in% best_upstream_ligands & to %in% best_upstream_receptors)
# convert to a matrix
lr_network_top_df <- lr_network_top_df %>% spread("from","weight",fill = 0)
lr_network_top_matrix <- lr_network_top_df %>% select(-to) %>% as.matrix() %>% magrittr::set_rownames(lr_network_top_df$to)

# perform hierarchical clustering to order the ligands and receptors
dist_receptors <- dist(lr_network_top_matrix, method = "binary")
hclust_receptors <- hclust(dist_receptors, method = "ward.D2")
order_receptors <- hclust_receptors$labels[hclust_receptors$order]

dist_ligands <- dist(lr_network_top_matrix %>% t(), method = "binary")
hclust_ligands <- hclust(dist_ligands, method = "ward.D2")
order_ligands_receptor <- hclust_ligands$labels[hclust_ligands$order]


#heatmap of Ligand-receptor interactions
vis_ligand_receptor_network <- lr_network_top_matrix[order_receptors[1:30], order_ligands_receptor]
p_ligand_receptor_network <- vis_ligand_receptor_network %>% t() %>% make_heatmap_ggplot("Prioritized DC1-ligands","receptors expressed by late mature DC1 cells", color = "mediumvioletred", x_axis_position = "top",legend_title = "Prior interaction potential")
p_ligand_receptor_network
ggsave(filename = 'LRheatmap_HR.png', path = 'C:/Users/marliesbr/Desktop/projects/metaNN/metalinks_upgrade/usecases/cholesterol_SJ/results/', device='png', dpi=700)


#ligand target signaling paths

ltf_file <- 'ltf_matrix_metalinks_mouseNNv2.rds'
ligand_tf_matrix <- readRDS(file.path(data.dir,ltf_file)) 
ligand_tf_matrix <- t(ligand_tf_matrix)

ligands_oi <- "Cholesterol" 
targets_oi <- c("Cyp51","Fdft1", "Fdps")

active_signaling_network <- get_ligand_signaling_path(ligands_all = ligands_oi,
                                                      targets_all = targets_oi,
                                                      weighted_networks = weighted_networks,
                                                      ligand_tf_matrix = ligand_tf_matrix,
                                                      top_n_regulators = 4,
                                                      minmax_scaling = TRUE) 

graph <- diagrammer_format_signaling_graph(signaling_graph_list = active_signaling_network,
                                           ligands_all = ligands_oi, targets_all = targets_oi,
                                           sig_color = "indianred", gr_color = "steelblue")

render_graph(graph_min_max, layout = "tree")

#export as svg
svg <- export_svg(render_graph(graph, layout = "tree", output = "graph"))
file_path <- "C:/Users/marliesbr/Desktop/projects/metaNN/metalinks_upgrade/usecases/cholesterol_SJ/results/tree_layout_graph3.svg"
writeLines(svg, file_path)

#test contextualisation
data.dir <- "C:/Users/marliesbr/Desktop/projects/metaNN/data"
lr_network_file <- "lr_network_metalinks_mouseNNv2.rds" 
lr_network <- readRDS(file.path(data.dir,lr_network_file))
lt_file <- "lt_matrix_metalinks_mouseNNv2.rds"
ligand_target_matrix <- readRDS(file.path(data.dir, lt_file))

seuratObj <- readRDS("C:/Users/marliesbr/Desktop/projects/metaNN/use_cases_mNN/NN_test_DC1_chol/GSE228544_seuratObj_paper_dietSAM2and3_WT_subset_2023.rds")
seuratObj@meta.data %>% head()
seuratObj@meta.data$final_annotation2021 %>% table() #check if final_annotation2 is the latest
Idents(object = seuratObj) <- "final_annotation2021"
DimPlot(seuratObj, reduction = "SCT_umap", group.by = "final_annotation2021") 

receiver <- "Late mature cDC1s"
expressed_genes_receiver <- get_expressed_genes(receiver, seuratObj, pct = 0.10)
background_expressed_genes <- expressed_genes_receiver %>% .[. %in% rownames(ligand_target_matrix)] 
geneset_oi <- readr::read_tsv("C:/Users/marliesbr/Desktop/projects/metaNN/use_cases_mNN/NN_test_DC1_chol/geneset_homeo_DC1.txt", col_names = "gene") %>% pull(gene) %>% .[. %in% rownames(ligand_target_matrix)]

ligands <- lr_network %>% pull(from) %>% unique() #currently no way to filter metabolite ligands based on gene expression data so we just consider all of them
receptors <- lr_network %>% pull(to) %>% unique()
expressed_receptors <- intersect(receptors,expressed_genes_receiver)

lr_network_expressed <- lr_network %>% filter(to %in% expressed_receptors) 

metalinksv1file <-"metalinks_data.csv"
metalinksv1 <- read.csv(file.path(data.dir,metalinksv1file))

filter_TissueLoc <- function(metalinks,tissueloc){ 
  metalinks %>% filter(grepl(paste0(tissueloc,"|All Tissues"), Tissue.Location)) #also add metabolites present in all tissues
  
}

context <- filter_TissueLoc(metalinks = metalinksv1, tissueloc = "Spleen")
context_ligands <- context$MetName %>% unique()

lr_network_expressed <- lr_network_expressed %>% filter(from %in% context_ligands) 
head(lr_network_expressed)

potential_ligands <- lr_network_expressed %>% pull(from) %>% unique()
head(potential_ligands)

ligand_activities <- predict_ligand_activities(geneset = geneset_oi, background_expressed_genes = background_expressed_genes, ligand_target_matrix = ligand_target_matrix, potential_ligands = potential_ligands)

ligand_activities <- ligand_activities %>% arrange(-aupr_corrected) 
index <- which(ligand_activities$test_ligand == "Cholesterol") #ranked 1st based on pearson!
index <- which(ligand_activities$test_ligand == "beta-Sitosterol") #previously 1st rankend now removed by contextualisation

best_upstream_ligands <- ligand_activities %>% top_n(20, pearson) %>% arrange(-pearson) %>% pull(test_ligand)
head(best_upstream_ligands)



p_hist_lig_activity = ggplot(ligand_activities, aes(x=pearson)) + 
  geom_histogram(color="black", fill="darkorange")  + 
  # geom_density(alpha=.1, fill="orange") +
  geom_vline(aes(xintercept=min(ligand_activities %>% top_n(20, pearson) %>% pull(pearson))), color="red", linetype="dashed", size=1) + 
  labs(x="ligand activity (PCC)", y = "# ligands") +
  theme_classic()
p_hist_lig_activity


active_ligand_target_links_df <- best_upstream_ligands %>% lapply(get_weighted_ligand_target_links,geneset = geneset_oi, ligand_target_matrix = ligand_target_matrix, n = 250) %>% bind_rows()


nrow(active_ligand_target_links_df)


active_ligand_target_links <- prepare_ligand_target_visualization(ligand_target_df = active_ligand_target_links_df, ligand_target_matrix = ligand_target_matrix, cutoff = 0.25)

nrow(active_ligand_target_links_df)
head(active_ligand_target_links_df)

order_ligands <- intersect(best_upstream_ligands, colnames(active_ligand_target_links)) %>% rev()
order_targets <- active_ligand_target_links_df$target %>% unique()
vis_ligand_target <- active_ligand_target_links[order_targets,order_ligands] %>% t()

row.names(vis_ligand_target)[4] <- "CL" #manually rename long metabolite for plotting reasons
p_ligand_target_network <- vis_ligand_target %>% 
  make_heatmap_ggplot(str_wrap("Prioritized DC1-ligands present in spleen", width = 30),str_wrap("Homeostatic signature genes in late mature DC1s", width = 80),
                      color = "purple",legend_position = "top", x_axis_position = "top",
                      legend_title = "Regulatory potential") + 
  scale_fill_gradient2(low = "whitesmoke",  high = "purple", breaks = c(0, 0.02, 0.04)) + 
  theme(axis.text.x = element_text(face = "italic")) +
  theme(axis.title.y = element_text(vjust = 0.5))
  
p_ligand_target_network
#ggsave(filename = 'regpotplot_HR_context.svg', path = 'C:/Users/marliesbr/Desktop/projects/metaNN/metalinks_upgrade/usecases/cholesterol_SJ/results/', device='svg', dpi=700)

#LRheatmap: check if filtered properly
#get weighted_networks for mouse genes

sig_file <- "sig_network_metalinks_mouseNNv2.rds"
gr_file <- "gr_network_metalinks_mouseNNv2.rds"
sig_network <- readRDS(file.path(data.dir,sig_file))
gr_network <- readRDS(file.path(data.dir,gr_file))

source_weights_df <- source_weights_df %>% bind_rows(tibble(source = "metalinks",weight = 1)) 

wn_file <- 'wn_metalinks_mouseNNv2_hubcorrected.rds'
weighted_networks <- readRDS(file.path(data.dir,wn_file))

# get the ligand-receptor network of the top-ranked ligands

lr_network_top <- lr_network %>% filter(from %in% best_upstream_ligands & to %in% expressed_receptors) %>% distinct(from,to)
best_upstream_receptors <- lr_network_top %>% pull(to) %>% unique()

# get the weights of the ligand-receptor interactions as used in the NicheNet model
lr_network_top_df <- weighted_networks$lr_sig %>% filter(from %in% best_upstream_ligands & to %in% best_upstream_receptors)
# convert to a matrix
lr_network_top_df <- lr_network_top_df %>% spread("from","weight",fill = 0)
lr_network_top_matrix <- lr_network_top_df %>% select(-to) %>% as.matrix() %>% magrittr::set_rownames(lr_network_top_df$to)

# perform hierarchical clustering to order the ligands and receptors
dist_receptors <- dist(lr_network_top_matrix, method = "binary")
hclust_receptors <- hclust(dist_receptors, method = "ward.D2")
order_receptors <- hclust_receptors$labels[hclust_receptors$order]

dist_ligands <- dist(lr_network_top_matrix %>% t(), method = "binary")
hclust_ligands <- hclust(dist_ligands, method = "ward.D2")
order_ligands_receptor <- hclust_ligands$labels[hclust_ligands$order]




#heatmap of Ligand-receptor interactions
vis_ligand_receptor_network <- lr_network_top_matrix[order_receptors, order_ligands_receptor]
colnames(vis_ligand_receptor_network)[1] <- "CL" #replacing long name 'CL(20:4(8Z,11Z,14Z,17Z)/20:4(5Z,8Z,11Z,14Z)/18:2(9Z,12Z)/16:0)' to save space
p_ligand_receptor_network <- vis_ligand_receptor_network %>% t() %>% 
  make_heatmap_ggplot("Prioritized DC1-ligands","receptors expressed by late mature DC1 cells", 
                                                                                         color = "mediumvioletred", x_axis_position = "top",
                                                                                         legend_title = "Prior interaction potential" + 
                                                                                           theme(axis.text.x = element_text(angle = 45)))
p_ligand_receptor_network 

#ggsave(filename = 'LRheatmap_context_HR.svg', path = 'C:/Users/marliesbr/Desktop/projects/metaNN/metalinks_upgrade/usecases/cholesterol_SJ/results/', device='svg', dpi=700)




