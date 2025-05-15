library(Seurat)

# Load the Bosteels Seurat object
seurat_obj <- readRDS("GSE228544_seuratObj_paper_dietSAM2and3_WT_subset_2023.rds")

# Export expression matrix (log-normalized or raw counts)
expr_mat <- as.data.frame(as.matrix(GetAssayData(seurat_obj, slot = "data")))
write.csv(expr_mat, "expression_matrix_cpdb.csv")

# Export metadata (cell types)
cell_ann <- seurat_obj@meta.data
write.csv(cell_ann, "cell_annotations_cpdb.csv")
