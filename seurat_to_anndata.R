# Load your list of Seurat objects
seurat_list <- readRDS("V11L12-109.rds")

# Give names to each sample if not already present
names(seurat_list) <- paste0("slice", seq_along(seurat_list))

# Merge them all into one Seurat object
seurat_merged <- merge(
  seurat_list[[1]],
  y = seurat_list[-1],
  add.cell.ids = names(seurat_list)
)

# Save as intermediate h5Seurat
SaveH5Seurat(seurat_merged, filename = "V11L12-109_merged.h5Seurat")

# Convert to h5ad for Python
Convert("V11L12-109_merged.h5Seurat", dest = "h5ad")