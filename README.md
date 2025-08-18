# CellPhoneDB analysis on Bosteels dataset
Pipeline and resources used for running **CellPhoneDB v5** on the **Bosteels single-cell RNA-seq dataset**, focusing on **ligand–receptor interaction inference**. The analysis uses **human orthologs**, converted from the original mouse data.

## Summary
- Extracted expression matrix and cell metadata from the Bosteels Seurat object.
- Converted mouse gene symbols to human HGNC symbols using `gprofiler`.
- Generated `.h5ad` expression input and `meta.txt` files for CellPhoneDB.
- Ran **Method 1 (simple analysis)** to compute average expression of ligand–receptor pairs.

### CellPhoneDB analysis (Method 1: Simple Means)
- Run with:
  - No statistical inference
  - Threshold-based filtering (≥10% cells expressing)

## Files
| File | Description |
|------|-------------|
| `prepare_bosteels_expression_and_metadata.R` | R script to extract expression matrix and metadata from Seurat object. |
| `mouse_to_human.py` | Python script to convert mouse genes to human HGNC symbols using g:Profiler. |
| `cpdb_bosteels.ipynb` | Notebook to run CellPhoneDB pipeline on the processed data. |
| `step3_degs_cpdb.ipynb` | Method 3 (DEG-aware): computes per-cluster DEGs with Scanpy (Wilcoxon) and runs cpdb_degs_analysis_method. |
| `degs_metabolite_plots.ipynb` | Reads Method-3 outputs and generates metabolite-centric plots (bar plot, heatmap, bipartite sketch). |
| `cpdb_output/` | Outputs from Method 1. |
| `cpdb_output_DEGs/` | Outputs from Method 3. |
| `cpdb_step3_plots/` | Saved figures from degs_metabolite_plots.ipynb. |

## Environment setup
To ensure compatibility with CellPhoneDB v5, the following conda environment was created and used:
```bash
# Create a new environment
conda create -n cpdb_3.8 python=3.8
conda activate cpdb_3.8

# Install CellPhoneDB and required packages
pip install cellphonedb==5.0.1
pip install anndata pandas scanpy gprofiler-official
```

## How to reproduce
1. Export expression and metadata
• Run prepare_bosteels_expression_and_metadata.R to obtain:
  •	expression_matrix.csv (genes × cells, typically log-normalized data slot)
  •	cell_annotations.csv (rows = cells, must include final cell type label)
2. Convert mouse → human
• Run mouse_to_human.py to create expression_matrix_human_cpdb.csv (rows = HGNC symbols, columns = cells).
3. Run CPDB (Method 1 and/or Method 2)
Open cpdb_bosteels.ipynb. It:
•	Aligns expression columns with metadata rows
•	Saves bosteels_counts.h5ad and bosteels_meta.txt
•	Downloads CellPhoneDB v5 into db/v5.0.0/
•	Runs CPDB (choose statistical Method 2 or simple means Method 1)
4. Run CPDB (Method 3: DEG-aware)
• Open step3_degs_cpdb.ipynb. It:
	•	Computes per-cluster DEGs (Scanpy Wilcoxon, FDR < 0.05, logFC > 0)
	•	Writes bosteels_degs.txt (two columns: cell_type, gene)
	•	Runs cpdb_degs_analysis_method to produce cpdb_output_DEGs/
5. Visualise Method-3 outputs
• Open degs_metabolite_plots.ipynb to generate:
	•	top_metabolites_barplot.png
	•	metabolite_receiver_heatmap.png
	•	metabolite_network.png


## Troubleshooting:
1.
```text
AllCountsFilteredException: All counts filtered
```
This occurs when CPDB cannot match gene identifiers to its human database.
	•	Ensure your expression row index contains HGNC symbols (uppercase) and that you pass counts_data="hgnc_symbol".
	•	Drop rows with missing or None labels after the conversion step.
	•	Remove duplicated gene symbols by aggregating to the max/mean expression per symbol before writing .h5ad.
	•	Make sure expression_matrix_human*.csv and cell_annotations.csv share the same cell names.

2. s
```text
Can’t run cellphonedb plot …
```
The v5 PyPI package may not install a CLI. Use the Python API (as in the notebooks) or plot directly with pandas/seaborn.

3. s
```text
Unicode/decoding errors
```
If you ever see a UnicodeDecodeError while reading CPDB’s DB files, it usually stems from a mismatched CSV reader. Using the official db_utils.download_database(...) and the API (as in the notebooks) avoids custom CSV reading and resolves this.

## 📎 Resources
- [CellPhoneDB v5 github](https://github.com/ventolab/CellphoneDB)
