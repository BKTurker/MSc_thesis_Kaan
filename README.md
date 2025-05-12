# CellPhoneDB analysis on Bosteels bataset
Pipeline and resources used for running **CellPhoneDB v5** on the **Bosteels single-cell RNA-seq dataset**, focusing on **ligand–receptor interaction inference**. The analysis uses **human orthologs**, converted from the original mouse data.

## Summary
- Extracted expression matrix and cell metadata from the Bosteels Seurat object.
- Converted mouse gene symbols to human HGNC symbols using `gprofiler`.
- Generated `.h5ad` expression input and `meta.txt` files for CellPhoneDB.
- Ran **Method 1 (simple analysis)** to compute average expression of ligand–receptor pairs.

### CellPhoneDB Analysis (Method 1: Simple Means)

- Run with:
  - No statistical inference
  - Threshold-based filtering (≥10% cells expressing)

## Files
| File | Description |
|------|-------------|
| `prepare_bosteels_expression_and_metadata.R` | R script to extract expression matrix and metadata from Seurat object. |
| `mouse_to_human.py` | Python script to convert mouse genes to human HGNC symbols using g:Profiler. |
| `cpdb_bosteels.ipynb` | Notebook to run CellPhoneDB pipeline on the processed data. |

## Environment Setup

To ensure compatibility with CellPhoneDB v5, the following conda environment was created and used:

```bash
# Create a new environment
conda create -n cpdb_3.8 python=3.8
conda activate cpdb_3.8

# Install CellPhoneDB and required packages
pip install cellphonedb==5.0.1
pip install anndata pandas scanpy gprofiler-official
```

## How to Reproduce
1. prepare_bosteels_expression_and_metadata.R
2. mouse_to_human.py
3. run_cpdb.py

## Issue:
```text
AllCountsFilteredException: All counts filtered
```

## Planned to try
- [ ] **Method 2**: Statistical analysis (permutation-based)
- [ ] **Method 3**: DEG-filtered interaction inference

## 📎 Resources
- [CellPhoneDB v5 Documentation](https://github.com/ventolab/CellphoneDB)
