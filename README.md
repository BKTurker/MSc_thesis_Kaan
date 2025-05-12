# LIANA+ analysis of the Vicari dataset
The goal is to use LIANA+ to analyze cell–cell communication in the mouse striatum using the Vicari single-cell RNA-seq dataset. It is used to infer and rank ligand–receptor interactions across cell types, compare communication between lesioned and intact conditions, and assess the involvement of dopaminergic signaling.

## What has been done
- Preprocessed Vicari dataset
- Subsetted to **striatum** cells only
- Ran **LIANA+** using the `mouseconsensus` ligand–receptor resource
- Exported results for CCPlotR and created R-based visualizations
- Differential CCC analysis between lesioned and intact striatum
- Identified and ranked interactions
- Visualized network changes using:
  - Heatmaps
  - Circos plots
  - Δ-rank scatter plots
 
## What's found
- LIANA+ ranked ligands and inferred CCC networks across striatal cell types.
- Differential ligand activity between **intact** and **lesioned** conditions revealed several condition-specific ligands.
- **Dopamine-related genes (e.g., `Th`, `Drd1`, `Drd2`) were present in the dataset**, but **no dopamine-mediated interactions were inferred** in either condition.
 
## Issues
- **Dopamine not detected as a ligand** → required manually adding a dummy gene
- **Early errors with `nan` or `inf` in `.raw`** solved via custom `clean_nonfinite()` cleaning function
- **Missing genes in resource** (e.g., when using default `consensus`) → resolved by switching to `mouseconsensus`
- **LIANA+ `rank_aggregate` failed silently** when conditions had very small cluster sizes → handled by filtering and error catching
- **`liana.plot` not available** in the current version of the LIANA Python package, as a result, all visualizations were handled via **R and CCPlotR**
- **CCPlotR**:
  - Only supports 5-column input (`source`, `target`, `ligand`, `receptor`, `score`)
  - Extra fields like `"|Complex"` needed to be stripped using `gsub()` in R
  - Functions like `cc_dotplot` and `cc_barplot` didn’t accept `score_name=` (removed argument)

## Key Files
| File | Description |
|------|-------------|
| `V11L12-109_merged.h5ad`     | Input file for Python LIANA pipeline (AnnData format) |
| `V11L12-109_merged.h5Seurat` | Intermediate format from Seurat used to generate `.h5ad` |
| `seurat_to_anndata.R`        | R script used to convert Seurat object to `.h5ad` |
| `liana_vicari.ipynb` | Full Python pipeline for LIANA+ analysis |
| `liana_results.csv`        | Final LIANA+ result table used in downstream analyses and visualizations |
| `visualizations.Rmd` | RMarkdown file for CCPlotR visualizations |
| `results/` | All outputs from LIANA pipeline (e.g., ranked ligands, heatmaps, comparisons) |

## Visualizations (CCPlotR)
- Heatmap: `cc_heatmap()`
- Circos (option A & B): `cc_circos()`
- Dotplot: `cc_dotplot()`

### Conda environment
```bash
conda create -n liana_env python=3.10
conda activate liana_env
pip install liana scanpy pandas seaborn matplotlib anndata
```

## Resources
**Tool:** [LIANA+ github](https://github.com/saezlab/liana-py)  
