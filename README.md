# CellPhoneDB analysis on the Bosteels dataset
Pipeline and resources used for running **CellPhoneDB v5** on the **Bosteels single-cell RNA-seq dataset** as part of the MSc thesis benchmark on metabolite-mediated cell-cell communication. The analysis focuses on whether **cholesterol-associated small-molecule signaling** is retained in CellPhoneDB outputs during cDC1 maturation.

Because CellPhoneDB is human-centered, the original mouse gene symbols from the Bosteels dataset were converted to **human HGNC orthologs** before running the analysis.

## Summary
- Exported expression matrix and metadata from the Bosteels Seurat object.
- Converted mouse gene symbols to human HGNC symbols.
- Generated CellPhoneDB-compatible `.h5ad` and `meta.txt` input files.
- Ran CellPhoneDB v5 on the cDC1 maturation-state labels.
- Ran the **DEG-aware Method 3** workflow using Scanpy-derived per-cluster DEGs.
- Restricted downstream interpretation to curated **small-molecule families**.
- Generated small-molecule ranking, receiver heatmap, edge-count distribution, and network plots.

## Final thesis result
After restricting Method 3 outputs to curated small-molecule families, only a small subset of families retained supported cDC1 sender-receiver pairs. **Prostaglandin** was the most broadly supported family, followed by **ectonucleoside** and **lipoxin/leukotriene**, while **arachidonoylglycerol** showed limited support.

Importantly, **cholesterol-associated families were present in the CellPhoneDB annotation but had zero supported cDC1 sender-receiver pairs** under the DEG-aware filtering strategy used here. Therefore, CellPhoneDB did not recover the expected cholesterol-associated signal in this benchmark after small-molecule filtering. This matches the thesis result reported in Section 3.2.6, and the CellPhoneDB figures 3.10-3.13.  

## Files
| File / folder | Description |
|---|---|
| `prepare_bosteels_expression_and_metadata.R` | R script to extract the expression matrix and metadata from the Bosteels Seurat object. |
| `mouse_to_human.py` | Python script to convert mouse gene symbols to human HGNC symbols using MyGeneInfo / ortholog mapping. |
| `cpdb_bosteels.ipynb` | Notebook for preparing CellPhoneDB input files and running the main CellPhoneDB workflow. |
| `step3_degs_cpdb.ipynb` | DEG-aware CellPhoneDB Method 3 notebook. Computes DEGs per cell type with Scanpy and runs `cpdb_degs_analysis_method`. |
| `degs_metabolite_plots.ipynb` | Notebook for post-processing Method 3 outputs and generating small-molecule-focused plots. |
| `cpdb_output/` | CellPhoneDB outputs from non-DEG runs, where applicable. |
| `cpdb_output_DEGs/` | CellPhoneDB Method 3 outputs, including `degs_analysis_significant_means...` and `degs_analysis_relevant_interactions...`. |
| `cpdb_step3_plots/` | Final small-molecule-focused plots generated from Method 3 outputs. |

## Main outputs
The final analysis generated the following CellPhoneDB-specific result plots:

| Output | Description |
|---|---|
| `top_metabolites_barplot.png` | Small-molecule family ranking by the number of supported cDC1 sender-receiver pairs. |
| `metabolite_network.png` | Small-molecule interaction network across cDC1 maturation states. |
| `overall_cholesterol_distribution.png` / equivalent histogram output | Distribution of small-molecule family edge counts, showing cholesterol in the zero-count mode. |
| `metabolite_receiver_heatmap.png` | Mean interaction scores for retained small-molecule families across cDC1 receiver states. |

## Environment setup
To ensure compatibility with CellPhoneDB v5, the following conda environment was used:

```bash
conda create -n cpdb_3.8 python=3.8
conda activate cpdb_3.8

# Core packages
pip install cellphonedb==5.0.1
pip install anndata pandas scanpy numpy

# Gene conversion and plotting
pip install mygene gprofiler-official seaborn matplotlib networkx
```

-----

## How to reproduce
1. Export expression and metadata
- Run prepare_bosteels_expression_and_metadata.R to obtain:
	- 	expression_matrix.csv
	- 	cell_annotations.csv
The expression matrix should have genes as rows and cells as columns. The metadata should contain the final cell-type or maturation-state annotation.

2. Convert mouse genes to human HGNC symbols
- Run mouse_to_human.py to create expression_matrix_human_cpdb.csv
Rows correspond to human HGNC symbols and columns correspond to cells.

3. Prepare CellPhoneDB input files
- Open cpdb_bosteels.ipynb
	- This notebook:
		* loads expression_matrix_human_cpdb.csv
		* loads the Bosteels metadata
		* aligns expression columns with metadata rows
		* writes bosteels_counts.h5ad
		* writes bosteels_meta.txt
		* downloads the CellPhoneDB v5 database into db/v5.0.0/

4. Run DEG-aware CellPhoneDB Method 3
- Open step3_degs_cpdb.ipynb.
	- This notebook:
		* reads bosteels_counts.h5ad
		* reads bosteels_meta.txt
		* computes one-versus-rest DEGs per cell_type using Scanpy Wilcoxon testing
		* filters DEGs using adjusted p-value < 0.05 and positive log fold change
		* writes bosteels_degs.txt
		* runs cpdb_degs_analysis_method
		* writes outputs into cpdb_output_DEGs/
Method 3 was used to emphasize context-dependent signaling in cDC1 maturation states.

5. Generate small-molecule focused plots
- Open degs_metabolite_plots.ipynb. It:
	- This notebook:
		* reads the Method 3 output files from cpdb_output_DEGs/
		* extracts CellPhoneDB "Signaling by ..." family annotations
		* filters to curated small-molecule families
		* checks whether cholesterol-related families are present
		* counts supported sender-receiver pairs per family
		* generates the final bar plot, network, distribution plot, and receiver heatmap

## Interpretation notes
CellPhoneDB v5 represents small-molecule signaling through curated "Signaling by ..." families. These should be interpreted carefully because the unfiltered CellPhoneDB family labels can include both protein-centered interaction families and small-molecule families. For the final thesis figures, the output was therefore restricted to curated small-molecule families before interpretation.

CellPhoneDB does not directly measure metabolites. It uses transcript-based proxies, such as producer enzyme expression and receptor or receptor complex expression. Under Method 3, an interaction is retained only when the required partners pass the expression threshold, and at least one interaction member appears in the user-provided DEG list. The final CellPhoneDB result should therefore be interpreted as a transcriptome-supported small-molecule interaction screen, not as direct evidence of metabolite abundance or transfer.

## Troubleshooting:
1. AllCountsFilteredException: All counts filtered
This occurs when CellPhoneDB cannot match the supplied gene identifiers to its human database.

Suggested checks:
* Ensure the expression row names are human HGNC symbols.
* Use counts_data="hgnc_symbol".
* Remove missing, None, or duplicated gene symbols after ortholog conversion.
* Confirm that expression matrix columns and metadata cell barcodes match.

2. cellphonedb command not found
The CellPhoneDB v5 PyPI package may not install a CLI entry point. Use the Python API in the notebooks instead.

3. Unicode or decoding errors
If a UnicodeDecodeError occurs while reading CellPhoneDB database files, re-download the database with:
```bash
from cellphonedb.utils import db_utils
db_utils.download_database("db/v5.0.0", "v5.0.0")
Then rerun the notebook from a clean cpdb_3.8 kernel.
```

## 📎 Resources
- [CellPhoneDB v5 github](https://github.com/ventolab/CellphoneDB)
