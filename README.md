# MEBOCOST + COMPASS Integration on the Bosteels Dataset

## Objective
This branch contains the MEBOCOST analysis for the **Bosteels et al. cDC1 maturation dataset**. The goal is to infer metabolite-mediated cell-cell communication from scRNA-seq data and to compare MEBOCOST predictions **without** and **with** COMPASS-derived metabolic flux constraints.

The analysis focuses on whether MEBOCOST can recover cholesterol-related communication in the Bosteels use case and how COMPASS filtering changes the ranked metabolite-sensor communication landscape.

---
## Repository contents
### Input preparation
- `prepare_bosteels_expression_and_metadata.R`  
  R script used to export the Seurat object into MEBOCOST-compatible input files.

- `expression_matrix.csv`  
  Gene expression matrix exported from the Bosteels Seurat object.  
  Format: genes x cells.

- `cell_annotations.csv`  
  Cell-level metadata exported from the Bosteels Seurat object.  
  Format: cells x annotations.
---
## Analysis notebooks
### MEBOCOST without COMPASS
- [`mebo_bosteels_w/o_compass.ipynb`](./mebo_bosteels_w/o_compass.ipynb)
This notebook runs MEBOCOST directly on the expression matrix and cell annotations, without flux constraints.

Main steps:
1. Load expression matrix and cell annotations.
2. Match shared cells between both files.
3. Create the MEBOCOST object using `final_annotation` as the cell-type label.
4. Run `infer_commu()` with 1,000 permutations.
5. Filter significant interactions using `permutation_test_fdr <= 0.05`.
6. Rank significant interactions by descending `Commu_Score`.
7. Export ranked interaction tables, metabolite-level summaries, and plots.
---
### MEBOCOST with COMPASS
- [`run_bosteels_w/compass.ipynb`](./run_bosteels_w/compass.ipynb)
This notebook first runs MEBOCOST without flux constraints, exports a cluster-averaged expression matrix for COMPASS, and then applies COMPASS-derived flux constraints to the MEBOCOST predictions.

Main steps:
1. Load expression matrix and cell annotations.
2. Create the MEBOCOST object.
3. Run initial MEBOCOST inference.
4. Export `avg_exp_mat.tsv` for COMPASS.
5. Run COMPASS externally using the mouse metabolic model.
6. Apply COMPASS-derived efflux and influx constraints using `mebo_obj._ConstainFlux_()`.
7. Filter significant COMPASS-constrained interactions using `permutation_test_fdr <= 0.05`.
8. Rank significant interactions by descending `Commu_Score`.
9. Export ranked tables, metabolite-level summaries, and plots.
---
## MEBOCOST without COMPASS outputs
Outputs are stored in:
- [`no_compass_outputs/`](./no_compass_outputs/)

### Main result table
- [`bosteels_mebocost_results_no_compass.tsv`](./no_compass_outputs/bosteels_mebocost_results_no_compass.tsv)
This file contains the full MEBOCOST result table before flux filtering.

### Ranked interaction outputs
Significant interactions were filtered using:
```python
permutation_test_fdr <= 0.05
```

and ranked by descending:

```python
Commu_Score
```

Exported ranking files:
- [`bosteels_mebocost_ranked_interactions_no_compass.tsv`](./no_compass_outputs/bosteels_mebocost_ranked_interactions_no_compass.tsv)  
  Full ranked table of significant MEBOCOST interactions.

- [`bosteels_mebocost_ranked_interactions_no_compass_compact.tsv`](./no_compass_outputs/bosteels_mebocost_ranked_interactions_no_compass_compact.tsv)  
  Compact ranked table with the main columns used for thesis reporting.

- [`bosteels_mebocost_metabolite_rank_summary_no_compass.tsv`](./no_compass_outputs/bosteels_mebocost_metabolite_rank_summary_no_compass.tsv)  
  Metabolite-level summary reporting the best rank, best percentile, number of edges, maximum communication score, and mean communication score per metabolite.

### Plots
- [`no_compass_plot_ranked_interactions.png`](./no_compass_outputs/no_compass_plot_ranked_interactions.png)  
  Top 20 ranked metabolite-mediated interactions without COMPASS.

- [`no_compass_plot_eventnum_bar.png`](./no_compass_outputs/no_compass_plot_eventnum_bar.png)  
  Number of sending and receiving events per cell type.

- [`no_compass_plot_commu_network.png`](./no_compass_outputs/no_compass_plot_commu_network.png)  
  Directional communication network between cDC1 states.

- [`no_compass_plot_count_dotplot.png`](./no_compass_outputs/no_compass_plot_count_dotplot.png)  
  Number of communication events between sender and receiver cell types.

- [`no_compass_plot_commu_dotmap.png`](./no_compass_outputs/no_compass_plot_commu_dotmap.png)  
  Metabolite-sensor pairs across sender-receiver combinations.

- [`no_compass_plot_flowplot.png`](./no_compass_outputs/no_compass_plot_flowplot.png)  
  Sender → metabolite → sensor → receiver flow plot.

- [`no_compass_plot_violin_metabolites.png`](./no_compass_outputs/no_compass_plot_violin_metabolites.png)  
  Violin plots of inferred metabolite enzyme scores.

- [`no_compass_plot_violin_sensors.png`](./no_compass_outputs/no_compass_plot_violin_sensors.png)  
  Violin plots of sensor gene expression.
---

## MEBOCOST with COMPASS outputs
Outputs are stored in:
- [`compass_outputs/`](./compass_outputs/)

### COMPASS input
- [`avg_exp_mat.tsv`](./compass_outputs/avg_exp_mat.tsv)

Cluster-averaged expression matrix used as input for COMPASS.

### Raw COMPASS output
Raw COMPASS files are stored in:
- [`compass_outputs/compass_res/`](./compass_outputs/compass_res/)

This folder contains:
- `compass.log`
- `model.json.gz`
- `reactions.tsv`
- `secretions.tsv`
- `uptake.tsv`

These files are required to reproduce the flux-constrained MEBOCOST analysis.

### MEBOCOST result tables
- [`bosteels_mebocost_results_before_compass.tsv`](./compass_outputs/bosteels_mebocost_results_before_compass.tsv)  
  Initial MEBOCOST result table before applying COMPASS constraints.

- [`bosteels_mebocost_results_compass.tsv`](./compass_outputs/bosteels_mebocost_results_compass.tsv)  
  Final MEBOCOST result table after applying COMPASS-derived efflux and influx constraints.

### Ranked interaction outputs
Significant COMPASS-constrained interactions were filtered using:

```python
permutation_test_fdr <= 0.05
```

and ranked by descending:

```python
Commu_Score
```

Exported ranking files:
- [`bosteels_mebocost_ranked_interactions_compass.tsv`](./compass_outputs/bosteels_mebocost_ranked_interactions_compass.tsv)  
  Full ranked table of significant COMPASS-constrained interactions.

- [`bosteels_mebocost_ranked_interactions_compass_compact.tsv`](./compass_outputs/bosteels_mebocost_ranked_interactions_compass_compact.tsv)  
  Compact ranked table with the main columns used for thesis reporting, including flux columns when available.

- [`bosteels_mebocost_metabolite_rank_summary_compass.tsv`](./compass_outputs/bosteels_mebocost_metabolite_rank_summary_compass.tsv)  
  Metabolite-level summary reporting the best rank, best percentile, number of edges, maximum communication score, and mean communication score per metabolite after COMPASS filtering.

### Plots
- [`compass_plot_ranked_interactions.png`](./compass_outputs/compass_plot_ranked_interactions.png)  
  Top 20 ranked metabolite-mediated interactions after COMPASS filtering.

- [`compass_plot_eventnum_bar.png`](./compass_outputs/compass_plot_eventnum_bar.png)  
  Number of sending and receiving events per cell type after COMPASS filtering.

- [`compass_plot_commu_network.png`](./compass_outputs/compass_plot_commu_network.png)  
  Directional communication network after COMPASS filtering.

- [`compass_plot_count_dotplot.png`](./compass_outputs/compass_plot_count_dotplot.png)  
  Number of communication events between sender and receiver cell types after COMPASS filtering.

- [`compass_plot_commu_dotmap.png`](./compass_outputs/compass_plot_commu_dotmap.png)  
  Metabolite-sensor pairs across sender-receiver combinations after COMPASS filtering.

- [`compass_plot_flowplot.png`](./compass_outputs/compass_plot_flowplot.png)  
  Sender → metabolite → sensor → receiver flow plot after COMPASS filtering.

- [`compass_plot_violin_metabolites.png`](./compass_outputs/compass_plot_violin_metabolites.png)  
  Violin plots of inferred metabolite enzyme scores after COMPASS filtering.

- [`compass_plot_violin_sensors.png`](./compass_outputs/compass_plot_violin_sensors.png)  
  Violin plots of sensor gene expression after COMPASS filtering.
---
## Environment setup
A dedicated conda environment was used for MEBOCOST and COMPASS compatibility.

```bash
conda create -n mebocost_x86 python=3.10
conda activate mebocost_x86

pip install mebocost
pip install pandas==1.5.3
pip install numpy==1.24
pip install scanpy==1.9.3
pip install docplex
```

IBM CPLEX was also required for COMPASS. In this analysis, IBM ILOG CPLEX 22.1.1 was used

On Apple Silicon machines, the environment was run under x86/Rosetta compatibility because COMPASS and CPLEX were more stable in that setup
---

## Running COMPASS
After generating `avg_exp_mat.tsv`, COMPASS was run externally from the terminal:

```bash
export exptsv_path=./avg_exp_mat.tsv
export output_path=./compass_res
export temp_path=./compass_res_tmp
export species=mus_musculus
export compass=$(which compass)

$compass --data $exptsv_path \
         --num-thread 8 \
         --species $species \
         --output-dir $output_path \
         --temp-dir $temp_path \
         --calc-metabolites \
         --lambda 0
```

The generated `compass_res/` folder was then used by MEBOCOST:

```python
updated_res = mebo_obj._ConstainFlux_(
    compass_folder="./compass_res",
    efflux_cut="auto",
    influx_cut="auto",
    inplace=False
)
```

---
## Ranking strategy
For both MEBOCOST runs, the same ranking strategy was used:
1. Filter interactions using:

```python
permutation_test_fdr <= 0.05
```

2. Rank significant interactions by descending:
```python
Commu_Score
```

3. Compute metabolite-level summaries using:
- best interaction rank
- best percentile
- number of significant edges
- maximum communication score
- mean communication score

These ranked outputs were used for thesis-level comparison of ligand or metabolite prioritization across tools.

---
## Notes

- MEBOCOST without COMPASS produced the initial enzyme/sensor-based metabolite communication predictions.
- COMPASS filtering added metabolic feasibility by constraining sender efflux and receiver influx.
- Ranked interaction tables and metabolite-level summaries were added to support tool comparison in the thesis.
- The raw COMPASS output folder was uploaded for reproducibility.
