# MEBOCOST + COMPASS integration on the Bosteels cDC1 dataset
## Objective
This branch contains the MEBOCOST analysis of the Bosteels et al. splenic cDC1 dataset. The aim was to infer metabolite-mediated cell-cell communication between cDC1 maturation states and to evaluate whether cholesterol-associated communication is recovered with and without COMPASS-derived flux constraints.

MEBOCOST was run in two modes:
1. **MEBOCOST without COMPASS**, using enzyme-derived metabolite scores and sensor expression only.
2. **MEBOCOST + COMPASS**, adding predicted metabolite efflux and influx constraints to filter metabolically less feasible sender-receiver edges.

## Input files
The input files were generated from the processed Bosteels Seurat object:
- `expression_matrix.csv`: log-normalized expression matrix, genes × cells
- `cell_annotations.csv`: cell metadata, cells × annotations
- `final_annotation`: column used as the cDC1 maturation-state label

The conversion script is:
- `prepare_bosteels_expression_and_metadata.R`

## Environment
The analysis was run in a custom conda environment named `mebocost_x86`.
This environment was configured under x86_64/Rosetta compatibility on Apple Silicon because COMPASS and CPLEX were easier to run in this setup.
Main packages:
- Python 3.10
- MEBOCOST v1.0.2
- pandas 1.5.3
- numpy 1.24
- scanpy 1.9.3
- IBM ILOG CPLEX 22.1.1
- docplex

Example setup:
```bash
conda create -n mebocost_x86 python=3.10
conda activate mebocost_x86

pip install mebocost
pip install pandas==1.5.3
pip install numpy==1.24
pip install scanpy==1.9.3
pip install docplex
```
CPLEX must be installed separately.

## MEBOCOST without COMPASS
Notebook:
* mebo_bosteels_without_compass.ipynb

Main settings:

```bash
commu_res = mebo_obj.infer_commu(
    n_shuffle=1000,
    seed=12345,
    Return=True,
    min_cell_number=1,
    pval_method="permutation_test_fdr",
    pval_cutoff=0.05
)
```
Output table:
* bosteels_mebocost_results_no_compass.tsv

Main result:
* 58 significant metabolite-mediated communication events were detected.
* Interactions were filtered with permutation_test_fdr <= 0.05.
* Significant edges were ranked by descending Commu_Score.
* Cholesterol was detected, but it was not the top-ranked signal.
* The best cholesterol interaction ranked 16 out of 58 significant edges.
* The no-COMPASS ranking was dominated by prostaglandin E2 and uridine diphosphate glucose.

Output figures:
* no_compass_outputs/no_compass_plot_eventnum_bar.png
* no_compass_outputs/no_compass_plot_commu_network.png
* no_compass_outputs/no_compass_plot_count_dotplot.png
* no_compass_outputs/no_compass_plot_commu_dotmap.png
* no_compass_outputs/no_compass_plot_flowplot.png
* no_compass_outputs/no_compass_plot_violin_metabolites.png
* no_compass_outputs/no_compass_plot_violin_sensors.png
* no_compass_outputs/no_compass_plot_ranked_interactions.png

## COMPASS integration
Before running COMPASS, a cluster-averaged expression matrix was exported:
* avg_exp_mat.tsv
  
COMPASS was then run externally using the mouse metabolic model. Example terminal command:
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

The resulting COMPASS flux estimates were imported back into MEBOCOST using:
```bash
updated_res = mebo_obj._ConstainFlux_(
    compass_folder="./compass_res",
    efflux_cut="auto",
    influx_cut="auto",
    inplace=False
)
```

## MEBOCOST with COMPASS
Notebook:
* run_bosteels_with_compass.ipynb

Output table:
* bosteels_mebocost_results_compass.tsv

Additional COMPASS-specific columns:
* sender_transport_flux
* receiver_transport_flux

Main result:
* COMPASS filtering changed the ranking of significant metabolite-mediated interactions.
* Prostaglandin E2 was reduced from the top-ranked output.
* Cholesterol-associated interactions became more prominent.
* The best cholesterol interaction moved from rank 16 before COMPASS to rank 8 after COMPASS.

Output figures:
* compass_outputs/compass_plot_eventnum_bar.png
* compass_outputs/compass_plot_commu_network.png
* compass_outputs/compass_plot_count_dotplot.png
* compass_outputs/compass_plot_commu_dotmap.png
* compass_outputs/compass_plot_flowplot.png
* compass_outputs/compass_plot_violin_metabolites.png
* compass_outputs/compass_plot_violin_sensors.png
* compass_outputs/compass_plot_ranked_interactions.png

Ranking outputs
For downstream comparison with SigmaNicheNet and other tools, MEBOCOST results were exported as ranked tables.

Ranking rule:
1. Filter interactions with permutation_test_fdr <= 0.05.
2. Rank remaining sender-metabolite-sensor-receiver edges by descending Commu_Score.
3. For metabolite-level ranking, assign each metabolite its maximum Commu_Score across significant edges.

Recommended output files:
* ranked_outputs/mebocost_no_compass_ranked_edges.tsv
* ranked_outputs/mebocost_no_compass_ranked_metabolites.tsv
* ranked_outputs/mebocost_compass_ranked_edges.tsv
* ranked_outputs/mebocost_compass_ranked_metabolites.tsv
* ranked_outputs/mebocost_cholesterol_rank_summary.tsv

Interpretation
The MEBOCOST no-COMPASS run detected cholesterol-mediated communication, but cholesterol ranked below prostaglandin E2 and uridine diphosphate glucose. After COMPASS filtering, cholesterol-associated Cd36 interactions moved higher in the ranked output. This indicates that adding flux constraints can change the prioritization of metabolite-mediated communication events and can make the cholesterol signal easier to interpret in the Bosteels cDC1 maturation benchmark.
