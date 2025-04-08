# MEBOCOST + Compass integration (Bosteels dataset)

## Objective
Run MEBOCOST on the **Bosteels** use case to predict metabolite-mediated cell-cell communication. MEBOCOST is applied both **with and without** COMPASS-derived metabolic flux constraints, to assess the impact on cholesterol-related communication.

## Completed steps

### Environment setup
- Created and configured a conda environment: `mebocost_x86`
- Installed all necessary Python dependencies including:
  - `mebocost`
  - `cplex` (IBM ILOG CPLEX 22.1.1) with matching (`x86_64`) Apple M1, ARM-based architecture.
  - `docplex` for CPLEX communication
  - All dependencies required by MEBOCOST
  - Compatible versions of `pandas`, `scanpy`, and `numpy` (adjusted for COMPASS compatibility)

### Data preparation
- Converted and loaded:
  - Gene expression matrix: `expression_matrix.csv`
  - Cell annotation metadata: `cell_annotations.csv`

### MEBOCOST inference (without Compass)
- Ran MEBOCOST on raw expression data without flux constraints
- Exported group-averaged expression matrix: `avg_exp_mat.tsv`
- Initial inference results:
  - Output: `bosteels_mebocost_results.tsv`
  - Communication events detected: **58**
- Notebook: [`mebo_bosteels_w:o_compass.ipynb`](./mebo_bosteels_w:o_compass.ipynb)

### Compass integration
- Ran COMPASS externally on `avg_exp_mat.tsv` to estimate metabolite production/secretion fluxes
- Applied constraints using `mebo_obj._ConstainFlux_()` from MEBOCOST
- Flux-constrained results:
  - Output: `bosteels_mebocost_results_compass.tsv`
- Notebook for full analysis: [`run_bosteels_w:compass.ipynb`](./run_bosteels_w:compass.ipynb)

### Visualization & output (post-Compass)
Output folder: [`compass_outputs/`](./compass_outputs/)
