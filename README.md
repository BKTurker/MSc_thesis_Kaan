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
- R script used: `prepare_bosteels_expression_and_metadata.R`

### MEBOCOST Without flux constraints
- Performed MEBOCOST inference directly from expression data
- Detected communication events: **58**
- Saved group-averaged matrix for Compass: `avg_exp_mat.tsv`
- Notebook: [`mebo_bosteels_w:o_compass.ipynb`](./mebo_bosteels_w:o_compass.ipynb)
- Output plots in: [`no_compass_outputs/`](./no_compass_outputs/)

### MEBOCOST + Compass Flux Integration
- Ran Compass externally using `avg_exp_mat.tsv`
- Applied metabolite flux constraints via `mebo_obj._ConstainFlux_()`
- Generated flux-refined communication predictions
- Notebook: [`run_bosteels_w:compass.ipynb`](./run_bosteels_w:compass.ipynb)
- Output results: `bosteels_mebocost_results_compass.tsv`
- Output plots in: [`compass_outputs/`](./compass_outputs/)

## Environment setup: `mebocost_x86`

To ensure compatibility with **MEBOCOST**, **COMPASS**, and **CPLEX**, a custom conda environment targeting x86-based architecture (Intel Mac or Rosetta on Apple Silicon) has been built.

### Steps

```bash
# Create the environment
conda create -n mebocost_x86 python=3.10
conda activate mebocost_x86

# Install MEBOCOST
pip install mebocost

# Specific versions for compatibility with Compass
pip install pandas==1.5.3
pip install numpy==1.24

# Scanpy compatibility
pip install scanpy==1.9.3

# Install IBM CPLEX and docplex (you must have access to the CPLEX installer)
# Follow IBM documentation to install CPLEX locally (v22.1.1 is used)
pip install docplex
