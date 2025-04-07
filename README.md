# MEBOCOST + Compass integration (Bosteels dataset)

## Objective
Run MEBOCOST on the **Bosteels** use case to predict metabolite-mediated cell-cell communication. MEBOCOST should be used both with and without **COMPASS**-derived flux constraints to evaluate the enrichment and biological relevance of cholesterol-based communication predictions.

## Completed steps

### Environment setup
- Created and configured a conda environment: `mebocost_x86`
- Installed all necessary Python dependencies including:
  - `mebocost`
  - `cplex` (IBM ILOG CPLEX 22.1.1) with matching (`x86_64`) Apple M1, ARM-based architecture.
  - `docplex` for CPLEX communication
  - All dependencies required by MEBOCOST

### Data preparation
- Converted and loaded:
  - Gene expression matrix: `expression_matrix.csv`
  - Cell annotation metadata: `cell_annotations.csv`

### Ran MEBOCOST initial inference
- Ran MEBOCOST successfully on Bosteels dataset without Compass (no flux constraints)
- Output:
  - Average expression matrix saved to: `avg_exp_mat.tsv` for downstream flux modeling
  - Inference detected: **58** communication events

---

## Pending tasks

### - Integrating Compass constraints
