# CellChat analysis of Bosteels dataset (metabolite-only)

## Accomplished so far:
- Processed **Bosteels scRNA-seq data** using CellChat
- Filtered CellChat database to include **only non-protein signaling**
- Inferred and visualized metabolite-mediated interaction networks
- Detected expression of **cholesterol-related genes** across dendritic cell subsets
- Identified and visualized **signaling roles** of different cDC1 maturation states
- Ranked all metabolite pathways based on total **information flow**

## Not completed:
- No significant **cholesterol-mediated interactions** were inferred by CellChat
  - Although genes involved in cholesterol signaling were expressed, the communication probabilities did not meet CellChat's inference threshold

## Files:
- `cellchat_bosteels.Rmd`: Full pipeline
- `cellchat_bosteels.html`: Report
