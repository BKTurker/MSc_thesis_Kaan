# CellChat analysis of Bosteels dataset (metabolite-only)

## Accomplished:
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

# CellChat analysis of Vicari dataset (striatum region)

## Accomplished:
- Loaded and merged all samples from the Vicari dataset.
- Subsetted to **striatum region**, then split into **intact** and **lesioned** tissue.
- Ran **CellChat pipelines** separately on intact and lesioned conditions.
- Used the `CellChatDB.mouse` database with `Non-protein Signaling` enabled.
- Merged CellChat objects and performed comparative analysis:
  - Interaction counts and strengths
  - Differential interaction visualizations
  - Network centrality analysis
- Focused on **dopaminergic signaling**.

## What is found:
- Several **neurotransmitter-related pathways** were detected (e.g., **GABA-A**, **GABA-B**, **Glutamate**, **2-AG**, **Ach**).
- **Dopamine signaling was not detected** in either the lesioned or intact striatum CellChat results.
- The `Dopamine` pathway exists in the CellChat mouse database.
- Dopamine-related genes (`Th`, `Drd1`, `Drd2`, `Drd3`, etc.) were **lowly expressed or not detected** in the filtered striatum data.
- This may reflect the **Technical dropout** of CellChat in scRNA-seq.
