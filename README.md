# SigmaNicheNet analyses
This branch contains the SigmaNicheNet-specific analyses performed for my MSc thesis project on metabolite-mediated cell-cell communication.

SigmaNicheNet was used as the main target-aware metabolite prioritization framework in the thesis. The goal was to evaluate whether candidate metabolites can be prioritized from receiver-cell transcriptional responses, rather than only from metabolite-sensor, enzyme-sensor, or ligand-receptor co-expression. The SigmaNicheNet workflows and prior resources used here were provided within the thesis project. This repository documents how these workflows were applied to benchmark datasets and how the outputs were organized for comparison with other CCC tools.

This repository does not represent the official SigmaNicheNet package.

## Benchmark datasets
Two benchmark settings were analyzed:

1. **Bosteels et al.**: cholesterol-associated signaling during homeostatic cDC1 maturation.
2. **Vicari et al.**: dopamine-associated signaling in intact versus 6-OHDA-lesioned striatum.

SigmaNicheNet was run in a sender-agnostic, metabolite-aware mode. In this setting, candidate metabolites are ranked according to how well their predicted downstream target-gene profiles match a receiver-cell gene set of interest. SigmaNicheNet therefore does not directly infer metabolite abundance or metabolite transfer. Instead, it infers metabolite activity from the compatibility between prior metabolite-sensor-target knowledge and the observed transcriptional response in receiver cells.

## Bosteels dataset: cholesterol-associated cDC1 maturation
### Aim
The Bosteels analysis tested whether SigmaNicheNet could recover cholesterol as a candidate metabolite explaining the homeostatic maturation program of late-mature cDC1s.

### Workflow
The analysis:
- loaded the Bosteels scRNA-seq Seurat object;
- used the author-provided cell-type annotation;
- defined late-mature cDC1s as the receiver population;
- used the provided homeostatic cDC1 maturation gene set as the receiver gene set of interest;
- loaded the Metalinks-derived SigmaNicheNet mouse prior resources;
- filtered candidate metabolites using tissue-context information;
- retained candidate ligands whose receptors or sensors were expressed in the receiver cells;
- ranked ligands using SigmaNicheNet ligand-activity scores;
- generated ligand-activity, ligand-receptor, ligand-target, and cholesterol-centered signaling visualizations.

### Main findings
SigmaNicheNet prioritized cholesterol as the strongest candidate metabolite in the Bosteels benchmark. Cholesterol was linked to the late-mature cDC1 homeostatic maturation gene program, showed receptor/sensor support in the receiver population, and was connected to sterol/mevalonate-related target genes such as `Cyp51`, `Fdft1`, and `Fdps`.

## Vicari dataset: dopamine-associated striatal signaling
### Aim
The Vicari analysis tested whether SigmaNicheNet could recover dopamine-associated or L-DOPA-associated signaling from receiver transcriptional signatures in intact and 6-OHDA-lesioned striatal tissue.

### Workflow
The analysis:
- loaded the Vicari spatial transcriptomics data;
- compared intact and 6-OHDA-lesioned conditions;
- generated receiver gene sets by differential expression analysis;
- loaded the processed MetalinksDB-based mouse SigmaNicheNet prior;
- ranked metabolite ligands across slices using SigmaNicheNet ligand-activity scores;
- inspected dopamine and L-DOPA ranks across slices;
- generated regulatory-potential heatmaps for top-ranked metabolites and lesion-responsive receiver genes.

### Main findings
Dopamine was retained in all analyzed Vicari slices. Its strongest prioritization was observed in slice B1, where dopamine ranked first among the 116 candidate metabolites tested. L-DOPA showed more variable prioritization and ranked highest in slice C1. The Vicari analysis was more challenging than the Bosteels analysis because dopamine-related sender-side transcriptomic markers were sparse in the Visium data, while spatial metabolomics measurements were used only as biological context and not as direct input to SigmaNicheNet.

## Repository contents
This branch contains analysis scripts and selected output files for the SigmaNicheNet use cases.

### Main scripts
- `snn_bosteels.R`  
  Cleaned SigmaNicheNet workflow for the Bosteels cholesterol/cDC1 maturation benchmark.

- `snn_vicari.Rmd`  
  Cleaned SigmaNicheNet workflow for the Vicari dopamine/6-OHDA striatum benchmark.

### Original use-case scripts
- `sigmaNicheNet_usecases/Cholesterol_Bosteels/test_DC1_chol_metalinks_Kaan.R`  
  Project use-case script for the Bosteels cholesterol analysis.

- `sigmaNicheNet_usecases/Dopamine_Vicari/240426_sigmaNN_V11L12_109_metalinks_Kaan.Rmd`  
  Project use-case script for the Vicari dopamine analysis.

### Bosteels results
The folder `bosteels_results/` contains selected outputs from the Bosteels SigmaNicheNet analysis:

- `ligand_activities.csv`  
  Ranked SigmaNicheNet ligand-activity table.

- `ligand_activity_histogram.png`  
  Distribution of ligand-activity scores.

- `ligand_receptor_heatmap.png`  
  Heatmap of ligand-receptor/sensor interaction potential for top-ranked candidate metabolites.

- `ligand_target_heatmap.png`  
  Heatmap of predicted ligand-target regulatory potential.

- `signaling_graph_cholesterol.svg`  
  Cholesterol-centered signaling graph connecting cholesterol to selected downstream target genes.

### Vicari results
The folder `vicari_results/` contains SigmaNicheNet regulatory-potential heatmaps for the four analyzed Vicari slices:

- `regpotplot_HR_datasetV11L12-109_A1.png`
- `regpotplot_HR_datasetV11L12-109_B1.png`
- `regpotplot_HR_datasetV11L12-109_C1.png`
- `regpotplot_HR_datasetV11L12-109_D1.png`

These heatmaps visualize predicted regulatory-potential links between prioritized metabolite ligands and lesion-responsive receiver genes.

## Required input files
Large input objects and prior-network resources are not included in this repository because of file size, licensing, and data-sharing restrictions. The scripts assume that the required objects are available locally.

Typical SigmaNicheNet prior files include:
- `lr_network_metalinks_mouseNNv2.rds`
- `lt_matrix_metalinks_mouseNNv2.rds`
- `gr_network_metalinks_mouseNNv2.rds`
- `sig_network_metalinks_mouseNNv2.rds`
- `wn_metalinks_mouseNNv2_hubcorrected.rds`
- `ltf_matrix_metalinks_mouseNNv2.rds`
- `metalinks_data.csv`

The Bosteels analysis additionally requires:
- a processed Bosteels Seurat object;
- the homeostatic cDC1 maturation gene set.

The Vicari analysis additionally requires:
- processed Vicari Visium Seurat objects or equivalent spatial transcriptomics input.

## Software
The analyses were performed mainly in R using:
- `Seurat`
- `nichenetr`
- `tidyverse`
- `dplyr`
- `ggplot2`
- `patchwork`
- visualization packages used for heatmaps and network plots

## Interpretation note
SigmaNicheNet results should be interpreted as receiver-target-based hypotheses of metabolite activity. The method does not directly measure metabolite abundance, secretion, uptake, or transfer between cells. A high SigmaNicheNet rank indicates that a metabolite has a predicted regulatory profile consistent with the receiver cell's transcriptional response. It does not prove that the metabolite was experimentally measured, secreted, or transferred from a specific sender cell.

For this reason, the thesis compared SigmaNicheNet with complementary tools, including MEBOCOST, CellChat, CellPhoneDB, LIANA+, and NeuronChat.

## Data availability and confidentiality
Some input data, prior-network resources, and intermediate files are not included because they may be large, project-specific, or subject to data-sharing restrictions. To reproduce the analyses, one should obtain the corresponding datasets and prior resources through the appropriate channels and place them in the expected local directories before running the scripts.
