# LIANA+ analysis of the Vicari dataset
This repository contains the LIANA+ analysis of the Vicari striatal dataset, focusing on metabolite-mediated cell-cell communication in the 6-OHDA lesion model.

The analysis was updated from a standard ligand-receptor LIANA+ workflow to the LIANA+ metabolite-prior workflow. The aim is to test whether LIANA+ can recover dopamine-associated metabolite communication on the Vicari benchmark and to compare its output with that of Sigma-NicheNet.

## Objective
The main goal was to apply LIANA+ to the Vicari dataset and evaluate whether dopamine or L-DOPA are retained as metabolite-mediated communication signals.

Specifically, the analysis asks:
- Which metabolite ligands are prioritized by LIANA+?
- Do metabolite priorities differ between intact and lesioned striatum?
- Are Dopamine or L-DOPA retained through the LIANA+ metabolite workflow?
- How do LIANA+ results compare with the dopamine-focused Sigma-NicheNet benchmark?

## What has been done
- Loaded and preprocessed the merged Vicari AnnData object (`V11L12-109_merged.h5ad`)
- Subsetted the dataset to the striatum region
- Exported the same Metalinks ligand-receptor resource used by Sigma-NicheNet
- Ran LIANA+ using the metabolite-prior workflow
- Used Metalinks production-degradation information to infer metabolite activity from transcriptomics
- Converted human production-degradation genes to mouse orthologs using g:Profiler
- Ran LIANA+ metabolite-receptor inference globally and separately for intact and lesioned conditions
- Ranked inferred metabolite ligands by LIANA+ magnitude rank
- Compared metabolite priorities between intact and lesioned tissue
- Tracked Dopamine and L-DOPA through the LIANA+ pipeline
- Generated thesis-ready visualizations
 
## Main findings
LIANA+ prioritized broad metabolite classes rather than dopamine-related metabolites. The strongest inferred metabolite ligands included amino acids, lipids, nucleotides, and energy-related metabolites such as L-glutamine, glycine, cholesterol, GABA, AMP, and ADP.

Dopamine and L-DOPA were present in the Metalinks ligand-receptor resource, meaning they were available as candidate metabolite ligands. However, they were not retained in the inferred metabolite modality and did not appear in the final LIANA+ metabolite-mediated communication output.

This suggests that, in this transcriptomics-only LIANA+ metabolite-prior run, the available production-degradation and transporter gene evidence was not sufficient to infer dopamine or L-DOPA activity in the Vicari striatum.

## Important interpretation

The negative dopamine result does not mean that dopamine is absent from the Vicari biology. The original Vicari study includes evidence from spatial metabolomics for dopamine-related signals. Instead, this result shows a limitation of transcriptomics-based metabolite inference: a metabolite may be present in the prior resource, but still be lost if its enzyme or transporter support is insufficient in the expression matrix.

Therefore, LIANA+ is interpreted here as informative for alternative metabolite-prior communication patterns, but it did not recover the dopamine ground-truth signal in this benchmark.

## Figures generated
| Figure | Description |
|---|---|
| `figure_top_metabolite_ligands_priority_score.png` | Top inferred metabolite ligands ranked by LIANA+ priority score |
| `figure_delta_priority_metabolite_ligands.png` | Lesion-associated shifts in metabolite priority |
| `figure_dopamine_liana_attrition.png` | Dopamine and L-DOPA retention across the LIANA+ workflow |
| `figure_metabolite_sender_receiver_heatmap.png` | Mean metabolite-mediated communication score across sender-receiver clusters |
| `figure_top_metabolite_receptor_pairs.png` | Top inferred metabolite-receptor pairs |

## Issues and troubleshooting
Several technical issues were encountered and resolved during the analysis:
- The initial standard LIANA+ ligand-receptor workflow was not metabolite-resolved and was therefore replaced by the metabolite-prior workflow.
- The default `mouseconsensus` resource did not represent dopamine as a metabolite ligand.
- The shared Metalinks LR resource from Sigma-NicheNet was therefore reused for fairer comparison.
- Human production-degradation genes from Metalinks had to be converted to mouse symbols.
- `li.rs.get_hcop_orthologs()` failed. g:Profiler was used instead for human-to-mouse orthologue conversion.
- The final working setup used:
  - metabolite-receptor resource from Sigma-NicheNet Metalinks
  - production-degradation network from LIANA/Metalinks
  - custom formatting for LIANA+ metabolite inference
- `liana.plot` was not available in the Python package version used, so all figures were generated with custom Python plotting code.

## Key files
| File | Description |
|---|---|
| `V11L12-109_merged.h5ad` | Input AnnData object used for the LIANA+ analysis |
| `V11L12-109_merged.h5Seurat` | Original/intermediate Seurat-format object |
| `seurat_to_anndata.R` | Script used to convert Seurat object to AnnData |
| `liana_metalinks_lr_resource.csv` | Metalinks ligand-receptor resource exported from Sigma-NicheNet prior |
| `liana_vicari.ipynb` | Main Python notebook for LIANA+ analysis |
| `liana_results.csv` | Earlier standard LIANA+ ligand-receptor results |
| `results_liana_metabolite/` | Outputs from the LIANA+ metabolite-prior workflow |
| `visualizations.Rmd` | Earlier R/CCPlotR visualizations |

### Conda environment
```bash
conda create -n liana_env python=3.10
conda activate liana_env
pip install liana scanpy mudata decoupler pandas numpy scipy matplotlib seaborn anndata gprofiler-official
```

## Resources
**Tool:** [LIANA+ github](https://github.com/saezlab/liana-py)  
