# MSc Thesis Repository
This repository contains the analysis code and supporting outputs for my MSc thesis:

**Sigma-NicheNet: modeling metabolite-mediated cell-cell communication**

The project evaluates SigmaNicheNet for metabolite-mediated cell-cell communication inference and compares it with several existing CCC tools using two benchmark use cases:
1. **Bosteels et al. cDC1 maturation dataset**  
   Cholesterol-associated signaling during homeostatic cDC1 maturation.
2. **Vicari et al. 6-OHDA striatum dataset**  
   Dopamine-associated signaling in intact versus lesioned striatal tissue.

## Repository structure
| Branch | Content |
|---|---|
| `main` | General repository overview and documentation |
| `CellChat` | CellChat analyses for the Bosteels cholesterol benchmark and the Vicari dopamine benchmark |
| `MEBOCOST` | MEBOCOST analyses for the Bosteels dataset, including runs with and without COMPASS filtering |
| `CellphoneDB` | CellPhoneDB v5 analysis for the Bosteels dataset, including gene identifier conversion and small-molecule filtering |
| `LIANA+` | LIANA+ metabolite-mediated communication analysis for the Vicari dataset |
| `NeuronChat` | NeuronChat analysis for the Vicari dataset, focused on neural communication patterns |
| `SigmaNicheNet` | SigmaNicheNet analyses for the Bosteels and Vicari benchmark datasets, if applicable |

To inspect a specific analysis, switch to the corresponding branch using the branch selector on GitHub.

## Notes
Large input data files are not included in this repository unless explicitly stated. The analyses use processed input objects derived from the original Bosteels et al. and Vicari et al. datasets, as described in the thesis Materials and Methods.

This repository is intended to document the computational workflows used for the thesis and to support reproducibility of the reported analyses.
