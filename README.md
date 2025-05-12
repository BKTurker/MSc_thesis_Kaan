# NeuronChat analysis of the Vicari dataset
**NeuronChat pipeline** applied to the **mouse striatum** from the **Vicari Visium spatial transcriptomics dataset**. The aim is to analyze and compare **neural-specific cell–cell communication** in **intact** vs **lesioned** striatal tissue and to focus on **neurotransmitter-mediated signaling**, especially **dopaminergic** communication.

## Results
- **Lesioned tissue** showed slightly higher **overall interaction strength** than intact.
- **GABAergic signaling (Gabbr1)** consistently ranked top in both conditions.
- Clear **signaling changes** observed in several neurotransmitter pathways (e.g., Glutamate, Nrxn-Nlgn).
- No dopamine interactions detected in either condition, consistent with **low `Slc6a3` expression**.
- Spatial plots confirmed **absence of detectable `Slc6a3`** signal across all four slices.

## Errors
### Mismatched metadata and expression matrix
```r
Error in `.rowNamesDF<-`(x, value = value) : invalid 'row.names' length
```
Fix: Explicitly aligned colnames(expr) with rownames(meta) before calling createNeuronChat().
### Non-conformable array error in pairwise comparison
```r
Error in Gi * Gj : non-conformable arrays
```
Fix: Filtered networks to retain only shared interaction pairs and matching cell groups using a custom align_nets() function.
### SpatialFeaturePlot shows zero expression for Slc6a3
Although Th had weak signals, Slc6a3 was not detected in any spot. This likely explains the absence of dopaminergic signaling predictions by NeuronChat, CellChat, and LIANA+.

## Files
| File                             | Description                                                |
|----------------------------------|------------------------------------------------------------|
| `neuronchat_vicari.Rmd`     | Full pipeline for NeuronChat analysis |

## Resources
[CellPhoneDB v5 github](https://github.com/Wei-BioMath/NeuronChat)
