# CellChat analyses
This branch contains the CellChat-specific analyses performed for the MSc thesis:

**SigmaNicheNet: Modeling metabolite-mediated cell-cell communication**
CellChat was used as a comparator method to evaluate whether transcriptomics-based non-protein signaling inference can recover expected metabolite-associated signals in two benchmark datasets:

1. **Bosteels et al.**: cholesterol-associated signaling during cDC1 maturation  
2. **Vicari et al.**: dopamine-associated signaling in intact vs. 6-OHDA-lesioned striatum  

All CellChat analyses used the `CellChatDB.mouse` **Non-protein Signaling** subset unless stated otherwise. CellChat does not directly measure metabolite abundance. Non-protein signaling is inferred indirectly from curated pathway annotations, proxy genes, receptors, sensors, cofactors, and the expression evidence available in the transcriptomic data.

---

## Bosteels dataset: cholesterol-associated cDC1 maturation

### Aim

The Bosteels analysis tested whether CellChat can recover cholesterol-associated non-protein signaling during homeostatic cDC1 maturation.

### Workflow
- Processed the Bosteels scRNA-seq Seurat object using CellChat.
- Restricted `CellChatDB.mouse` to **Non-protein Signaling**.
- Inferred metabolite-mediated communication between cDC1 maturation states.
- Generated global interaction visualizations, pathway rankings, and centrality summaries.
- Ranked non-protein signaling pathways by CellChat **information flow**.
- Investigated the CellChat cholesterol pathway and its retained gene-level components.
- Extracted cholesterol-specific CellChat interactions.

### Main findings
- CellChat retained **10 significant non-protein signaling pathways**.
- **Cholesterol was retained**, but ranked **8th out of 10** by information flow.
- CellChat recovered **18 significant cholesterol-associated edges**.
- These cholesterol-associated edges were represented by:
  - `Cholesterol-DHCR24 - Rora`
  - `Cholesterol-DHCR7 - Rora`
  - `Cholesterol-LIPA - Rora`
- All cholesterol-associated edges converged on **late mature cDC1s** as receiver cells.
- At the gene-expression level, only `Rora` from the CellChat cholesterol pathway was directly retained in the Bosteels Seurat object and CellChat signaling matrix.

### Interpretation
CellChat detected cholesterol-associated communication in the Bosteels dataset, but the signal was relatively low-ranked and represented through a restricted proxy-based pathway footprint. This contrasts with SigmaNicheNet, which prioritized cholesterol more strongly based on receiver-cell target-gene activity.

---

## Vicari dataset: dopamine-associated striatal signaling

### Aim

The Vicari analysis tested whether CellChat can recover dopamine-associated non-protein signaling when comparing intact and 6-OHDA-lesioned striatum.

### Workflow
- Loaded and processed the Vicari spatial transcriptomics dataset.
- Subsetted the data to the **striatum** region.
- Split the striatal data into **intact** and **6-OHDA-lesioned** conditions.
- Ran CellChat separately on intact and lesioned striatal samples.
- Used the `CellChatDB.mouse` **Non-protein Signaling** subset.
- Compared pathway-level information flow between conditions.
- Inspected dopamine-related pathway output and dopamine marker genes.

### Main findings
- CellChat prioritized broad neurotransmitter pathways, especially **Glutamate**, **GABA-A**, and **GABA-B**, in both intact and lesioned striatum.
- Dopamine-associated signaling was retained only at low information flow:
  - `SerotoninDopamin` in intact striatum: information flow = **0.151**
  - `Dopamine` in lesioned striatum: information flow = **0.039**
- Dopamine-related biology was further inspected using marker genes covering synthesis, transport, and receptor-mediated sensing:
  - `Th`
  - `Slc6a3`
  - `Drd1`
  - `Drd2`
  - `Drd5`
- Compared with SigmaNicheNet, CellChat did not prioritize dopamine as the dominant lesion-relevant signal.

### Interpretation
CellChat was useful for exploring broad non-protein and neurotransmitter signaling in the Vicari striatum. However, dopamine-associated signaling was weaker than glutamatergic and GABAergic signaling. This suggests that CellChat can retain dopamine-related pathway labels when database support and expression evidence are present, but its pathway-level ranking did not strongly prioritize dopamine in this benchmark.

---

## Files
- `cellchat_bosteels.Rmd`: CellChat workflow for the Bosteels cholesterol/cDC1 maturation benchmark.
- `cellchat_bosteels.html`: Rendered Bosteels CellChat report.
- `cellchat_vicari_benchmark.Rmd`: CellChat workflow for the Vicari intact vs. 6-OHDA-lesioned striatum benchmark.
- `cellchat_vicari_benchmark.html`: Rendered Vicari CellChat report.
- `bosteels_results/`: Output files generated from the Bosteels CellChat analysis.
- `vicari_results/`: Output files generated from the Vicari CellChat analysis.

---

## Reproducibility notes
The input Seurat objects are not included in this branch because of file size and data-sharing restrictions. The R Markdown files assume that the processed Seurat objects are available locally.

Analyses were performed in R using Seurat and CellChat. The main CellChat quantity used for pathway-level prioritization was **information flow**, defined by CellChat as the aggregated communication probability of a signaling pathway across sender-receiver pairs.

---

## Interpretation note
CellChat results should be interpreted as transcriptomics-based communication hypotheses. In the non-protein signaling setting, CellChat does not directly quantify metabolites. Instead, it uses curated pathway annotations and transcriptomic proxy evidence. Therefore, low ranking or absence of a metabolite-associated pathway does not necessarily mean that the metabolite is biologically absent. It can also reflect database representation, proxy-gene detectability, and CellChat filtering.
