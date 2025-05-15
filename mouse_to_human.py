#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Robust conversion of mouse gene symbols to human HGNC symbols using mygene
"""

from gprofiler import GProfiler
import pandas as pd
from mygene import MyGeneInfo

gp = GProfiler(return_dataframe=True)

# Step 1: Load your expression matrix
exp = pd.read_csv("expression_matrix_cpdb.csv", index_col=0)
mouse_genes = exp.index.tolist()
print(f"🔍 Loaded {len(mouse_genes):,} mouse genes")

# Step 2: Initialize MyGeneInfo
mg = MyGeneInfo()

# Step 3: Query mouse genes to get human orthologs
results = mg.querymany(mouse_genes,
                       scopes="symbol",
                       fields="homologene",
                       species="mouse",
                       as_dataframe=False)

# Step 4: Map to human HGNC symbols
mouse_to_human_entrez = {}
for rec in results:
    if isinstance(rec, dict) and 'homologene' in rec:
        for taxid, h_entrez in rec['homologene']['genes']:
            if taxid == 9606:  # Human
                mouse_to_human_entrez[rec['query']] = str(h_entrez)
                break

print(f"✅ Found human orthologs for {len(mouse_to_human_entrez):,} mouse genes")

# Step 5: Remap expression matrix to human Entrez IDs
exp = exp.loc[exp.index.isin(mouse_to_human_entrez)]
exp.index = exp.index.map(mouse_to_human_entrez)

# Step 6: Convert Entrez IDs to HGNC symbols using mygene
print("🔁 Mapping Entrez IDs to HGNC symbols using MyGeneInfo...")
human_info = mg.getgenes(exp.index.unique().tolist(), fields="symbol", species="human")

entrez_to_symbol = {
    str(item['query']): item['symbol']
    for item in human_info
    if 'symbol' in item and item['symbol'] is not None
}

# Apply mapping
exp.index = exp.index.map(entrez_to_symbol)
exp = exp[~exp.index.isna()]
exp.index = exp.index.astype(str).str.upper()

# Final check
print(f"✅ Final expression matrix shape: {exp.shape}")
print("🔎 Example gene symbols:", exp.index[:10].tolist())
exp.to_csv("expression_matrix_human_cpdb.csv")

print(exp.index[:10])
