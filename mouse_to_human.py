#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed May  7 16:41:42 2025

@author: bkt
"""

from gprofiler import GProfiler
import pandas as pd

# Load gene names from your expression matrix
exp = pd.read_csv("./expression_matrix.csv", index_col=0)
mouse_genes = exp.index.tolist()

# Convert with g:Profiler
gp = GProfiler(return_dataframe=True)
converted = gp.convert(organism='mmusculus', query=mouse_genes, target_namespace='HGNC')

# Map converted names back to expression matrix
gene_map = dict(zip(converted['incoming'], converted['name']))
exp.index = exp.index.map(gene_map)

# Drop unmapped genes
exp = exp[~exp.index.isna()]
exp.to_csv("expression_matrix_human.csv")