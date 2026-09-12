#!/usr/bin/env python
# -*- coding: utf-8 -*-

# --- K-MAD release: project-root resolution (added during packaging) -----------
import os as _os
PROJECT_ROOT = _os.environ.get(
    'KMAD_PROJECT_ROOT',
    _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')))
# -------------------------------------------------------------------------------
from pathlib import Path
import pandas as pd

indir = Path(PROJECT_ROOT + "/runs/PPI_verify/module/Figure8b_cytoscape_input")

infile = indir / "Figure8b_module_edges.csv"

network_out = indir / "Figure8b_edges_NETWORK_ONLY.csv"
attr_out = indir / "Figure8b_edges_ATTRIBUTES_ONLY.csv"

df = pd.read_csv(infile)

# 去掉可能导致 Cytoscape 解析混乱的引号、换行、特殊字符
df["edge_label_clean"] = (
    df["edge_label"]
    .astype(str)
    .str.replace('"', "", regex=False)
    .str.replace("Σ", "sum", regex=False)
)

# Cytoscape 的边 name 通常是 source (interaction) target
df["edge_name"] = (
    df["source"].astype(str)
    + " ("
    + df["interaction"].astype(str)
    + ") "
    + df["target"].astype(str)
)

# 1) 只用于导入网络结构：绝对只保留三列
network_df = df[["source", "interaction", "target"]].copy()
network_df.to_csv(network_out, index=False)

# 2) 只用于导入边属性
attr_df = df[
    [
        "edge_name",
        "source",
        "target",
        "interaction",
        "n_edges",
        "sum_weight",
        "edge_label_clean",
        "edge_width",
        "edge_transparency",
        "edge_color",
    ]
].copy()

attr_df.to_csv(attr_out, index=False)

print("Saved network-only file:")
print(network_out)

print("\nSaved edge-attribute file:")
print(attr_out)

print("\nNetwork-only preview:")
print(network_df)

print("\nAttribute preview:")
print(attr_df)