#!/usr/bin/env python
# -*- coding: utf-8 -*-

# --- K-MAD release: project-root resolution (added during packaging) -----------
import os as _os
PROJECT_ROOT = _os.environ.get(
    'KMAD_PROJECT_ROOT',
    _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')))
# -------------------------------------------------------------------------------
from pathlib import Path
import re
import pandas as pd
import numpy as np
import networkx as nx
import matplotlib.pyplot as plt

# =========================================================
# 1. 输入输出路径
# =========================================================
BASE_DIR = Path(PROJECT_ROOT + "/runs/PPI_verify/module_supplementary")
EDGE_FILE = BASE_DIR / "dewr_main_reconstructed_edges.csv"

OUT_DIR = BASE_DIR / "supplementary_all12_module_network"
OUT_DIR.mkdir(parents=True, exist_ok=True)

FIG_PNG = OUT_DIR / "Supplementary_all12_module_interaction_network.png"
FIG_PDF = OUT_DIR / "Supplementary_all12_module_interaction_network.pdf"
STAT_CSV = OUT_DIR / "module_interaction_stats_all12.csv"
NODE_CSV = OUT_DIR / "module_node_summary_all12.csv"

# =========================================================
# 2. 模块命名与功能轴
# =========================================================
module_info = {
    "Leiden_r1_5_Module_1": {
        "label": "CYP/\nxenobiotic\ndetoxification",
        "axis": "Hepatic metabolism"
    },
    "Leiden_r1_5_Module_2": {
        "label": "Chemokine\nrecruitment",
        "axis": "Immune-inflammatory"
    },
    "Leiden_r1_5_Module_3": {
        "label": "Cell-cycle\nexecution",
        "axis": "Cell cycle"
    },
    "Leiden_r1_5_Module_4": {
        "label": "Stress-\nresponsive\ntranscription",
        "axis": "Stress/inflammation"
    },
    "Leiden_r1_5_Module_5": {
        "label": "ECM/\nfibrosis/\ninvasion",
        "axis": "Stromal remodeling"
    },
    "Leiden_r1_5_Module_6": {
        "label": "GH–IGF/\nJAK–STAT",
        "axis": "Growth-factor signaling"
    },
    "Leiden_r1_5_Module_7": {
        "label": "Amino acid/\none-carbon\nmetabolism",
        "axis": "Hepatic metabolism"
    },
    "Leiden_r1_5_Module_8": {
        "label": "Oncofetal/\nprogenitor\nMET/Wnt",
        "axis": "Progenitor-like signaling"
    },
    "Leiden_r1_5_Module_9": {
        "label": "Lipoprotein/\ncholesterol\nremodeling",
        "axis": "Hepatic metabolism"
    },
    "Leiden_r1_5_Module_10": {
        "label": "Bile acid/\nsterol\ntransport",
        "axis": "Hepatic metabolism"
    },
    "Leiden_r1_5_Module_11": {
        "label": "Checkpoint-\nbrake",
        "axis": "Cell cycle"
    },
    "Leiden_r1_5_Module_12": {
        "label": "Glycerolipid\nmetabolism",
        "axis": "Minor lipid metabolism"
    },
}

axis_colors = {
    "Cell cycle": "#E64B35",
    "Hepatic metabolism": "#3CB371",
    "Immune-inflammatory": "#4C9ED9",
    "Stress/inflammation": "#8E44AD",
    "Stromal remodeling": "#E67E22",
    "Growth-factor signaling": "#00A6A6",
    "Progenitor-like signaling": "#D4A017",
    "Minor lipid metabolism": "#8C6D5A",
}

# =========================================================
# 3. 读模块基因
# =========================================================
def read_gene_list(txt_file):
    genes = []
    with open(txt_file, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            # 兼容逗号、制表符、空格
            parts = re.split(r"[,\t\s]+", line)
            for p in parts:
                p = p.strip()
                if p:
                    genes.append(p)
    # 去重，保序
    seen = set()
    dedup = []
    for g in genes:
        if g not in seen:
            seen.add(g)
            dedup.append(g)
    return dedup

module_files = sorted(BASE_DIR.glob("Leiden_r1_5_Module_*.txt"),
                      key=lambda x: int(re.search(r"Module_(\d+)", x.name).group(1)))

modules = {}
for f in module_files:
    module_id = f.stem
    genes = read_gene_list(f)
    modules[module_id] = genes

print("Loaded modules:")
for k, v in modules.items():
    print(k, len(v))

# =========================================================
# 4. 读边文件
# =========================================================
edge_df = pd.read_csv(EDGE_FILE)

# 自动识别权重列
if "W_final" in edge_df.columns:
    weight_col = "W_final"
elif "weight" in edge_df.columns:
    weight_col = "weight"
else:
    raise ValueError("Cannot find edge weight column (W_final or weight).")

gene1_col = "gene1"
gene2_col = "gene2"

# 构建网络
G = nx.Graph()
for _, row in edge_df.iterrows():
    g1 = str(row[gene1_col]).strip()
    g2 = str(row[gene2_col]).strip()
    w = float(row[weight_col])
    if g1 and g2:
        G.add_edge(g1, g2, weight=w)

print(f"PPI graph loaded: {G.number_of_nodes()} nodes, {G.number_of_edges()} edges")

# =========================================================
# 5. 计算模块间连接
# =========================================================
module_ids = list(modules.keys())

# 先记录模块 node summary
node_records = []
for mid in module_ids:
    gene_set = [g for g in modules[mid] if g in G.nodes()]
    node_records.append({
        "Module_ID": mid,
        "Module_Label": module_info[mid]["label"].replace("\n", " "),
        "Functional_Axis": module_info[mid]["axis"],
        "Node_Count": len(gene_set)
    })
node_df = pd.DataFrame(node_records)
node_df.to_csv(NODE_CSV, index=False)

records = []
for i in range(len(module_ids)):
    for j in range(i + 1, len(module_ids)):
        m1 = module_ids[i]
        m2 = module_ids[j]
        genes1 = [g for g in modules[m1] if g in G.nodes()]
        genes2 = [g for g in modules[m2] if g in G.nodes()]

        inter_weights = []
        inter_edges = []

        for g1 in genes1:
            for g2 in genes2:
                if G.has_edge(g1, g2):
                    w = G[g1][g2]["weight"]
                    inter_weights.append(w)
                    inter_edges.append((g1, g2, w))

        if len(inter_weights) > 0:
            total_w = float(np.sum(inter_weights))
            mean_w = float(np.mean(inter_weights))
            max_w = float(np.max(inter_weights))
        else:
            total_w = 0.0
            mean_w = 0.0
            max_w = 0.0

        records.append({
            "Module_A": m1,
            "Module_B": m2,
            "Label_A": module_info[m1]["label"].replace("\n", " "),
            "Label_B": module_info[m2]["label"].replace("\n", " "),
            "Axis_A": module_info[m1]["axis"],
            "Axis_B": module_info[m2]["axis"],
            "Inter_Edge_Count": len(inter_weights),
            "Total_Inter_Weight": total_w,
            "Mean_Inter_Weight": mean_w,
            "Max_Inter_Weight": max_w
        })

inter_df = pd.DataFrame(records)

# 过滤掉 0 权重边
inter_df_plot = inter_df[
    (inter_df["Inter_Edge_Count"] > 0) &
    (inter_df["Total_Inter_Weight"] > 0)
].copy()

inter_df_plot = inter_df_plot.sort_values(
    ["Total_Inter_Weight", "Inter_Edge_Count"],
    ascending=False
)

inter_df_plot.to_csv(STAT_CSV, index=False)

print("\nNon-zero inter-module edges:")
print(inter_df_plot[["Module_A", "Module_B", "Inter_Edge_Count", "Total_Inter_Weight"]])

# =========================================================
# 6. 画 module-level interaction network
# =========================================================
MG = nx.Graph()

for mid in module_ids:
    n_count = len([g for g in modules[mid] if g in G.nodes()])
    MG.add_node(
        mid,
        size=n_count,
        label=module_info[mid]["label"],
        axis=module_info[mid]["axis"]
    )

for _, row in inter_df_plot.iterrows():
    MG.add_edge(
        row["Module_A"],
        row["Module_B"],
        n_edges=int(row["Inter_Edge_Count"]),
        total_w=float(row["Total_Inter_Weight"]),
        mean_w=float(row["Mean_Inter_Weight"])
    )

# 手动布局：让图更稳定、更清楚
module_positions = {
    "Leiden_r1_5_Module_3":  (2.8,  0.3),   # Cell-cycle execution
    "Leiden_r1_5_Module_11": (1.2,  1.8),   # Checkpoint-brake
    "Leiden_r1_5_Module_4":  (-0.4, -0.2),  # Stress-responsive transcription
    "Leiden_r1_5_Module_2":  (-2.1,  1.4),  # Chemokine recruitment
    "Leiden_r1_5_Module_5":  (0.8, -2.0),   # ECM/fibrosis/invasion
    "Leiden_r1_5_Module_1":  (-3.2,  0.2),  # CYP/xenobiotic detoxification
    "Leiden_r1_5_Module_6":  (2.6,  2.3),   # GH–IGF/JAK–STAT signaling
    "Leiden_r1_5_Module_7":  (-3.5, -1.3),  # Amino acid metabolism
    "Leiden_r1_5_Module_8":  (3.7,  1.5),   # Oncofetal/progenitor
    "Leiden_r1_5_Module_9":  (-2.2, -2.3),  # Lipoprotein/cholesterol remodeling
    "Leiden_r1_5_Module_10": (-4.2, -0.8),  # Bile acid/sterol transport
    "Leiden_r1_5_Module_12": (-1.0, -3.1),  # Glycerolipid/monoacylglycerol metabolism
}

fig, ax = plt.subplots(figsize=(16, 13))

# 节点大小
node_sizes = []
node_colors = []
for n in MG.nodes():
    node_sizes.append(3800 + MG.nodes[n]["size"] * 140)
    node_colors.append(axis_colors[MG.nodes[n]["axis"]])

nx.draw_networkx_nodes(
    MG,
    module_positions,
    node_size=node_sizes,
    node_color=node_colors,
    edgecolors="white",
    linewidths=3.0,
    alpha=0.95,
    ax=ax
)

# 边粗细
if MG.number_of_edges() > 0:
    edge_weights = [MG[u][v]["total_w"] for u, v in MG.edges()]
    ew_min, ew_max = min(edge_weights), max(edge_weights)

    def rescale(x, old_min, old_max, new_min=2.5, new_max=12):
        if old_max == old_min:
            return (new_min + new_max) / 2
        return new_min + (x - old_min) * (new_max - new_min) / (old_max - old_min)

    edge_widths = [rescale(w, ew_min, ew_max) for w in edge_weights]
else:
    edge_widths = []

for (u, v), w in zip(MG.edges(), edge_widths):
    nx.draw_networkx_edges(
        MG,
        module_positions,
        edgelist=[(u, v)],
        width=w,
        edge_color="#2C3E50",
        alpha=0.70,
        ax=ax
    )

# 节点标签
for n in MG.nodes():
    x, y = module_positions[n]
    ax.text(
        x, y,
        MG.nodes[n]["label"],
        fontsize=9,
        fontweight="bold",
        ha="center",
        va="center",
        color="white",
        linespacing=1.05
    )
# 边标签
edge_labels = {}
for u, v, d in MG.edges(data=True):
    edge_labels[(u, v)] = f"n={d['n_edges']}\nΣw={d['total_w']:.2f}"

nx.draw_networkx_edge_labels(
    MG,
    module_positions,
    edge_labels=edge_labels,
    font_size=10,
    font_color="black",
    font_weight="bold",
    rotate=False,
    ax=ax,
    bbox=dict(
        boxstyle="round,pad=0.35",
        facecolor="white",
        edgecolor="#2C3E50",
        linewidth=1.6,
        alpha=0.95
    )
)

# legend
legend_handles = []
used_axes = []
for axis, color in axis_colors.items():
    if axis in [module_info[mid]["axis"] for mid in module_ids]:
        used_axes.append((axis, color))

for axis, color in used_axes:
    handle = plt.Line2D(
        [0], [0],
        marker='o',
        color='w',
        markerfacecolor=color,
        markeredgecolor='white',
        markersize=12,
        label=axis
    )
    legend_handles.append(handle)

ax.legend(
    handles=legend_handles,
    title="Functional axes",
    fontsize=10,
    title_fontsize=12,
    loc="lower left",
    frameon=True,
    edgecolor="black"
)

ax.set_title(
    "Global interaction architecture of all 12 K-MAD modules",
    fontsize=22,
    fontweight="bold",
    pad=30
)

ax.axis("off")
ax.set_xlim(-5.2, 5.0)
ax.set_ylim(-4.0, 3.5)

plt.tight_layout()
plt.savefig(FIG_PNG, dpi=300, bbox_inches="tight")
plt.savefig(FIG_PDF, bbox_inches="tight")
plt.close()

print(f"\nSaved figure: {FIG_PNG}")
print(f"Saved figure: {FIG_PDF}")
print(f"Saved stats: {STAT_CSV}")
print(f"Saved node summary: {NODE_CSV}")