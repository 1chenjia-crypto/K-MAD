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
import numpy as np
import pandas as pd
import networkx as nx
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

# =========================================================
# 0. 路径设置
# =========================================================

BASE_DIR = Path(PROJECT_ROOT + "/runs/PPI_verify/module")
EDGE_FILE = BASE_DIR / "dewr_main_reconstructed_edges.csv"

OUT_DIR = BASE_DIR / "Figure8a_ppi_subnetwork_refined_v2"
OUT_DIR.mkdir(parents=True, exist_ok=True)

PNG_OUT = OUT_DIR / "Figure8a_ppi_subnetwork_refined_v2.png"
PDF_OUT = OUT_DIR / "Figure8a_ppi_subnetwork_refined_v2.pdf"

# =========================================================
# 1. 模块文件与显示名称
# =========================================================

module_files = {
    "Cell-cycle execution": BASE_DIR / "Cell-cycle execution.txt",
    "Checkpoint-brake": BASE_DIR / "checkpoint-brake.txt",
    "CYP detoxification": BASE_DIR / "CYP-detoxification.txt",
    "Stress-responsive transcription": BASE_DIR / "stress-responsive-transcription.txt",
    "ECM/fibrosis/invasion": BASE_DIR / "ECM-fibrosis-invasion.txt",
}

module_order = [
    "Cell-cycle execution",
    "Checkpoint-brake",
    "CYP detoxification",
    "Stress-responsive transcription",
    "ECM/fibrosis/invasion",
]

module_colors = {
    "Cell-cycle execution": "#E74C3C",
    "Checkpoint-brake": "#3498DB",
    "CYP detoxification": "#27AE60",
    "Stress-responsive transcription": "#8E44AD",
    "ECM/fibrosis/invasion": "#E67E22",
}

label_hubs = {
    "Cell-cycle execution": ["CDK1", "CCNB1", "AURKA"],
    "Checkpoint-brake": ["CDKN1A"],
    "CYP detoxification": ["CYP1A2", "CYP3A4", "CYP2E1"],
    "Stress-responsive transcription": ["FOS", "JUN"],
    "ECM/fibrosis/invasion": ["THBS1", "SERPINE1"],
}

# 保留你原始代码的整体空间逻辑，但稍微压缩模块中心
module_centers = {
    "Cell-cycle execution": np.array([2.6, 0.20]),
    "Checkpoint-brake": np.array([1.45, 1.25]),
    "CYP detoxification": np.array([-2.3, 0.95]),
    "Stress-responsive transcription": np.array([-0.65, -0.25]),
    "ECM/fibrosis/invasion": np.array([0.90, -1.35]),
}

# =========================================================
# 2. 基础函数
# =========================================================

def read_gene_list(path):
    genes = []
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            parts = re.split(r"[,\s;]+", line)
            parts = [x.strip() for x in parts if x.strip()]
            genes.extend(parts)
    return list(dict.fromkeys(genes))


def build_graph(edge_df, weight_col="W_final"):
    G = nx.Graph()
    for _, row in edge_df.iterrows():
        g1 = str(row["gene1"]).strip()
        g2 = str(row["gene2"]).strip()
        if not g1 or not g2 or g1 == g2:
            continue
        attrs = row.to_dict()
        G.add_edge(g1, g2, **attrs)
    return G


def get_weighted_degree(subG, weight_col="W_final"):
    wd = {}
    for node in subG.nodes():
        wd[node] = sum(
            float(d.get(weight_col, 0.0))
            for _, _, d in subG.edges(node, data=True)
        )
    return wd


def rescale(values, new_min, new_max):
    values = np.array(list(values), dtype=float)
    if len(values) == 0:
        return np.array([])
    vmin = np.nanmin(values)
    vmax = np.nanmax(values)
    if np.isclose(vmax, vmin):
        return np.repeat((new_min + new_max) / 2, len(values))
    return new_min + (values - vmin) * (new_max - new_min) / (vmax - vmin)


# =========================================================
# 3. 读入数据
# =========================================================

print("Reading modules ...")
modules = {}
for m, fp in module_files.items():
    genes = read_gene_list(fp)
    modules[m] = genes
    print(f"{m}: {len(genes)} genes")

print("\nReading edge file ...")
edge_df = pd.read_csv(EDGE_FILE)

for c in ["gene1", "gene2"]:
    if c not in edge_df.columns:
        raise ValueError(f"Missing required column: {c}")

if "W_final" not in edge_df.columns:
    if "weight" in edge_df.columns:
        edge_df["W_final"] = edge_df["weight"]
    else:
        raise ValueError("Cannot find W_final or weight column in edge file.")

edge_df["W_final"] = pd.to_numeric(edge_df["W_final"], errors="coerce").fillna(0.0)

G = build_graph(edge_df, weight_col="W_final")
print(f"Full graph: {G.number_of_nodes()} nodes, {G.number_of_edges()} edges")

# =========================================================
# 4. 构建五个 transition modules 的子网络
# =========================================================

all_module_genes = sorted(
    set(g for genes in modules.values() for g in genes if g in G.nodes())
)

big_subG = G.subgraph(all_module_genes).copy()
print(f"Figure 8a subnetwork: {big_subG.number_of_nodes()} nodes, {big_subG.number_of_edges()} edges")

node_module = {}
for n in big_subG.nodes():
    assigned = None
    for mn in module_order:
        if n in modules[mn]:
            assigned = mn
            break
    node_module[n] = assigned

nx.set_node_attributes(big_subG, node_module, "module")

# =========================================================
# 5. 节点大小：weighted degree 非线性放大，但不过度
# =========================================================

wd = get_weighted_degree(big_subG, weight_col="W_final")
wd_values = np.array([wd[n] for n in big_subG.nodes()], dtype=float)

# 轻度非线性，让 hub 更明显，但不夸张
wd_values_power = np.power(wd_values, 1.20)

# node_size 是面积，不是半径
node_sizes_scaled = rescale(wd_values_power, 120, 1700)
node_sizes = {
    node: node_sizes_scaled[i]
    for i, node in enumerate(big_subG.nodes())
}

# =========================================================
# 6. 布局：保留原始 spring_layout 思路，只做温和收紧
# =========================================================

init_pos = {}
rng = np.random.RandomState(42)

for mn, genes in modules.items():
    center = module_centers[mn]
    for g in genes:
        if g in big_subG.nodes():
            # 比原始代码略小的 jitter，避免太散
            init_pos[g] = center + rng.normal(scale=0.20, size=2)

pos = nx.spring_layout(
    big_subG,
    seed=42,
    pos=init_pos,
    fixed=None,
    k=0.45,          # 原来 0.8 太散，这里温和收紧
    weight="W_final",
    iterations=600,
    scale=2.8,       # 原来 4.0 太大，这里缩回来
)

# =========================================================
# 7. 边样式：弱边更淡，强边保留
# =========================================================

edges = list(big_subG.edges(data=True))
edge_weights = np.array([float(d.get("W_final", 0.0)) for _, _, d in edges])

edge_widths = rescale(np.power(edge_weights, 1.10), 0.25, 3.2)
edge_alphas = rescale(edge_weights, 0.06, 0.45)

# 分开画 intra 和 inter，跨模块边略深一点，但不夸张
intra = []
inter = []
for idx, (u, v, d) in enumerate(edges):
    if node_module[u] == node_module[v]:
        intra.append((idx, u, v))
    else:
        inter.append((idx, u, v))

# =========================================================
# 8. 绘图
# =========================================================

plt.rcParams["font.family"] = "DejaVu Sans"
plt.rcParams["pdf.fonttype"] = 42
plt.rcParams["ps.fonttype"] = 42

fig, ax = plt.subplots(figsize=(12.8, 8.8))

# 先画模块内部边
for idx, u, v in intra:
    nx.draw_networkx_edges(
        big_subG,
        pos,
        edgelist=[(u, v)],
        width=edge_widths[idx],
        edge_color="#95A5A6",
        alpha=min(edge_alphas[idx], 0.32),
        ax=ax,
    )

# 再画跨模块边
for idx, u, v in inter:
    nx.draw_networkx_edges(
        big_subG,
        pos,
        edgelist=[(u, v)],
        width=max(edge_widths[idx], 0.55),
        edge_color="#7F8C8D",
        alpha=max(edge_alphas[idx], 0.13),
        ax=ax,
    )

# 画节点
for mn in module_order:
    nodes = [n for n in big_subG.nodes() if node_module[n] == mn]
    sizes = [node_sizes[n] for n in nodes]

    nx.draw_networkx_nodes(
        big_subG,
        pos,
        nodelist=nodes,
        node_size=sizes,
        node_color=module_colors[mn],
        edgecolors="white",
        linewidths=1.8,
        alpha=0.96,
        ax=ax,
    )

# Hub 标注：仍然直接标在节点附近，但字号变大
hub_labels = {}
for mn, hubs in label_hubs.items():
    for h in hubs:
        if h in big_subG.nodes():
            hub_labels[h] = h

for node, label in hub_labels.items():
    x, y = pos[node]
    mn = node_module[node]

    ax.text(
        x,
        y,
        label,
        fontsize=13.5,
        fontweight="bold",
        ha="center",
        va="center",
        bbox=dict(
            boxstyle="round,pad=0.32",
            facecolor="white",
            edgecolor=module_colors[mn],
            linewidth=1.8,
            alpha=0.97,
        ),
        zorder=10,
    )

# 图例：去掉阴影，论文风格更干净
legend_elements = [
    Patch(
        facecolor=module_colors[m],
        edgecolor="white",
        linewidth=1.5,
        label=m,
    )
    for m in module_order
]

ax.legend(
    handles=legend_elements,
    loc="lower left",
    frameon=True,
    fontsize=11.5,
    title="Functional modules",
    title_fontsize=12.5,
    framealpha=0.96,
    edgecolor="#333333",
    fancybox=False,
    shadow=False,
    borderpad=0.7,
    labelspacing=0.55,
)

ax.set_title(
    "PPI-level architecture of K-MAD transition modules",
    fontsize=18,
    fontweight="bold",
    pad=12,
)

ax.axis("off")
ax.set_aspect("equal")

# 控制留白
xy = np.array(list(pos.values()))
x_min, y_min = xy.min(axis=0)
x_max, y_max = xy.max(axis=0)

x_pad = (x_max - x_min) * 0.10
y_pad = (y_max - y_min) * 0.12

ax.set_xlim(x_min - x_pad, x_max + x_pad)
ax.set_ylim(y_min - y_pad, y_max + y_pad)

plt.tight_layout()
plt.savefig(PNG_OUT, dpi=400, bbox_inches="tight")
plt.savefig(PDF_OUT, bbox_inches="tight")
plt.close()

print("\nDone.")
print(f"Saved PNG: {PNG_OUT}")
print(f"Saved PDF: {PDF_OUT}")