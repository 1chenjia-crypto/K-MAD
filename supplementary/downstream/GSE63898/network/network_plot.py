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
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, FancyBboxPatch
from adjustText import adjust_text  # 用于自动避让标签
import seaborn as sns

# =========================================================
# 0. 路径设置
# =========================================================
BASE_DIR = Path(PROJECT_ROOT + "/runs/PPI_verify/module")
EDGE_FILE = BASE_DIR / "dewr_main_reconstructed_edges.csv"

OUT_DIR = BASE_DIR / "Figure9_ppi_architecture_final_1"
OUT_DIR.mkdir(parents=True, exist_ok=True)

# 输出文件
FIG9A_PNG = OUT_DIR / "Figure9a_ppi_subnetwork.png"
FIG9A_PDF = OUT_DIR / "Figure9a_ppi_subnetwork.pdf"

FIG9B_PNG = OUT_DIR / "Figure9b_module_level_interaction.png"
FIG9B_PDF = OUT_DIR / "Figure9b_module_level_interaction.pdf"

FIG9C_PNG = OUT_DIR / "Figure9c_permutation_significance.png"
FIG9C_PDF = OUT_DIR / "Figure9c_permutation_significance.pdf"

MODULE_STATS_CSV = OUT_DIR / "module_internal_stats.csv"
INTER_STATS_CSV = OUT_DIR / "module_interaction_stats.csv"
PERM_SUMMARY_CSV = OUT_DIR / "permutation_weighted_density_summary.csv"
PERM_LONG_CSV = OUT_DIR / "permutation_weighted_density_long.csv"

# =========================================================
# 1. 模块文件与显示名称（优化配色方案）
# =========================================================
module_files = {
    "Cell-cycle execution": BASE_DIR / "Cell-cycle execution.txt",
    "Checkpoint-brake": BASE_DIR / "checkpoint-brake.txt",
    "CYP detoxification": BASE_DIR / "CYP-detoxification.txt",
    "Stress-responsive transcription": BASE_DIR / "stress-responsive-transcription.txt",
    "ECM/fibrosis/invasion": BASE_DIR / "ECM-fibrosis-invasion.txt"
}

# 更专业的配色方案
module_colors = {
    "Cell-cycle execution": "#E74C3C",            # 鲜艳红色
    "Checkpoint-brake": "#3498DB",                # 明亮蓝色
    "CYP detoxification": "#27AE60",              # 鲜绿色
    "Stress-responsive transcription": "#8E44AD", # 紫色
    "ECM/fibrosis/invasion": "#E67E22"            # 橙色
}

# Figure 9a 中要标注的 hub
label_hubs = {
    "Cell-cycle execution": ["CDK1", "CCNB1", "AURKA"],
    "Checkpoint-brake": ["CDKN1A"],
    "CYP detoxification": ["CYP1A2", "CYP3A4", "CYP2E1"],
    "Stress-responsive transcription": ["FOS", "JUN"],
    "ECM/fibrosis/invasion": ["THBS1", "SERPINE1"]
}

# Figure 9b 模块节点位置（进一步优化，留更多空间）
module_positions = {
    "Cell-cycle execution": (3.0, 0.8),
    "Checkpoint-brake": (1.8, 2.5),
    "CYP detoxification": (-2.0, 2.0),
    "Stress-responsive transcription": (0, -0.8),
    "ECM/fibrosis/invasion": (1.2, -2.3)
}

# =========================================================
# 2. 基础函数
# =========================================================
def read_gene_list(path):
    """读取模块基因列表，兼容一列/多列/逗号/空格"""
    genes = []
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            parts = re.split(r"[,\s;]+", line)
            parts = [x.strip() for x in parts if x.strip()]
            genes.extend(parts)
    genes = list(dict.fromkeys(genes))
    return genes

def build_graph(edge_df, weight_col="W_final"):
    G = nx.Graph()
    for _, row in edge_df.iterrows():
        g1 = str(row["gene1"]).strip()
        g2 = str(row["gene2"]).strip()
        if g1 == "" or g2 == "" or g1 == g2:
            continue
        attrs = row.to_dict()
        G.add_edge(g1, g2, **attrs)
    return G

def weighted_density(subG, weight_col="W_final"):
    n = subG.number_of_nodes()
    if n < 2:
        return 0.0
    total_weight = sum(d.get(weight_col, 0.0) for _, _, d in subG.edges(data=True))
    possible_pairs = n * (n - 1) / 2
    return total_weight / possible_pairs

def pair_density(subG):
    n = subG.number_of_nodes()
    if n < 2:
        return 0.0
    m = subG.number_of_edges()
    return m / (n * (n - 1) / 2)

def get_weighted_degree(subG, weight_col="W_final"):
    wd = {}
    for node in subG.nodes():
        wd[node] = sum(d.get(weight_col, 0.0) for _, _, d in subG.edges(node, data=True))
    return wd

def rescale(values, new_min, new_max):
    values = np.array(list(values), dtype=float)
    if len(values) == 0:
        return np.array([])
    vmin = np.min(values)
    vmax = np.max(values)
    if vmax == vmin:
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

required_cols = ["gene1", "gene2"]
for c in required_cols:
    if c not in edge_df.columns:
        raise ValueError(f"Missing required column: {c}")

if "W_final" not in edge_df.columns:
    if "weight" in edge_df.columns:
        edge_df["W_final"] = edge_df["weight"]
    else:
        raise ValueError("Cannot find W_final or weight column in edge file.")

edge_df["W_final"] = pd.to_numeric(edge_df["W_final"], errors="coerce").fillna(0.0)

for col in ["S_topo_norm", "S_semantic_final", "intent_bonus_norm",
            "node_semantic_bonus_norm", "W_shared_neighbor"]:
    if col in edge_df.columns:
        edge_df[col] = pd.to_numeric(edge_df[col], errors="coerce")

G = build_graph(edge_df, weight_col="W_final")
all_network_nodes = list(G.nodes())
print(f"Full graph: {G.number_of_nodes()} nodes, {G.number_of_edges()} edges")

# =========================================================
# 4. 计算模块内部统计
# =========================================================
module_internal_stats = []
module_subgraphs = {}

for module_name, genes in modules.items():
    genes_present = [g for g in genes if g in G.nodes()]
    subG = G.subgraph(genes_present).copy()
    module_subgraphs[module_name] = subG

    n = subG.number_of_nodes()
    m = subG.number_of_edges()
    total_w = sum(d.get("W_final", 0.0) for _, _, d in subG.edges(data=True))
    mean_w = total_w / m if m > 0 else 0.0
    median_w = np.median([d.get("W_final", 0.0) for _, _, d in subG.edges(data=True)]) if m > 0 else 0.0

    row = {
        "Module": module_name,
        "Node_Count": n,
        "Internal_Edge_Count": m,
        "PairDensity": pair_density(subG),
        "WeightedDensity": weighted_density(subG),
        "Total_Internal_Weight": total_w,
        "Mean_Edge_Weight": mean_w,
        "Median_Edge_Weight": median_w
    }

    for col in ["S_topo_norm", "S_semantic_final", "intent_bonus_norm",
                "node_semantic_bonus_norm", "W_shared_neighbor"]:
        if col in edge_df.columns:
            vals = [d.get(col, np.nan) for _, _, d in subG.edges(data=True)]
            row[f"Mean_{col}"] = np.nanmean(vals) if len(vals) > 0 else np.nan

    module_internal_stats.append(row)

module_internal_stats = pd.DataFrame(module_internal_stats)
module_internal_stats.to_csv(MODULE_STATS_CSV, index=False)

# =========================================================
# 5. 计算模块间互作统计
# =========================================================
module_names = list(modules.keys())
gene_to_module = {}
for mn, genes in modules.items():
    for g in genes:
        if g in G.nodes():
            gene_to_module[g] = mn

inter_rows = []
for i in range(len(module_names)):
    for j in range(i + 1, len(module_names)):
        m1 = module_names[i]
        m2 = module_names[j]

        genes1 = set([g for g in modules[m1] if g in G.nodes()])
        genes2 = set([g for g in modules[m2] if g in G.nodes()])

        inter_edges = []
        for u, v, d in G.edges(data=True):
            if (u in genes1 and v in genes2) or (u in genes2 and v in genes1):
                inter_edges.append((u, v, d))

        n_edges = len(inter_edges)
        total_w = sum(d.get("W_final", 0.0) for _, _, d in inter_edges)
        mean_w = total_w / n_edges if n_edges > 0 else 0.0
        max_w = max([d.get("W_final", 0.0) for _, _, d in inter_edges], default=0.0)

        row = {
            "Module_A": m1,
            "Module_B": m2,
            "Inter_Edge_Count": n_edges,
            "Total_Inter_Weight": total_w,
            "Mean_Inter_Weight": mean_w,
            "Max_Inter_Weight": max_w
        }

        for col in ["S_topo_norm", "S_semantic_final"]:
            if col in edge_df.columns:
                vals = [d.get(col, np.nan) for _, _, d in inter_edges]
                row[f"Mean_{col}"] = np.nanmean(vals) if len(vals) > 0 else np.nan

        inter_rows.append(row)

inter_df = pd.DataFrame(inter_rows).sort_values(
    ["Total_Inter_Weight", "Inter_Edge_Count"], ascending=False
)
inter_df.to_csv(INTER_STATS_CSV, index=False)

# =========================================================
# 6. Figure 9a: PPI subnetwork（修复标签重叠）
# =========================================================
print("\nPlotting Figure 9a (fixed label overlap)...")

all_module_genes = sorted(set(g for genes in modules.values() for g in genes if g in G.nodes()))
big_subG = G.subgraph(all_module_genes).copy()

node_module = {}
for n in big_subG.nodes():
    assigned = None
    for mn, genes in modules.items():
        if n in genes:
            assigned = mn
            break
    node_module[n] = assigned

nx.set_node_attributes(big_subG, node_module, "module")

wd = get_weighted_degree(big_subG, weight_col="W_final")
node_sizes_dict = {k: v for k, v in wd.items()}
scaled_node_sizes = dict(zip(
    node_sizes_dict.keys(),
    rescale(node_sizes_dict.values(), 120, 1400)  # 进一步增大
))

# 布局
init_pos = {}
rng = np.random.RandomState(42)

module_centers = {
    "Cell-cycle execution": np.array([3.5, 0.0]),
    "Checkpoint-brake": np.array([1.8, 2.8]),
    "CYP detoxification": np.array([-2.5, 1.8]),
    "Stress-responsive transcription": np.array([-1.2, -1.8]),
    "ECM/fibrosis/invasion": np.array([2.5, -2.5])
}

for mn, genes in modules.items():
    center = module_centers[mn]
    for g in genes:
        if g in big_subG.nodes():
            jitter = rng.normal(scale=0.3, size=2)
            init_pos[g] = center + jitter

pos = nx.spring_layout(
    big_subG,
    seed=42,
    pos=init_pos,
    fixed=None,
    k=0.9,
    weight="W_final",
    iterations=600,
    scale=5.0
)

# 画图
fig, ax = plt.subplots(figsize=(18, 15))

# 边
edge_weights = [d.get("W_final", 0.0) for _, _, d in big_subG.edges(data=True)]
edge_widths = rescale(edge_weights, 0.6, 6.0) if len(edge_weights) > 0 else []
edge_alphas = rescale(edge_weights, 0.25, 0.75) if len(edge_weights) > 0 else []

for (u, v, d), width, alpha in zip(big_subG.edges(data=True), edge_widths, edge_alphas):
    nx.draw_networkx_edges(
        big_subG, pos, ax=ax,
        edgelist=[(u, v)],
        width=width,
        edge_color="#95A5A6",
        alpha=alpha
    )

# 节点
for mn in module_names:
    nodes = [n for n in big_subG.nodes() if node_module[n] == mn]
    sizes = [scaled_node_sizes[n] for n in nodes]
    
    nx.draw_networkx_nodes(
        big_subG, pos, nodelist=nodes, ax=ax,
        node_size=sizes,
        node_color=module_colors[mn],
        edgecolors="white",
        linewidths=3.0,
        alpha=0.95
    )

# Hub标注：使用adjustText自动避让
hub_labels = {}
for mn, hubs in label_hubs.items():
    for h in hubs:
        if h in big_subG.nodes():
            hub_labels[h] = h

# 创建文本对象列表
texts = []
for node, label in hub_labels.items():
    x, y = pos[node]
    t = ax.text(
        x, y, label,
        fontsize=13,
        fontweight="bold",
        ha="center",
        va="center",
        bbox=dict(
            boxstyle="round,pad=0.5",
            facecolor="white",
            edgecolor=module_colors[node_module[node]],
            linewidth=2.5,
            alpha=0.98
        ),
        zorder=10
    )
    texts.append(t)

# 自动调整文本位置避免重叠
try:
    from adjustText import adjust_text
    adjust_text(
        texts,
        arrowprops=dict(arrowstyle='-', color='gray', lw=0.5, alpha=0.6),
        expand_points=(1.2, 1.2),
        expand_text=(1.05, 1.05),
        force_points=0.3,
        force_text=0.5,
        ax=ax
    )
except ImportError:
    print("Warning: adjustText not installed. Labels may overlap.")
    print("Install with: pip install adjustText --break-system-packages")

# 图例
legend_elements = [
    Patch(
        facecolor=module_colors[m],
        edgecolor='white',
        linewidth=2.5,
        label=m
    ) for m in module_names
]

legend = ax.legend(
    handles=legend_elements,
    loc="lower left",
    frameon=True,
    fontsize=14,
    title="Functional Modules",
    title_fontsize=16,
    framealpha=0.95,
    edgecolor="black",
    fancybox=True,
    shadow=True
)

ax.set_title(
    "PPI-level architecture of K-MAD transition modules",
    fontsize=26,
    fontweight="bold",
    pad=25
)
ax.axis("off")
plt.tight_layout()
plt.savefig(FIG9A_PNG, dpi=300, bbox_inches="tight")
plt.savefig(FIG9A_PDF, bbox_inches="tight")
plt.close()

print(f"Saved Figure 9a: {FIG9A_PNG}")

# =========================================================
# 7. Figure 9b: module-level interaction network（优化标签显示）
# =========================================================
print("Plotting Figure 9b (optimized nodes and labels)...")

inter_df_plot = inter_df[
    (inter_df["Inter_Edge_Count"] > 0) &
    (inter_df["Total_Inter_Weight"] > 0)
].copy()

inter_df_plot = inter_df_plot.sort_values(
    ["Total_Inter_Weight", "Inter_Edge_Count"],
    ascending=False
)

MG = nx.Graph()

for mn in module_names:
    n_count = len([g for g in modules[mn] if g in G.nodes()])
    MG.add_node(mn, size=n_count)

for _, row in inter_df_plot.iterrows():
    MG.add_edge(
        row["Module_A"],
        row["Module_B"],
        n_edges=int(row["Inter_Edge_Count"]),
        total_w=float(row["Total_Inter_Weight"]),
        mean_w=float(row["Mean_Inter_Weight"])
    )

inter_df_plot.to_csv(
    OUT_DIR / "module_interaction_stats_nonzero.csv",
    index=False
)

# -------------------------------
# 手动重新定义模块位置：往中间收
# -------------------------------
module_positions_9b = {
    "CYP detoxification": (-2.0, 0.9),
    "Stress-responsive transcription": (-0.7, -0.2),
    "Checkpoint-brake": (1.0, 1.0),
    "Cell-cycle execution": (2.3, 0.0),
    "ECM/fibrosis/invasion": (0.9, -1.8)
}

# 更大的画布
fig, ax = plt.subplots(figsize=(16, 13))

# -------------------------------
# 节点大小：保留大节点，但不要只靠它解决问题
# -------------------------------
module_node_sizes = []
for n in MG.nodes():
    n_size = MG.nodes[n]["size"]
    module_node_sizes.append(9000 + n_size * 180)

module_node_colors = [module_colors[n] for n in MG.nodes()]

nx.draw_networkx_nodes(
    MG,
    module_positions_9b,
    ax=ax,
    node_size=module_node_sizes,
    node_color=module_node_colors,
    edgecolors="white",
    linewidths=4.5,
    alpha=0.95
)

# -------------------------------
# 标签：换行 + 稍微减小字体
# -------------------------------
display_labels = {
    "Cell-cycle execution": "Cell-cycle\nexecution",
    "Checkpoint-brake": "Checkpoint\nbrake",
    "CYP detoxification": "CYP\ndetoxification",
    "Stress-responsive transcription": "Stress\nresponsive\ntranscription",
    "ECM/fibrosis/invasion": "ECM/fibrosis/\ninvasion"
}

for node, label in display_labels.items():
    x, y = module_positions_9b[node]
    ax.text(
        x, y, label,
        fontsize=14,
        fontweight="bold",
        ha="center",
        va="center",
        color="white",
        linespacing=1.1
    )

# -------------------------------
# 边宽：根据 total_w 缩放
# -------------------------------
mg_edge_weights = [MG[u][v]["total_w"] for u, v in MG.edges()]

if len(mg_edge_weights) > 0:
    mg_edge_widths = rescale(mg_edge_weights, 3.0, 14.0)
else:
    mg_edge_widths = []

for (u, v), w in zip(MG.edges(), mg_edge_widths):
    nx.draw_networkx_edges(
        MG,
        module_positions_9b,
        edgelist=[(u, v)],
        width=w,
        edge_color="#2C3E50",
        alpha=0.75,
        ax=ax
    )

# -------------------------------
# 边标签
# -------------------------------
edge_labels = {}
for u, v, d in MG.edges(data=True):
    edge_labels[(u, v)] = f"n={d['n_edges']}\nΣw={d['total_w']:.2f}"

nx.draw_networkx_edge_labels(
    MG,
    module_positions_9b,
    edge_labels=edge_labels,
    font_size=13,
    font_color="black",
    font_weight="bold",
    rotate=False,
    ax=ax,
    bbox=dict(
        boxstyle="round,pad=0.45",
        facecolor="white",
        edgecolor="#2C3E50",
        linewidth=2.2,
        alpha=0.95
    )
)

# -------------------------------
# 标题
# -------------------------------
ax.set_title(
    "Module-level interaction network",
    fontsize=26,
    fontweight="bold",
    pad=35
)

# -------------------------------
# 坐标范围：给标签留边距
# -------------------------------
ax.set_xlim(-3.2, 3.4)
ax.set_ylim(-2.7, 2.3)

ax.axis("off")

# 不建议这里再用 tight_layout()
plt.subplots_adjust(left=0.06, right=0.94, top=0.90, bottom=0.08)

plt.savefig(FIG9B_PNG, dpi=300, bbox_inches="tight", pad_inches=0.3)
plt.savefig(FIG9B_PDF, bbox_inches="tight", pad_inches=0.3)
plt.close()

print(f"Saved Figure 9b: {FIG9B_PNG}")


# =========================================================
# 8. Figure 9c: permutation significance（简化标注）
# =========================================================
print("Running permutation for Figure 9c ...")

N_PERM = 1000
np.random.seed(42)

perm_long_rows = []
perm_summary_rows = []

all_nodes = np.array(all_network_nodes)

for mn in module_names:
    genes_present = [g for g in modules[mn] if g in G.nodes()]
    subG = G.subgraph(genes_present).copy()
    n = subG.number_of_nodes()

    obs_wd = weighted_density(subG)
    obs_pd = pair_density(subG)
    obs_mean_edge = np.mean([d.get("W_final", 0.0) for _, _, d in subG.edges(data=True)]) if subG.number_of_edges() > 0 else 0.0

    rand_wd_list = []
    rand_pd_list = []
    rand_mean_edge_list = []
    rand_edge_counts = []

    for i in range(N_PERM):
        rand_nodes = np.random.choice(all_nodes, size=n, replace=False)
        randG = G.subgraph(rand_nodes).copy()

        rand_wd = weighted_density(randG)
        rand_pd = pair_density(randG)
        rand_me = np.mean([d.get("W_final", 0.0) for _, _, d in randG.edges(data=True)]) if randG.number_of_edges() > 0 else 0.0
        rand_ec = randG.number_of_edges()

        rand_wd_list.append(rand_wd)
        rand_pd_list.append(rand_pd)
        rand_mean_edge_list.append(rand_me)
        rand_edge_counts.append(rand_ec)

        perm_long_rows.append({
            "Module": mn,
            "Permutation": i + 1,
            "Random_WeightedDensity": rand_wd
        })

    rand_wd_arr = np.array(rand_wd_list)
    rand_pd_arr = np.array(rand_pd_list)
    rand_me_arr = np.array(rand_mean_edge_list)
    rand_ec_arr = np.array(rand_edge_counts)

    p_wd = (np.sum(rand_wd_arr >= obs_wd) + 1) / (N_PERM + 1)
    p_pd = (np.sum(rand_pd_arr >= obs_pd) + 1) / (N_PERM + 1)
    p_me = (np.sum(rand_me_arr >= obs_mean_edge) + 1) / (N_PERM + 1)

    fold_wd = obs_wd / np.mean(rand_wd_arr) if np.mean(rand_wd_arr) > 0 else np.nan

    perm_summary_rows.append({
        "Module": mn,
        "Node_Count": n,
        "Observed_Internal_Edges": subG.number_of_edges(),
        "Observed_PairDensity": obs_pd,
        "Observed_WeightedDensity": obs_wd,
        "Observed_Mean_Edge_Weight": obs_mean_edge,
        "Random_Mean_Internal_Edges": np.mean(rand_ec_arr),
        "Random_Mean_PairDensity": np.mean(rand_pd_arr),
        "Random_Mean_WeightedDensity": np.mean(rand_wd_arr),
        "Random_Mean_Edge_Weight": np.mean(rand_me_arr),
        "Fold_WeightedDensity_vs_Random": fold_wd,
        "Empirical_P_WeightedDensity": p_wd,
        "Empirical_P_PairDensity": p_pd,
        "Empirical_P_MeanEdgeWeight": p_me,
        "N_Permutation": N_PERM
    })

perm_long_df = pd.DataFrame(perm_long_rows)
perm_summary_df = pd.DataFrame(perm_summary_rows)

perm_long_df.to_csv(PERM_LONG_CSV, index=False)
perm_summary_df.to_csv(PERM_SUMMARY_CSV, index=False)

print("Plotting Figure 9c (simplified annotation)...")

plot_order = [
    "Cell-cycle execution",
    "Checkpoint-brake",
    "CYP detoxification",
    "Stress-responsive transcription",
    "ECM/fibrosis/invasion"
]

box_data = [
    perm_long_df.loc[perm_long_df["Module"] == m, "Random_WeightedDensity"].values
    for m in plot_order
]

fig, ax = plt.subplots(figsize=(16, 10))

positions = np.arange(1, len(plot_order) + 1)

bp = ax.boxplot(
    box_data,
    positions=positions,
    patch_artist=True,
    widths=0.7,
    showfliers=False,
    boxprops=dict(facecolor="#ECF0F1", edgecolor="#34495E", linewidth=1.8),
    whiskerprops=dict(color="#34495E", linewidth=1.8),
    capprops=dict(color="#34495E", linewidth=1.8),
    medianprops=dict(color="#E74C3C", linewidth=3.0)
)

# observed 红点
obs_vals = []
for m in plot_order:
    obs = perm_summary_df.loc[perm_summary_df["Module"] == m, "Observed_WeightedDensity"].values[0]
    obs_vals.append(obs)

ax.scatter(
    positions, obs_vals,
    color="#E74C3C",
    s=250,
    zorder=3,
    label="Observed",
    edgecolors="white",
    linewidths=2.5
)

# 标注：去掉星号，只保留Fold和P值
for i, m in enumerate(plot_order, start=1):
    row = perm_summary_df[perm_summary_df["Module"] == m].iloc[0]
    obs = row["Observed_WeightedDensity"]
    fold = row["Fold_WeightedDensity_vs_Random"]
    p = row["Empirical_P_WeightedDensity"]

    # 默认放在 observed 点上方一点
    y_text = obs + 0.018

    # 第一列 observed 太高，单独下调一点，避免和标题重合
    if m == "Cell-cycle execution":
        y_text = obs + 0.006

    ax.text(
        i, y_text,
        f"Fold={fold:.2f}\nP={p:.4f}",
        ha="center", va="bottom",
        fontsize=12,
        fontweight="bold",
        bbox=dict(
            boxstyle="round,pad=0.45",
            facecolor="white",
            edgecolor="#34495E",
            linewidth=2,
            alpha=0.95
        )
    )

# X轴标签
ax.set_xticks(positions)
ax.set_xticklabels([
    "Cell-cycle\nexecution",
    "Checkpoint\nbrake",
    "CYP\ndetoxification",
    "Stress-responsive\ntranscription",
    "ECM/fibrosis\ninvasion"
], fontsize=14, fontweight="bold")

ax.set_ylabel("Weighted density", fontsize=18, fontweight="bold")

ax.set_title(
    "Permutation significance of K-MAD transition modules",
    fontsize=26,
    fontweight="bold",
    pad=35
)

# 关键：显式增加顶部空间
ax.set_ylim(0, 0.47)

ax.grid(axis="y", linestyle="--", alpha=0.35, linewidth=1.0)
ax.set_axisbelow(True)

legend = ax.legend(
    frameon=True,
    loc="upper right",
    fontsize=14,
    framealpha=0.95,
    edgecolor="black",
    fancybox=True
)

ax.spines['top'].set_visible(False)
ax.spines['right'].set_visible(False)
ax.spines['left'].set_linewidth(2.0)
ax.spines['bottom'].set_linewidth(2.0)

# 不要用 tight_layout 压缩顶部；改成手动留白
plt.subplots_adjust(left=0.08, right=0.97, bottom=0.14, top=0.86)

plt.savefig(FIG9C_PNG, dpi=300, bbox_inches="tight", pad_inches=0.25)
plt.savefig(FIG9C_PDF, bbox_inches="tight", pad_inches=0.25)
plt.close()

print(f"Saved Figure 9c: {FIG9C_PNG}")

print("\n" + "="*60)
print("All figures completed!")
print("="*60)
print(f"Figure 9a: {FIG9A_PNG}")
print(f"Figure 9b: {FIG9B_PNG}")
print(f"Figure 9c: {FIG9C_PNG}")
print(f"Module stats: {MODULE_STATS_CSV}")
print(f"Inter-module stats: {INTER_STATS_CSV}")
print(f"Permutation summary: {PERM_SUMMARY_CSV}")
print(f"Permutation long: {PERM_LONG_CSV}")