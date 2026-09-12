#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
PPI-level module structure analysis for K-MAD transition modules

Input:
1. Five K-MAD module gene lists
2. DEWR reconstructed edge file with W_final and semantic/topological components

Output:
1. module_gene_coverage.csv
2. module_network_stats.csv
3. module_top_hubs.csv
4. module_top_internal_edges.csv
5. inter_module_connectivity.csv
6. top_bridge_edges.csv
7. transition_module_nodes.csv
8. transition_module_edges.csv
9. permutation_results.csv
10. Figure8a transition module PPI subnetwork
11. Figure8b module-level interaction network
12. Figure8c permutation / weighted-density summary
"""
# --- K-MAD release: project-root resolution (added during packaging) -----------
import os as _os
PROJECT_ROOT = _os.environ.get(
    'KMAD_PROJECT_ROOT',
    _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')))
# -------------------------------------------------------------------------------

from pathlib import Path
import re
import math
import random
import warnings
from itertools import combinations

import numpy as np
import pandas as pd
import networkx as nx
import matplotlib.pyplot as plt

warnings.filterwarnings("ignore")


# ============================================================
# 0. Path settings
# ============================================================

BASE_DIR = Path(PROJECT_ROOT + "/runs/PPI_verify/module")

EDGE_FILE = BASE_DIR / "dewr_main_reconstructed_edges.csv"

MODULE_FILES = {
    "Cell-cycle execution": BASE_DIR / "Cell-cycle execution.txt",
    "Checkpoint-brake": BASE_DIR / "checkpoint-brake.txt",
    "CYP detoxification": BASE_DIR / "CYP-detoxification.txt",
    "Stress-responsive transcription": BASE_DIR / "stress-responsive-transcription.txt",
    "ECM/fibrosis/invasion": BASE_DIR / "ECM-fibrosis-invasion.txt",
}

OUT_DIR = BASE_DIR / "ppi_module_structure_results"
OUT_DIR.mkdir(parents=True, exist_ok=True)

FIG_DIR = OUT_DIR / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

# permutation
RUN_PERMUTATION = True
N_PERMUTATION = 1000
RANDOM_SEED = 42

# plotting
TOP_HUBS_TO_LABEL_PER_MODULE = 3
TOP_BRIDGE_EDGES_TO_LABEL = 8


# ============================================================
# 1. Utility functions
# ============================================================

def normalize_gene(g):
    if pd.isna(g):
        return ""
    return str(g).replace("\ufeff", "").strip().upper()


def safe_name(x):
    x = str(x)
    x = x.replace("/", "_")
    x = x.replace(" ", "_")
    x = x.replace("-", "_")
    x = x.replace("(", "")
    x = x.replace(")", "")
    return x


def read_gene_list(path):
    if not path.exists():
        raise FileNotFoundError(f"Gene list not found: {path}")

    text = path.read_text(encoding="utf-8", errors="ignore")
    text = re.sub(r"[,;\t\r ]+", "\n", text)

    genes = []
    for line in text.split("\n"):
        g = normalize_gene(line)
        if g:
            genes.append(g)

    # deduplicate while preserving order
    seen = set()
    out = []
    for g in genes:
        if g not in seen:
            seen.add(g)
            out.append(g)

    return out


def pick_weight_col(df):
    candidates = ["W_final", "weight_clipped", "weight", "score_norm"]
    for c in candidates:
        if c in df.columns:
            return c
    raise ValueError(f"No usable weight column found. columns={df.columns.tolist()}")


def read_edge_file(path):
    if not path.exists():
        raise FileNotFoundError(f"Edge file not found: {path}")

    df = pd.read_csv(path)
    df.columns = [str(c).replace("\ufeff", "").strip() for c in df.columns]

    required = {"gene1", "gene2"}
    if not required.issubset(set(df.columns)):
        raise ValueError(f"Edge file must contain gene1/gene2 columns. columns={df.columns.tolist()}")

    weight_col = pick_weight_col(df)

    df["gene1"] = df["gene1"].map(normalize_gene)
    df["gene2"] = df["gene2"].map(normalize_gene)
    df[weight_col] = pd.to_numeric(df[weight_col], errors="coerce")

    df = df.dropna(subset=["gene1", "gene2", weight_col]).copy()
    df = df[(df["gene1"] != "") & (df["gene2"] != "")].copy()
    df = df[df["gene1"] != df["gene2"]].copy()

    # Standardize weight column
    df["edge_weight"] = df[weight_col].astype(float)

    # Convert undirected edge to sorted pair; keep the row with max edge_weight
    df["u"] = df[["gene1", "gene2"]].min(axis=1)
    df["v"] = df[["gene1", "gene2"]].max(axis=1)

    df = df.sort_values(["u", "v", "edge_weight"], ascending=[True, True, False])
    df = df.drop_duplicates(subset=["u", "v"], keep="first").copy()

    df["gene1"] = df["u"]
    df["gene2"] = df["v"]
    df = df.drop(columns=["u", "v"])

    return df.reset_index(drop=True), weight_col


def compute_pair_density(n_nodes, n_edges):
    if n_nodes <= 1:
        return 0.0
    return 2.0 * n_edges / (n_nodes * (n_nodes - 1))


def compute_weighted_density(n_nodes, total_weight):
    if n_nodes <= 1:
        return 0.0
    return 2.0 * total_weight / (n_nodes * (n_nodes - 1))


def build_graph(edge_df):
    G = nx.Graph()
    for _, row in edge_df.iterrows():
        g1 = row["gene1"]
        g2 = row["gene2"]
        attrs = row.to_dict()
        attrs["weight"] = float(row["edge_weight"])
        G.add_edge(g1, g2, **attrs)
    return G


def get_internal_edges(edge_df, genes):
    genes = set(genes)
    return edge_df[
        edge_df["gene1"].isin(genes) &
        edge_df["gene2"].isin(genes)
    ].copy()


def edge_label(row):
    return f"{row['gene1']}-{row['gene2']}"


def mean_existing(df, col):
    if col in df.columns and len(df) > 0:
        return float(pd.to_numeric(df[col], errors="coerce").mean())
    return np.nan


# ============================================================
# 2. Load modules and graph
# ============================================================

def load_inputs():
    print("=" * 80)
    print("Loading K-MAD transition modules and DEWR reconstructed network")
    print("=" * 80)

    modules = {}
    for module_name, module_file in MODULE_FILES.items():
        genes = read_gene_list(module_file)
        modules[module_name] = genes
        print(f"[Module] {module_name}: {len(genes)} genes")
        print("  " + ", ".join(genes[:20]) + (" ..." if len(genes) > 20 else ""))

    edge_df, weight_col = read_edge_file(EDGE_FILE)
    G = build_graph(edge_df)

    print("-" * 80)
    print(f"[Edge file] {EDGE_FILE}")
    print(f"[Weight column detected] {weight_col}")
    print(f"[Graph] nodes={G.number_of_nodes()}, edges={G.number_of_edges()}")
    print(f"[W_final/edge_weight] mean={edge_df['edge_weight'].mean():.4f}, "
          f"median={edge_df['edge_weight'].median():.4f}, "
          f"max={edge_df['edge_weight'].max():.4f}")

    return modules, edge_df, G, weight_col


# ============================================================
# 3. Gene coverage
# ============================================================

def analyze_gene_coverage(modules, G):
    rows = []
    graph_nodes = set(G.nodes())

    for module_name, genes in modules.items():
        genes = list(dict.fromkeys([normalize_gene(g) for g in genes if normalize_gene(g)]))
        present = [g for g in genes if g in graph_nodes]
        missing = [g for g in genes if g not in graph_nodes]

        rows.append({
            "Module": module_name,
            "Input_Genes": len(genes),
            "Genes_in_DEWR_Network": len(present),
            "Missing_Genes": len(missing),
            "Coverage": len(present) / len(genes) if len(genes) > 0 else 0,
            "Present_Gene_List": ";".join(present),
            "Missing_Gene_List": ";".join(missing),
        })

    out = pd.DataFrame(rows)
    out.to_csv(OUT_DIR / "module_gene_coverage.csv", index=False, encoding="utf-8-sig")

    print("\n[Saved] module_gene_coverage.csv")
    print(out[["Module", "Input_Genes", "Genes_in_DEWR_Network", "Missing_Genes", "Coverage"]])

    return out


# ============================================================
# 4. Module internal network statistics
# ============================================================

def analyze_module_network_stats(modules, edge_df, G):
    rows = []
    all_hub_rows = []
    all_edge_rows = []

    for module_name, genes in modules.items():
        genes_present = [g for g in genes if g in G.nodes()]
        internal_edges = get_internal_edges(edge_df, genes_present)

        n_nodes = len(genes_present)
        n_edges = len(internal_edges)
        total_weight = float(internal_edges["edge_weight"].sum()) if n_edges > 0 else 0.0

        pair_density = compute_pair_density(n_nodes, n_edges)
        weighted_density = compute_weighted_density(n_nodes, total_weight)
        mean_w = float(internal_edges["edge_weight"].mean()) if n_edges > 0 else 0.0
        median_w = float(internal_edges["edge_weight"].median()) if n_edges > 0 else 0.0

        stats_row = {
            "Module": module_name,
            "Node_Count": n_nodes,
            "Internal_Edge_Count": n_edges,
            "PairDensity": pair_density,
            "WeightedDensity": weighted_density,
            "Total_Internal_Weight": total_weight,
            "Mean_Edge_Weight": mean_w,
            "Median_Edge_Weight": median_w,
            "Mean_S_topo_norm": mean_existing(internal_edges, "S_topo_norm"),
            "Mean_S_semantic_final": mean_existing(internal_edges, "S_semantic_final"),
            "Mean_intent_bonus_norm": mean_existing(internal_edges, "intent_bonus_norm"),
            "Mean_node_semantic_bonus_norm": mean_existing(internal_edges, "node_semantic_bonus_norm"),
            "Mean_shared_neighbor": mean_existing(internal_edges, "W_shared_neighbor"),
        }
        rows.append(stats_row)

        # subgraph hub stats
        subG = G.subgraph(genes_present).copy()

        if subG.number_of_nodes() > 0:
            weighted_degree = dict(subG.degree(weight="edge_weight"))
            degree = dict(subG.degree())

            if subG.number_of_edges() > 0 and subG.number_of_nodes() > 2:
                betweenness = nx.betweenness_centrality(subG, weight="edge_weight", normalized=True)
            else:
                betweenness = {g: 0.0 for g in subG.nodes()}

            hub_df = pd.DataFrame({
                "Module": module_name,
                "Gene": list(subG.nodes()),
                "Degree": [degree[g] for g in subG.nodes()],
                "Weighted_Degree": [weighted_degree[g] for g in subG.nodes()],
                "Betweenness": [betweenness[g] for g in subG.nodes()],
            })

            hub_df = hub_df.sort_values(
                ["Weighted_Degree", "Degree", "Betweenness"],
                ascending=[False, False, False]
            )
            hub_df["Hub_Rank"] = np.arange(1, len(hub_df) + 1)
            all_hub_rows.append(hub_df)

        # top internal edges
        if n_edges > 0:
            tmp_edges = internal_edges.copy()
            tmp_edges["Module"] = module_name
            tmp_edges["Edge"] = tmp_edges.apply(edge_label, axis=1)
            tmp_edges = tmp_edges.sort_values("edge_weight", ascending=False)
            tmp_edges["Edge_Rank"] = np.arange(1, len(tmp_edges) + 1)

            keep_cols = [
                "Module", "Edge_Rank", "Edge", "gene1", "gene2",
                "edge_weight", "S_topo_norm", "S_semantic_final",
                "intent_bonus_norm", "node_semantic_bonus_norm",
                "W_shared_neighbor", "n_shared_sentences"
            ]
            keep_cols = [c for c in keep_cols if c in tmp_edges.columns]
            all_edge_rows.append(tmp_edges[keep_cols])

    stats_df = pd.DataFrame(rows)
    stats_df.to_csv(OUT_DIR / "module_network_stats.csv", index=False, encoding="utf-8-sig")

    if len(all_hub_rows) > 0:
        hubs_df = pd.concat(all_hub_rows, axis=0, ignore_index=True)
    else:
        hubs_df = pd.DataFrame()

    hubs_df.to_csv(OUT_DIR / "module_top_hubs_all.csv", index=False, encoding="utf-8-sig")

    top_hubs_df = hubs_df[hubs_df["Hub_Rank"] <= 10].copy()
    top_hubs_df.to_csv(OUT_DIR / "module_top_hubs_top10.csv", index=False, encoding="utf-8-sig")

    if len(all_edge_rows) > 0:
        edges_df = pd.concat(all_edge_rows, axis=0, ignore_index=True)
    else:
        edges_df = pd.DataFrame()

    edges_df.to_csv(OUT_DIR / "module_top_internal_edges_all.csv", index=False, encoding="utf-8-sig")

    top_edges_df = edges_df[edges_df["Edge_Rank"] <= 10].copy()
    top_edges_df.to_csv(OUT_DIR / "module_top_internal_edges_top10.csv", index=False, encoding="utf-8-sig")

    print("\n[Saved] module_network_stats.csv")
    print(stats_df[[
        "Module", "Node_Count", "Internal_Edge_Count",
        "PairDensity", "WeightedDensity", "Mean_Edge_Weight",
        "Mean_S_topo_norm", "Mean_S_semantic_final"
    ]])

    print("\n[Saved] module_top_hubs_top10.csv")
    print(top_hubs_df.head(20))

    print("\n[Saved] module_top_internal_edges_top10.csv")
    print(top_edges_df.head(20))

    return stats_df, hubs_df, edges_df


# ============================================================
# 5. Inter-module connectivity and bridge edges
# ============================================================

def analyze_inter_module_edges(modules, edge_df, G):
    gene_to_modules = {}
    for module_name, genes in modules.items():
        for g in genes:
            g = normalize_gene(g)
            if g in G.nodes():
                gene_to_modules.setdefault(g, []).append(module_name)

    inter_rows = []

    for _, row in edge_df.iterrows():
        g1 = row["gene1"]
        g2 = row["gene2"]

        mods1 = gene_to_modules.get(g1, [])
        mods2 = gene_to_modules.get(g2, [])

        if len(mods1) == 0 or len(mods2) == 0:
            continue

        for m1 in mods1:
            for m2 in mods2:
                if m1 == m2:
                    continue

                a, b = sorted([m1, m2])

                inter_rows.append({
                    "Module_A": a,
                    "Module_B": b,
                    "gene1": g1,
                    "gene2": g2,
                    "Edge": f"{g1}-{g2}",
                    "edge_weight": float(row["edge_weight"]),
                    "S_topo_norm": row["S_topo_norm"] if "S_topo_norm" in row else np.nan,
                    "S_semantic_final": row["S_semantic_final"] if "S_semantic_final" in row else np.nan,
                    "intent_bonus_norm": row["intent_bonus_norm"] if "intent_bonus_norm" in row else np.nan,
                    "node_semantic_bonus_norm": row["node_semantic_bonus_norm"] if "node_semantic_bonus_norm" in row else np.nan,
                    "W_shared_neighbor": row["W_shared_neighbor"] if "W_shared_neighbor" in row else np.nan,
                    "n_shared_sentences": row["n_shared_sentences"] if "n_shared_sentences" in row else np.nan,
                })

    if len(inter_rows) == 0:
        inter_edge_df = pd.DataFrame()
        summary_df = pd.DataFrame()
        top_bridge_df = pd.DataFrame()
    else:
        inter_edge_df = pd.DataFrame(inter_rows)
        inter_edge_df = inter_edge_df.drop_duplicates(
            subset=["Module_A", "Module_B", "gene1", "gene2"]
        )

        summary_df = (
            inter_edge_df
            .groupby(["Module_A", "Module_B"], as_index=False)
            .agg(
                Inter_Edge_Count=("Edge", "count"),
                Total_Inter_Weight=("edge_weight", "sum"),
                Mean_Inter_Weight=("edge_weight", "mean"),
                Max_Inter_Weight=("edge_weight", "max"),
                Mean_S_topo_norm=("S_topo_norm", "mean"),
                Mean_S_semantic_final=("S_semantic_final", "mean"),
            )
            .sort_values(["Total_Inter_Weight", "Inter_Edge_Count"], ascending=[False, False])
        )

        top_bridge_df = inter_edge_df.sort_values("edge_weight", ascending=False).copy()
        top_bridge_df["Bridge_Rank"] = np.arange(1, len(top_bridge_df) + 1)

    inter_edge_df.to_csv(OUT_DIR / "all_inter_module_edges.csv", index=False, encoding="utf-8-sig")
    summary_df.to_csv(OUT_DIR / "inter_module_connectivity.csv", index=False, encoding="utf-8-sig")
    top_bridge_df.to_csv(OUT_DIR / "top_bridge_edges_all.csv", index=False, encoding="utf-8-sig")
    top_bridge_df.head(30).to_csv(OUT_DIR / "top_bridge_edges_top30.csv", index=False, encoding="utf-8-sig")

    print("\n[Saved] inter_module_connectivity.csv")
    print(summary_df)

    print("\n[Saved] top_bridge_edges_top30.csv")
    print(top_bridge_df.head(20))

    return inter_edge_df, summary_df, top_bridge_df


# ============================================================
# 6. Transition-module subnetwork export
# ============================================================

def export_transition_subnetwork(modules, edge_df, G, hubs_df):
    module_order = list(modules.keys())

    gene_to_module = {}
    gene_to_all_modules = {}

    for module_name in module_order:
        for g in modules[module_name]:
            g = normalize_gene(g)
            if g not in G.nodes():
                continue

            gene_to_all_modules.setdefault(g, []).append(module_name)

            # first module as primary label; overlap will be marked separately
            if g not in gene_to_module:
                gene_to_module[g] = module_name

    transition_genes = set(gene_to_module.keys())

    sub_edges = edge_df[
        edge_df["gene1"].isin(transition_genes) &
        edge_df["gene2"].isin(transition_genes)
    ].copy()

    def classify_edge(row):
        m1 = gene_to_module.get(row["gene1"], "Unknown")
        m2 = gene_to_module.get(row["gene2"], "Unknown")
        if m1 == m2:
            return "intra-module"
        return "inter-module"

    sub_edges["module1"] = sub_edges["gene1"].map(lambda x: gene_to_module.get(x, "Unknown"))
    sub_edges["module2"] = sub_edges["gene2"].map(lambda x: gene_to_module.get(x, "Unknown"))
    sub_edges["edge_type"] = sub_edges.apply(classify_edge, axis=1)
    sub_edges["Edge"] = sub_edges.apply(edge_label, axis=1)

    # Node table
    node_rows = []

    transition_G = build_graph(sub_edges)

    weighted_degree = dict(transition_G.degree(weight="edge_weight"))
    degree = dict(transition_G.degree())

    hub_rank_map = {}
    if hubs_df is not None and len(hubs_df) > 0:
        for _, row in hubs_df.iterrows():
            hub_rank_map[(row["Module"], row["Gene"])] = row["Hub_Rank"]

    for g in sorted(transition_genes):
        primary_module = gene_to_module.get(g, "Unknown")
        all_mods = gene_to_all_modules.get(g, [])

        node_rows.append({
            "Gene": g,
            "Primary_Module": primary_module,
            "All_Modules": ";".join(all_mods),
            "Is_Overlapping_Gene": len(all_mods) > 1,
            "Transition_Degree": degree.get(g, 0),
            "Transition_Weighted_Degree": weighted_degree.get(g, 0.0),
            "Within_Module_Hub_Rank": hub_rank_map.get((primary_module, g), np.nan),
        })

    node_df = pd.DataFrame(node_rows)

    node_df.to_csv(OUT_DIR / "transition_module_nodes.csv", index=False, encoding="utf-8-sig")
    sub_edges.to_csv(OUT_DIR / "transition_module_edges.csv", index=False, encoding="utf-8-sig")

    print("\n[Saved] transition_module_nodes.csv")
    print("\n[Saved] transition_module_edges.csv")
    print(f"[Transition subnetwork] nodes={len(node_df)}, edges={len(sub_edges)}")

    return node_df, sub_edges, transition_G


# ============================================================
# 7. Size-matched permutation
# ============================================================

def weighted_density_for_gene_set(edge_df, genes):
    genes = set(genes)
    internal = edge_df[
        edge_df["gene1"].isin(genes) &
        edge_df["gene2"].isin(genes)
    ]
    n = len(genes)
    e = len(internal)
    total_w = float(internal["edge_weight"].sum()) if e > 0 else 0.0
    return {
        "n_nodes": n,
        "n_edges": e,
        "pair_density": compute_pair_density(n, e),
        "weighted_density": compute_weighted_density(n, total_w),
        "mean_edge_weight": float(internal["edge_weight"].mean()) if e > 0 else 0.0,
    }


def run_size_matched_permutation(modules, edge_df, G):
    random.seed(RANDOM_SEED)
    np.random.seed(RANDOM_SEED)

    background = sorted(G.nodes())
    rows = []

    for module_name, genes in modules.items():
        genes_present = [g for g in genes if g in G.nodes()]
        n = len(genes_present)

        if n < 2:
            continue

        obs = weighted_density_for_gene_set(edge_df, genes_present)

        random_weighted_density = []
        random_pair_density = []
        random_mean_weight = []
        random_edges = []

        for i in range(N_PERMUTATION):
            sampled = random.sample(background, n)
            stat = weighted_density_for_gene_set(edge_df, sampled)
            random_weighted_density.append(stat["weighted_density"])
            random_pair_density.append(stat["pair_density"])
            random_mean_weight.append(stat["mean_edge_weight"])
            random_edges.append(stat["n_edges"])

        random_weighted_density = np.array(random_weighted_density)
        random_pair_density = np.array(random_pair_density)
        random_mean_weight = np.array(random_mean_weight)
        random_edges = np.array(random_edges)

        p_weighted_density = (1 + np.sum(random_weighted_density >= obs["weighted_density"])) / (1 + N_PERMUTATION)
        p_pair_density = (1 + np.sum(random_pair_density >= obs["pair_density"])) / (1 + N_PERMUTATION)
        p_mean_weight = (1 + np.sum(random_mean_weight >= obs["mean_edge_weight"])) / (1 + N_PERMUTATION)

        rows.append({
            "Module": module_name,
            "Node_Count": n,
            "Observed_Internal_Edges": obs["n_edges"],
            "Observed_PairDensity": obs["pair_density"],
            "Observed_WeightedDensity": obs["weighted_density"],
            "Observed_Mean_Edge_Weight": obs["mean_edge_weight"],
            "Random_Mean_Internal_Edges": float(random_edges.mean()),
            "Random_Mean_PairDensity": float(random_pair_density.mean()),
            "Random_Mean_WeightedDensity": float(random_weighted_density.mean()),
            "Random_Mean_Edge_Weight": float(random_mean_weight.mean()),
            "Fold_WeightedDensity_vs_Random": (
                obs["weighted_density"] / random_weighted_density.mean()
                if random_weighted_density.mean() > 0 else np.inf
            ),
            "Empirical_P_WeightedDensity": p_weighted_density,
            "Empirical_P_PairDensity": p_pair_density,
            "Empirical_P_MeanEdgeWeight": p_mean_weight,
            "N_Permutation": N_PERMUTATION,
        })

    out = pd.DataFrame(rows)
    out.to_csv(OUT_DIR / "permutation_results.csv", index=False, encoding="utf-8-sig")

    print("\n[Saved] permutation_results.csv")
    print(out)

    return out


# ============================================================
# 8. Plotting
# ============================================================

MODULE_COLORS = {
    "Cell-cycle execution": "#E64B35",
    "Checkpoint-brake": "#4DBBD5",
    "CYP detoxification": "#00A087",
    "Stress-responsive transcription": "#3C5488",
    "ECM/fibrosis/invasion": "#F39B7F",
}

def plot_transition_subnetwork(node_df, edge_df, hubs_df, top_bridge_df):
    print("\n[Plot] Figure8a transition module PPI subnetwork")

    G = nx.Graph()

    for _, row in node_df.iterrows():
        G.add_node(
            row["Gene"],
            module=row["Primary_Module"],
            weighted_degree=float(row["Transition_Weighted_Degree"])
        )

    for _, row in edge_df.iterrows():
        G.add_edge(
            row["gene1"],
            row["gene2"],
            weight=float(row["edge_weight"]),
            edge_type=row["edge_type"]
        )

    if G.number_of_nodes() == 0:
        print("[WARN] empty transition subnetwork")
        return

    # layout
    pos = nx.spring_layout(G, seed=42, weight="weight", k=0.55, iterations=300)

    node_colors = [
        MODULE_COLORS.get(G.nodes[n].get("module", "Unknown"), "#BDBDBD")
        for n in G.nodes()
    ]

    node_sizes = []
    max_wd = max([G.nodes[n].get("weighted_degree", 0.0) for n in G.nodes()] + [1.0])
    for n in G.nodes():
        wd = G.nodes[n].get("weighted_degree", 0.0)
        node_sizes.append(80 + 620 * wd / max_wd)

    weights = np.array([G.edges[e].get("weight", 0.0) for e in G.edges()])
    if len(weights) > 0:
        w_min, w_max = weights.min(), weights.max()
        if w_max > w_min:
            edge_widths = 0.4 + 2.8 * (weights - w_min) / (w_max - w_min)
        else:
            edge_widths = np.ones(len(weights)) * 1.2
    else:
        edge_widths = []

    edge_colors = [
        "#999999" if G.edges[e].get("edge_type") == "intra-module" else "#222222"
        for e in G.edges()
    ]

    plt.figure(figsize=(13, 11))

    nx.draw_networkx_edges(
        G, pos,
        width=edge_widths,
        edge_color=edge_colors,
        alpha=0.42
    )

    nx.draw_networkx_nodes(
        G, pos,
        node_color=node_colors,
        node_size=node_sizes,
        linewidths=0.5,
        edgecolors="black",
        alpha=0.92
    )

    # label top hubs per module
    labels = {}

    if hubs_df is not None and len(hubs_df) > 0:
        for module in MODULE_FILES.keys():
            sub = hubs_df[
                (hubs_df["Module"] == module) &
                (hubs_df["Hub_Rank"] <= TOP_HUBS_TO_LABEL_PER_MODULE)
            ]
            for g in sub["Gene"].tolist():
                if g in G.nodes():
                    labels[g] = g

    # label top bridge genes from top bridge edges
    if top_bridge_df is not None and len(top_bridge_df) > 0:
        bridge_sub = top_bridge_df.head(TOP_BRIDGE_EDGES_TO_LABEL)
        for _, row in bridge_sub.iterrows():
            if row["gene1"] in G.nodes():
                labels[row["gene1"]] = row["gene1"]
            if row["gene2"] in G.nodes():
                labels[row["gene2"]] = row["gene2"]

    nx.draw_networkx_labels(
        G, pos,
        labels=labels,
        font_size=8,
        font_weight="bold"
    )

    from matplotlib.patches import Patch
    legend_handles = [
        Patch(facecolor=MODULE_COLORS[m], edgecolor="black", label=m)
        for m in MODULE_FILES.keys()
    ]

    plt.legend(
        handles=legend_handles,
        loc="lower left",
        fontsize=9,
        frameon=False
    )

    plt.title(
        "PPI-level architecture of K-MAD transition modules",
        fontsize=16,
        fontweight="bold"
    )
    plt.axis("off")
    plt.tight_layout()

    out_png = FIG_DIR / "Figure8a_transition_module_PPI_subnetwork.png"
    out_pdf = FIG_DIR / "Figure8a_transition_module_PPI_subnetwork.pdf"

    plt.savefig(out_png, dpi=400, bbox_inches="tight")
    plt.savefig(out_pdf, bbox_inches="tight")
    plt.close()

    print(f"[Saved] {out_png}")
    print(f"[Saved] {out_pdf}")


def plot_module_level_network(inter_summary_df, stats_df):
    print("\n[Plot] Figure8b module-level interaction network")

    module_names = list(MODULE_FILES.keys())

    MG = nx.Graph()

    stats_map = stats_df.set_index("Module").to_dict(orient="index") if len(stats_df) > 0 else {}

    for m in module_names:
        wd = stats_map.get(m, {}).get("WeightedDensity", 0.0)
        n = stats_map.get(m, {}).get("Node_Count", 1)
        MG.add_node(m, weighted_density=wd, node_count=n)

    if inter_summary_df is not None and len(inter_summary_df) > 0:
        for _, row in inter_summary_df.iterrows():
            MG.add_edge(
                row["Module_A"],
                row["Module_B"],
                weight=float(row["Total_Inter_Weight"]),
                count=int(row["Inter_Edge_Count"]),
                mean_weight=float(row["Mean_Inter_Weight"]),
            )

    pos = nx.circular_layout(MG)

    node_sizes = []
    for n in MG.nodes():
        node_count = MG.nodes[n].get("node_count", 1)
        node_sizes.append(900 + 35 * node_count)

    node_colors = [MODULE_COLORS.get(n, "#BDBDBD") for n in MG.nodes()]

    edge_weights = np.array([MG.edges[e]["weight"] for e in MG.edges()] + [1.0])
    ew_min, ew_max = edge_weights.min(), edge_weights.max()

    widths = []
    for e in MG.edges():
        w = MG.edges[e]["weight"]
        if ew_max > ew_min:
            widths.append(1.0 + 5.0 * (w - ew_min) / (ew_max - ew_min))
        else:
            widths.append(2.0)

    plt.figure(figsize=(9, 8))

    nx.draw_networkx_edges(
        MG, pos,
        width=widths,
        edge_color="#555555",
        alpha=0.55
    )

    nx.draw_networkx_nodes(
        MG, pos,
        node_color=node_colors,
        node_size=node_sizes,
        edgecolors="black",
        linewidths=0.8,
        alpha=0.95
    )

    label_map = {
        "Cell-cycle execution": "Cell-cycle\nexecution",
        "Checkpoint-brake": "Checkpoint\nbrake",
        "CYP detoxification": "CYP\n detoxification",
        "Stress-responsive transcription": "Stress\ntranscription",
        "ECM/fibrosis/invasion": "ECM/fibrosis\ninvasion",
    }

    nx.draw_networkx_labels(
        MG, pos,
        labels=label_map,
        font_size=9,
        font_weight="bold"
    )

    edge_labels = {}
    for e in MG.edges():
        count = MG.edges[e]["count"]
        weight = MG.edges[e]["weight"]
        edge_labels[e] = f"n={count}\nΣw={weight:.2f}"

    nx.draw_networkx_edge_labels(
        MG, pos,
        edge_labels=edge_labels,
        font_size=7,
        rotate=False
    )

    plt.title(
        "Module-level interaction network",
        fontsize=15,
        fontweight="bold"
    )
    plt.axis("off")
    plt.tight_layout()

    out_png = FIG_DIR / "Figure8b_module_level_interaction_network.png"
    out_pdf = FIG_DIR / "Figure8b_module_level_interaction_network.pdf"

    plt.savefig(out_png, dpi=400, bbox_inches="tight")
    plt.savefig(out_pdf, bbox_inches="tight")
    plt.close()

    print(f"[Saved] {out_png}")
    print(f"[Saved] {out_pdf}")


def plot_permutation_summary(perm_df):
    if perm_df is None or len(perm_df) == 0:
        return

    print("\n[Plot] Figure8c permutation weighted-density summary")

    df = perm_df.copy()
    df["Module_short"] = df["Module"].map({
        "Cell-cycle execution": "Cell-cycle\nexecution",
        "Checkpoint-brake": "Checkpoint\nbrake",
        "CYP detoxification": "CYP\n detoxification",
        "Stress-responsive transcription": "Stress\ntranscription",
        "ECM/fibrosis/invasion": "ECM/fibrosis\ninvasion",
    })

    x = np.arange(len(df))
    width = 0.36

    plt.figure(figsize=(10.5, 6.2))

    plt.bar(
        x - width / 2,
        df["Observed_WeightedDensity"],
        width=width,
        edgecolor="black",
        label="Observed"
    )

    plt.bar(
        x + width / 2,
        df["Random_Mean_WeightedDensity"],
        width=width,
        edgecolor="black",
        label="Random mean"
    )

    for i, (_, row) in enumerate(df.iterrows()):
        p = row["Empirical_P_WeightedDensity"]
        if p < 0.001:
            lab = "***"
        elif p < 0.01:
            lab = "**"
        elif p < 0.05:
            lab = "*"
        else:
            lab = "ns"

        ymax = max(row["Observed_WeightedDensity"], row["Random_Mean_WeightedDensity"])
        plt.text(i, ymax * 1.05 + 0.001, lab, ha="center", va="bottom", fontsize=12, fontweight="bold")

    plt.xticks(x, df["Module_short"], fontsize=10)
    plt.ylabel("Weighted density", fontsize=12, fontweight="bold")
    plt.title(
        "Network-level significance of K-MAD transition modules",
        fontsize=15,
        fontweight="bold"
    )
    plt.legend(frameon=False)
    plt.grid(axis="y", linestyle="--", alpha=0.25)
    plt.tight_layout()

    out_png = FIG_DIR / "Figure8c_permutation_weighted_density_summary.png"
    out_pdf = FIG_DIR / "Figure8c_permutation_weighted_density_summary.pdf"

    plt.savefig(out_png, dpi=400, bbox_inches="tight")
    plt.savefig(out_pdf, bbox_inches="tight")
    plt.close()

    print(f"[Saved] {out_png}")
    print(f"[Saved] {out_pdf}")


# ============================================================
# 9. Main
# ============================================================

def main():
    modules, edge_df, G, weight_col = load_inputs()

    coverage_df = analyze_gene_coverage(modules, G)

    stats_df, hubs_df, internal_edges_df = analyze_module_network_stats(
        modules=modules,
        edge_df=edge_df,
        G=G
    )

    inter_edges_df, inter_summary_df, top_bridge_df = analyze_inter_module_edges(
        modules=modules,
        edge_df=edge_df,
        G=G
    )

    node_df, transition_edges_df, transition_G = export_transition_subnetwork(
        modules=modules,
        edge_df=edge_df,
        G=G,
        hubs_df=hubs_df
    )

    if RUN_PERMUTATION:
        perm_df = run_size_matched_permutation(
            modules=modules,
            edge_df=edge_df,
            G=G
        )
    else:
        perm_df = pd.DataFrame()

    plot_transition_subnetwork(
        node_df=node_df,
        edge_df=transition_edges_df,
        hubs_df=hubs_df,
        top_bridge_df=top_bridge_df
    )

    plot_module_level_network(
        inter_summary_df=inter_summary_df,
        stats_df=stats_df
    )

    plot_permutation_summary(perm_df)

    print("\n" + "=" * 80)
    print("PPI-level module structure analysis finished.")
    print(f"Output directory: {OUT_DIR}")
    print("=" * 80)


if __name__ == "__main__":
    main()