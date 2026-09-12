# tools/e_tools/network_metrics.py
# -*- coding: utf-8 -*-

import os
import numpy as np
import pandas as pd

from tools.shared.text_utils import normalize_gene


def load_reconstructed_edges(edge_file):
    """
    Load DEWR reconstructed edge file.

    Expected columns:
      gene1, gene2, W_final

    Optional columns:
      W_topo, W_semantic, S_topo_norm, S_semantic_final
    """
    if not os.path.exists(edge_file):
        raise FileNotFoundError(f"Reconstructed edge file not found: {edge_file}")

    df = pd.read_csv(edge_file, sep=None, engine="python", encoding="utf-8-sig")
    df.columns = [str(c).replace("\ufeff", "").strip() for c in df.columns]

    if "gene1" not in df.columns or "gene2" not in df.columns:
        raise ValueError(f"Edge file must contain gene1/gene2 columns: {edge_file}")

    df["gene1"] = df["gene1"].map(normalize_gene)
    df["gene2"] = df["gene2"].map(normalize_gene)

    if "W_final" not in df.columns:
        for c in ["weight", "Weight", "w_final", "Wfinal"]:
            if c in df.columns:
                df["W_final"] = pd.to_numeric(df[c], errors="coerce")
                break

    if "W_final" not in df.columns:
        df["W_final"] = 1.0

    if "W_topo" not in df.columns:
        if "S_topo_norm" in df.columns:
            df["W_topo"] = pd.to_numeric(df["S_topo_norm"], errors="coerce")
        else:
            df["W_topo"] = np.nan

    if "W_semantic" not in df.columns:
        if "S_semantic_final" in df.columns:
            df["W_semantic"] = pd.to_numeric(df["S_semantic_final"], errors="coerce")
        else:
            df["W_semantic"] = np.nan

    df["W_final"] = pd.to_numeric(df["W_final"], errors="coerce")
    df = df.dropna(subset=["gene1", "gene2", "W_final"]).copy()
    df = df[df["gene1"] != df["gene2"]].copy()

    g1_std = []
    g2_std = []

    for a, b in zip(df["gene1"], df["gene2"]):
        if a <= b:
            g1_std.append(a)
            g2_std.append(b)
        else:
            g1_std.append(b)
            g2_std.append(a)

    df["gene1"] = g1_std
    df["gene2"] = g2_std

    df = df.sort_values(["gene1", "gene2", "W_final"], ascending=[True, True, False])
    df = df.drop_duplicates(subset=["gene1", "gene2"], keep="first").reset_index(drop=True)

    return df


def build_edge_lookup(edge_df):
    """
    Build undirected edge lookup.
    """
    lookup = {}

    for _, r in edge_df.iterrows():
        key = tuple(sorted([r["gene1"], r["gene2"]]))

        lookup[key] = {
            "W_final": float(r["W_final"]),
            "W_topo": float(r["W_topo"]) if "W_topo" in r.index and not pd.isna(r["W_topo"]) else np.nan,
            "W_semantic": float(r["W_semantic"]) if "W_semantic" in r.index and not pd.isna(r["W_semantic"]) else np.nan,
        }

    return lookup


def compute_module_topology_metrics(module_genes, edge_lookup):
    """
    Compute topology compactness metrics for one module.
    """
    genes = sorted(set([normalize_gene(g) for g in module_genes if normalize_gene(g)]))
    n = len(genes)

    possible_edges = n * (n - 1) / 2.0

    internal = []

    for i in range(n):
        for j in range(i + 1, n):
            key = tuple(sorted([genes[i], genes[j]]))
            if key in edge_lookup:
                internal.append(edge_lookup[key])

    internal_edge_count = len(internal)

    pair_density = internal_edge_count / possible_edges if possible_edges > 0 else 0.0

    if internal:
        w_final = np.array([x["W_final"] for x in internal], dtype=float)
        w_topo = np.array([x["W_topo"] for x in internal if not np.isnan(x["W_topo"])], dtype=float)
        w_sem = np.array([x["W_semantic"] for x in internal if not np.isnan(x["W_semantic"])], dtype=float)

        mean_wfinal = float(np.mean(w_final))
        weighted_density = float(np.sum(w_final) / possible_edges) if possible_edges > 0 else 0.0
        mean_wtopo = float(np.mean(w_topo)) if len(w_topo) > 0 else 0.0
        mean_wsemantic = float(np.mean(w_sem)) if len(w_sem) > 0 else 0.0
    else:
        mean_wfinal = 0.0
        weighted_density = 0.0
        mean_wtopo = 0.0
        mean_wsemantic = 0.0

    return {
        "Num_Genes": int(n),
        "Internal_Edge_Count": int(internal_edge_count),
        "PairDensity": float(pair_density),
        "WeightedDensity": float(weighted_density),
        "Mean_Wfinal": float(mean_wfinal),
        "Mean_Wtopo": float(mean_wtopo),
        "Mean_Wsemantic": float(mean_wsemantic),
    }
