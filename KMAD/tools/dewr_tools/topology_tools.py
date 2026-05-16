# tools/dewr_tools/topology_tools.py
# -*- coding: utf-8 -*-

import numpy as np
import networkx as nx

from tools.shared.math_utils import minmax_normalize


def percentile_clip_and_normalize(arr, q_low=1, q_high=99):
    """
    Percentile clipping followed by min-max normalization.
    This matches the DEWR main-result version.
    """
    arr = np.array(arr, dtype=np.float32)

    if len(arr) == 0:
        return arr

    lo = np.percentile(arr, q_low)
    hi = np.percentile(arr, q_high)

    if hi <= lo:
        return minmax_normalize(arr)

    arr_clip = np.clip(arr, lo, hi)
    return minmax_normalize(arr_clip)


def compute_tom(adj_matrix: np.ndarray) -> np.ndarray:
    """
    Compute topological overlap matrix from weighted adjacency.
    """
    A = adj_matrix.astype(np.float32)

    L = A @ A
    k = A.sum(axis=1)

    k_i = k[:, None]
    k_j = k[None, :]

    denom = np.minimum(k_i, k_j) + 1.0 - A
    denom = np.where(denom < 1e-8, 1e-8, denom)

    tom = (L + A) / denom
    np.fill_diagonal(tom, 0.0)

    tom = np.clip(tom, 0.0, 1.0)
    return tom


def compute_topology_features_main(
    filtered_ppi,
    genes_order,
    gene2idx,
    adj_dense,
    edge_betweenness_weight=0.40,
):
    """
    Main-result topology feature calculation.

    This matches your current standalone DEWR main-result script:
      S_topo = (1 - edge_betweenness_weight) * TOM + edge_betweenness_weight * edge_betweenness

    Added columns:
      tom_value
      edge_betweenness
      S_topo
      S_topo_norm
    """
    out = filtered_ppi.copy()

    tom_matrix = compute_tom(adj_dense)

    G = nx.Graph()
    for _, row in out.iterrows():
        G.add_edge(
            row["gene1"],
            row["gene2"],
            weight=float(row.get("score_norm", row.get("weight", 1.0))),
        )

    edge_betweenness = nx.edge_betweenness_centrality(G, weight="weight")

    topo_vals = []
    edge_bet_vals = []
    tom_vals = []

    for _, row in out.iterrows():
        g1 = row["gene1"]
        g2 = row["gene2"]

        i = gene2idx[g1]
        j = gene2idx[g2]

        tom_val = float(tom_matrix[i, j])
        eb = edge_betweenness.get((g1, g2), edge_betweenness.get((g2, g1), 0.0))

        s_topo = (
            (1.0 - edge_betweenness_weight) * tom_val +
            edge_betweenness_weight * eb
        )

        tom_vals.append(tom_val)
        edge_bet_vals.append(eb)
        topo_vals.append(s_topo)

    out["tom_value"] = np.array(tom_vals, dtype=np.float32)
    out["edge_betweenness"] = np.array(edge_bet_vals, dtype=np.float32)
    out["S_topo"] = np.array(topo_vals, dtype=np.float32)
    out["S_topo_norm"] = percentile_clip_and_normalize(out["S_topo"].values)

    return out


def compute_topology_scores(filtered_ppi, gene2idx, tom_matrix, tom_weight=0.4):
    """
    Backward-compatible older topology score function.
    Keep this to avoid breaking older calls.
    """
    out = filtered_ppi.copy()
    stopo_vals = []

    for _, row in out.iterrows():
        i = gene2idx[row["gene1"]]
        j = gene2idx[row["gene2"]]
        stopo = (1 - tom_weight) * row["score_norm"] + tom_weight * tom_matrix[i, j]
        stopo_vals.append(stopo)

    out["S_topo"] = np.array(stopo_vals, dtype=np.float32)
    out["S_topo_norm"] = minmax_normalize(out["S_topo"].values)

    return out
