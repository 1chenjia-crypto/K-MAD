# tools/dewr_tools/topology_tools.py
# -*- coding: utf-8 -*-

import numpy as np

from tools.shared.math_utils import minmax_normalize


def compute_tom(adj_matrix: np.ndarray) -> np.ndarray:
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


def compute_topology_scores(filtered_ppi, gene2idx, tom_weight=0.4):
    stopo_vals = []
    tom_matrix = compute_tom_from_edges(filtered_ppi, gene2idx)  # 下面会在 agent 里直接传 tom_matrix 更稳
    for _, row in filtered_ppi.iterrows():
        i = gene2idx[row["gene1"]]
        j = gene2idx[row["gene2"]]
        stopo = (1 - tom_weight) * row["score_norm"] + tom_weight * tom_matrix[i, j]
        stopo_vals.append(stopo)

    filtered_ppi["S_topo"] = np.array(stopo_vals, dtype=np.float32)
    filtered_ppi["S_topo_norm"] = minmax_normalize(filtered_ppi["S_topo"].values)
    return filtered_ppi