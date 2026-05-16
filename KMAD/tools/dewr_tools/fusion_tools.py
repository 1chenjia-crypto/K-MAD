# tools/dewr_tools/fusion_tools.py
# -*- coding: utf-8 -*-

import numpy as np
from collections import defaultdict

from tools.shared.math_utils import minmax_normalize, cosine_safe
from tools.shared.text_utils import normalize_gene


def percentile_clip_and_normalize(arr, q_low=1, q_high=99):
    """
    Percentile clipping followed by min-max normalization.
    Used in the DEWR main-result version to reduce the effect of extreme edge scores.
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


def compute_gene_intent_and_node_semantic(
    genes_order,
    gene_embeddings,
    intent_vec,
    W_semantic,
):
    """
    Compute normalized gene-level:
      - intent similarity
      - node semantic weight
    """
    gene_intent_sim = {}

    for g in genes_order:
        g_norm = normalize_gene(g)
        gene_intent_sim[g_norm] = max(
            0.0,
            cosine_safe(gene_embeddings[g_norm], intent_vec)
        )

    gene_intent_arr = percentile_clip_and_normalize(
        np.array([gene_intent_sim[normalize_gene(g)] for g in genes_order], dtype=np.float32)
    )

    gene_intent_norm = {
        normalize_gene(g): float(gene_intent_arr[i])
        for i, g in enumerate(genes_order)
    }

    node_sem_arr = percentile_clip_and_normalize(
        np.array([W_semantic.get(normalize_gene(g), 0.0) for g in genes_order], dtype=np.float32)
    )

    node_sem_norm = {
        normalize_gene(g): float(node_sem_arr[i])
        for i, g in enumerate(genes_order)
    }

    return gene_intent_norm, node_sem_norm


def compute_shared_neighbor_bonus(filtered_ppi):
    """
    Compute shared-neighbor bonus for each edge.
    Added column:
      W_shared_neighbor
    """
    out = filtered_ppi.copy()

    neighbors_map = defaultdict(set)
    for _, row in out.iterrows():
        g1 = row["gene1"]
        g2 = row["gene2"]
        neighbors_map[g1].add(g2)
        neighbors_map[g2].add(g1)

    shared_neighbor_bonus = []
    for _, row in out.iterrows():
        g1 = row["gene1"]
        g2 = row["gene2"]
        shared = len(neighbors_map[g1] & neighbors_map[g2])
        shared_neighbor_bonus.append(np.log1p(shared))

    out["W_shared_neighbor"] = percentile_clip_and_normalize(
        np.array(shared_neighbor_bonus, dtype=np.float32)
    )

    return out


def add_main_semantic_features(
    filtered_ppi,
    gene2idx,
    gene_sentences,
    S_semantic_init,
    S_gat,
    gene_intent_norm,
    node_sem_norm,
    eta_prior_semantic=0.60,
    eta_gat_semantic=0.40,
    low_topo_threshold=0.25,
    low_evidence_penalty=0.05,
):
    """
    Main-result semantic fusion:
      S_semantic_prior = S_semantic_init[i, j]
      S_semantic_final_raw = eta_prior * prior + eta_gat * gat
      S_semantic_final = percentile-normalized raw semantic score

    Also computes:
      intent_bonus_norm
      node_semantic_bonus_norm
      n_shared_sentences
      low_evidence_penalty
    """
    out = filtered_ppi.copy()

    edge_s_semantic_prior = []
    edge_s_semantic_final = []
    edge_intent_bonus = []
    edge_node_semantic_bonus = []
    edge_n_shared_sent = []
    edge_low_evidence_penalty = []

    for _, row in out.iterrows():
        g1 = row["gene1"]
        g2 = row["gene2"]

        i = gene2idx[g1]
        j = gene2idx[g2]

        prior_sem = float(S_semantic_init[i, j])
        gat_sem = float(S_gat[i, j])

        final_sem = eta_prior_semantic * prior_sem + eta_gat_semantic * gat_sem

        idx1 = set(gene_sentences.get(g1, []))
        idx2 = set(gene_sentences.get(g2, []))
        n_shared = len(idx1 & idx2)

        penalty = 0.0
        if n_shared == 0 and float(row["S_topo_norm"]) < low_topo_threshold:
            penalty = low_evidence_penalty

        edge_s_semantic_prior.append(prior_sem)
        edge_s_semantic_final.append(final_sem)
        edge_intent_bonus.append((gene_intent_norm.get(g1, 0.0) + gene_intent_norm.get(g2, 0.0)) / 2.0)
        edge_node_semantic_bonus.append((node_sem_norm.get(g1, 0.0) + node_sem_norm.get(g2, 0.0)) / 2.0)
        edge_n_shared_sent.append(n_shared)
        edge_low_evidence_penalty.append(penalty)

    out["S_semantic_prior"] = np.array(edge_s_semantic_prior, dtype=np.float32)
    out["S_semantic_final_raw"] = np.array(edge_s_semantic_final, dtype=np.float32)
    out["S_semantic_final"] = percentile_clip_and_normalize(out["S_semantic_final_raw"].values)

    out["intent_bonus_norm"] = percentile_clip_and_normalize(
        np.array(edge_intent_bonus, dtype=np.float32)
    )

    out["node_semantic_bonus_norm"] = percentile_clip_and_normalize(
        np.array(edge_node_semantic_bonus, dtype=np.float32)
    )

    out["n_shared_sentences"] = edge_n_shared_sent
    out["low_evidence_penalty"] = np.array(edge_low_evidence_penalty, dtype=np.float32)

    return out


def compute_smooth_wfinal(
    filtered_ppi,
    lambda_topo=0.45,
    lambda_sem=0.30,
    lambda_intent=0.08,
    lambda_node_sem=0.10,
    lambda_shared=0.07,
):
    """
    Main-result smooth additive fusion.

    No adaptive lambda.
    No semantic gate.
    No new edges.

    W_final =
        lambda_topo * S_topo_norm
      + lambda_sem * S_semantic_final
      + lambda_intent * intent_bonus_norm
      + lambda_node_sem * node_semantic_bonus_norm
      + lambda_shared * W_shared_neighbor
      - low_evidence_penalty
    """
    out = filtered_ppi.copy()

    W_final_arr = (
        lambda_topo * out["S_topo_norm"].values +
        lambda_sem * out["S_semantic_final"].values +
        lambda_intent * out["intent_bonus_norm"].values +
        lambda_node_sem * out["node_semantic_bonus_norm"].values +
        lambda_shared * out["W_shared_neighbor"].values -
        out["low_evidence_penalty"].values
    )

    W_final_arr = percentile_clip_and_normalize(W_final_arr, q_low=1, q_high=99)
    W_final_arr = np.clip(W_final_arr, 0.0, 1.0)

    out["W_final"] = W_final_arr

    return out
