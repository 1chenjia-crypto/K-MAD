# tools/magent_tools/feature_tools.py
# -*- coding: utf-8 -*-

from collections import defaultdict
import numpy as np
import pandas as pd
from sklearn.metrics.pairwise import cosine_similarity


def cosine_safe(a, b):
    a = np.array(a, dtype=np.float32)
    b = np.array(b, dtype=np.float32)
    na = np.linalg.norm(a)
    nb = np.linalg.norm(b)
    if na < 1e-8 or nb < 1e-8:
        return 0.0
    return float(np.dot(a, b) / (na * nb + 1e-8))


def compute_module_features(
    module_genes,
    all_edges_df,
    delta_report,
    edge_evidence,
    gene_embeddings,
    W_semantic_node,
    intent_vec
):
    mod_set = set(module_genes)
    n = len(module_genes)

    mod_edges_df = all_edges_df[
        all_edges_df["gene1"].isin(mod_set) &
        all_edges_df["gene2"].isin(mod_set)
    ].copy()

    edge_count = len(mod_edges_df)
    max_possible_edges = n * (n - 1) / 2.0 if n >= 2 else 0.0
    internal_density = edge_count / max_possible_edges if max_possible_edges > 0 else 0.0
    weighted_density = mod_edges_df["weight"].sum() / max_possible_edges if max_possible_edges > 0 else 0.0
    mean_edge_weight = mod_edges_df["weight"].mean() if edge_count > 0 else 0.0

    mean_W_topo = np.nan
    mean_W_semantic = np.nan
    mean_lambda = np.nan
    mean_intent_bonus = np.nan
    mean_W_shared = np.nan
    evidence_edge_ratio = 0.0
    mean_evidence_sentences = 0.0

    if delta_report is not None and edge_count > 0:
        dr_sub = delta_report[
            delta_report["gene1"].isin(mod_set) &
            delta_report["gene2"].isin(mod_set)
        ].copy()

        if len(dr_sub) > 0:
            if "S_topo_norm" in dr_sub.columns:
                mean_W_topo = dr_sub["S_topo_norm"].mean()
            if "S_semantic_final" in dr_sub.columns:
                mean_W_semantic = dr_sub["S_semantic_final"].mean()
            if "lambda_edge" in dr_sub.columns:
                mean_lambda = dr_sub["lambda_edge"].mean()
            if "intent_bonus_norm" in dr_sub.columns:
                mean_intent_bonus = dr_sub["intent_bonus_norm"].mean()
            if "W_shared_neighbor" in dr_sub.columns:
                mean_W_shared = dr_sub["W_shared_neighbor"].mean()
            if "n_evidence_sentences" in dr_sub.columns:
                mean_evidence_sentences = dr_sub["n_evidence_sentences"].mean()
                evidence_edge_ratio = (dr_sub["n_evidence_sentences"] > 0).mean()
    else:
        if edge_count > 0:
            n_with_evidence = 0
            n_support_list = []
            for _, row in mod_edges_df.iterrows():
                k1 = f"{row['gene1']}|{row['gene2']}"
                k2 = f"{row['gene2']}|{row['gene1']}"
                ev = edge_evidence.get(k1) or edge_evidence.get(k2)
                if ev:
                    n_support = ev.get("n_shared_sentences", 0)
                    n_support_list.append(n_support)
                    if n_support > 0:
                        n_with_evidence += 1
            evidence_edge_ratio = n_with_evidence / edge_count if edge_count > 0 else 0.0
            if len(n_support_list) > 0:
                mean_evidence_sentences = float(np.mean(n_support_list))

    node_sem_vals = [W_semantic_node[g] for g in module_genes if g in W_semantic_node]
    mean_node_semantic = float(np.mean(node_sem_vals)) if len(node_sem_vals) > 0 else 0.0

    emb_list = [gene_embeddings[g] for g in module_genes if g in gene_embeddings]
    semantic_cohesion = 0.0
    if len(emb_list) >= 2:
        arr = np.vstack(emb_list)
        sim = cosine_similarity(arr)
        upper = sim[np.triu_indices_from(sim, k=1)]
        if len(upper) > 0:
            semantic_cohesion = float(np.mean(upper))

    intent_alignment = 0.0
    if intent_vec is not None and len(emb_list) > 0:
        center = np.mean(np.vstack(emb_list), axis=0)
        intent_alignment = cosine_safe(center, intent_vec)

    return {
        "Num_Genes": n,
        "Num_Edges": edge_count,
        "Internal_Density": float(internal_density),
        "Weighted_Density": float(weighted_density),
        "Mean_Edge_Weight": float(mean_edge_weight),
        "Mean_W_topo": float(mean_W_topo) if not pd.isna(mean_W_topo) else np.nan,
        "Mean_W_semantic": float(mean_W_semantic) if not pd.isna(mean_W_semantic) else np.nan,
        "Mean_lambda_edge": float(mean_lambda) if not pd.isna(mean_lambda) else np.nan,
        "Mean_intent_bonus": float(mean_intent_bonus) if not pd.isna(mean_intent_bonus) else np.nan,
        "Mean_W_shared": float(mean_W_shared) if not pd.isna(mean_W_shared) else np.nan,
        "Evidence_Edge_Ratio": float(evidence_edge_ratio),
        "Mean_n_evidence_sentences": float(mean_evidence_sentences),
        "Mean_Node_Semantic": float(mean_node_semantic),
        "Semantic_Cohesion": float(semantic_cohesion),
        "Intent_Alignment": float(intent_alignment),
    }