#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
DEWR main-result version for GSE63898
------------------------------------
特点：
1) 不创造新边（主结果版先稳住）
2) 不用 adaptive lambda
3) 不用 semantic gate
4) 用平滑加性融合
5) 轻惩罚 low-evidence edges
6) 分位数裁剪 + 归一化，避免极端边权影响 Leiden
"""
# --- K-MAD release: project-root resolution (added during packaging) -----------
# The original script used an absolute personal path.  Set KMAD_PROJECT_ROOT to the
# directory that holds runs/, gene_list/, resources/ ...; it defaults to the package
# root two levels above this file.  No other line of the original code was changed.
import os as _os
PROJECT_ROOT = _os.environ.get(
    'KMAD_PROJECT_ROOT',
    _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')))
# -------------------------------------------------------------------------------

import os
import json
import numpy as np
import pandas as pd
import networkx as nx
from collections import defaultdict

from tools.dewr_tools.bundle_loader import load_kagent_bundle
from tools.dewr_tools.gat_tools import build_semantic_from_gat
from tools.dewr_tools.topology_tools import compute_tom
from tools.shared.math_utils import minmax_normalize, cosine_safe


# =========================================================
# 配置
# =========================================================
KAGENT_OUTPUT_DIR = PROJECT_ROOT + "/runs/GSE63898_HCC_vs_Cirrhosis/20260413_144755/KAgent_output"

# 使用你刚刚跑出来的 node_priority 主结果版 core graph
PRIMARY_PPI_FILE = PROJECT_ROOT + "/runs/GSE63898/node_subnetwork_from_score700_result_main/core_score700_edges.csv"

OUTPUT_DIR = PROJECT_ROOT + "/runs/GSE63898/DEWR_result_main"
os.makedirs(OUTPUT_DIR, exist_ok=True)

# ---------------------------------------------------------
# GAT semantic graph 参数
# ---------------------------------------------------------
TOPK = 15
THRESHOLD = 0.60

# ---------------------------------------------------------
# 拓扑项
# TOM + edge betweenness
# ---------------------------------------------------------
TOM_WEIGHT = 0.35
EDGE_BETWEENNESS_WEIGHT = 0.40

# ---------------------------------------------------------
# semantic 融合
# prior semantic 稍强于 GAT semantic
# ---------------------------------------------------------
ETA_PRIOR_SEMANTIC = 0.60
ETA_GAT_SEMANTIC = 0.40

# ---------------------------------------------------------
# W_final 平滑融合权重
# ---------------------------------------------------------
LAMBDA_TOPO = 0.45
LAMBDA_SEM = 0.30
LAMBDA_INTENT = 0.08
LAMBDA_NODE_SEM = 0.10
LAMBDA_SHARED = 0.07

# ---------------------------------------------------------
# 证据不足时的轻惩罚
# ---------------------------------------------------------
LOW_TOPO_THRESHOLD = 0.25
LOW_EVIDENCE_PENALTY = 0.05

# ---------------------------------------------------------
# 输出阈值
# ---------------------------------------------------------
WFINAL_THRESHOLDS = [0.40, 0.45, 0.50, 0.55, 0.60, 0.65, 0.70]


# =========================================================
# 工具函数
# =========================================================
def save_json(obj, path):
    with open(path, "w", encoding="utf-8") as f:
        json.dump(obj, f, indent=2, ensure_ascii=False)


def normalize_gene(g):
    if pd.isna(g):
        return ""
    return str(g).replace("\ufeff", "").strip().upper()


def compute_density(n_nodes, n_edges):
    if n_nodes <= 1:
        return 0.0
    return 2.0 * n_edges / (n_nodes * (n_nodes - 1))


def robust_read_ppi(ppi_file):
    """
    兼容以下格式：
    - gene1,gene2,weight
    - gene1,gene2,score,weight
    - gene1,gene2,combined_score
    自动补齐 score_norm
    """
    if not os.path.exists(ppi_file):
        raise FileNotFoundError(f"PPI file not found: {ppi_file}")

    try:
        df = pd.read_csv(ppi_file, sep=None, engine="python", encoding="utf-8-sig")
    except Exception:
        df = pd.read_csv(ppi_file, sep=None, engine="python")

    df.columns = [str(c).replace("\ufeff", "").strip() for c in df.columns]

    required = {"gene1", "gene2"}
    if not required.issubset(set(df.columns)):
        raise ValueError(f"PPI 文件缺少 gene1/gene2 列: {ppi_file}, columns={df.columns.tolist()}")

    df["gene1"] = df["gene1"].map(normalize_gene)
    df["gene2"] = df["gene2"].map(normalize_gene)

    if "score" in df.columns:
        df["score"] = pd.to_numeric(df["score"], errors="coerce")
    elif "combined_score" in df.columns:
        df["score"] = pd.to_numeric(df["combined_score"], errors="coerce")
    elif "weight" in df.columns:
        w = pd.to_numeric(df["weight"], errors="coerce")
        if w.max() <= 1.0:
            df["score"] = w * 1000.0
        else:
            df["score"] = w
    else:
        raise ValueError(f"PPI 文件缺少 score/combined_score/weight 列: {ppi_file}")

    if "weight" in df.columns:
        df["weight"] = pd.to_numeric(df["weight"], errors="coerce")
    else:
        if df["score"].max() > 1.0:
            df["weight"] = df["score"] / 1000.0
        else:
            df["weight"] = df["score"]

    df = df.dropna(subset=["gene1", "gene2", "score", "weight"]).copy()
    df = df[(df["gene1"] != "") & (df["gene2"] != "")].copy()
    df = df[df["gene1"] != df["gene2"]].copy()

    score_vals = df["score"].values.astype(np.float32)
    if score_vals.max() > 1.0:
        score_norm = score_vals / 1000.0
    else:
        score_norm = score_vals.copy()

    score_norm = np.clip(score_norm, 0.0, 1.0)
    df["score_norm"] = score_norm.astype(np.float32)

    return df[["gene1", "gene2", "score", "weight", "score_norm"]].copy()


def deduplicate_undirected_edges(df, weight_col="weight"):
    out = df.copy()
    out = out[out["gene1"] != out["gene2"]].copy()

    g1_std, g2_std = [], []
    for a, b in zip(out["gene1"], out["gene2"]):
        if a <= b:
            g1_std.append(a)
            g2_std.append(b)
        else:
            g1_std.append(b)
            g2_std.append(a)

    out["gene1_std"] = g1_std
    out["gene2_std"] = g2_std

    if weight_col in out.columns:
        out = out.sort_values(["gene1_std", "gene2_std", weight_col], ascending=[True, True, False])
    else:
        out = out.sort_values(["gene1_std", "gene2_std"])

    out = out.drop_duplicates(subset=["gene1_std", "gene2_std"], keep="first").copy()
    out["gene1"] = out["gene1_std"]
    out["gene2"] = out["gene2_std"]
    out = out.drop(columns=["gene1_std", "gene2_std"])

    return out.reset_index(drop=True)


def align_ppi_to_genes(ppi_df, genes_order):
    gene_set = set(genes_order)
    out = ppi_df[
        ppi_df["gene1"].isin(gene_set) &
        ppi_df["gene2"].isin(gene_set)
    ].copy()

    out = out.drop_duplicates(subset=["gene1", "gene2"]).reset_index(drop=True)
    return out


def build_adjacency_from_ppi(ppi_df, genes_order, gene2idx, use_col="score_norm"):
    n = len(genes_order)
    adj = np.zeros((n, n), dtype=np.float32)

    for _, row in ppi_df.iterrows():
        g1, g2 = row["gene1"], row["gene2"]
        i = gene2idx[g1]
        j = gene2idx[g2]
        w = float(row[use_col])

        adj[i, j] = w
        adj[j, i] = w

    return adj


def percentile_clip_and_normalize(arr, q_low=1, q_high=99):
    """
    先做分位数裁剪，再 min-max 归一化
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


def build_gene_sent_count(gene_sentences):
    return {g: len(set(idxs)) for g, idxs in gene_sentences.items()}


# =========================================================
# 主流程
# =========================================================
def main():
    print("=" * 80)
    print("DEWR main-result version for GSE63898")
    print("=" * 80)
    print(f"KAGENT_OUTPUT_DIR = {KAGENT_OUTPUT_DIR}")
    print(f"PRIMARY_PPI_FILE  = {PRIMARY_PPI_FILE}")
    print(f"OUTPUT_DIR        = {OUTPUT_DIR}")
    print(f"TOPK              = {TOPK}")
    print(f"THRESHOLD         = {THRESHOLD}")

    # -----------------------------------------------------
    # 1. 加载 K-Agent bundle
    # -----------------------------------------------------
    bundle = load_kagent_bundle(KAGENT_OUTPUT_DIR)

    gene_embeddings = bundle["gene_embeddings"]
    W_semantic = bundle["W_semantic"]
    intent_vec = bundle["intent_vec"]
    S_semantic_init = bundle["S_semantic_init"]
    genes_order = bundle["genes_order"]
    gene2idx = bundle["gene2idx"]
    gene_sentences = bundle["gene_sentences"]

    print(f"[INFO] genes_order size = {len(genes_order)}")

    # -----------------------------------------------------
    # 2. 读取 core PPI
    # -----------------------------------------------------
    ppi_df = robust_read_ppi(PRIMARY_PPI_FILE)
    ppi_df = deduplicate_undirected_edges(ppi_df, weight_col="weight")
    filtered_ppi = align_ppi_to_genes(ppi_df, genes_order)

    print(f"[INFO] input PPI raw edges     = {len(ppi_df)}")
    print(f"[INFO] aligned input edges     = {len(filtered_ppi)}")

    ppi_nodes = set(filtered_ppi["gene1"]) | set(filtered_ppi["gene2"])
    print(f"[INFO] aligned input nodes     = {len(ppi_nodes)}")
    print(f"[INFO] aligned input density   = {compute_density(len(ppi_nodes), len(filtered_ppi)):.6f}")

    if len(filtered_ppi) == 0:
        raise ValueError("aligned input PPI has 0 edges after intersecting with genes_order")

    # -----------------------------------------------------
    # 3. 拓扑项：TOM + edge betweenness
    # -----------------------------------------------------
    print("\n[拓扑] 计算 TOM + edge betweenness...")

    adj_dense = build_adjacency_from_ppi(filtered_ppi, genes_order, gene2idx, use_col="score_norm")
    tom_matrix = compute_tom(adj_dense)

    G = nx.Graph()
    for _, row in filtered_ppi.iterrows():
        G.add_edge(row["gene1"], row["gene2"], weight=float(row["score_norm"]))

    print("  计算 edge betweenness（可能需要几分钟）...")
    edge_betweenness = nx.edge_betweenness_centrality(G, weight="weight")

    stopo_vals = []
    edge_bet_vals = []

    for _, row in filtered_ppi.iterrows():
        g1, g2 = row["gene1"], row["gene2"]
        i = gene2idx[g1]
        j = gene2idx[g2]

        tom_val = float(tom_matrix[i, j])
        eb = edge_betweenness.get((g1, g2), edge_betweenness.get((g2, g1), 0.0))

        stopo = (1.0 - EDGE_BETWEENNESS_WEIGHT) * tom_val + EDGE_BETWEENNESS_WEIGHT * eb

        stopo_vals.append(stopo)
        edge_bet_vals.append(eb)

    filtered_ppi["tom_value"] = np.array(topo_vals := stopo_vals, dtype=np.float32)
    filtered_ppi["edge_betweenness"] = np.array(edge_bet_vals, dtype=np.float32)
    filtered_ppi["S_topo"] = np.array(topo_vals, dtype=np.float32)
    filtered_ppi["S_topo_norm"] = percentile_clip_and_normalize(filtered_ppi["S_topo"].values)

    # -----------------------------------------------------
    # 4. 构建 GAT semantic graph
    # -----------------------------------------------------
    print("\n[语义] 构建 GAT semantic graph...")

    refined_embeddings = np.array([gene_embeddings[g] for g in genes_order], dtype=np.float32)
    S_sparse_gat = build_semantic_from_gat(
        refined_embeddings,
        topk=TOPK,
        threshold=THRESHOLD
    )
    S_gat = S_sparse_gat.toarray().astype(np.float32)

    # -----------------------------------------------------
    # 5. gene-level intent / node semantic
    # -----------------------------------------------------
    print("\n[节点] 计算 intent / node semantic...")

    gene_intent_sim = {}
    for g in genes_order:
        gene_intent_sim[g] = max(0.0, cosine_safe(gene_embeddings[g], intent_vec))

    gene_intent_arr = percentile_clip_and_normalize(
        np.array([gene_intent_sim[g] for g in genes_order], dtype=np.float32)
    )
    gene_intent_norm = {g: float(gene_intent_arr[i]) for i, g in enumerate(genes_order)}

    node_sem_arr = percentile_clip_and_normalize(
        np.array([W_semantic.get(g, 0.0) for g in genes_order], dtype=np.float32)
    )
    node_sem_norm = {g: float(node_sem_arr[i]) for i, g in enumerate(genes_order)}

    # -----------------------------------------------------
    # 6. shared-neighbor bonus
    # -----------------------------------------------------
    print("\n[邻居] 计算 shared-neighbor bonus...")

    neighbors_map = defaultdict(set)
    for _, row in filtered_ppi.iterrows():
        g1, g2 = row["gene1"], row["gene2"]
        neighbors_map[g1].add(g2)
        neighbors_map[g2].add(g1)

    shared_neighbor_bonus = []
    for _, row in filtered_ppi.iterrows():
        g1, g2 = row["gene1"], row["gene2"]
        shared = len(neighbors_map[g1] & neighbors_map[g2])
        shared_neighbor_bonus.append(np.log1p(shared))

    shared_neighbor_bonus = percentile_clip_and_normalize(np.array(shared_neighbor_bonus, dtype=np.float32))
    filtered_ppi["W_shared_neighbor"] = shared_neighbor_bonus

    # -----------------------------------------------------
    # 7. semantic fusion + light evidence penalty
    # -----------------------------------------------------
    print("\n[语义融合] prior + GAT + light evidence penalty...")

    gene_sent_count = build_gene_sent_count(gene_sentences)

    edge_s_semantic_prior = []
    edge_s_semantic_final = []
    edge_intent_bonus = []
    edge_node_semantic_bonus = []
    edge_n_shared_sent = []
    edge_low_evidence_penalty = []

    for _, row in filtered_ppi.iterrows():
        g1, g2 = row["gene1"], row["gene2"]
        i = gene2idx[g1]
        j = gene2idx[g2]

        prior_sem = float(S_semantic_init[i, j])
        gat_sem = float(S_gat[i, j])

        final_sem = ETA_PRIOR_SEMANTIC * prior_sem + ETA_GAT_SEMANTIC * gat_sem

        idx1 = set(gene_sentences.get(g1, []))
        idx2 = set(gene_sentences.get(g2, []))
        n_shared = len(idx1 & idx2)

        low_evidence_penalty = 0.0
        if n_shared == 0 and float(row["S_topo_norm"]) < LOW_TOPO_THRESHOLD:
            low_evidence_penalty = LOW_EVIDENCE_PENALTY

        edge_s_semantic_prior.append(prior_sem)
        edge_s_semantic_final.append(final_sem)
        edge_intent_bonus.append((gene_intent_norm[g1] + gene_intent_norm[g2]) / 2.0)
        edge_node_semantic_bonus.append((node_sem_norm[g1] + node_sem_norm[g2]) / 2.0)
        edge_n_shared_sent.append(n_shared)
        edge_low_evidence_penalty.append(low_evidence_penalty)

    filtered_ppi["S_semantic_prior"] = np.array(edge_s_semantic_prior, dtype=np.float32)
    filtered_ppi["S_semantic_final_raw"] = np.array(edge_s_semantic_final, dtype=np.float32)
    filtered_ppi["S_semantic_final"] = percentile_clip_and_normalize(filtered_ppi["S_semantic_final_raw"].values)

    filtered_ppi["intent_bonus_norm"] = percentile_clip_and_normalize(
        np.array(edge_intent_bonus, dtype=np.float32)
    )
    filtered_ppi["node_semantic_bonus_norm"] = percentile_clip_and_normalize(
        np.array(edge_node_semantic_bonus, dtype=np.float32)
    )
    filtered_ppi["n_shared_sentences"] = edge_n_shared_sent
    filtered_ppi["low_evidence_penalty"] = np.array(edge_low_evidence_penalty, dtype=np.float32)

    # -----------------------------------------------------
    # 8. final smooth fusion
    # -----------------------------------------------------
    print("\n[融合] 计算 W_final...")

    W_final_arr = (
        LAMBDA_TOPO * filtered_ppi["S_topo_norm"].values +
        LAMBDA_SEM * filtered_ppi["S_semantic_final"].values +
        LAMBDA_INTENT * filtered_ppi["intent_bonus_norm"].values +
        LAMBDA_NODE_SEM * filtered_ppi["node_semantic_bonus_norm"].values +
        LAMBDA_SHARED * filtered_ppi["W_shared_neighbor"].values -
        filtered_ppi["low_evidence_penalty"].values
    )

    W_final_arr = percentile_clip_and_normalize(W_final_arr, q_low=1, q_high=99)
    W_final_arr = np.clip(W_final_arr, 0.0, 1.0)
    filtered_ppi["W_final"] = W_final_arr

    # -----------------------------------------------------
    # 9. 输出完整重构边表
    # -----------------------------------------------------
    reconstructed = filtered_ppi[[
        "gene1", "gene2",
        "score", "weight", "score_norm",
        "tom_value", "edge_betweenness",
        "S_topo", "S_topo_norm",
        "S_semantic_prior",
        "S_semantic_final_raw", "S_semantic_final",
        "intent_bonus_norm",
        "W_shared_neighbor",
        "node_semantic_bonus_norm",
        "n_shared_sentences",
        "low_evidence_penalty",
        "W_final"
    ]].copy()

    reconstructed = deduplicate_undirected_edges(reconstructed, weight_col="W_final")

    reconstructed_file = os.path.join(OUTPUT_DIR, "dewr_main_reconstructed_edges.csv")
    reconstructed.to_csv(reconstructed_file, index=False, encoding="utf-8-sig")
    print(f"[SAVE] reconstructed edges -> {reconstructed_file}")

    recon_nodes = set(reconstructed["gene1"]) | set(reconstructed["gene2"])
    recon_edges = len(reconstructed)

    print("-" * 80)
    print("[INFO] DEWR reconstructed network")
    print(f"  Nodes        = {len(recon_nodes)}")
    print(f"  Edges        = {recon_edges}")
    print(f"  Density      = {compute_density(len(recon_nodes), recon_edges):.6f}")
    print(f"  W_final mean = {reconstructed['W_final'].mean():.4f}")
    print(f"  W_final std  = {reconstructed['W_final'].std():.4f}")

    # -----------------------------------------------------
    # 10. 多阈值筛边并导出
    # -----------------------------------------------------
    print("\n[筛选] 多阈值输出...")

    summary_rows = []

    for thr in WFINAL_THRESHOLDS:
        thr_tag = f"{thr:.2f}".replace(".", "_")
        thr_dir = os.path.join(OUTPUT_DIR, f"Wfinal_ge_{thr_tag}")
        os.makedirs(thr_dir, exist_ok=True)

        filtered = reconstructed[reconstructed["W_final"] >= thr].copy()
        filtered = deduplicate_undirected_edges(filtered, weight_col="W_final")
        node_set = set(filtered["gene1"]) | set(filtered["gene2"])

        n_nodes = len(node_set)
        n_edges = len(filtered)
        dens = compute_density(n_nodes, n_edges)

        print(f"  W_final >= {thr:.2f}: nodes={n_nodes}, edges={n_edges}, density={dens:.6f}")

        leiden_file = os.path.join(thr_dir, f"dewr_edges_Wfinal_ge_{thr_tag}_for_leiden.csv")
        cytoscape_file = os.path.join(thr_dir, f"dewr_edges_Wfinal_ge_{thr_tag}_for_cytoscape.csv")

        filtered[["gene1", "gene2", "W_final"]].to_csv(
            leiden_file, index=False, encoding="utf-8-sig"
        )
        filtered[["gene1", "gene2", "W_final"]].to_csv(
            cytoscape_file, index=False, encoding="utf-8-sig"
        )

        summary_rows.append({
            "threshold": thr,
            "num_nodes": n_nodes,
            "num_edges": n_edges,
            "density": dens,
            "mean_wfinal": float(filtered["W_final"].mean()) if len(filtered) > 0 else 0.0,
            "std_wfinal": float(filtered["W_final"].std()) if len(filtered) > 0 else 0.0,
            "leiden_file": leiden_file,
            "cytoscape_file": cytoscape_file
        })

    summary_df = pd.DataFrame(summary_rows)
    summary_csv = os.path.join(OUTPUT_DIR, "threshold_summary_main.csv")
    summary_df.to_csv(summary_csv, index=False, encoding="utf-8-sig")

    config_json = os.path.join(OUTPUT_DIR, "dewr_main_config.json")
    save_json({
        "KAGENT_OUTPUT_DIR": KAGENT_OUTPUT_DIR,
        "PRIMARY_PPI_FILE": PRIMARY_PPI_FILE,
        "OUTPUT_DIR": OUTPUT_DIR,
        "TOPK": TOPK,
        "THRESHOLD": THRESHOLD,
        "TOM_WEIGHT": TOM_WEIGHT,
        "EDGE_BETWEENNESS_WEIGHT": EDGE_BETWEENNESS_WEIGHT,
        "ETA_PRIOR_SEMANTIC": ETA_PRIOR_SEMANTIC,
        "ETA_GAT_SEMANTIC": ETA_GAT_SEMANTIC,
        "LAMBDA_TOPO": LAMBDA_TOPO,
        "LAMBDA_SEM": LAMBDA_SEM,
        "LAMBDA_INTENT": LAMBDA_INTENT,
        "LAMBDA_NODE_SEM": LAMBDA_NODE_SEM,
        "LAMBDA_SHARED": LAMBDA_SHARED,
        "LOW_TOPO_THRESHOLD": LOW_TOPO_THRESHOLD,
        "LOW_EVIDENCE_PENALTY": LOW_EVIDENCE_PENALTY,
        "WFINAL_THRESHOLDS": WFINAL_THRESHOLDS
    }, config_json)

    print("=" * 80)
    print("DEWR main-result version finished.")
    print(f"[SAVE] threshold summary -> {summary_csv}")
    print(f"[SAVE] run config -> {config_json}")
    print("=" * 80)


if __name__ == "__main__":
    main()