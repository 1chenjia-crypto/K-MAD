#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
node_priority for GSE63898 main-result version
更适合 cirrhosis -> HCC:
1) 降低 intent 权重
2) final priority 用平滑加权融合，不用 max
3) 可选加入 trajectory genes bonus
4) 用 conditional expansion，不用全量 1-hop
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
import pickle
import numpy as np
import pandas as pd
import networkx as nx
from collections import defaultdict


# =========================================================
# 配置
# =========================================================
KAGENT_OUTPUT_DIR = PROJECT_ROOT + "/runs/GSE63898_HCC_vs_Cirrhosis/20260413_144755/KAgent_output"
PRIMARY_PPI_FILE = PROJECT_ROOT + "/GSE63898_cirrhosis_hcc/GSE63898_PPI_700.tsv"
OUTPUT_DIR = PROJECT_ROOT + "/runs/GSE63898/node_subnetwork_from_score700_result_main"

os.makedirs(OUTPUT_DIR, exist_ok=True)

# ---------------------------------------------------------
# seed / bonus 参数
# ---------------------------------------------------------
HIGH_SEED_PERCENT = 0.12
SECONDARY_SEED_PERCENT = 0.25

DISEASE_BONUS = 0.05
TRAJECTORY_BONUS = 0.05   # 可选：如果提供 trajectory_genes.txt

# ---------------------------------------------------------
# 知识通道：降低 intent 权重
# ---------------------------------------------------------
ALPHA_WSEM = 0.55
BETA_INTENT = 0.15
GAMMA_LIT = 0.20
ETA_DISEASE = 0.10

# ---------------------------------------------------------
# 拓扑通道：比原来更平衡
# ---------------------------------------------------------
TOPO_DEGREE_WEIGHT = 0.45
TOPO_BETWEENNESS_WEIGHT = 0.25
TOPO_CORENESS_WEIGHT = 0.20
TOPO_PAGERANK_WEIGHT = 0.10

# ---------------------------------------------------------
# 最终融合：平滑加权，不用 max
# ---------------------------------------------------------
FINAL_KNOWLEDGE_WEIGHT = 0.60
FINAL_TOPOLOGY_WEIGHT = 0.40

# ---------------------------------------------------------
# 条件扩展阈值
# ---------------------------------------------------------
MIN_NEIGHBOR_SUPPORT = 2
MIN_EDGE_WEIGHT = 0.70
MIN_NEIGHBOR_PRIORITY = 0.40
MIN_NEIGHBOR_TOPOLOGY = 0.30


# =========================================================
# 工具函数
# =========================================================
def normalize_gene(g):
    if pd.isna(g):
        return ""
    return str(g).replace("\ufeff", "").strip().upper()


def load_pickle(path):
    with open(path, "rb") as f:
        return pickle.load(f)


def load_txt_genes(path):
    genes = set()
    if not os.path.exists(path):
        return genes
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            g = normalize_gene(line.strip())
            if g:
                genes.add(g)
    return genes


def save_json(obj, path):
    with open(path, "w", encoding="utf-8") as f:
        json.dump(obj, f, indent=2, ensure_ascii=False)


def minmax_normalize_dict(score_dict):
    if len(score_dict) == 0:
        return {}

    vals = np.array(list(score_dict.values()), dtype=float)
    vmin = float(np.min(vals))
    vmax = float(np.max(vals))

    if vmax <= vmin:
        return {k: 0.0 for k in score_dict}

    return {k: (float(v) - vmin) / (vmax - vmin) for k, v in score_dict.items()}


def percentile_normalize_dict(score_dict, lower=1, upper=99):
    """
    分位数裁剪后再做 min-max，减少极端值影响
    """
    if len(score_dict) == 0:
        return {}

    vals = np.array(list(score_dict.values()), dtype=float)
    lo = np.percentile(vals, lower)
    hi = np.percentile(vals, upper)

    if hi <= lo:
        return minmax_normalize_dict(score_dict)

    out = {}
    for k, v in score_dict.items():
        vv = min(max(float(v), lo), hi)
        out[k] = (vv - lo) / (hi - lo)
    return out


def cosine_safe(a, b):
    a = np.array(a, dtype=float).reshape(-1)
    b = np.array(b, dtype=float).reshape(-1)

    na = np.linalg.norm(a)
    nb = np.linalg.norm(b)

    if na == 0.0 or nb == 0.0:
        return 0.0

    return float(np.dot(a, b) / (na * nb))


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


def build_graph_from_ppi(ppi_df):
    G = nx.Graph()
    for _, row in ppi_df.iterrows():
        a = row["gene1"]
        b = row["gene2"]
        w = float(row["weight"])
        if not a or not b or a == b:
            continue
        G.add_edge(a, b, weight=w)
    return G


def build_weighted_neighbor_index(ppi_df):
    neighbors = defaultdict(dict)
    for _, row in ppi_df.iterrows():
        a = row["gene1"]
        b = row["gene2"]
        w = float(row["weight"])
        neighbors[a][b] = max(w, neighbors[a].get(b, -1e9))
        neighbors[b][a] = max(w, neighbors[b].get(a, -1e9))
    return neighbors


def conditional_expand_nodes(
    ppi_genes,
    neighbors,
    high_seeds,
    secondary_seeds,
    node_priority_norm,
    topology_score_norm,
    disease_related_genes,
    trajectory_genes,
    min_neighbor_support=2,
    min_edge_weight=0.70,
    min_neighbor_priority=0.40,
    min_neighbor_topology=0.30,
):
    ppi_gene_set = set(ppi_genes)
    disease_related_genes = set(disease_related_genes)
    trajectory_genes = set(trajectory_genes)

    seed_nodes = set(high_seeds)

    for g in secondary_seeds:
        if g not in ppi_gene_set:
            continue

        cond1 = node_priority_norm.get(g, 0.0) >= min_neighbor_priority
        cond2 = topology_score_norm.get(g, 0.0) >= min_neighbor_topology
        cond3 = g in disease_related_genes
        cond4 = g in trajectory_genes

        if cond1 or cond2 or cond3 or cond4:
            seed_nodes.add(g)

    expanded_nodes = set(seed_nodes)

    candidate_neighbors = set()
    for s in seed_nodes:
        candidate_neighbors.update(neighbors.get(s, {}).keys())
    candidate_neighbors = candidate_neighbors - seed_nodes

    for g in candidate_neighbors:
        if g not in ppi_gene_set:
            continue

        seed_links = []
        for nb, w in neighbors.get(g, {}).items():
            if nb in seed_nodes:
                seed_links.append(float(w))

        n_seed_links = len(seed_links)
        max_seed_w = max(seed_links) if len(seed_links) > 0 else 0.0

        cond_support = n_seed_links >= min_neighbor_support
        cond_weight = max_seed_w >= min_edge_weight
        cond_priority = node_priority_norm.get(g, 0.0) >= min_neighbor_priority
        cond_topology = topology_score_norm.get(g, 0.0) >= min_neighbor_topology
        cond_disease = g in disease_related_genes
        cond_trajectory = g in trajectory_genes

        support_count = sum([
            cond_support,
            cond_weight,
            cond_priority,
            cond_topology,
            cond_disease,
            cond_trajectory
        ])

        if support_count >= 2:
            expanded_nodes.add(g)

    expanded_nodes = expanded_nodes & ppi_gene_set
    return seed_nodes, expanded_nodes


# =========================================================
# 主流程
# =========================================================
def main():
    print("=" * 80)
    print("Node prioritization for GSE63898 (main-result version)")
    print("=" * 80)
    print(f"KAGENT_OUTPUT_DIR = {KAGENT_OUTPUT_DIR}")
    print(f"PRIMARY_PPI_FILE  = {PRIMARY_PPI_FILE}")
    print(f"OUTPUT_DIR        = {OUTPUT_DIR}")

    # -----------------------------------------------------
    # 1. 读取 PPI
    # -----------------------------------------------------
    if not os.path.exists(PRIMARY_PPI_FILE):
        raise FileNotFoundError(f"PPI 文件不存在: {PRIMARY_PPI_FILE}")

    ppi_df = pd.read_csv(PRIMARY_PPI_FILE, sep=None, engine="python")
    ppi_df.columns = [c.strip() for c in ppi_df.columns]

    if "gene1" not in ppi_df.columns:
        if "preferredName_A" in ppi_df.columns:
            ppi_df.rename(columns={
                "preferredName_A": "gene1",
                "preferredName_B": "gene2",
                "score": "combined_score"
            }, inplace=True)

    ppi_df["gene1"] = ppi_df["gene1"].map(normalize_gene)
    ppi_df["gene2"] = ppi_df["gene2"].map(normalize_gene)

    if "weight" not in ppi_df.columns:
        if "combined_score" in ppi_df.columns:
            ppi_df["weight"] = pd.to_numeric(ppi_df["combined_score"], errors="coerce") / 1000.0
        else:
            raise ValueError("缺少 weight 或 combined_score 列")

    ppi_df["weight"] = pd.to_numeric(ppi_df["weight"], errors="coerce")
    ppi_df = ppi_df.dropna(subset=["weight"]).copy()
    ppi_df = deduplicate_undirected_edges(ppi_df, weight_col="weight")

    ppi_genes = sorted(set(ppi_df["gene1"]) | set(ppi_df["gene2"]))
    print(f"[INFO] PPI nodes = {len(ppi_genes)}")
    print(f"[INFO] PPI unique edges = {len(ppi_df)}")

    # 构图
    G = build_graph_from_ppi(ppi_df)

    # -----------------------------------------------------
    # 2. 读取 K-Agent 输出
    # -----------------------------------------------------
    w_semantic_path = os.path.join(KAGENT_OUTPUT_DIR, "W_semantic.pkl")
    gene_embeddings_path = os.path.join(KAGENT_OUTPUT_DIR, "gene_embeddings.pkl")
    intent_vec_path = os.path.join(KAGENT_OUTPUT_DIR, "intent_vec.npy")
    gene_sentences_path = os.path.join(KAGENT_OUTPUT_DIR, "gene_sentences.pkl")
    disease_related_path = os.path.join(KAGENT_OUTPUT_DIR, "disease_related_genes.txt")

    # 可选：你自己整理的持续上调/持续下调/转折基因
    trajectory_genes_path = os.path.join(KAGENT_OUTPUT_DIR, "trajectory_genes.txt")

    for fp in [w_semantic_path, gene_embeddings_path, intent_vec_path, gene_sentences_path]:
        if not os.path.exists(fp):
            raise FileNotFoundError(f"K-Agent 文件不存在: {fp}")

    W_semantic_raw = load_pickle(w_semantic_path)
    gene_embeddings_raw = load_pickle(gene_embeddings_path)
    intent_vec = np.load(intent_vec_path)
    gene_sentences_raw = load_pickle(gene_sentences_path)
    disease_related_genes = load_txt_genes(disease_related_path)
    trajectory_genes = load_txt_genes(trajectory_genes_path)

    W_semantic = {normalize_gene(k): float(v) for k, v in W_semantic_raw.items()}
    gene_embeddings = {
        normalize_gene(k): np.array(v, dtype=float).reshape(-1)
        for k, v in gene_embeddings_raw.items()
    }
    gene_sentences = {
        normalize_gene(k): list(v)
        for k, v in gene_sentences_raw.items()
    }
    intent_vec = np.array(intent_vec, dtype=float).reshape(-1)

    print(f"[INFO] K-Agent genes = {len(W_semantic)}")
    print(f"[INFO] disease_related_genes = {len(disease_related_genes)}")
    print(f"[INFO] trajectory_genes = {len(trajectory_genes)}")

    # -----------------------------------------------------
    # 3. 知识通道
    # -----------------------------------------------------
    print("\n[知识通道] 计算 knowledge scores...")

    wsem_scores = {g: float(W_semantic.get(g, 0.0)) for g in ppi_genes}
    wsem_norm = percentile_normalize_dict(wsem_scores)

    intent_scores = {}
    for g in ppi_genes:
        if g in gene_embeddings:
            sim = cosine_safe(gene_embeddings[g], intent_vec)
            intent_scores[g] = max(0.0, sim)
        else:
            intent_scores[g] = 0.0
    intent_norm = percentile_normalize_dict(intent_scores)

    lit_scores = {g: float(len(set(gene_sentences.get(g, [])))) for g in ppi_genes}
    lit_norm = percentile_normalize_dict(lit_scores)

    disease_prior = {g: 1.0 if g in disease_related_genes else 0.0 for g in ppi_genes}
    trajectory_prior = {g: 1.0 if g in trajectory_genes else 0.0 for g in ppi_genes}

    knowledge_score_raw = {}
    for g in ppi_genes:
        score = (
            ALPHA_WSEM * wsem_norm.get(g, 0.0) +
            BETA_INTENT * intent_norm.get(g, 0.0) +
            GAMMA_LIT * lit_norm.get(g, 0.0) +
            ETA_DISEASE * disease_prior.get(g, 0.0)
        )

        if g in disease_related_genes:
            score += DISEASE_BONUS
        if g in trajectory_genes:
            score += TRAJECTORY_BONUS

        knowledge_score_raw[g] = float(score)

    knowledge_score = percentile_normalize_dict(knowledge_score_raw)

    # -----------------------------------------------------
    # 4. 拓扑通道
    # -----------------------------------------------------
    print("\n[拓扑通道] 计算 topology scores...")

    degree_dict = dict(G.degree())
    degree_scores = {g: float(degree_dict.get(g, 0.0)) for g in ppi_genes}
    degree_norm = percentile_normalize_dict(degree_scores)

    print("  计算 betweenness centrality（可能需要几分钟）...")
    betweenness_full = nx.betweenness_centrality(G, weight="weight", normalized=True)
    betweenness_scores = {g: float(betweenness_full.get(g, 0.0)) for g in ppi_genes}
    betweenness_norm = percentile_normalize_dict(betweenness_scores)

    print("  计算 core number...")
    core_number_full = nx.core_number(G)
    coreness_scores = {g: float(core_number_full.get(g, 0.0)) for g in ppi_genes}
    coreness_norm = percentile_normalize_dict(coreness_scores)

    print("  计算 pagerank...")
    pagerank_full = nx.pagerank(G, alpha=0.85, weight="weight")
    pagerank_scores = {g: float(pagerank_full.get(g, 0.0)) for g in ppi_genes}
    pagerank_norm = percentile_normalize_dict(pagerank_scores)

    topology_score_raw = {}
    for g in ppi_genes:
        score = (
            TOPO_DEGREE_WEIGHT * degree_norm.get(g, 0.0) +
            TOPO_BETWEENNESS_WEIGHT * betweenness_norm.get(g, 0.0) +
            TOPO_CORENESS_WEIGHT * coreness_norm.get(g, 0.0) +
            TOPO_PAGERANK_WEIGHT * pagerank_norm.get(g, 0.0)
        )
        topology_score_raw[g] = float(score)

    topology_score = percentile_normalize_dict(topology_score_raw)

    # -----------------------------------------------------
    # 5. 最终平滑融合
    # -----------------------------------------------------
    print("\n[融合] knowledge + topology...")

    final_priority_raw = {}
    for g in ppi_genes:
        score = (
            FINAL_KNOWLEDGE_WEIGHT * knowledge_score.get(g, 0.0) +
            FINAL_TOPOLOGY_WEIGHT * topology_score.get(g, 0.0)
        )
        final_priority_raw[g] = float(score)

    final_priority = percentile_normalize_dict(final_priority_raw)

    # -----------------------------------------------------
    # 6. 双层 seeds
    # -----------------------------------------------------
    print("\n[筛选] high-confidence / secondary seeds...")

    node_df = pd.DataFrame({
        "gene": ppi_genes,
        "W_semantic_norm": [wsem_norm.get(g, 0.0) for g in ppi_genes],
        "IntentSim_norm": [intent_norm.get(g, 0.0) for g in ppi_genes],
        "LiteratureSupport_norm": [lit_norm.get(g, 0.0) for g in ppi_genes],
        "DiseasePrior": [disease_prior.get(g, 0.0) for g in ppi_genes],
        "TrajectoryPrior": [trajectory_prior.get(g, 0.0) for g in ppi_genes],

        "Degree": [degree_scores.get(g, 0.0) for g in ppi_genes],
        "Degree_norm": [degree_norm.get(g, 0.0) for g in ppi_genes],
        "Betweenness": [betweenness_scores.get(g, 0.0) for g in ppi_genes],
        "Betweenness_norm": [betweenness_norm.get(g, 0.0) for g in ppi_genes],
        "Coreness": [coreness_scores.get(g, 0.0) for g in ppi_genes],
        "Coreness_norm": [coreness_norm.get(g, 0.0) for g in ppi_genes],
        "PageRank": [pagerank_scores.get(g, 0.0) for g in ppi_genes],
        "PageRank_norm": [pagerank_norm.get(g, 0.0) for g in ppi_genes],

        "KnowledgeScore_raw": [knowledge_score_raw.get(g, 0.0) for g in ppi_genes],
        "KnowledgeScore": [knowledge_score.get(g, 0.0) for g in ppi_genes],
        "TopologyScore_raw": [topology_score_raw.get(g, 0.0) for g in ppi_genes],
        "TopologyScore": [topology_score.get(g, 0.0) for g in ppi_genes],

        "is_disease_related": [1 if g in disease_related_genes else 0 for g in ppi_genes],
        "is_trajectory_gene": [1 if g in trajectory_genes else 0 for g in ppi_genes],

        "NodePriority_raw": [final_priority_raw.get(g, 0.0) for g in ppi_genes],
        "NodePriority": [final_priority.get(g, 0.0) for g in ppi_genes],
    }).sort_values(
        ["NodePriority", "KnowledgeScore", "TopologyScore", "Degree"],
        ascending=False
    ).reset_index(drop=True)

    n_total = len(node_df)
    n_high = max(1, int(np.ceil(n_total * HIGH_SEED_PERCENT)))
    n_secondary = max(n_high, int(np.ceil(n_total * SECONDARY_SEED_PERCENT)))

    high_conf_seeds = node_df.head(n_high)["gene"].tolist()
    secondary_seed_pool = node_df.iloc[n_high:n_secondary]["gene"].tolist()

    print(f"[INFO] high-confidence seeds = {len(high_conf_seeds)}/{n_total}")
    print(f"[INFO] secondary seed pool = {len(secondary_seed_pool)}/{n_total}")

    # -----------------------------------------------------
    # 7. 条件扩展
    # -----------------------------------------------------
    print("\n[扩展] conditional expansion...")

    neighbors = build_weighted_neighbor_index(ppi_df)

    seed_nodes, expanded_nodes = conditional_expand_nodes(
        ppi_genes=ppi_genes,
        neighbors=neighbors,
        high_seeds=high_conf_seeds,
        secondary_seeds=secondary_seed_pool,
        node_priority_norm=final_priority,
        topology_score_norm=topology_score,
        disease_related_genes=disease_related_genes,
        trajectory_genes=trajectory_genes,
        min_neighbor_support=MIN_NEIGHBOR_SUPPORT,
        min_edge_weight=MIN_EDGE_WEIGHT,
        min_neighbor_priority=MIN_NEIGHBOR_PRIORITY,
        min_neighbor_topology=MIN_NEIGHBOR_TOPOLOGY,
    )

    print(f"[INFO] final seed_nodes = {len(seed_nodes)}")
    print(f"[INFO] expanded core nodes = {len(expanded_nodes)}")

    # -----------------------------------------------------
    # 8. 提取 core subnetwork
    # -----------------------------------------------------
    core_ppi = ppi_df[
        ppi_df["gene1"].isin(expanded_nodes) &
        ppi_df["gene2"].isin(expanded_nodes)
    ].copy()

    core_ppi = deduplicate_undirected_edges(core_ppi, weight_col="weight")
    core_nodes = sorted(set(core_ppi["gene1"]) | set(core_ppi["gene2"]))

    print(f"[INFO] core nodes = {len(core_nodes)}")
    print(f"[INFO] core edges = {len(core_ppi)}")

    # -----------------------------------------------------
    # 9. 输出
    # -----------------------------------------------------
    node_out = os.path.join(OUTPUT_DIR, "node_priority_main_scores.csv")
    high_seed_out = os.path.join(OUTPUT_DIR, "high_confidence_seeds.txt")
    secondary_seed_out = os.path.join(OUTPUT_DIR, "secondary_seed_pool.txt")
    final_seed_out = os.path.join(OUTPUT_DIR, "final_seed_nodes.txt")
    core_nodes_out = os.path.join(OUTPUT_DIR, "core_nodes_with_neighbors.txt")
    core_ppi_out = os.path.join(OUTPUT_DIR, "core_score700_edges.csv")
    summary_out = os.path.join(OUTPUT_DIR, "core_subnetwork_summary.json")

    node_df.to_csv(node_out, index=False, encoding="utf-8-sig")

    with open(high_seed_out, "w", encoding="utf-8") as f:
        for g in high_conf_seeds:
            f.write(g + "\n")

    with open(secondary_seed_out, "w", encoding="utf-8") as f:
        for g in secondary_seed_pool:
            f.write(g + "\n")

    with open(final_seed_out, "w", encoding="utf-8") as f:
        for g in sorted(seed_nodes):
            f.write(g + "\n")

    with open(core_nodes_out, "w", encoding="utf-8") as f:
        for g in sorted(core_nodes):
            f.write(g + "\n")

    core_ppi.to_csv(core_ppi_out, index=False, encoding="utf-8-sig")

    summary = {
        "primary_ppi_file": PRIMARY_PPI_FILE,
        "num_primary_nodes": int(len(ppi_genes)),
        "num_primary_edges": int(len(ppi_df)),

        "high_seed_percent": float(HIGH_SEED_PERCENT),
        "secondary_seed_percent": float(SECONDARY_SEED_PERCENT),

        "num_high_confidence_seeds": int(len(high_conf_seeds)),
        "num_secondary_seed_pool": int(len(secondary_seed_pool)),
        "num_final_seed_nodes": int(len(seed_nodes)),

        "num_disease_related_genes": int(len(disease_related_genes)),
        "num_trajectory_genes": int(len(trajectory_genes)),

        "num_core_nodes": int(len(core_nodes)),
        "num_core_edges": int(len(core_ppi)),

        "alpha_wsem": ALPHA_WSEM,
        "beta_intent": BETA_INTENT,
        "gamma_lit": GAMMA_LIT,
        "eta_disease": ETA_DISEASE,

        "topo_degree_weight": TOPO_DEGREE_WEIGHT,
        "topo_betweenness_weight": TOPO_BETWEENNESS_WEIGHT,
        "topo_coreness_weight": TOPO_CORENESS_WEIGHT,
        "topo_pagerank_weight": TOPO_PAGERANK_WEIGHT,

        "final_knowledge_weight": FINAL_KNOWLEDGE_WEIGHT,
        "final_topology_weight": FINAL_TOPOLOGY_WEIGHT,

        "disease_bonus": DISEASE_BONUS,
        "trajectory_bonus": TRAJECTORY_BONUS,

        "min_neighbor_support": MIN_NEIGHBOR_SUPPORT,
        "min_edge_weight": MIN_EDGE_WEIGHT,
        "min_neighbor_priority": MIN_NEIGHBOR_PRIORITY,
        "min_neighbor_topology": MIN_NEIGHBOR_TOPOLOGY,
    }
    save_json(summary, summary_out)

    print("-" * 80)
    print(f"[SAVE] node priority table -> {node_out}")
    print(f"[SAVE] high-confidence seeds -> {high_seed_out}")
    print(f"[SAVE] secondary seeds -> {secondary_seed_out}")
    print(f"[SAVE] final seed nodes -> {final_seed_out}")
    print(f"[SAVE] core nodes -> {core_nodes_out}")
    print(f"[SAVE] core edges -> {core_ppi_out}")
    print(f"[SAVE] summary -> {summary_out}")
    print("=" * 80)
    print("Done.")
    print("=" * 80)


if __name__ == "__main__":
    main()