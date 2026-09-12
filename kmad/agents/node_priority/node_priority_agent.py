#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
NodePriority-Agent.

This agent builds a knowledge-topology prioritized core PPI subnetwork
from:
  - K-Agent output bundle
  - primary high-confidence PPI file

It is adapted from the standalone GSE63898 node-priority script.
"""

import json
import pickle
from pathlib import Path
from collections import defaultdict

import numpy as np
import pandas as pd
import networkx as nx

from protocol.messages import AgentMessage


# ---------------------------------------------------------
# Default parameters
# ---------------------------------------------------------
DEFAULT_PARAMS = {
    "high_seed_percent": 0.12,
    "secondary_seed_percent": 0.25,

    "disease_bonus": 0.05,
    "trajectory_bonus": 0.05,

    "alpha_wsem": 0.55,
    "beta_intent": 0.15,
    "gamma_lit": 0.20,
    "eta_disease": 0.10,

    "topo_degree_weight": 0.45,
    "topo_betweenness_weight": 0.25,
    "topo_coreness_weight": 0.20,
    "topo_pagerank_weight": 0.10,

    "final_knowledge_weight": 0.60,
    "final_topology_weight": 0.40,

    "min_neighbor_support": 2,
    "min_edge_weight": 0.70,
    "min_neighbor_priority": 0.40,
    "min_neighbor_topology": 0.30,
}


def normalize_gene(g):
    if pd.isna(g):
        return ""
    return str(g).replace("\ufeff", "").strip().upper()


def load_pickle(path):
    with open(path, "rb") as f:
        return pickle.load(f)


def load_txt_genes(path):
    genes = set()
    path = Path(path)
    if not path.exists():
        return genes

    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            g = normalize_gene(line.strip())
            if g:
                genes.add(g)

    return genes


def save_json(obj, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8") as f:
        json.dump(obj, f, indent=2, ensure_ascii=False)


def percentile_normalize_dict(score_dict, lower=1, upper=99):
    if len(score_dict) == 0:
        return {}

    vals = np.array(list(score_dict.values()), dtype=float)
    lo = np.percentile(vals, lower)
    hi = np.percentile(vals, upper)

    if hi <= lo:
        vmin = float(np.min(vals))
        vmax = float(np.max(vals))
        if vmax <= vmin:
            return {k: 0.0 for k in score_dict}
        return {k: (float(v) - vmin) / (vmax - vmin) for k, v in score_dict.items()}

    out = {}
    for k, v in score_dict.items():
        vv = min(max(float(v), lo), hi)
        out[k] = float((vv - lo) / (hi - lo))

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
        out = out.sort_values(
            ["gene1_std", "gene2_std", weight_col],
            ascending=[True, True, False],
        )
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
    min_neighbor_support,
    min_edge_weight,
    min_neighbor_priority,
    min_neighbor_topology,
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
            cond_trajectory,
        ])

        if support_count >= 2:
            expanded_nodes.add(g)

    expanded_nodes = expanded_nodes & ppi_gene_set
    return seed_nodes, expanded_nodes


class NodePriorityAgent:
    """
    Real NodePriority-Agent.

    Required inputs:
      - kagent_output_dir
      - ppi_file
      - output_dir

    Optional inputs:
      - parameter overrides, such as high_seed_percent, min_edge_weight, etc.
    """

    def run(self, message: AgentMessage):
        print("[NodePriority-Agent] ============================================================")
        print("[NodePriority-Agent] 启动 NodePriority-Agent：core PPI subnetwork extraction")
        print("[NodePriority-Agent] ============================================================")

        inputs = message.inputs or {}

        kagent_output_dir = Path(inputs["kagent_output_dir"])
        ppi_file = Path(inputs["ppi_file"])
        output_dir = Path(inputs["output_dir"])
        output_dir.mkdir(parents=True, exist_ok=True)

        params = dict(DEFAULT_PARAMS)
        for k in DEFAULT_PARAMS:
            if k in inputs:
                params[k] = inputs[k]

        print(f"[NodePriority-Agent] KAgent output dir = {kagent_output_dir}")
        print(f"[NodePriority-Agent] PPI file          = {ppi_file}")
        print(f"[NodePriority-Agent] Output dir        = {output_dir}")

        if not ppi_file.exists():
            raise FileNotFoundError(f"PPI file not found: {ppi_file}")

        # -------------------------------------------------
        # 1. Load PPI
        # -------------------------------------------------
        ppi_df = pd.read_csv(ppi_file, sep=None, engine="python")
        ppi_df.columns = [c.strip() for c in ppi_df.columns]

        if "gene1" not in ppi_df.columns:
            if "preferredName_A" in ppi_df.columns:
                ppi_df.rename(
                    columns={
                        "preferredName_A": "gene1",
                        "preferredName_B": "gene2",
                        "score": "combined_score",
                    },
                    inplace=True,
                )

        if "gene1" not in ppi_df.columns or "gene2" not in ppi_df.columns:
            raise ValueError(f"PPI file must contain gene1/gene2 columns. columns={ppi_df.columns.tolist()}")

        ppi_df["gene1"] = ppi_df["gene1"].map(normalize_gene)
        ppi_df["gene2"] = ppi_df["gene2"].map(normalize_gene)

        if "weight" not in ppi_df.columns:
            if "combined_score" in ppi_df.columns:
                ppi_df["weight"] = pd.to_numeric(ppi_df["combined_score"], errors="coerce") / 1000.0
            elif "score" in ppi_df.columns:
                score = pd.to_numeric(ppi_df["score"], errors="coerce")
                ppi_df["weight"] = score / 1000.0 if score.max() > 1.0 else score
            else:
                raise ValueError("PPI file lacks weight / combined_score / score column")

        ppi_df["weight"] = pd.to_numeric(ppi_df["weight"], errors="coerce")
        ppi_df = ppi_df.dropna(subset=["weight"]).copy()

        # -------------------------------------------------
        # Candidate PPI construction:
        #   1) keep STRING high-confidence edges, weight >= 0.70
        #   2) keep edges whose both endpoints are in candidate gene list
        #
        # This makes NodePriority-Agent consistent with the manuscript:
        # STRING background -> score>700 PPI -> candidate PPI -> core PPI.
        # -------------------------------------------------
        score_threshold = float(inputs.get("score_threshold", 0.70))

        before_score_edges = len(ppi_df)
        ppi_df = ppi_df[ppi_df["weight"] >= score_threshold].copy()
        print(
            f"[NodePriority-Agent] [PPI filter] weight >= {score_threshold:.2f}: "
            f"{before_score_edges} -> {len(ppi_df)} edges"
        )

        candidate_gene_file = (
            inputs.get("candidate_gene_file")
            or inputs.get("candidate_gene_list")
            or inputs.get("gene_list_file")
        )

        candidate_genes = set()
        if candidate_gene_file:
            candidate_genes = load_txt_genes(candidate_gene_file)

        if candidate_genes:
            before_candidate_edges = len(ppi_df)
            ppi_df = ppi_df[
                ppi_df["gene1"].isin(candidate_genes) &
                ppi_df["gene2"].isin(candidate_genes)
            ].copy()
            print(
                f"[NodePriority-Agent] [PPI filter] candidate genes={len(candidate_genes)}: "
                f"{before_candidate_edges} -> {len(ppi_df)} edges"
            )
        else:
            print("[NodePriority-Agent] [PPI filter] No candidate gene file provided; skip candidate-gene filtering.")

        if len(ppi_df) == 0:
            raise ValueError(
                "NodePriority-Agent got 0 PPI edges after score/candidate-gene filtering. "
                "Please check candidate_gene_file and PPI background."
            )

        ppi_df = deduplicate_undirected_edges(ppi_df, weight_col="weight")

        ppi_genes = sorted(set(ppi_df["gene1"]) | set(ppi_df["gene2"]))

        print(f"[NodePriority-Agent] [Step 1] Candidate PPI nodes={len(ppi_genes)}, edges={len(ppi_df)}")

        G = build_graph_from_ppi(ppi_df)

        # -------------------------------------------------
        # 2. Load K-Agent output
        # -------------------------------------------------
        w_semantic_path = kagent_output_dir / "W_semantic.pkl"
        gene_embeddings_path = kagent_output_dir / "gene_embeddings.pkl"
        intent_vec_path = kagent_output_dir / "intent_vec.npy"
        gene_sentences_path = kagent_output_dir / "gene_sentences.pkl"
        disease_related_path = kagent_output_dir / "disease_related_genes.txt"
        trajectory_genes_path = kagent_output_dir / "trajectory_genes.txt"

        for fp in [w_semantic_path, gene_embeddings_path, intent_vec_path, gene_sentences_path]:
            if not fp.exists():
                raise FileNotFoundError(f"K-Agent output file not found: {fp}")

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

        print(f"[NodePriority-Agent] [Step 2] K-Agent genes={len(W_semantic)}")
        print(f"[NodePriority-Agent] [Step 2] disease genes={len(disease_related_genes)}")
        print(f"[NodePriority-Agent] [Step 2] trajectory genes={len(trajectory_genes)}")

        # -------------------------------------------------
        # 3. Knowledge scores
        # -------------------------------------------------
        wsem_scores = {g: float(W_semantic.get(g, 0.0)) for g in ppi_genes}
        wsem_norm = percentile_normalize_dict(wsem_scores)

        intent_scores = {}
        for g in ppi_genes:
            if g in gene_embeddings:
                intent_scores[g] = max(0.0, cosine_safe(gene_embeddings[g], intent_vec))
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
                params["alpha_wsem"] * wsem_norm.get(g, 0.0) +
                params["beta_intent"] * intent_norm.get(g, 0.0) +
                params["gamma_lit"] * lit_norm.get(g, 0.0) +
                params["eta_disease"] * disease_prior.get(g, 0.0)
            )

            if g in disease_related_genes:
                score += params["disease_bonus"]
            if g in trajectory_genes:
                score += params["trajectory_bonus"]

            knowledge_score_raw[g] = float(score)

        knowledge_score = percentile_normalize_dict(knowledge_score_raw)

        # -------------------------------------------------
        # 4. Topology scores
        # -------------------------------------------------
        print("[NodePriority-Agent] [Step 3] Computing topology scores...")

        degree_dict = dict(G.degree())
        degree_scores = {g: float(degree_dict.get(g, 0.0)) for g in ppi_genes}
        degree_norm = percentile_normalize_dict(degree_scores)

        betweenness_full = nx.betweenness_centrality(G, weight="weight", normalized=True)
        betweenness_scores = {g: float(betweenness_full.get(g, 0.0)) for g in ppi_genes}
        betweenness_norm = percentile_normalize_dict(betweenness_scores)

        core_number_full = nx.core_number(G)
        coreness_scores = {g: float(core_number_full.get(g, 0.0)) for g in ppi_genes}
        coreness_norm = percentile_normalize_dict(coreness_scores)

        pagerank_full = nx.pagerank(G, alpha=0.85, weight="weight")
        pagerank_scores = {g: float(pagerank_full.get(g, 0.0)) for g in ppi_genes}
        pagerank_norm = percentile_normalize_dict(pagerank_scores)

        topology_score_raw = {}
        for g in ppi_genes:
            score = (
                params["topo_degree_weight"] * degree_norm.get(g, 0.0) +
                params["topo_betweenness_weight"] * betweenness_norm.get(g, 0.0) +
                params["topo_coreness_weight"] * coreness_norm.get(g, 0.0) +
                params["topo_pagerank_weight"] * pagerank_norm.get(g, 0.0)
            )
            topology_score_raw[g] = float(score)

        topology_score = percentile_normalize_dict(topology_score_raw)

        # -------------------------------------------------
        # 5. Final priority
        # -------------------------------------------------
        final_priority_raw = {}
        for g in ppi_genes:
            score = (
                params["final_knowledge_weight"] * knowledge_score.get(g, 0.0) +
                params["final_topology_weight"] * topology_score.get(g, 0.0)
            )
            final_priority_raw[g] = float(score)

        final_priority = percentile_normalize_dict(final_priority_raw)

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
            ascending=False,
        ).reset_index(drop=True)

        n_total = len(node_df)
        n_high = max(1, int(np.ceil(n_total * params["high_seed_percent"])))
        n_secondary = max(n_high, int(np.ceil(n_total * params["secondary_seed_percent"])))

        high_conf_seeds = node_df.head(n_high)["gene"].tolist()
        secondary_seed_pool = node_df.iloc[n_high:n_secondary]["gene"].tolist()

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
            min_neighbor_support=params["min_neighbor_support"],
            min_edge_weight=params["min_edge_weight"],
            min_neighbor_priority=params["min_neighbor_priority"],
            min_neighbor_topology=params["min_neighbor_topology"],
        )

        core_ppi = ppi_df[
            ppi_df["gene1"].isin(expanded_nodes) &
            ppi_df["gene2"].isin(expanded_nodes)
        ].copy()

        core_ppi = deduplicate_undirected_edges(core_ppi, weight_col="weight")
        core_nodes = sorted(set(core_ppi["gene1"]) | set(core_ppi["gene2"]))

        print(f"[NodePriority-Agent] [Step 4] high seeds={len(high_conf_seeds)}")
        print(f"[NodePriority-Agent] [Step 4] final seed nodes={len(seed_nodes)}")
        print(f"[NodePriority-Agent] [Step 4] core nodes={len(core_nodes)}, core edges={len(core_ppi)}")

        # -------------------------------------------------
        # 6. Save outputs
        # -------------------------------------------------
        node_out = output_dir / "node_priority_main_scores.csv"
        high_seed_out = output_dir / "high_confidence_seeds.txt"
        secondary_seed_out = output_dir / "secondary_seed_pool.txt"
        final_seed_out = output_dir / "final_seed_nodes.txt"
        core_nodes_out = output_dir / "core_nodes_with_neighbors.txt"
        core_ppi_out = output_dir / "core_score700_edges.csv"
        summary_out = output_dir / "core_subnetwork_summary.json"

        node_df.to_csv(node_out, index=False, encoding="utf-8-sig")
        core_ppi.to_csv(core_ppi_out, index=False, encoding="utf-8-sig")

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

        summary = {
            "primary_ppi_file": str(ppi_file),
            "kagent_output_dir": str(kagent_output_dir),
            "num_primary_nodes": int(len(ppi_genes)),
            "num_primary_edges": int(len(ppi_df)),
            "num_high_confidence_seeds": int(len(high_conf_seeds)),
            "num_secondary_seed_pool": int(len(secondary_seed_pool)),
            "num_final_seed_nodes": int(len(seed_nodes)),
            "num_disease_related_genes": int(len(disease_related_genes)),
            "num_trajectory_genes": int(len(trajectory_genes)),
            "num_core_nodes": int(len(core_nodes)),
            "num_core_edges": int(len(core_ppi)),
            "params": params,
        }

        save_json(summary, summary_out)

        outputs = {
            "node_priority_output_dir": str(output_dir),
            "node_priority_score_file": str(node_out),
            "high_confidence_seed_file": str(high_seed_out),
            "secondary_seed_file": str(secondary_seed_out),
            "final_seed_file": str(final_seed_out),
            "core_nodes_file": str(core_nodes_out),
            "core_ppi_file": str(core_ppi_out),
            "summary_file": str(summary_out),
            "num_core_nodes": int(len(core_nodes)),
            "num_core_edges": int(len(core_ppi)),
        }

        print(
            f"[NodePriority-Agent] ✅ NodePriority-Agent 完成！"
            f"core_nodes={len(core_nodes)}, core_edges={len(core_ppi)}"
        )

        return AgentMessage(
            message_id=message.message_id,
            run_id=message.run_id,
            sender="NodePriority-Agent",
            receiver="DEWR-Agent",
            task_type=message.task_type,
            inputs=message.inputs,
            outputs=outputs,
            status="completed",
        )
