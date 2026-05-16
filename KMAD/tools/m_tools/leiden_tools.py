# tools/magent_tools/leiden_tools.py
# -*- coding: utf-8 -*-

import os
import json
import numpy as np
import pandas as pd
import leidenalg


def safe_mkdir(path):
    os.makedirs(path, exist_ok=True)


def minmax_normalize(arr):
    arr = np.array(arr, dtype=float)
    if arr.size == 0:
        return arr
    if np.nanmax(arr) == np.nanmin(arr):
        return np.zeros_like(arr)
    return (arr - np.nanmin(arr)) / (np.nanmax(arr) - np.nanmin(arr))


def run_leiden_resolution_sweep(
    G,
    clipped_edges_df,
    delta_report,
    edge_evidence,
    gene_embeddings,
    W_semantic_node,
    intent_vec,
    resolution_list,
    output_dir,
    compute_module_features_fn,
    min_module_size=3,
    leiden_seed=42
):
    id2gene = {i: G.vs[i]["name"] for i in range(G.vcount())}

    all_module_rows = []
    cluster_proposals = []

    for resolution in resolution_list:
        res_tag = str(resolution).replace(".", "_")
        res_dir = os.path.join(output_dir, f"resolution_{res_tag}")
        safe_mkdir(res_dir)

        partition = leidenalg.find_partition(
            G,
            leidenalg.RBConfigurationVertexPartition,
            weights="weight",
            resolution_parameter=resolution,
            seed=leiden_seed
        )

        raw_module_count = len(partition)
        valid_module_count = 0
        module_summary_rows = []

        for i, cluster in enumerate(partition):
            genes = [id2gene[nid] for nid in cluster]
            if len(genes) < min_module_size:
                continue

            mod_name = f"Leiden_r{res_tag}_Module_{i+1}"
            mod_file_base = os.path.join(res_dir, mod_name)

            feat = compute_module_features_fn(
                module_genes=genes,
                all_edges_df=clipped_edges_df,
                delta_report=delta_report,
                edge_evidence=edge_evidence,
                gene_embeddings=gene_embeddings,
                W_semantic_node=W_semantic_node,
                intent_vec=intent_vec
            )

            valid_module_count += 1

            with open(mod_file_base + ".txt", "w", encoding="utf-8") as f:
                f.write("\n".join(sorted(genes)))

            mod_set = set(genes)
            mod_edges_df = clipped_edges_df[
                clipped_edges_df["gene1"].isin(mod_set) &
                clipped_edges_df["gene2"].isin(mod_set)
            ].copy()
            mod_edges_df.to_csv(mod_file_base + "_edges.csv", index=False)

            row = {
                "Resolution": resolution,
                "Module": mod_name,
                **feat,
                "Genes": ";".join(sorted(genes))
            }
            module_summary_rows.append(row)
            all_module_rows.append(row)

        res_summary_df = pd.DataFrame(module_summary_rows)
        res_summary_file = os.path.join(res_dir, f"leiden_resolution_{res_tag}_summary.csv")
        res_summary_df.to_csv(res_summary_file, index=False)

        proposal = {
            "sender": "M-Agent",
            "receiver": "E-Agent",
            "algorithm": "Leiden",
            "partition_type": "RBConfigurationVertexPartition",
            "resolution": resolution,
            "num_modules_raw": raw_module_count,
            "num_modules_valid": valid_module_count,
            "summary_file": os.path.basename(res_summary_file),
            "module_dir": res_dir,
            "weighted_edge_file": "filtered_edges.csv"
        }

        proposal_path = os.path.join(res_dir, f"Cluster_Proposal_resolution_{res_tag}.json")
        with open(proposal_path, "w", encoding="utf-8") as f:
            json.dump(proposal, f, indent=2, ensure_ascii=False)

        cluster_proposals.append(proposal)

    all_summary_df = pd.DataFrame(all_module_rows)
    all_summary_path = os.path.join(output_dir, "multi_resolution_module_summary.csv")
    all_summary_df.to_csv(all_summary_path, index=False)

    return all_summary_df, cluster_proposals


def select_best_resolution(
    all_summary_df,
    output_dir,
    weighted_density=0.30,
    semantic_cohesion=0.25,
    intent_alignment=0.20,
    evidence_edge_ratio=0.10,
    module_size_score=0.15
):
    if all_summary_df.empty:
        raise ValueError("没有任何有效 Leiden 模块，无法选择最佳 resolution")

    grouped = all_summary_df.groupby("Resolution").agg({
        "Weighted_Density": "mean",
        "Semantic_Cohesion": "mean",
        "Intent_Alignment": "mean",
        "Evidence_Edge_Ratio": "mean",
        "Num_Genes": "mean",
        "Module": "count"
    }).reset_index()

    grouped.rename(columns={"Module": "Num_Modules"}, inplace=True)

    grouped["Weighted_Density_norm"] = minmax_normalize(grouped["Weighted_Density"].values)
    grouped["Semantic_Cohesion_norm"] = minmax_normalize(grouped["Semantic_Cohesion"].values)
    grouped["Intent_Alignment_norm"] = minmax_normalize(grouped["Intent_Alignment"].values)
    grouped["Evidence_Edge_Ratio_norm"] = minmax_normalize(grouped["Evidence_Edge_Ratio"].values)
    grouped["Num_Genes_norm"] = minmax_normalize(grouped["Num_Genes"].values)

    grouped["Resolution_Score"] = (
        weighted_density * grouped["Weighted_Density_norm"] +
        semantic_cohesion * grouped["Semantic_Cohesion_norm"] +
        intent_alignment * grouped["Intent_Alignment_norm"] +
        evidence_edge_ratio * grouped["Evidence_Edge_Ratio_norm"] +
        module_size_score * grouped["Num_Genes_norm"]
    )

    grouped = grouped.sort_values("Resolution_Score", ascending=False)
    grouped.to_csv(os.path.join(output_dir, "resolution_ranking.csv"), index=False)

    best_resolution = grouped.iloc[0]["Resolution"]
    return best_resolution, grouped

# ============================================================
# Agent-callable wrapper
# ============================================================

def _normalize_gene_for_runner(g):
    if pd.isna(g):
        return ""
    return str(g).replace("\ufeff", "").strip().upper()


def _compute_density_for_runner(n_nodes, n_edges):
    if n_nodes <= 1:
        return 0.0
    return 2.0 * n_edges / (n_nodes * (n_nodes - 1))


def _default_compute_module_features(
    module_genes,
    all_edges_df,
    delta_report=None,
    edge_evidence=None,
    gene_embeddings=None,
    W_semantic_node=None,
    intent_vec=None
):
    """
    Lightweight fallback module feature function.

    This is used when M-Agent runs Leiden before the full E-Agent feature
    system is connected. It computes basic topology features and fills
    semantic/evidence fields with safe defaults.

    Later, this can be replaced by the richer feature function from
    tools/m_tools/feature_tools.py or E-Agent tools.
    """
    module_genes = sorted(set(module_genes))
    mod_set = set(module_genes)

    sub_edges = all_edges_df[
        all_edges_df["gene1"].isin(mod_set) &
        all_edges_df["gene2"].isin(mod_set)
    ].copy()

    n_genes = len(module_genes)
    n_edges = len(sub_edges)
    density = _compute_density_for_runner(n_genes, n_edges)

    if n_edges > 0 and "weight" in sub_edges.columns:
        mean_w = float(pd.to_numeric(sub_edges["weight"], errors="coerce").fillna(0).mean())
        weighted_density = float(sub_edges["weight"].sum() / (n_genes * (n_genes - 1) / 2.0)) if n_genes > 1 else 0.0
    else:
        mean_w = 0.0
        weighted_density = 0.0

    # optional node semantic summary
    if W_semantic_node:
        vals = [float(W_semantic_node.get(g, 0.0)) for g in module_genes]
        mean_node_semantic = float(np.mean(vals)) if vals else 0.0
    else:
        mean_node_semantic = 0.0

    return {
        "Num_Genes": int(n_genes),
        "Num_Edges": int(n_edges),
        "Pair_Density": float(density),
        "Weighted_Density": float(weighted_density),
        "Mean_Edge_Weight": float(mean_w),

        # placeholders compatible with select_best_resolution
        "Semantic_Cohesion": float(mean_node_semantic),
        "Intent_Alignment": 0.0,
        "Evidence_Edge_Ratio": 0.0,
    }


def _build_igraph_from_edge_file(input_edge_file, weight_col="W_final"):
    """
    Read edge table and build igraph weighted graph.

    Expected columns:
      gene1, gene2, weight_col

    The output DataFrame always contains:
      gene1, gene2, weight
    so it is compatible with run_leiden_resolution_sweep().
    """
    if not os.path.exists(input_edge_file):
        raise FileNotFoundError(f"input_edge_file not found: {input_edge_file}")

    df = pd.read_csv(input_edge_file)
    df.columns = [str(c).strip() for c in df.columns]

    required_cols = {"gene1", "gene2", weight_col}
    if not required_cols.issubset(set(df.columns)):
        raise ValueError(
            f"input edge file requires columns {required_cols}, "
            f"but got columns={list(df.columns)}"
        )

    df["gene1"] = df["gene1"].map(_normalize_gene_for_runner)
    df["gene2"] = df["gene2"].map(_normalize_gene_for_runner)
    df[weight_col] = pd.to_numeric(df[weight_col], errors="coerce")

    df = df.dropna(subset=["gene1", "gene2", weight_col]).copy()
    df = df[(df["gene1"] != "") & (df["gene2"] != "")].copy()
    df = df[df["gene1"] != df["gene2"]].copy()

    # undirected dedup: keep max weight
    df["g1"] = df[["gene1", "gene2"]].min(axis=1)
    df["g2"] = df[["gene1", "gene2"]].max(axis=1)

    df = (
        df.groupby(["g1", "g2"], as_index=False)[weight_col]
          .max()
          .rename(columns={"g1": "gene1", "g2": "gene2"})
    )

    df = df.rename(columns={weight_col: "weight"})
    df["weight"] = pd.to_numeric(df["weight"], errors="coerce").fillna(0.0)
    df = df[df["weight"] > 0].copy()

    if df.empty:
        raise ValueError("No valid edges remained after preprocessing.")

    import igraph as ig

    edge_tuples = list(df[["gene1", "gene2", "weight"]].itertuples(index=False, name=None))
    G = ig.Graph.TupleList(edge_tuples, directed=False, weights=True)
    G.es["weight"] = [float(w) for w in G.es["weight"]]

    if G.is_multiple():
        G.simplify(combine_edges=max)

    return G, df


def run_leiden(config):
    """
    Agent-callable M-Agent Leiden wrapper.

    Required config:
      - input_edge_file
      - output_dir

    Optional config:
      - resolution_list
      - min_module_size
      - leiden_seed
      - weight_col
      - compute_module_features_fn
      - delta_report
      - edge_evidence
      - gene_embeddings
      - W_semantic_node
      - intent_vec
      - select_best
    """
    input_edge_file = config["input_edge_file"]
    output_dir = config["output_dir"]

    resolution_list = config.get(
        "resolution_list",
        [0.6, 0.8, 1.0, 1.2, 1.5, 1.8, 2.0]
    )
    min_module_size = int(config.get("min_module_size", 3))
    leiden_seed = int(config.get("leiden_seed", 42))
    weight_col = config.get("weight_col", "W_final")
    select_best = bool(config.get("select_best", False))

    safe_mkdir(output_dir)

    print("=" * 80)
    print("M-Agent run_leiden(config)")
    print("=" * 80)
    print(f"input_edge_file : {input_edge_file}")
    print(f"output_dir      : {output_dir}")
    print(f"weight_col      : {weight_col}")
    print(f"resolution_list : {resolution_list}")
    print(f"min_module_size : {min_module_size}")
    print(f"leiden_seed     : {leiden_seed}")

    G, clipped_edges_df = _build_igraph_from_edge_file(
        input_edge_file=input_edge_file,
        weight_col=weight_col
    )

    compute_fn = config.get("compute_module_features_fn", _default_compute_module_features)

    all_summary_df, cluster_proposals = run_leiden_resolution_sweep(
        G=G,
        clipped_edges_df=clipped_edges_df,
        delta_report=config.get("delta_report", {}),
        edge_evidence=config.get("edge_evidence", {}),
        gene_embeddings=config.get("gene_embeddings", {}),
        W_semantic_node=config.get("W_semantic_node", {}),
        intent_vec=config.get("intent_vec", None),
        resolution_list=resolution_list,
        output_dir=output_dir,
        compute_module_features_fn=compute_fn,
        min_module_size=min_module_size,
        leiden_seed=leiden_seed
    )

    all_summary_path = os.path.join(output_dir, "multi_resolution_module_summary.csv")

    best_resolution = None
    resolution_ranking_file = None

    if select_best and not all_summary_df.empty:
        best_resolution, ranking_df = select_best_resolution(
            all_summary_df=all_summary_df,
            output_dir=output_dir
        )
        resolution_ranking_file = os.path.join(output_dir, "resolution_ranking.csv")

    result = {
        "status": "completed",
        "algorithm": "Leiden",
        "input_edge_file": input_edge_file,
        "output_dir": output_dir,
        "multi_resolution_summary_file": all_summary_path,
        "num_modules_total": int(len(all_summary_df)),
        "num_graph_nodes": int(G.vcount()),
        "num_graph_edges": int(G.ecount()),
        "resolution_list": resolution_list,
        "min_module_size": min_module_size,
        "leiden_seed": leiden_seed,
        "weight_col": weight_col,
        "cluster_proposals": cluster_proposals,
        "best_resolution": None if best_resolution is None else float(best_resolution),
        "resolution_ranking_file": resolution_ranking_file,
    }

    result_file = os.path.join(output_dir, "magent_leiden_result.json")
    with open(result_file, "w", encoding="utf-8") as f:
        json.dump(result, f, indent=2, ensure_ascii=False)

    result["result_file"] = result_file

    print("=" * 80)
    print("M-Agent run_leiden(config) finished.")
    print(f"[SAVE] {all_summary_path}")
    print(f"[SAVE] {result_file}")
    print("=" * 80)

    return result
