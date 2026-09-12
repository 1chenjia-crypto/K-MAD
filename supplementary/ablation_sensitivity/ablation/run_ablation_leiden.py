#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Controlled K-MAD component ablation for Reviewer 2 Major Concern 3.

This script is intentionally independent from the original KMAP/KMAP_multiagent
pipeline. It reads frozen manuscript-aligned inputs and writes all new outputs
under bib-kmad/results/ablation.
"""
# --- K-MAD release: project-root resolution (added during packaging) -----------
import os as _os
PROJECT_ROOT = _os.environ.get('KMAD_PROJECT_ROOT', _os.path.abspath(
    _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')))
# -------------------------------------------------------------------------------

import argparse
import json
import math
import os
from collections import defaultdict

import numpy as np
import pandas as pd

try:
    import igraph as ig
    import leidenalg
except ImportError as exc:
    raise SystemExit(
        "Missing Leiden dependencies. Please run this script in an environment "
        "with python-igraph and leidenalg installed.\nOriginal error: %s" % exc
    )


ROOT = PROJECT_ROOT
DEFAULT_OUTPUT = os.path.join(ROOT, "bib-kmad", "results", "ablation")

ORIGINAL_PPI = os.path.join(ROOT, "GSE63898_cirrhosis_hcc", "GSE63898_PPI_700.tsv")
CORE_PPI = os.path.join(
    ROOT,
    "runs",
    "GSE63898",
    "node_subnetwork_from_score700_result_main",
    "core_score700_edges.csv",
)
DEWR_EDGES = os.path.join(
    ROOT,
    "runs",
    "GSE63898",
    "DEWR_result_main",
    "dewr_main_reconstructed_edges.csv",
)
DEWR_CONFIG = os.path.join(
    ROOT,
    "runs",
    "GSE63898",
    "DEWR_result_main",
    "dewr_main_config.json",
)

RESOLUTIONS = [0.6, 0.8, 1.0, 1.2, 1.5, 1.8, 2.0, 2.2, 2.5]
SEEDS = [42]
MIN_MODULE_SIZE = 3


def ensure_dir(path):
    os.makedirs(path, exist_ok=True)


def norm_gene(x):
    return str(x).replace("\ufeff", "").strip().upper()


def minmax(values):
    arr = np.asarray(values, dtype=float)
    if arr.size == 0:
        return arr
    lo = np.nanmin(arr)
    hi = np.nanmax(arr)
    if not np.isfinite(lo) or not np.isfinite(hi) or hi == lo:
        return np.zeros_like(arr)
    return (arr - lo) / (hi - lo)


def percentile_clip_minmax(values, lo_pct=1.0, hi_pct=99.0):
    arr = np.asarray(values, dtype=float)
    if arr.size == 0:
        return arr
    lo = np.nanpercentile(arr, lo_pct)
    hi = np.nanpercentile(arr, hi_pct)
    clipped = np.clip(arr, lo, hi)
    return minmax(clipped)


def density(n_nodes, n_edges):
    if n_nodes <= 1:
        return 0.0
    return 2.0 * n_edges / (n_nodes * (n_nodes - 1))


def weighted_density(edge_weights, n_nodes):
    if n_nodes <= 1:
        return 0.0
    return float(np.sum(edge_weights)) / (n_nodes * (n_nodes - 1) / 2.0)


def read_original_ppi(path):
    df = pd.read_csv(path, sep="\t")
    df.columns = [str(c).strip().replace("\ufeff", "") for c in df.columns]
    score_col = "combined_score"
    if score_col not in df.columns:
        raise ValueError("Original PPI must contain combined_score")
    df = df.rename(columns={score_col: "score"})
    df["gene1"] = df["gene1"].map(norm_gene)
    df["gene2"] = df["gene2"].map(norm_gene)
    df["score"] = pd.to_numeric(df["score"], errors="coerce")
    df["weight"] = df["score"] / 1000.0
    return clean_edges(df[["gene1", "gene2", "score", "weight"]], "weight")


def read_core_ppi(path):
    df = pd.read_csv(path)
    df.columns = [str(c).strip().replace("\ufeff", "") for c in df.columns]
    if "combined_score" in df.columns and "score" not in df.columns:
        df = df.rename(columns={"combined_score": "score"})
    df["gene1"] = df["gene1"].map(norm_gene)
    df["gene2"] = df["gene2"].map(norm_gene)
    df["score"] = pd.to_numeric(df["score"], errors="coerce")
    if "weight" not in df.columns:
        df["weight"] = df["score"] / 1000.0
    df["weight"] = pd.to_numeric(df["weight"], errors="coerce")
    return clean_edges(df[["gene1", "gene2", "score", "weight"]], "weight")


def read_dewr(path):
    df = pd.read_csv(path)
    df.columns = [str(c).strip().replace("\ufeff", "") for c in df.columns]
    df["gene1"] = df["gene1"].map(norm_gene)
    df["gene2"] = df["gene2"].map(norm_gene)
    numeric_cols = [
        "score",
        "weight",
        "S_topo_norm",
        "S_semantic_prior",
        "S_semantic_final",
        "intent_bonus_norm",
        "node_semantic_bonus_norm",
        "W_shared_neighbor",
        "low_evidence_penalty",
        "W_final",
    ]
    for col in numeric_cols:
        if col in df.columns:
            df[col] = pd.to_numeric(df[col], errors="coerce")
    return df


def clean_edges(df, weight_col):
    out = df.copy()
    out["gene1"] = out["gene1"].map(norm_gene)
    out["gene2"] = out["gene2"].map(norm_gene)
    out[weight_col] = pd.to_numeric(out[weight_col], errors="coerce")
    out = out.dropna(subset=["gene1", "gene2", weight_col])
    out = out[out["gene1"] != out["gene2"]].copy()
    out["g1"] = out[["gene1", "gene2"]].min(axis=1)
    out["g2"] = out[["gene1", "gene2"]].max(axis=1)
    keep_cols = ["g1", "g2", weight_col]
    if "score" in out.columns:
        keep_cols.append("score")
    out = out[keep_cols]
    agg = {weight_col: "max"}
    if "score" in out.columns:
        agg["score"] = "max"
    out = out.groupby(["g1", "g2"], as_index=False).agg(agg)
    out = out.rename(columns={"g1": "gene1", "g2": "gene2", weight_col: "weight"})
    out["weight"] = out["weight"].clip(lower=0.0)
    return out[["gene1", "gene2", "weight"] + (["score"] if "score" in out.columns else [])]


def dewr_weighted_edges(dewr, weight_col, normalize=False):
    df = dewr[["gene1", "gene2", weight_col]].copy()
    if normalize:
        df[weight_col] = percentile_clip_minmax(df[weight_col].values)
    return clean_edges(df, weight_col)


def no_propagation_fusion(dewr, cfg):
    required = [
        "S_topo_norm",
        "S_semantic_prior",
        "intent_bonus_norm",
        "node_semantic_bonus_norm",
        "W_shared_neighbor",
        "low_evidence_penalty",
    ]
    missing = [c for c in required if c not in dewr.columns]
    if missing:
        raise ValueError("Missing columns for no-propagation fusion: %s" % missing)
    raw = (
        float(cfg["LAMBDA_TOPO"]) * dewr["S_topo_norm"].fillna(0.0).values
        + float(cfg["LAMBDA_SEM"]) * dewr["S_semantic_prior"].fillna(0.0).values
        + float(cfg["LAMBDA_INTENT"]) * dewr["intent_bonus_norm"].fillna(0.0).values
        + float(cfg["LAMBDA_NODE_SEM"]) * dewr["node_semantic_bonus_norm"].fillna(0.0).values
        + float(cfg["LAMBDA_SHARED"]) * dewr["W_shared_neighbor"].fillna(0.0).values
        - dewr["low_evidence_penalty"].fillna(0.0).values
    )
    tmp = dewr[["gene1", "gene2"]].copy()
    tmp["W_no_propagation_fusion"] = percentile_clip_minmax(raw)
    return clean_edges(tmp, "W_no_propagation_fusion")


def build_ablation_edges(cfg):
    original = read_original_ppi(ORIGINAL_PPI)
    core = read_core_ppi(CORE_PPI)
    dewr = read_dewr(DEWR_EDGES)

    ablations = []
    ablations.append(
        (
            "A0_original_ppi_leiden",
            "Original DEG-PPI network with STRING confidence-derived weights; no node-priority, no DEWR.",
            original,
        )
    )
    ablations.append(
        (
            "A1_node_priority_only",
            "Node-priority core network with original STRING confidence-derived weights; no DEWR.",
            core,
        )
    )
    ablations.append(
        (
            "A2_topology_only_dewr",
            "Node-priority core represented by DEWR topology score S_topo_norm only.",
            dewr_weighted_edges(dewr, "S_topo_norm", normalize=False),
        )
    )
    ablations.append(
        (
            "A3_semantic_prior_only",
            "Node-priority core represented by K-Agent semantic prior S_semantic_prior only.",
            dewr_weighted_edges(dewr, "S_semantic_prior", normalize=True),
        )
    )
    ablations.append(
        (
            "A4_topology_semantic_no_propagation",
            "DEWR fusion using S_semantic_prior instead of propagated S_semantic_final.",
            no_propagation_fusion(dewr, cfg),
        )
    )
    ablations.append(
        (
            "A5_semantic_propagation_only",
            "Node-priority core represented by embedding-derived top-k propagated semantic score S_semantic_final only.",
            dewr_weighted_edges(dewr, "S_semantic_final", normalize=True),
        )
    )
    ablations.append(
        (
            "A6_full_kmad",
            "Full manuscript-aligned K-MAD edge weights W_final.",
            dewr_weighted_edges(dewr, "W_final", normalize=False),
        )
    )
    return ablations


def graph_from_edges(edges):
    tuples = list(edges[["gene1", "gene2", "weight"]].itertuples(index=False, name=None))
    graph = ig.Graph.TupleList(tuples, directed=False, weights=True)
    graph.es["weight"] = [float(w) for w in graph.es["weight"]]
    if graph.is_multiple():
        graph.simplify(combine_edges=max)
    return graph


def conductance_for_vertices(graph, vertices):
    vertex_set = set(vertices)
    internal = 0.0
    cut = 0.0
    for edge in graph.es:
        s, t = edge.tuple
        w = float(edge["weight"])
        s_in = s in vertex_set
        t_in = t in vertex_set
        if s_in and t_in:
            internal += w
        elif s_in or t_in:
            cut += w
    volume = 2.0 * internal + cut
    rest_volume = 2.0 * (sum(graph.es["weight"]) - internal) + cut
    denom = min(volume, rest_volume)
    if denom <= 0:
        return 0.0
    return float(cut / denom)


def run_leiden_for_ablation(name, desc, edges, output_dir, resolutions, seeds, min_module_size):
    ab_dir = os.path.join(output_dir, name)
    ensure_dir(ab_dir)
    edge_file = os.path.join(ab_dir, "input_edges.csv")
    edges.to_csv(edge_file, index=False, encoding="utf-8-sig")

    graph = graph_from_edges(edges)
    total_weight = float(sum(graph.es["weight"]))

    all_module_rows = []
    aggregate_rows = []
    membership_rows = []

    for seed in seeds:
        for resolution in resolutions:
            partition = leidenalg.find_partition(
                graph,
                leidenalg.RBConfigurationVertexPartition,
                weights=graph.es["weight"],
                resolution_parameter=float(resolution),
                seed=int(seed),
            )
            valid = []
            for cid, cluster in enumerate(partition):
                if len(cluster) >= min_module_size:
                    valid.append((cid, list(cluster)))

            valid = sorted(valid, key=lambda x: (-len(x[1]), x[0]))
            modularity = float(graph.modularity(partition.membership, weights=graph.es["weight"]))

            for rank, (cid, cluster) in enumerate(valid, start=1):
                genes = sorted(graph.vs[v]["name"] for v in cluster)
                subg = graph.subgraph(cluster)
                n_nodes = subg.vcount()
                n_edges = subg.ecount()
                weights = [float(w) for w in subg.es["weight"]]
                mean_w = float(np.mean(weights)) if weights else 0.0
                module_name = "seed%s_r%s_module_%02d" % (
                    seed,
                    str(resolution).replace(".", "_"),
                    rank,
                )
                row = {
                    "Ablation": name,
                    "Description": desc,
                    "Seed": seed,
                    "Resolution": resolution,
                    "Module": module_name,
                    "Raw_Cluster_ID": cid,
                    "Num_Genes": n_nodes,
                    "Num_Edges": n_edges,
                    "Internal_Density": density(n_nodes, n_edges),
                    "Mean_Edge_Weight": mean_w,
                    "Weighted_Density": weighted_density(weights, n_nodes),
                    "Conductance": conductance_for_vertices(graph, cluster),
                    "Genes": ";".join(genes),
                }
                all_module_rows.append(row)
                for gene in genes:
                    membership_rows.append(
                        {
                            "Ablation": name,
                            "Seed": seed,
                            "Resolution": resolution,
                            "Module": module_name,
                            "Gene": gene,
                        }
                    )

            module_df = pd.DataFrame([r for r in all_module_rows if r["Seed"] == seed and r["Resolution"] == resolution])
            agg = {
                "Ablation": name,
                "Description": desc,
                "Seed": seed,
                "Resolution": resolution,
                "Graph_Nodes": graph.vcount(),
                "Graph_Edges": graph.ecount(),
                "Graph_Density": density(graph.vcount(), graph.ecount()),
                "Total_Edge_Weight": total_weight,
                "Raw_Clusters": len(partition),
                "Valid_Modules": len(valid),
                "Modularity": modularity,
            }
            if not module_df.empty:
                agg.update(
                    {
                        "Mean_Module_Size": float(module_df["Num_Genes"].mean()),
                        "Median_Module_Size": float(module_df["Num_Genes"].median()),
                        "Mean_Internal_Density": float(module_df["Internal_Density"].mean()),
                        "Median_Internal_Density": float(module_df["Internal_Density"].median()),
                        "Mean_Weighted_Density": float(module_df["Weighted_Density"].mean()),
                        "Median_Weighted_Density": float(module_df["Weighted_Density"].median()),
                        "Mean_Conductance": float(module_df["Conductance"].mean()),
                        "Median_Conductance": float(module_df["Conductance"].median()),
                    }
                )
            aggregate_rows.append(agg)

    pd.DataFrame(all_module_rows).to_csv(
        os.path.join(ab_dir, "all_modules.csv"), index=False, encoding="utf-8-sig"
    )
    pd.DataFrame(membership_rows).to_csv(
        os.path.join(ab_dir, "gene_membership.csv"), index=False, encoding="utf-8-sig"
    )
    pd.DataFrame(aggregate_rows).to_csv(
        os.path.join(ab_dir, "aggregate_metrics.csv"), index=False, encoding="utf-8-sig"
    )
    return all_module_rows, aggregate_rows


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output-dir", default=DEFAULT_OUTPUT)
    parser.add_argument("--resolutions", default=",".join(str(x) for x in RESOLUTIONS))
    parser.add_argument("--seeds", default=",".join(str(x) for x in SEEDS))
    parser.add_argument("--min-module-size", type=int, default=MIN_MODULE_SIZE)
    args = parser.parse_args()

    ensure_dir(args.output_dir)
    resolutions = [float(x) for x in args.resolutions.split(",") if x.strip()]
    seeds = [int(x) for x in args.seeds.split(",") if x.strip()]

    with open(DEWR_CONFIG, "r", encoding="utf-8") as handle:
        cfg = json.load(handle)

    ablations = build_ablation_edges(cfg)

    all_modules = []
    all_aggregates = []
    manifest = {
        "purpose": "Controlled component ablation for K-MAD revision",
        "input_files": {
            "original_ppi": ORIGINAL_PPI,
            "node_priority_core_ppi": CORE_PPI,
            "dewr_edges": DEWR_EDGES,
            "dewr_config": DEWR_CONFIG,
        },
        "leiden": {
            "package": "leidenalg",
            "partition": "RBConfigurationVertexPartition",
            "resolutions": resolutions,
            "seeds": seeds,
            "min_module_size": args.min_module_size,
        },
        "ablation_definitions": [],
    }

    for name, desc, edges in ablations:
        manifest["ablation_definitions"].append(
            {
                "name": name,
                "description": desc,
                "num_edges": int(len(edges)),
                "num_nodes": int(len(set(edges["gene1"]).union(set(edges["gene2"])))),
            }
        )
        module_rows, aggregate_rows = run_leiden_for_ablation(
            name=name,
            desc=desc,
            edges=edges,
            output_dir=args.output_dir,
            resolutions=resolutions,
            seeds=seeds,
            min_module_size=args.min_module_size,
        )
        all_modules.extend(module_rows)
        all_aggregates.extend(aggregate_rows)

    pd.DataFrame(all_modules).to_csv(
        os.path.join(args.output_dir, "ablation_all_modules.csv"),
        index=False,
        encoding="utf-8-sig",
    )
    pd.DataFrame(all_aggregates).to_csv(
        os.path.join(args.output_dir, "ablation_aggregate_metrics.csv"),
        index=False,
        encoding="utf-8-sig",
    )
    with open(os.path.join(args.output_dir, "ablation_manifest.json"), "w", encoding="utf-8") as handle:
        json.dump(manifest, handle, indent=2, ensure_ascii=False)

    print("Ablation completed.")
    print("Output:", args.output_dir)


if __name__ == "__main__":
    main()
