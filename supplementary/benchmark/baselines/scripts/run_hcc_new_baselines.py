#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Run additional HCC baseline module-detection methods.

Methods:
  - Louvain via igraph Graph.community_multilevel
  - MCL via a local Markov clustering implementation
  - ClusterONE via official cluster_one-1.0.jar

All outputs are written under bib-kmad/new_baseline/results and do not touch the
frozen A0-A6 ablation outputs.
"""
# --- K-MAD release: project-root resolution (added during packaging) -----------
import os as _os
PROJECT_ROOT = _os.environ.get('KMAD_PROJECT_ROOT', _os.path.abspath(
    _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')))
# -------------------------------------------------------------------------------

import argparse
import csv
import hashlib
import json
import os
import subprocess
from collections import defaultdict

import numpy as np
import pandas as pd
import igraph as ig


ROOT = PROJECT_ROOT
DEFAULT_INPUT = os.path.join(ROOT, "GSE63898_cirrhosis_hcc", "GSE63898_PPI_700.tsv")
DEFAULT_OUTPUT = os.path.join(ROOT, "bib-kmad", "new_baseline", "results")
DEFAULT_CLUSTERONE_JAR = os.path.join(
    ROOT, "bib-kmad", "new_baseline", "tools", "cluster_one-1.0.jar"
)

MIN_MODULE_SIZE = 3
MCL_INFLATION = 2.0
MCL_EXPANSION = 2
MCL_MAX_ITER = 100
MCL_PRUNE_THRESHOLD = 1e-6
MCL_CONVERGENCE_TOL = 1e-6


def ensure_dir(path):
    os.makedirs(path, exist_ok=True)


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def norm_gene(x):
    return str(x).replace("\ufeff", "").strip().upper()


def read_ppi(path):
    df = pd.read_csv(path, sep="\t")
    df.columns = [str(c).replace("\ufeff", "").strip() for c in df.columns]
    if "combined_score" not in df.columns:
        raise ValueError("Expected column combined_score in input PPI")
    df["gene1"] = df["gene1"].map(norm_gene)
    df["gene2"] = df["gene2"].map(norm_gene)
    df["combined_score"] = pd.to_numeric(df["combined_score"], errors="coerce")
    df = df.dropna(subset=["gene1", "gene2", "combined_score"])
    df = df[df["gene1"] != df["gene2"]].copy()
    df["g1"] = df[["gene1", "gene2"]].min(axis=1)
    df["g2"] = df[["gene1", "gene2"]].max(axis=1)
    df = (
        df.groupby(["g1", "g2"], as_index=False)["combined_score"]
        .max()
        .rename(columns={"g1": "gene1", "g2": "gene2"})
    )
    df["weight"] = df["combined_score"] / 1000.0
    return df[["gene1", "gene2", "combined_score", "weight"]]


def graph_from_edges(edges):
    tuples = list(edges[["gene1", "gene2", "weight"]].itertuples(index=False, name=None))
    graph = ig.Graph.TupleList(tuples, directed=False, weights=True)
    graph.es["weight"] = [float(w) for w in graph.es["weight"]]
    if graph.is_multiple():
        graph.simplify(combine_edges=max)
    return graph


def density(n_nodes, n_edges):
    if n_nodes <= 1:
        return 0.0
    return 2.0 * n_edges / (n_nodes * (n_nodes - 1))


def weighted_density(edge_weights, n_nodes):
    if n_nodes <= 1:
        return 0.0
    return float(np.sum(edge_weights)) / (n_nodes * (n_nodes - 1) / 2.0)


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


def standardize_modules(method, modules, graph, min_module_size):
    rows = []
    membership_rows = []
    assigned = set()
    name_to_vid = {graph.vs[i]["name"]: i for i in range(graph.vcount())}

    valid_modules = []
    for module in modules:
        genes = sorted(set(norm_gene(g) for g in module if norm_gene(g) in name_to_vid))
        if len(genes) >= min_module_size:
            valid_modules.append(genes)
    valid_modules = sorted(valid_modules, key=lambda g: (-len(g), g))

    for idx, genes in enumerate(valid_modules, start=1):
        module_id = "%s_module_%02d" % (method, idx)
        vids = [name_to_vid[g] for g in genes]
        subg = graph.subgraph(vids)
        weights = [float(w) for w in subg.es["weight"]]
        row = {
            "Method": method,
            "Module": module_id,
            "Num_Genes": subg.vcount(),
            "Num_Edges": subg.ecount(),
            "Internal_Density": density(subg.vcount(), subg.ecount()),
            "Mean_Edge_Weight": float(np.mean(weights)) if weights else 0.0,
            "Weighted_Density": weighted_density(weights, subg.vcount()),
            "Conductance": conductance_for_vertices(graph, vids),
            "Genes": ";".join(genes),
        }
        rows.append(row)
        for gene in genes:
            membership_rows.append(
                {
                    "Method": method,
                    "Module": module_id,
                    "Gene": gene,
                    "Status": "assigned",
                    "Module_Size": len(genes),
                }
            )
            assigned.add(gene)

    for gene in sorted(set(graph.vs["name"]) - assigned):
        membership_rows.append(
            {
                "Method": method,
                "Module": "UNASSIGNED",
                "Gene": gene,
                "Status": "unassigned",
                "Module_Size": 0,
            }
        )

    return pd.DataFrame(rows), pd.DataFrame(membership_rows)


def aggregate_metrics(method, module_df, graph, extra):
    assigned = set()
    for genes in module_df.get("Genes", []):
        assigned.update([g for g in str(genes).split(";") if g])
    row = {
        "Method": method,
        "Graph_Nodes": graph.vcount(),
        "Graph_Edges": graph.ecount(),
        "Graph_Density": density(graph.vcount(), graph.ecount()),
        "Total_Edge_Weight": float(sum(graph.es["weight"])),
        "Valid_Modules": int(len(module_df)),
        "Assigned_Genes": int(len(assigned)),
        "Unassigned_Genes": int(graph.vcount() - len(assigned)),
        "Gene_Coverage": float(len(assigned) / graph.vcount()) if graph.vcount() else 0.0,
        **extra,
    }
    if len(module_df) > 0:
        for col in [
            "Num_Genes",
            "Internal_Density",
            "Weighted_Density",
            "Conductance",
        ]:
            row["Mean_" + col] = float(module_df[col].mean())
            row["Median_" + col] = float(module_df[col].median())
    return pd.DataFrame([row])


def write_standard_outputs(method, edges, graph, module_df, membership_df, aggregate_df, manifest, output_root):
    out_dir = os.path.join(output_root, method)
    ensure_dir(out_dir)
    edges.to_csv(os.path.join(out_dir, "input_edges.csv"), index=False, encoding="utf-8-sig")
    module_df.to_csv(os.path.join(out_dir, "all_modules.csv"), index=False, encoding="utf-8-sig")
    membership_df.to_csv(os.path.join(out_dir, "gene_membership.csv"), index=False, encoding="utf-8-sig")
    aggregate_df.to_csv(os.path.join(out_dir, "aggregate_metrics.csv"), index=False, encoding="utf-8-sig")
    with open(os.path.join(out_dir, "run_manifest.json"), "w", encoding="utf-8") as handle:
        json.dump(manifest, handle, indent=2, ensure_ascii=False)
    return out_dir


def run_louvain(edges, graph, min_module_size, output_root, input_sha):
    method = "louvain"
    clustering = graph.community_multilevel(weights=graph.es["weight"])
    modules = [[graph.vs[v]["name"] for v in cluster] for cluster in clustering]
    module_df, membership_df = standardize_modules(method, modules, graph, min_module_size)
    modularity = float(clustering.modularity)
    aggregate_df = aggregate_metrics(
        method,
        module_df,
        graph,
        {
            "Algorithm": "igraph.community_multilevel",
            "Modularity": modularity,
            "Resolution": "not_applicable",
            "Seed": "not_exposed_by_igraph_community_multilevel",
            "Min_Module_Size": min_module_size,
        },
    )
    manifest = {
        "method": method,
        "algorithm": "Louvain multilevel modularity optimization",
        "implementation": "igraph.Graph.community_multilevel",
        "input_file_sha256": input_sha,
        "weights": "combined_score / 1000",
        "min_module_size": min_module_size,
        "seed": "not_exposed_by_igraph_community_multilevel",
    }
    return write_standard_outputs(method, edges, graph, module_df, membership_df, aggregate_df, manifest, output_root)


def run_mcl(edges, graph, min_module_size, output_root, input_sha):
    method = "mcl"
    genes = sorted(set(edges["gene1"]).union(set(edges["gene2"])))
    idx = {g: i for i, g in enumerate(genes)}
    n = len(genes)
    mat = np.zeros((n, n), dtype=float)
    for row in edges.itertuples(index=False):
        i = idx[row.gene1]
        j = idx[row.gene2]
        w = float(row.weight)
        mat[i, j] = max(mat[i, j], w)
        mat[j, i] = max(mat[j, i], w)
    np.fill_diagonal(mat, 1.0)
    mat = normalize_columns(mat)

    converged = False
    iterations = 0
    for it in range(1, MCL_MAX_ITER + 1):
        old = mat
        for _ in range(MCL_EXPANSION - 1):
            mat = np.dot(mat, mat)
        mat = np.power(mat, MCL_INFLATION)
        mat[mat < MCL_PRUNE_THRESHOLD] = 0.0
        mat = normalize_columns(mat)
        delta = float(np.max(np.abs(mat - old)))
        iterations = it
        if delta < MCL_CONVERGENCE_TOL:
            converged = True
            break

    attractors = np.where(np.diag(mat) > 0)[0]
    raw_modules = []
    for attractor in attractors:
        members = np.where(mat[attractor, :] > MCL_PRUNE_THRESHOLD)[0]
        if len(members) > 0:
            raw_modules.append([genes[i] for i in members])

    unique = {}
    for module in raw_modules:
        key = tuple(sorted(set(module)))
        unique[key] = list(key)
    modules = list(unique.values())

    module_df, membership_df = standardize_modules(method, modules, graph, min_module_size)
    aggregate_df = aggregate_metrics(
        method,
        module_df,
        graph,
        {
            "Algorithm": "local Markov clustering",
            "Inflation": MCL_INFLATION,
            "Expansion": MCL_EXPANSION,
            "Max_Iter": MCL_MAX_ITER,
            "Prune_Threshold": MCL_PRUNE_THRESHOLD,
            "Convergence_Tol": MCL_CONVERGENCE_TOL,
            "Converged": converged,
            "Iterations": iterations,
            "Min_Module_Size": min_module_size,
        },
    )
    manifest = {
        "method": method,
        "algorithm": "Markov Cluster Algorithm",
        "implementation": "local numpy implementation in run_hcc_new_baselines.py",
        "input_file_sha256": input_sha,
        "weights": "combined_score / 1000",
        "self_loop_weight": 1.0,
        "inflation": MCL_INFLATION,
        "expansion": MCL_EXPANSION,
        "max_iter": MCL_MAX_ITER,
        "prune_threshold": MCL_PRUNE_THRESHOLD,
        "convergence_tol": MCL_CONVERGENCE_TOL,
        "converged": converged,
        "iterations": iterations,
        "min_module_size": min_module_size,
    }
    return write_standard_outputs(method, edges, graph, module_df, membership_df, aggregate_df, manifest, output_root)


def normalize_columns(mat):
    colsum = mat.sum(axis=0)
    colsum[colsum == 0] = 1.0
    return mat / colsum


def write_clusterone_input(edges, path):
    with open(path, "w", encoding="utf-8") as handle:
        for row in edges.itertuples(index=False):
            handle.write("%s\t%s\t%.8f\n" % (row.gene1, row.gene2, float(row.weight)))


def parse_clusterone_csv(path):
    modules = []
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        reader = csv.DictReader(handle)
        if reader.fieldnames is None:
            return modules
        fields = {f.lower(): f for f in reader.fieldnames}
        members_field = None
        for key in ["members", "member names", "nodes", "proteins"]:
            if key in fields:
                members_field = fields[key]
                break
        if members_field is None:
            members_field = reader.fieldnames[-1]
        for row in reader:
            raw = row.get(members_field, "")
            genes = []
            for token in raw.replace(";", " ").replace(",", " ").split():
                gene = norm_gene(token)
                if gene:
                    genes.append(gene)
            if genes:
                modules.append(genes)
    return modules


def run_clusterone(edges, graph, min_module_size, output_root, input_sha, jar_path):
    method = "clusterone"
    out_dir = os.path.join(output_root, method)
    ensure_dir(out_dir)
    edge_list = os.path.join(out_dir, "clusterone_input_edge_list.txt")
    raw_csv = os.path.join(out_dir, "clusterone_raw_output.csv")
    write_clusterone_input(edges, edge_list)
    cmd = [
        "java",
        "-jar",
        jar_path,
        "-f",
        "edge_list",
        "-F",
        "csv",
        "-s",
        str(min_module_size),
        edge_list,
    ]
    proc = subprocess.run(cmd, check=True, capture_output=True, text=True)
    with open(raw_csv, "w", encoding="utf-8") as handle:
        handle.write(proc.stdout)
    with open(os.path.join(out_dir, "clusterone_stderr.log"), "w", encoding="utf-8") as handle:
        handle.write(proc.stderr)

    modules = parse_clusterone_csv(raw_csv)
    module_df, membership_df = standardize_modules(method, modules, graph, min_module_size)
    aggregate_df = aggregate_metrics(
        method,
        module_df,
        graph,
        {
            "Algorithm": "ClusterONE",
            "Jar": jar_path,
            "Output_Format": "csv",
            "Input_Format": "edge_list",
            "Min_Module_Size": min_module_size,
            "Min_Density": "ClusterONE_default_auto",
            "Max_Overlap": "ClusterONE_default",
            "Penalty": "ClusterONE_default",
        },
    )
    manifest = {
        "method": method,
        "algorithm": "ClusterONE",
        "implementation": "official cluster_one-1.0.jar",
        "jar_path": jar_path,
        "jar_sha256": sha256_file(jar_path),
        "input_file_sha256": input_sha,
        "weights": "combined_score / 1000",
        "command": cmd,
        "min_module_size": min_module_size,
        "min_density": "ClusterONE_default_auto",
        "max_overlap": "ClusterONE_default",
        "penalty": "ClusterONE_default",
    }
    return write_standard_outputs(method, edges, graph, module_df, membership_df, aggregate_df, manifest, output_root)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", default=DEFAULT_INPUT)
    parser.add_argument("--output-dir", default=DEFAULT_OUTPUT)
    parser.add_argument("--clusterone-jar", default=DEFAULT_CLUSTERONE_JAR)
    parser.add_argument("--min-module-size", type=int, default=MIN_MODULE_SIZE)
    args = parser.parse_args()

    ensure_dir(args.output_dir)
    edges = read_ppi(args.input)
    graph = graph_from_edges(edges)
    input_sha = sha256_file(args.input)

    if graph.vcount() != 352 or graph.ecount() != 1070:
        raise ValueError("Unexpected input graph scale: nodes=%s edges=%s" % (graph.vcount(), graph.ecount()))

    all_dirs = []
    all_dirs.append(run_louvain(edges, graph, args.min_module_size, args.output_dir, input_sha))
    all_dirs.append(run_mcl(edges, graph, args.min_module_size, args.output_dir, input_sha))
    all_dirs.append(run_clusterone(edges, graph, args.min_module_size, args.output_dir, input_sha, args.clusterone_jar))

    combined_modules = []
    combined_aggregates = []
    for out_dir in all_dirs:
        combined_modules.append(pd.read_csv(os.path.join(out_dir, "all_modules.csv")))
        combined_aggregates.append(pd.read_csv(os.path.join(out_dir, "aggregate_metrics.csv")))
    pd.concat(combined_modules, ignore_index=True).to_csv(
        os.path.join(args.output_dir, "new_baseline_all_modules.csv"),
        index=False,
        encoding="utf-8-sig",
    )
    pd.concat(combined_aggregates, ignore_index=True).to_csv(
        os.path.join(args.output_dir, "new_baseline_aggregate_metrics.csv"),
        index=False,
        encoding="utf-8-sig",
    )

    run_manifest = {
        "purpose": "Additional baseline methods for HCC candidate PPI",
        "input_file": args.input,
        "input_sha256": input_sha,
        "graph_nodes": graph.vcount(),
        "graph_edges": graph.ecount(),
        "edge_weight": "combined_score / 1000",
        "methods": ["louvain", "mcl", "clusterone"],
        "output_dirs": all_dirs,
    }
    with open(os.path.join(args.output_dir, "new_baseline_run_manifest.json"), "w", encoding="utf-8") as handle:
        json.dump(run_manifest, handle, indent=2, ensure_ascii=False)
    print("New baselines completed.")
    print("Output:", args.output_dir)


if __name__ == "__main__":
    main()
