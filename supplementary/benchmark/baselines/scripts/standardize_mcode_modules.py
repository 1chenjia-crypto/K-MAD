#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""Standardize user-provided Cytoscape MCODE module gene lists."""
# --- K-MAD release: project-root resolution (added during packaging) -----------
import os as _os
PROJECT_ROOT = _os.environ.get('KMAD_PROJECT_ROOT', _os.path.abspath(
    _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')))
# -------------------------------------------------------------------------------

import argparse
import hashlib
import json
import os

import numpy as np
import pandas as pd
import igraph as ig


ROOT = PROJECT_ROOT
DEFAULT_INPUT = os.path.join(ROOT, "GSE63898_cirrhosis_hcc", "GSE63898_PPI_700.tsv")
DEFAULT_MCODE_DIR = os.path.join(ROOT, "bib-kmad", "benchmark", "cirrhosis-hcc", "mcode")
DEFAULT_OUTPUT = os.path.join(ROOT, "bib-kmad", "new_baseline", "results", "mcode")
MIN_MODULE_SIZE = 3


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


def read_mcode_modules(mcode_dir):
    modules = []
    source_files = []
    for name in sorted(os.listdir(mcode_dir)):
        path = os.path.join(mcode_dir, name)
        if not os.path.isfile(path):
            continue
        genes = []
        with open(path, "r", encoding="utf-8", errors="replace") as handle:
            for line in handle:
                gene = norm_gene(line)
                if gene:
                    genes.append(gene)
        if genes:
            modules.append((name, sorted(set(genes))))
            source_files.append({"file": path, "sha256": sha256_file(path), "num_genes": len(set(genes))})
    return modules, source_files


def standardize_modules(modules, graph, min_module_size):
    name_to_vid = {graph.vs[i]["name"]: i for i in range(graph.vcount())}
    rows = []
    membership_rows = []
    assigned = set()
    dropped = []

    for idx, (source_name, genes) in enumerate(modules, start=1):
        valid_genes = [g for g in genes if g in name_to_vid]
        missing = sorted(set(genes) - set(valid_genes))
        if len(valid_genes) < min_module_size:
            dropped.append({"source_module": source_name, "reason": "below_min_module_size_or_missing", "genes": ";".join(genes)})
            continue
        module_id = "mcode_module_%02d" % idx
        vids = [name_to_vid[g] for g in valid_genes]
        subg = graph.subgraph(vids)
        weights = [float(w) for w in subg.es["weight"]]
        rows.append(
            {
                "Method": "mcode",
                "Module": module_id,
                "Source_Module": source_name,
                "Num_Genes": subg.vcount(),
                "Num_Edges": subg.ecount(),
                "Internal_Density": density(subg.vcount(), subg.ecount()),
                "Mean_Edge_Weight": float(np.mean(weights)) if weights else 0.0,
                "Weighted_Density": weighted_density(weights, subg.vcount()),
                "Conductance": conductance_for_vertices(graph, vids),
                "Missing_Input_Genes": ";".join(missing),
                "Genes": ";".join(sorted(valid_genes)),
            }
        )
        for gene in sorted(valid_genes):
            membership_rows.append(
                {
                    "Method": "mcode",
                    "Module": module_id,
                    "Gene": gene,
                    "Status": "assigned",
                    "Module_Size": len(valid_genes),
                }
            )
            assigned.add(gene)

    for gene in sorted(set(graph.vs["name"]) - assigned):
        membership_rows.append(
            {
                "Method": "mcode",
                "Module": "UNASSIGNED",
                "Gene": gene,
                "Status": "unassigned",
                "Module_Size": 0,
            }
        )
    return pd.DataFrame(rows), pd.DataFrame(membership_rows), pd.DataFrame(dropped)


def aggregate(module_df, graph):
    assigned = set()
    for genes in module_df.get("Genes", []):
        assigned.update([g for g in str(genes).split(";") if g])
    row = {
        "Method": "mcode",
        "Graph_Nodes": graph.vcount(),
        "Graph_Edges": graph.ecount(),
        "Graph_Density": density(graph.vcount(), graph.ecount()),
        "Total_Edge_Weight": float(sum(graph.es["weight"])),
        "Valid_Modules": int(len(module_df)),
        "Assigned_Genes": int(len(assigned)),
        "Unassigned_Genes": int(graph.vcount() - len(assigned)),
        "Gene_Coverage": float(len(assigned) / graph.vcount()) if graph.vcount() else 0.0,
        "Algorithm": "Cytoscape MCODE plugin",
        "Parameter_Set": "user_reported_default_recommended_settings",
        "Min_Module_Size": MIN_MODULE_SIZE,
    }
    if len(module_df) > 0:
        for col in ["Num_Genes", "Internal_Density", "Weighted_Density", "Conductance"]:
            row["Mean_" + col] = float(module_df[col].mean())
            row["Median_" + col] = float(module_df[col].median())
    return pd.DataFrame([row])


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", default=DEFAULT_INPUT)
    parser.add_argument("--mcode-dir", default=DEFAULT_MCODE_DIR)
    parser.add_argument("--output-dir", default=DEFAULT_OUTPUT)
    parser.add_argument("--min-module-size", type=int, default=MIN_MODULE_SIZE)
    args = parser.parse_args()

    ensure_dir(args.output_dir)
    edges = read_ppi(args.input)
    graph = graph_from_edges(edges)
    if graph.vcount() != 352 or graph.ecount() != 1070:
        raise ValueError("Unexpected input graph scale: nodes=%s edges=%s" % (graph.vcount(), graph.ecount()))

    modules, source_files = read_mcode_modules(args.mcode_dir)
    module_df, membership_df, dropped_df = standardize_modules(modules, graph, args.min_module_size)
    aggregate_df = aggregate(module_df, graph)

    edges.to_csv(os.path.join(args.output_dir, "input_edges.csv"), index=False, encoding="utf-8-sig")
    module_df.to_csv(os.path.join(args.output_dir, "all_modules.csv"), index=False, encoding="utf-8-sig")
    membership_df.to_csv(os.path.join(args.output_dir, "gene_membership.csv"), index=False, encoding="utf-8-sig")
    aggregate_df.to_csv(os.path.join(args.output_dir, "aggregate_metrics.csv"), index=False, encoding="utf-8-sig")
    dropped_df.to_csv(os.path.join(args.output_dir, "dropped_modules.csv"), index=False, encoding="utf-8-sig")

    manifest = {
        "method": "mcode",
        "algorithm": "Cytoscape MCODE plugin",
        "implementation": "Cytoscape MCODE plugin; user reported default/recommended settings",
        "parameter_status": "reported_default_recommended_settings; exact plugin version and parameters require manual verification",
        "input_file": args.input,
        "input_sha256": sha256_file(args.input),
        "input_graph_nodes": graph.vcount(),
        "input_graph_edges": graph.ecount(),
        "edge_weight": "combined_score / 1000 for evaluator metrics; Cytoscape MCODE edge-weight usage unresolved",
        "raw_mcode_dir": args.mcode_dir,
        "raw_module_files": source_files,
        "min_module_size": args.min_module_size,
        "valid_modules": int(len(module_df)),
        "unresolved_manual_verification": [
            "Cytoscape version",
            "MCODE plugin version",
            "exact MCODE parameters",
            "whether MCODE used weighted or unweighted network in Cytoscape",
        ],
    }
    with open(os.path.join(args.output_dir, "run_manifest.json"), "w", encoding="utf-8") as handle:
        json.dump(manifest, handle, indent=2, ensure_ascii=False)

    print("MCODE standardization completed.")
    print("Output:", args.output_dir)


if __name__ == "__main__":
    main()
