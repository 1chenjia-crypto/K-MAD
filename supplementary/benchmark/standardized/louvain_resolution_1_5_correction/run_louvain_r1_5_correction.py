#!/usr/bin/env python3
"""Matched-resolution Louvain correction for the standardized benchmark.

This script only regenerates the Louvain baseline at resolution=1.5 for the
three frozen benchmark scenarios and evaluates the resulting partitions with
the final Reference-C adapted Core&Peel Reactome evaluator. It does not modify
or overwrite historical benchmark outputs.
"""
# --- K-MAD release: project-root resolution (added during packaging) -----------
import os as _os
PROJECT_ROOT = _os.environ.get('KMAD_PROJECT_ROOT', _os.path.abspath(
    _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')))
# -------------------------------------------------------------------------------

import hashlib
import inspect
import json
import os
import random
import sys
from datetime import datetime

import igraph as ig
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

ROOT = PROJECT_ROOT
BENCH = os.path.join(ROOT, "bib-kmad", "benchmark")
OUTDIR = os.path.join(BENCH, "louvain_resolution_1_5_correction")

sys.path.insert(0, BENCH)
import _run_reactome_full_universe as R
from _pathway_level_evaluator import read_gmt, wilson, bh
from _run_final_benchmark import evaluate_reactomepa

SCENARIOS = {
    "cirrhosis-hcc": {
        "label": "GSE63898 HCC vs cirrhosis",
        "reference": "HCC",
        "ppi": os.path.join(ROOT, "GSE63898_cirrhosis_hcc", "GSE63898_PPI_700.tsv"),
    },
    "colorectal-adenoma": {
        "label": "GSE20916 colorectal adenocarcinoma vs adenoma",
        "reference": "colorectal_adenocarcinoma",
        "ppi": os.path.join(
            ROOT,
            "multi-disease",
            "colorectal-adenoma",
            "ppi",
            "GSE20916_candidate_ppi_edges_score700.tsv",
        ),
    },
    "melanoma": {
        "label": "GSE3189 melanoma vs nevus",
        "reference": "melanoma",
        "ppi": os.path.join(
            ROOT,
            "multi-disease",
            "melanoma",
            "ppi",
            "GSE3189_candidate_ppi_edges_score700.tsv",
        ),
    },
}

METHOD_ORDER = ["K-MAD", "PPI-Leiden", "Louvain", "MCL", "ClusterONE", "MCODE"]
RESOLUTION = 1.5
SEED = 42
MIN_MODULE_SIZE = 3


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def norm_gene(value):
    return str(value).replace("\ufeff", "").strip().upper()


def ensure_dir(path):
    os.makedirs(path, exist_ok=True)


def read_ppi(path):
    df = pd.read_csv(path, sep="\t")
    df.columns = [str(c).replace("\ufeff", "").strip() for c in df.columns]
    if "gene1" not in df.columns or "gene2" not in df.columns:
        raise ValueError(f"Expected gene1/gene2 columns in {path}")
    if "combined_score" not in df.columns:
        raise ValueError(f"Expected combined_score column in {path}")
    df["gene1"] = df["gene1"].map(norm_gene)
    df["gene2"] = df["gene2"].map(norm_gene)
    df["combined_score"] = pd.to_numeric(df["combined_score"], errors="coerce")
    df = df.dropna(subset=["gene1", "gene2", "combined_score"])
    df = df[(df["gene1"] != "") & (df["gene2"] != "")]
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
    loop_ids = [i for i, is_loop in enumerate(graph.is_loop()) if is_loop]
    if loop_ids:
        graph.delete_edges(loop_ids)
    return graph


def density(n_nodes, n_edges):
    if n_nodes <= 1:
        return 0.0
    return 2.0 * n_edges / (n_nodes * (n_nodes - 1))


def modules_from_clustering(graph, clustering):
    modules = []
    for cluster in clustering:
        genes = sorted({graph.vs[v]["name"] for v in cluster})
        modules.append(genes)
    modules = sorted(modules, key=lambda x: (-len(x), x))
    return modules


def write_partition(scenario, info, edges, graph, modules):
    out = os.path.join(OUTDIR, scenario)
    ensure_dir(out)
    edges.to_csv(os.path.join(out, "input_edges.csv"), index=False)

    partition_rows = []
    for idx, genes in enumerate(modules, start=1):
        partition_rows.append(
            {
                "scenario": scenario,
                "method": "Louvain",
                "raw_cluster_id": f"Louvain_r1_5_RawCluster_{idx}",
                "resolution": RESOLUTION,
                "cluster_size": len(genes),
                "retained_after_min_size": len(genes) >= MIN_MODULE_SIZE,
                "genes": ";".join(genes),
            }
        )
    pd.DataFrame(partition_rows).to_csv(
        os.path.join(out, "louvain_r1_5_complete_partition.tsv"), sep="\t", index=False
    )

    valid = []
    assigned = set()
    module_rows = []
    membership_rows = []
    for idx, genes in enumerate([m for m in modules if len(m) >= MIN_MODULE_SIZE], start=1):
        module_id = f"Louvain_r1_5_Module_{idx}"
        valid.append((module_id, set(genes)))
        assigned.update(genes)
        sub = graph.subgraph([graph.vs.find(name=g).index for g in genes])
        weights = [float(w) for w in sub.es["weight"]]
        module_rows.append(
            {
                "scenario": scenario,
                "method": "Louvain",
                "module_id": module_id,
                "resolution": RESOLUTION,
                "module_size": len(genes),
                "num_edges": sub.ecount(),
                "internal_density": density(sub.vcount(), sub.ecount()),
                "mean_edge_weight": float(np.mean(weights)) if weights else 0.0,
                "genes": ";".join(genes),
            }
        )
        for gene in genes:
            membership_rows.append(
                {
                    "scenario": scenario,
                    "method": "Louvain",
                    "module_id": module_id,
                    "gene_symbol": gene,
                    "status": "assigned",
                    "resolution": RESOLUTION,
                }
            )

    for gene in sorted(set(graph.vs["name"]) - assigned):
        membership_rows.append(
            {
                "scenario": scenario,
                "method": "Louvain",
                "module_id": "UNASSIGNED",
                "gene_symbol": gene,
                "status": "unassigned",
                "resolution": RESOLUTION,
            }
        )

    pd.DataFrame(module_rows).to_csv(os.path.join(out, "louvain_r1_5_modules.tsv"), sep="\t", index=False)
    pd.DataFrame(membership_rows).to_csv(
        os.path.join(out, "louvain_r1_5_gene_membership.tsv"), sep="\t", index=False
    )
    return valid, {
        "scenario": scenario,
        "label": info["label"],
        "input_ppi_path": info["ppi"],
        "input_ppi_sha256": sha256_file(info["ppi"]),
        "input_edges_after_cleanup": int(len(edges)),
        "graph_nodes": int(graph.vcount()),
        "graph_edges": int(graph.ecount()),
        "complete_modules": int(len(valid)),
        "genes_assigned": int(len(assigned)),
        "genes_unassigned": int(graph.vcount() - len(assigned)),
    }


def load_ref_c():
    return {
        "HCC": set(json.load(open(os.path.join(BENCH, "direct_reference", "ref_C_HCC.json")))),
        "colorectal_adenocarcinoma": set(
            json.load(open(os.path.join(BENCH, "direct_reference", "ref_C_colorectal_adenocarcinoma.json")))
        ),
        "melanoma": set(json.load(open(os.path.join(BENCH, "direct_reference", "ref_C_melanoma.json")))),
    }


def add_ranks(df):
    df = df.copy()
    df["rank_frac"] = df.groupby(["scenario", "reference"])["supported_fraction"].rank(
        ascending=False, method="min"
    ).astype(int)
    df["rank_abs"] = df.groupby(["scenario", "reference"])["unique_supported_pathways"].rank(
        ascending=False, method="min"
    ).astype(int)
    df["__m"] = df["method"].map(lambda m: METHOD_ORDER.index(m) if m in METHOD_ORDER else 99)
    return df.sort_values(["scenario", "reference", "rank_frac", "__m"]).drop(columns="__m")


def fisher_kmad_vs_baselines(updated):
    rows = []
    for (scenario, reference), g in updated.groupby(["scenario", "reference"]):
        kmad = g[g["method"] == "K-MAD"].iloc[0]
        local = []
        for baseline in ["PPI-Leiden", "Louvain", "MCL", "ClusterONE", "MCODE"]:
            if baseline not in set(g["method"]):
                continue
            b = g[g["method"] == baseline].iloc[0]
            table = [
                [
                    int(kmad["unique_supported_pathways"]),
                    int(kmad["unique_significant_pathways"] - kmad["unique_supported_pathways"]),
                ],
                [
                    int(b["unique_supported_pathways"]),
                    int(b["unique_significant_pathways"] - b["unique_supported_pathways"]),
                ],
            ]
            _, p = fisher_exact(table, alternative="two-sided")
            local.append(
                {
                    "scenario": scenario,
                    "reference": reference,
                    "comparison": f"K-MAD_vs_{baseline}",
                    "baseline": baseline,
                    "kmad_supported": table[0][0],
                    "kmad_total": int(kmad["unique_significant_pathways"]),
                    "baseline_supported": table[1][0],
                    "baseline_total": int(b["unique_significant_pathways"]),
                    "fisher_raw_p": float(p),
                }
            )
        qvals = bh([r["fisher_raw_p"] for r in local]) if local else []
        for row, q in zip(local, qvals):
            row["bh_adjusted_p_within_5_kmad_vs_baseline_comparisons"] = float(q)
        rows.extend(local)
    return pd.DataFrame(rows)


def main():
    ensure_dir(OUTDIR)
    random.seed(SEED)
    np.random.seed(SEED)
    ig.set_random_number_generator(random.Random(SEED))

    pathways = read_gmt(R.GMT)
    universe = set().union(*[genes for _, genes in pathways])
    refs = load_ref_c()

    method_modules = {}
    scenario_manifest = []
    all_membership_paths = {}

    for scenario, info in SCENARIOS.items():
        edges = read_ppi(info["ppi"])
        graph = graph_from_edges(edges)
        clustering = graph.community_multilevel(
            weights=graph.es["weight"], return_levels=False, resolution=RESOLUTION
        )
        modules = modules_from_clustering(graph, clustering)
        valid, manifest_row = write_partition(scenario, info, edges, graph, modules)
        method_modules[scenario] = {"Louvain": valid}
        scenario_manifest.append(manifest_row)
        all_membership_paths[scenario] = os.path.join(
            OUTDIR, scenario, "louvain_r1_5_gene_membership.tsv"
        )

    result_rows = []
    detail_rows = []
    for scenario, info in SCENARIOS.items():
        ref_name = info["reference"]
        summ, detail = evaluate_reactomepa(
            method_modules[scenario], universe, pathways, {ref_name: refs[ref_name]}
        )
        for row in summ:
            row["scenario"] = scenario
            result_rows.append(row)
        for row in detail:
            row["scenario"] = scenario
            detail_rows.append(row)

    louvain_results = pd.DataFrame(result_rows)
    louvain_results = add_ranks(louvain_results)
    louvain_results.to_csv(os.path.join(OUTDIR, "louvain_r1_5_reference_C_results.tsv"), sep="\t", index=False)
    pd.DataFrame(detail_rows).to_csv(
        os.path.join(OUTDIR, "louvain_r1_5_reference_C_pathway_detail.tsv"), sep="\t", index=False
    )

    old = pd.read_csv(os.path.join(BENCH, "direct_reference", "benchmark_C_direct.tsv"), sep="\t")
    endpoints = {s: info["reference"] for s, info in SCENARIOS.items()}
    updated_parts = []
    for scenario, reference in endpoints.items():
        g = old[(old["scenario"] == scenario) & (old["reference"] == reference)].copy()
        g = g[g["method"] != "Louvain"]
        updated_parts.append(g)
        updated_parts.append(
            louvain_results[
                (louvain_results["scenario"] == scenario) & (louvain_results["reference"] == reference)
            ][g.columns]
        )
    updated = pd.concat(updated_parts, ignore_index=True)
    updated = add_ranks(updated)
    updated.to_csv(os.path.join(OUTDIR, "benchmark_C_direct_louvain_r1_5_corrected.tsv"), sep="\t", index=False)

    fisher_df = fisher_kmad_vs_baselines(updated)
    fisher_df.to_csv(os.path.join(OUTDIR, "kmad_vs_baselines_fisher_reference_C.tsv"), sep="\t", index=False)

    compare_rows = []
    for scenario, reference in endpoints.items():
        hist = old[(old["scenario"] == scenario) & (old["reference"] == reference) & (old["method"] == "Louvain")].iloc[0]
        corr = louvain_results[
            (louvain_results["scenario"] == scenario) & (louvain_results["reference"] == reference)
        ].iloc[0]
        compare_rows.append(
            {
                "scenario": scenario,
                "historical_louvain_resolution": "default_1.0",
                "historical_fraction": float(hist["supported_fraction"]),
                "corrected_resolution": RESOLUTION,
                "corrected_fraction": float(corr["supported_fraction"]),
                "delta_fraction": float(corr["supported_fraction"] - hist["supported_fraction"]),
            }
        )
    pd.DataFrame(compare_rows).to_csv(os.path.join(OUTDIR, "old_vs_corrected_louvain.tsv"), sep="\t", index=False)

    software = {
        "python": sys.version,
        "python_executable": sys.executable,
        "igraph_version": getattr(ig, "__version__", "not_recoverable"),
        "igraph_community_multilevel_signature": str(inspect.signature(ig.Graph.community_multilevel)),
        "numpy": np.__version__,
        "pandas": pd.__version__,
    }
    script_path = os.path.abspath(__file__)
    manifest = {
        "analysis": "matched-resolution Louvain correction for standardized benchmark",
        "timestamp": datetime.now().isoformat(timespec="seconds"),
        "output_dir": OUTDIR,
        "script_path": script_path,
        "script_sha256": sha256_file(script_path),
        "software": software,
        "implementation": "igraph.Graph.community_multilevel",
        "resolution": RESOLUTION,
        "seed": SEED,
        "rng": "random.Random(42) via igraph.set_random_number_generator; random.seed(42); numpy.random.seed(42)",
        "number_of_runs_per_scenario": 1,
        "no_resolution_sweep": True,
        "no_multiple_seed_selection": True,
        "no_benchmark_driven_parameter_selection": True,
        "statement": "No resolution sweep or benchmark-driven parameter selection was performed.",
        "input_network": {
            "directed": False,
            "weight": "STRING combined_score / 1000",
            "self_loops": "removed",
            "duplicate_undirected_edges": "collapsed by maximum combined_score",
            "candidate_gene_thresholds_changed": False,
            "string_input_changed": False,
        },
        "minimum_retained_module_size": MIN_MODULE_SIZE,
        "evaluator": {
            "name": "final Reference-C adapted Core&Peel Reactome evaluator",
            "source": os.path.join(BENCH, "_run_final_benchmark.py"),
            "reference": "disease-specific direct Open Targets Reference C, OT 26.06",
            "reactome_gmt": R.GMT,
            "reactome_universe": len(universe),
            "minGSSize": 10,
            "maxGSSize": 500,
            "minimum_evaluable_module_reactome_genes": 3,
            "ora": "separately per module",
            "multiple_testing": "BH separately within each module",
            "support_rule": "complete Reactome pathway gene set contains >=2 Reference-C genes",
        },
        "scenarios": scenario_manifest,
        "membership_files": all_membership_paths,
        "complete_partition_files": {s: os.path.join(OUTDIR, s, "louvain_r1_5_complete_partition.tsv") for s in SCENARIOS},
        "historical_outputs_not_overwritten": True,
        "other_methods_changed": False,
    }
    with open(os.path.join(OUTDIR, "run_manifest.json"), "w") as handle:
        json.dump(manifest, handle, indent=2)
    pd.DataFrame([software]).to_csv(os.path.join(OUTDIR, "software_versions.tsv"), sep="\t", index=False)

    print("FINAL_LOUVAIN_RESULTS")
    print(louvain_results.to_string(index=False))
    print("UPDATED_TABLE")
    print(updated[["scenario", "reference", "method", "unique_supported_pathways", "unique_significant_pathways", "supported_fraction", "rank_frac"]].to_string(index=False))
    print("FISHER")
    print(fisher_df.to_string(index=False))
    print(f"Wrote {OUTDIR}")


if __name__ == "__main__":
    main()
