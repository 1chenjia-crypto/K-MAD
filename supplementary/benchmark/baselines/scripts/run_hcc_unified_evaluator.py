#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""Unified HCC benchmark evaluator for six module-discovery workflows."""
# --- K-MAD release: project-root resolution (added during packaging) -----------
import os as _os
PROJECT_ROOT = _os.environ.get('KMAD_PROJECT_ROOT', _os.path.abspath(
    _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')))
# -------------------------------------------------------------------------------

import argparse
import hashlib
import json
import math
import os
import random
from collections import defaultdict

import numpy as np
import pandas as pd
from scipy import stats as scipy_stats


ROOT = PROJECT_ROOT
COMMON_PPI = os.path.join(ROOT, "GSE63898_cirrhosis_hcc", "GSE63898_PPI_700.tsv")
OUTPUT_DIR = os.path.join(ROOT, "bib-kmad", "new_baseline", "results", "hcc_benchmark_v1")

MODULE_SOURCES = {
    "Leiden": {
        "path": os.path.join(ROOT, "bib-kmad", "results", "ablation", "A0_original_ppi_leiden", "all_modules.csv"),
        "resolution": 1.5,
    },
    "K-MAD": {
        "path": os.path.join(ROOT, "bib-kmad", "results", "ablation", "A6_full_kmad", "all_modules.csv"),
        "resolution": 1.5,
    },
    "Louvain": {
        "path": os.path.join(ROOT, "bib-kmad", "new_baseline", "results", "louvain", "all_modules.csv"),
    },
    "MCL": {
        "path": os.path.join(ROOT, "bib-kmad", "new_baseline", "results", "mcl", "all_modules.csv"),
    },
    "ClusterONE": {
        "path": os.path.join(ROOT, "bib-kmad", "new_baseline", "results", "clusterone", "all_modules.csv"),
    },
    "MCODE": {
        "path": os.path.join(ROOT, "bib-kmad", "new_baseline", "results", "mcode", "all_modules.csv"),
    },
}

GMT_FILES = [
    os.path.join(ROOT, "KMAP", "resources", "enrichment_db", "GO_Biological_Process_2023.gmt"),
    os.path.join(ROOT, "KMAP", "resources", "enrichment_db", "KEGG_2021_Human.gmt"),
    os.path.join(ROOT, "KMAP", "resources", "enrichment_db", "Reactome_2022.gmt"),
    os.path.join(ROOT, "KMAP", "resources", "enrichment_db", "MSigDB_Hallmark_2020.gmt"),
]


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


def build_graph(edges):
    genes = sorted(set(edges["gene1"]).union(set(edges["gene2"])))
    adj = {g: {} for g in genes}
    for row in edges.itertuples(index=False):
        adj[row.gene1][row.gene2] = float(row.weight)
        adj[row.gene2][row.gene1] = float(row.weight)
    degree = {g: len(adj[g]) for g in genes}
    strength = {g: sum(adj[g].values()) for g in genes}
    return genes, adj, degree, strength


def load_modules():
    rows = []
    membership = []
    for method, spec in MODULE_SOURCES.items():
        df = pd.read_csv(spec["path"])
        if "resolution" in spec:
            df = df[pd.to_numeric(df["Resolution"], errors="coerce").eq(float(spec["resolution"]))].copy()
        for i, row in enumerate(df.itertuples(index=False), start=1):
            genes = sorted(set(norm_gene(g) for g in str(getattr(row, "Genes")).split(";") if norm_gene(g)))
            module = getattr(row, "Module")
            module_id = "%s__%s" % (method, module)
            rows.append(
                {
                    "Method": method,
                    "Module": module_id,
                    "Source_Module": module,
                    "Num_Genes_Source": len(genes),
                    "Genes": ";".join(genes),
                }
            )
            for gene in genes:
                membership.append({"Method": method, "Module": module_id, "Gene": gene})
    return pd.DataFrame(rows), pd.DataFrame(membership)


def module_topology(genes, adj, all_genes):
    mod = sorted(set(genes) & set(all_genes))
    n = len(mod)
    internal_edges = 0
    internal_weight = 0.0
    cut_weight = 0.0
    mod_set = set(mod)
    for i, g in enumerate(mod):
        for h, w in adj[g].items():
            if h in mod_set:
                if g < h:
                    internal_edges += 1
                    internal_weight += w
            else:
                cut_weight += w
    possible = n * (n - 1) / 2.0
    internal_density = internal_edges / possible if possible > 0 else 0.0
    weighted_density = internal_weight / possible if possible > 0 else 0.0
    mean_edge_weight = internal_weight / internal_edges if internal_edges > 0 else 0.0
    total_weight = sum(sum(adj[g].values()) for g in all_genes) / 2.0
    volume = 2.0 * internal_weight + cut_weight
    rest_volume = 2.0 * (total_weight - internal_weight) + cut_weight
    denom = min(volume, rest_volume)
    conductance = cut_weight / denom if denom > 0 else 0.0
    return {
        "Num_Genes": n,
        "Num_Edges": internal_edges,
        "Internal_Density": internal_density,
        "Mean_Edge_Weight": mean_edge_weight,
        "Weighted_Density": weighted_density,
        "Conductance": conductance,
    }


def make_degree_bins(genes, degree, n_bins=10):
    ordered = sorted(genes, key=lambda g: (degree[g], g))
    bins = {}
    size = max(1, math.ceil(len(ordered) / n_bins))
    for i, g in enumerate(ordered):
        bins[g] = i // size
    by_bin = defaultdict(list)
    for g, b in bins.items():
        by_bin[b].append(g)
    return bins, by_bin


def sample_degree_matched(module_genes, bins, by_bin, all_genes, rng):
    chosen = set()
    all_list = list(all_genes)
    for gene in module_genes:
        b = bins.get(gene)
        candidates = [g for g in by_bin.get(b, []) if g not in chosen]
        if not candidates:
            candidates = [g for g in all_list if g not in chosen]
        if not candidates:
            break
        chosen.add(rng.choice(candidates))
    return sorted(chosen)


def add_degree_null(module_df, adj, all_genes, degree, n_perm, seed):
    rng = random.Random(seed)
    bins, by_bin = make_degree_bins(all_genes, degree)
    out = []
    for row in module_df.to_dict("records"):
        genes = [g for g in row["Genes"].split(";") if g in adj]
        obs = row["Weighted_Density"]
        null_vals = []
        for _ in range(n_perm):
            sampled = sample_degree_matched(genes, bins, by_bin, all_genes, rng)
            null_vals.append(module_topology(sampled, adj, all_genes)["Weighted_Density"])
        null_mean = float(np.mean(null_vals)) if null_vals else 0.0
        null_sd = float(np.std(null_vals, ddof=1)) if len(null_vals) > 1 else 0.0
        p_emp = (sum(v >= obs for v in null_vals) + 1.0) / (len(null_vals) + 1.0)
        enrich = obs / null_mean if null_mean > 0 else float("nan")
        row.update(
            {
                "Degree_Null_N": n_perm,
                "Degree_Null_Mean_Weighted_Density": null_mean,
                "Degree_Null_SD_Weighted_Density": null_sd,
                "Degree_Matched_Density_Enrichment": enrich,
                "Degree_Matched_Density_Empirical_P": p_emp,
            }
        )
        out.append(row)
    return pd.DataFrame(out)


def read_gmts(paths, background):
    gene_sets = []
    bg = set(background)
    for path in paths:
        db = os.path.basename(path).replace(".gmt", "")
        with open(path, "r", encoding="utf-8", errors="replace") as handle:
            for line in handle:
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 3:
                    continue
                term = parts[0]
                genes = set(norm_gene(g) for g in parts[2:] if norm_gene(g)) & bg
                if len(genes) >= 3:
                    gene_sets.append({"Database": db, "Term": term, "Genes": genes})
    return gene_sets


def log_comb(n, k):
    if k < 0 or k > n:
        return float("-inf")
    return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)


def hypergeom_sf(k, M, K, N):
    max_i = min(K, N)
    logs = []
    for i in range(k, max_i + 1):
        logs.append(log_comb(K, i) + log_comb(M - K, N - i) - log_comb(M, N))
    if not logs:
        return 1.0
    m = max(logs)
    return min(1.0, math.exp(m) * sum(math.exp(x - m) for x in logs))


def bh_fdr(pvals):
    n = len(pvals)
    order = sorted(range(n), key=lambda i: pvals[i])
    out = [1.0] * n
    prev = 1.0
    for rank, idx in enumerate(reversed(order), start=1):
        original_rank = n - rank + 1
        val = min(prev, pvals[idx] * n / original_rank)
        out[idx] = min(1.0, val)
        prev = val
    return out


def add_functional(module_df, gene_sets, background, alpha=0.05):
    bg = set(background)
    M = len(bg)
    all_enrich = []
    summaries = []
    for row in module_df.to_dict("records"):
        genes = set(row["Genes"].split(";")) & bg
        pvals = []
        tmp = []
        for gs in gene_sets:
            overlap = genes & gs["Genes"]
            k = len(overlap)
            if k == 0:
                continue
            p = float(scipy_stats.hypergeom.sf(k - 1, M, len(gs["Genes"]), len(genes)))
            pvals.append(p)
            tmp.append(
                {
                    "Method": row["Method"],
                    "Module": row["Module"],
                    "Database": gs["Database"],
                    "Term": gs["Term"],
                    "Overlap": k,
                    "Module_Size": len(genes),
                    "Gene_Set_Size": len(gs["Genes"]),
                    "P_Value": p,
                    "Overlap_Genes": ";".join(sorted(overlap)),
                }
            )
        if tmp:
            fdrs = bh_fdr(pvals)
            for rec, fdr in zip(tmp, fdrs):
                rec["FDR"] = fdr
            sig = [rec for rec in tmp if rec["FDR"] <= alpha]
            tmp_sorted = sorted(tmp, key=lambda x: x["FDR"])
            best = tmp_sorted[0]
            best_fdr = best["FDR"]
            best_term = best["Term"]
            best_db = best["Database"]
        else:
            sig = []
            best_fdr = 1.0
            best_term = ""
            best_db = ""
        all_enrich.extend(tmp)
        specificity = -math.log10(max(best_fdr, 1e-300)) / math.log10(len(genes) + 1.0) if genes else 0.0
        summaries.append(
            {
                "Method": row["Method"],
                "Module": row["Module"],
                "Functional_Module": bool(len(sig) > 0),
                "Functional_Sig_Terms": len(sig),
                "Functional_Best_FDR": best_fdr,
                "Functional_Best_Term": best_term,
                "Functional_Best_DB": best_db,
                "Functional_Specificity": specificity,
            }
        )
    return pd.DataFrame(summaries), pd.DataFrame(all_enrich)


def normal_cdf(x):
    return 0.5 * (1.0 + math.erf(x / math.sqrt(2.0)))


def mann_whitney_approx(x, y):
    x = [v for v in x if pd.notna(v)]
    y = [v for v in y if pd.notna(v)]
    n1, n2 = len(x), len(y)
    if n1 == 0 or n2 == 0:
        return {"U": float("nan"), "P": float("nan"), "Effect": float("nan")}
    res = scipy_stats.mannwhitneyu(x, y, alternative="two-sided", method="auto")
    u = float(res.statistic)
    return {"U": u, "P": float(res.pvalue), "Effect": u / (n1 * n2)}


def fisher_exact_two_sided(a, b, c, d):
    return float(scipy_stats.fisher_exact([[a, b], [c, d]], alternative="two-sided").pvalue)


def summarize(module_df, background):
    rows = []
    for method, group in module_df.groupby("Method"):
        assigned = set()
        for genes in group["Genes"]:
            assigned.update([g for g in genes.split(";") if g])
        rows.append(
            {
                "Method": method,
                "Valid_Modules": len(group),
                "Assigned_Genes": len(assigned),
                "Unassigned_Genes": len(set(background) - assigned),
                "Gene_Coverage": len(assigned) / len(background),
                "Median_Module_Size": float(group["Num_Genes"].median()),
                "Median_Conductance": float(group["Conductance"].median()),
                "Median_Internal_Density": float(group["Internal_Density"].median()),
                "Median_Weighted_Density": float(group["Weighted_Density"].median()),
                "Median_Degree_Matched_Density_Enrichment": float(group["Degree_Matched_Density_Enrichment"].median()),
                "Functional_Module_Rate": float(group["Functional_Module"].mean()),
                "Median_Functional_Specificity": float(group["Functional_Specificity"].median()),
            }
        )
    summary = pd.DataFrame(rows)
    rank_specs = {
        "Rank_Gene_Coverage": ("Gene_Coverage", False),
        "Rank_Conductance": ("Median_Conductance", True),
        "Rank_Density_Enrichment": ("Median_Degree_Matched_Density_Enrichment", False),
        "Rank_Functional_Module_Rate": ("Functional_Module_Rate", False),
        "Rank_Functional_Specificity": ("Median_Functional_Specificity", False),
    }
    for rank_col, (metric, ascending) in rank_specs.items():
        summary[rank_col] = summary[metric].rank(method="average", ascending=ascending)
    rank_cols = list(rank_specs.keys())
    summary["Median_Rank"] = summary[rank_cols].median(axis=1)
    return summary.sort_values("Median_Rank")


def pairwise_stats(module_df, methods):
    metrics = [
        "Conductance",
        "Degree_Matched_Density_Enrichment",
        "Functional_Specificity",
    ]
    rows = []
    kmad = module_df[module_df["Method"].eq("K-MAD")]
    for baseline in methods:
        if baseline == "K-MAD":
            continue
        base = module_df[module_df["Method"].eq(baseline)]
        for metric in metrics:
            stat = mann_whitney_approx(kmad[metric].tolist(), base[metric].tolist())
            rows.append(
                {
                    "Comparison": "K-MAD_vs_%s" % baseline,
                    "Metric": metric,
                    "Test": "Mann-Whitney U asymptotic normal approximation",
                    "K-MAD_Median": float(kmad[metric].median()),
                    "Baseline_Median": float(base[metric].median()),
                    "U": stat["U"],
                    "P_Value": stat["P"],
                    "Effect_U_over_n1n2": stat["Effect"],
                }
            )
        a = int(kmad["Functional_Module"].sum())
        b = len(kmad) - a
        c = int(base["Functional_Module"].sum())
        d = len(base) - c
        rows.append(
            {
                "Comparison": "K-MAD_vs_%s" % baseline,
                "Metric": "Functional_Module_Rate",
                "Test": "Fisher exact two-sided",
                "K-MAD_Median": a / len(kmad) if len(kmad) else float("nan"),
                "Baseline_Median": c / len(base) if len(base) else float("nan"),
                "U": float("nan"),
                "P_Value": fisher_exact_two_sided(a, b, c, d),
                "Effect_U_over_n1n2": float("nan"),
            }
        )
    pvals = [r["P_Value"] for r in rows]
    fdrs = bh_fdr(pvals)
    for r, f in zip(rows, fdrs):
        r["FDR"] = f
    return pd.DataFrame(rows)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output-dir", default=OUTPUT_DIR)
    parser.add_argument("--degree-null-permutations", type=int, default=200)
    parser.add_argument("--random-seed", type=int, default=20260821)
    args = parser.parse_args()

    ensure_dir(args.output_dir)
    edges = read_ppi(COMMON_PPI)
    all_genes, adj, degree, strength = build_graph(edges)
    if len(all_genes) != 352 or len(edges) != 1070:
        raise ValueError("Unexpected common PPI scale")

    module_base, membership = load_modules()
    topo_rows = []
    for row in module_base.to_dict("records"):
        genes = [g for g in row["Genes"].split(";") if g]
        topo = module_topology(genes, adj, all_genes)
        out = {**row, **topo}
        topo_rows.append(out)
    module_df = pd.DataFrame(topo_rows)
    module_df = add_degree_null(module_df, adj, all_genes, degree, args.degree_null_permutations, args.random_seed)

    gene_sets = read_gmts(GMT_FILES, all_genes)
    functional_summary, enrichment_detail = add_functional(module_df, gene_sets, all_genes)
    module_df = module_df.merge(functional_summary, on=["Method", "Module"], how="left")

    method_summary = summarize(module_df, all_genes)
    stats = pairwise_stats(module_df, sorted(module_df["Method"].unique()))

    module_base.to_csv(os.path.join(args.output_dir, "benchmark_all_modules.csv"), index=False, encoding="utf-8-sig")
    module_df.to_csv(os.path.join(args.output_dir, "benchmark_module_metrics.csv"), index=False, encoding="utf-8-sig")
    method_summary.to_csv(os.path.join(args.output_dir, "benchmark_method_summary.csv"), index=False, encoding="utf-8-sig")
    stats.to_csv(os.path.join(args.output_dir, "benchmark_pairwise_statistics.csv"), index=False, encoding="utf-8-sig")
    enrichment_detail.to_csv(os.path.join(args.output_dir, "benchmark_enrichment_detail.csv"), index=False, encoding="utf-8-sig")
    membership.to_csv(os.path.join(args.output_dir, "benchmark_gene_membership.csv"), index=False, encoding="utf-8-sig")

    manifest = {
        "purpose": "HCC six-method unified benchmark",
        "common_ppi": COMMON_PPI,
        "common_ppi_sha256": sha256_file(COMMON_PPI),
        "common_graph_nodes": len(all_genes),
        "common_graph_edges": len(edges),
        "module_sources": MODULE_SOURCES,
        "gmt_files": [{"path": p, "sha256": sha256_file(p)} for p in GMT_FILES],
        "functional_resource_note": "GO/KEGG/Reactome/Hallmark used as common functional characterization, not fully independent validation.",
        "degree_null_permutations": args.degree_null_permutations,
        "random_seed": args.random_seed,
        "statistics": {
            "mann_whitney": "scipy.stats.mannwhitneyu two-sided method=auto",
            "fisher_exact": "scipy.stats.fisher_exact two-sided",
            "hypergeometric_enrichment": "scipy.stats.hypergeom.sf",
            "multiple_testing": "BH-FDR",
            "composite_score": "not computed",
        },
    }
    with open(os.path.join(args.output_dir, "benchmark_manifest.json"), "w", encoding="utf-8") as handle:
        json.dump(manifest, handle, indent=2, ensure_ascii=False)
    print("Unified benchmark completed.")
    print("Output:", args.output_dir)


if __name__ == "__main__":
    main()
