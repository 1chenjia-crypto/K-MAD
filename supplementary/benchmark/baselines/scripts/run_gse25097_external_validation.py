#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""External GSE25097 validation for fixed HCC discovery module collections.

This script does not discover modules or tune parameters. It takes the fixed
module collections from the HCC benchmark, estimates discovery directions in
GSE63898, and tests expression-pattern replication in GSE25097.
"""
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
from collections import defaultdict

import numpy as np
import pandas as pd
import scipy
from scipy import stats as scipy_stats


ROOT = PROJECT_ROOT
MODULE_FILE = os.path.join(
    ROOT, "bib-kmad", "new_baseline", "results", "hcc_benchmark_v1", "benchmark_all_modules.csv"
)
DISCOVERY_EXPR = os.path.join(
    ROOT, "LIHC", "data", "geo", "process", "GSE63898_processed", "GSE63898_gene_expression_with_symbols.csv"
)
DISCOVERY_SAMPLE_INFO = os.path.join(
    ROOT, "LIHC", "data", "geo", "process", "GSE63898_processed", "GSE63898_sample_info.csv"
)
VALIDATION_EXPR = os.path.join(ROOT, "runs", "GSE25097", "GSE25097_gene_expression_with_symbols.csv")
VALIDATION_SAMPLE_INFO = os.path.join(ROOT, "runs", "GSE25097", "GSE25097_sample_info.csv")
OUTPUT_DIR = os.path.join(ROOT, "bib-kmad", "new_baseline", "results", "gse25097_external_v1")


def ensure_dir(path):
    os.makedirs(path, exist_ok=True)


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def norm_gene(value):
    return str(value).replace("\ufeff", "").strip().upper()


def bh_adjust(p_values):
    p = np.asarray([1.0 if pd.isna(x) else float(x) for x in p_values], dtype=float)
    n = len(p)
    order = np.argsort(p)
    out = np.empty(n, dtype=float)
    prev = 1.0
    for rank in range(n, 0, -1):
        idx = order[rank - 1]
        val = min(prev, p[idx] * n / rank)
        out[idx] = val
        prev = val
    return out


def load_modules(path):
    df = pd.read_csv(path)
    rows = []
    for row in df.to_dict("records"):
        genes = sorted(set(norm_gene(g) for g in str(row["Genes"]).split(";") if norm_gene(g)))
        rows.append(
            {
                "Method": row["Method"],
                "Module": row["Module"],
                "Source_Module": row.get("Source_Module", row["Module"]),
                "Num_Genes_Source": int(row.get("Num_Genes_Source", len(genes))),
                "Genes": genes,
            }
        )
    return rows


def load_expression(expr_path, sample_info_path):
    sample_info = pd.read_csv(sample_info_path)
    sample_info.columns = [str(c).replace("\ufeff", "").strip() for c in sample_info.columns]
    expr = pd.read_csv(expr_path)
    expr.columns = [str(c).replace("\ufeff", "").strip() for c in expr.columns]
    gene_col = "gene_symbol" if "gene_symbol" in expr.columns else expr.columns[0]
    expr[gene_col] = expr[gene_col].map(norm_gene)
    expr = expr[expr[gene_col].ne("") & expr[gene_col].ne("---")].copy()
    sample_cols = [c for c in expr.columns if c != gene_col and c in set(sample_info["sample_id"])]
    expr[sample_cols] = expr[sample_cols].apply(pd.to_numeric, errors="coerce")
    expr = expr[[gene_col] + sample_cols].groupby(gene_col, as_index=True).mean()
    sample_info = sample_info[sample_info["sample_id"].isin(sample_cols)].copy()
    sample_info = sample_info.set_index("sample_id").loc[sample_cols].reset_index()
    return expr, sample_info, sample_cols


def zscore_expression(expr):
    values = expr.astype(float)
    means = values.mean(axis=1)
    sds = values.std(axis=1, ddof=0)
    keep = sds.replace(0, np.nan).notna()
    z = values.loc[keep].sub(means.loc[keep], axis=0).div(sds.loc[keep], axis=0)
    return z


def compute_module_scores(modules, zexpr, sample_cols, dataset):
    rows = []
    coverage = []
    available = set(zexpr.index)
    for module in modules:
        genes = module["Genes"]
        covered = [g for g in genes if g in available]
        coverage.append(
            {
                "Dataset": dataset,
                "Method": module["Method"],
                "Module": module["Module"],
                "Source_Module": module["Source_Module"],
                "Num_Genes_Source": module["Num_Genes_Source"],
                "Num_Genes_Covered": len(covered),
                "Coverage_Fraction": len(covered) / len(genes) if genes else 0.0,
                "Covered_Genes": ";".join(covered),
            }
        )
        if len(covered) == 0:
            scores = pd.Series([np.nan] * len(sample_cols), index=sample_cols)
        else:
            scores = zexpr.loc[covered, sample_cols].mean(axis=0)
        for sample_id, score in scores.items():
            rows.append(
                {
                    "Dataset": dataset,
                    "Method": module["Method"],
                    "Module": module["Module"],
                    "Sample_ID": sample_id,
                    "Module_Score": float(score) if pd.notna(score) else np.nan,
                }
            )
    return pd.DataFrame(rows), pd.DataFrame(coverage)


def hedges_g(x, y):
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    x = x[np.isfinite(x)]
    y = y[np.isfinite(y)]
    nx, ny = len(x), len(y)
    if nx < 2 or ny < 2:
        return np.nan
    sx = np.var(x, ddof=1)
    sy = np.var(y, ddof=1)
    pooled = ((nx - 1) * sx + (ny - 1) * sy) / (nx + ny - 2)
    if pooled <= 0:
        return np.nan
    d = (np.mean(x) - np.mean(y)) / math.sqrt(pooled)
    correction = 1.0 - 3.0 / (4.0 * (nx + ny) - 9.0)
    return d * correction


def auc_from_scores(pos, neg):
    pos = np.asarray(pos, dtype=float)
    neg = np.asarray(neg, dtype=float)
    pos = pos[np.isfinite(pos)]
    neg = neg[np.isfinite(neg)]
    if len(pos) == 0 or len(neg) == 0:
        return np.nan
    values = np.concatenate([pos, neg])
    ranks = scipy_stats.rankdata(values)
    rank_pos = np.sum(ranks[: len(pos)])
    auc = (rank_pos - len(pos) * (len(pos) + 1) / 2.0) / (len(pos) * len(neg))
    return float(auc)


def bootstrap_ci(pos, neg, n_boot, seed):
    rng = np.random.default_rng(seed)
    pos = np.asarray(pos, dtype=float)
    neg = np.asarray(neg, dtype=float)
    pos = pos[np.isfinite(pos)]
    neg = neg[np.isfinite(neg)]
    if len(pos) < 2 or len(neg) < 2 or n_boot <= 0:
        return np.nan, np.nan, np.nan, np.nan
    diffs = []
    gs = []
    for _ in range(n_boot):
        bx = rng.choice(pos, size=len(pos), replace=True)
        by = rng.choice(neg, size=len(neg), replace=True)
        diffs.append(float(np.mean(bx) - np.mean(by)))
        gs.append(hedges_g(bx, by))
    diffs = np.asarray(diffs, dtype=float)
    gs = np.asarray(gs, dtype=float)
    gs = gs[np.isfinite(gs)]
    diff_low, diff_high = np.percentile(diffs, [2.5, 97.5])
    if len(gs) == 0:
        return float(diff_low), float(diff_high), np.nan, np.nan
    g_low, g_high = np.percentile(gs, [2.5, 97.5])
    return float(diff_low), float(diff_high), float(g_low), float(g_high)


def compare_groups(score_df, sample_info, positive_group, negative_groups, label, n_boot, seed):
    merged = score_df.merge(
        sample_info[["sample_id", "group"]], left_on="Sample_ID", right_on="sample_id", how="left"
    )
    rows = []
    for i, ((method, module), sub) in enumerate(merged.groupby(["Method", "Module"], sort=False)):
        pos = sub.loc[sub["group"].eq(positive_group), "Module_Score"].dropna().to_numpy(dtype=float)
        neg = sub.loc[sub["group"].isin(negative_groups), "Module_Score"].dropna().to_numpy(dtype=float)
        mean_pos = float(np.mean(pos)) if len(pos) else np.nan
        mean_neg = float(np.mean(neg)) if len(neg) else np.nan
        diff = mean_pos - mean_neg if pd.notna(mean_pos) and pd.notna(mean_neg) else np.nan
        if len(pos) > 0 and len(neg) > 0:
            p_value = float(scipy_stats.mannwhitneyu(pos, neg, alternative="two-sided").pvalue)
            auc = auc_from_scores(pos, neg)
        else:
            p_value = np.nan
            auc = np.nan
        g = hedges_g(pos, neg)
        dlow, dhigh, glow, ghigh = bootstrap_ci(pos, neg, n_boot, seed + i)
        rows.append(
            {
                "Contrast": label,
                "Method": method,
                "Module": module,
                "Positive_Group": positive_group,
                "Negative_Groups": ";".join(negative_groups),
                "N_Positive": len(pos),
                "N_Negative": len(neg),
                "Mean_Positive": mean_pos,
                "Mean_Negative": mean_neg,
                "Mean_Difference": diff,
                "Mean_Difference_CI95_Low": dlow,
                "Mean_Difference_CI95_High": dhigh,
                "Hedges_g": g,
                "Hedges_g_CI95_Low": glow,
                "Hedges_g_CI95_High": ghigh,
                "AUC_Positive_vs_Negative": auc,
                "Mann_Whitney_U_P": p_value,
                "Direction": 1 if diff > 0 else (-1 if diff < 0 else 0),
            }
        )
    out = pd.DataFrame(rows)
    out["BH_FDR"] = bh_adjust(out["Mann_Whitney_U_P"].tolist())
    return out


def summarize_external(discovery, validation, cov_discovery, cov_validation):
    primary = validation[validation["Contrast"].eq("GSE25097_tumor_vs_cirrhosis")].copy()
    disc = discovery[discovery["Contrast"].eq("GSE63898_HCC_vs_cirrhosis")].copy()
    merged = primary.merge(
        disc[["Method", "Module", "Mean_Difference", "Hedges_g", "Direction", "Mann_Whitney_U_P", "BH_FDR"]],
        on=["Method", "Module"],
        suffixes=("_Validation", "_Discovery"),
        how="left",
    )
    cov = cov_validation[cov_validation["Dataset"].eq("GSE25097")][
        ["Method", "Module", "Num_Genes_Source", "Num_Genes_Covered", "Coverage_Fraction"]
    ]
    merged = merged.merge(cov, on=["Method", "Module"], how="left")
    merged["Direction_Concordant"] = (
        merged["Direction_Validation"].ne(0)
        & merged["Direction_Discovery"].ne(0)
        & merged["Direction_Validation"].eq(merged["Direction_Discovery"])
    )
    merged["Replicated_Nominal"] = merged["Direction_Concordant"] & merged["Mann_Whitney_U_P_Validation"].lt(0.05)
    merged["Replicated_FDR"] = merged["Direction_Concordant"] & merged["BH_FDR_Validation"].lt(0.05)

    summaries = []
    for method, sub in merged.groupby("Method", sort=False):
        eligible = sub[sub["Num_Genes_Covered"].ge(3)].copy()
        summaries.append(
            {
                "Method": method,
                "Num_Modules": len(sub),
                "Num_Modules_Evaluable": len(eligible),
                "Median_Module_Gene_Coverage": float(eligible["Coverage_Fraction"].median()) if len(eligible) else np.nan,
                "Median_Abs_Validation_Hedges_g": float(eligible["Hedges_g_Validation"].abs().median())
                if len(eligible)
                else np.nan,
                "Median_Abs_Validation_Mean_Difference": float(eligible["Mean_Difference_Validation"].abs().median())
                if len(eligible)
                else np.nan,
                "Direction_Concordance_Rate": float(eligible["Direction_Concordant"].mean()) if len(eligible) else np.nan,
                "Nominal_Replication_Rate": float(eligible["Replicated_Nominal"].mean()) if len(eligible) else np.nan,
                "FDR_Replication_Rate": float(eligible["Replicated_FDR"].mean()) if len(eligible) else np.nan,
                "Num_FDR_Replicated_Modules": int(eligible["Replicated_FDR"].sum()) if len(eligible) else 0,
            }
        )
    return merged, pd.DataFrame(summaries)


def pairwise_method_tests(module_validation):
    rows = []
    metrics = [
        ("abs_validation_hedges_g", "Hedges_g_Validation"),
        ("abs_validation_mean_difference", "Mean_Difference_Validation"),
    ]
    methods = sorted(module_validation["Method"].unique())
    for metric_name, col in metrics:
        for method in methods:
            if method == "K-MAD":
                continue
            a = module_validation.loc[
                module_validation["Method"].eq("K-MAD") & module_validation["Num_Genes_Covered"].ge(3), col
            ].abs()
            b = module_validation.loc[
                module_validation["Method"].eq(method) & module_validation["Num_Genes_Covered"].ge(3), col
            ].abs()
            a = a[np.isfinite(a)]
            b = b[np.isfinite(b)]
            p = np.nan
            if len(a) > 0 and len(b) > 0:
                p = float(scipy_stats.mannwhitneyu(a, b, alternative="two-sided").pvalue)
            rows.append(
                {
                    "Metric": metric_name,
                    "Comparison": "K-MAD_vs_%s" % method,
                    "K-MAD_N": len(a),
                    "Baseline_N": len(b),
                    "K-MAD_Median": float(np.median(a)) if len(a) else np.nan,
                    "Baseline_Median": float(np.median(b)) if len(b) else np.nan,
                    "Mann_Whitney_U_P": p,
                }
            )
    out = pd.DataFrame(rows)
    out["BH_FDR"] = bh_adjust(out["Mann_Whitney_U_P"].tolist()) if len(out) else []
    return out


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output-dir", default=OUTPUT_DIR)
    parser.add_argument("--bootstrap", type=int, default=1000)
    parser.add_argument("--seed", type=int, default=20260821)
    args = parser.parse_args()

    ensure_dir(args.output_dir)

    modules = load_modules(MODULE_FILE)
    discovery_expr, discovery_info, discovery_samples = load_expression(DISCOVERY_EXPR, DISCOVERY_SAMPLE_INFO)
    validation_expr, validation_info, validation_samples = load_expression(VALIDATION_EXPR, VALIDATION_SAMPLE_INFO)

    discovery_scores, discovery_cov = compute_module_scores(
        modules, zscore_expression(discovery_expr), discovery_samples, "GSE63898"
    )
    validation_scores, validation_cov = compute_module_scores(
        modules, zscore_expression(validation_expr), validation_samples, "GSE25097"
    )

    discovery_contrasts = compare_groups(
        discovery_scores, discovery_info, "HCC", ["cirrhosis"], "GSE63898_HCC_vs_cirrhosis", args.bootstrap, args.seed
    )
    validation_primary = compare_groups(
        validation_scores,
        validation_info,
        "tumor",
        ["cirrhosis"],
        "GSE25097_tumor_vs_cirrhosis",
        args.bootstrap,
        args.seed + 100000,
    )
    validation_secondary = compare_groups(
        validation_scores,
        validation_info,
        "tumor",
        ["cirrhosis", "healthy", "non_tumor"],
        "GSE25097_tumor_vs_all_non_tumor",
        args.bootstrap,
        args.seed + 200000,
    )
    validation_contrasts = pd.concat([validation_primary, validation_secondary], ignore_index=True)

    module_validation, method_summary = summarize_external(
        discovery_contrasts, validation_contrasts, discovery_cov, validation_cov
    )
    pairwise = pairwise_method_tests(module_validation)

    discovery_scores.to_csv(os.path.join(args.output_dir, "gse63898_discovery_module_scores.csv"), index=False)
    validation_scores.to_csv(os.path.join(args.output_dir, "gse25097_validation_module_scores.csv"), index=False)
    pd.concat([discovery_cov, validation_cov], ignore_index=True).to_csv(
        os.path.join(args.output_dir, "external_module_gene_coverage.csv"), index=False
    )
    discovery_contrasts.to_csv(os.path.join(args.output_dir, "gse63898_discovery_contrasts.csv"), index=False)
    validation_contrasts.to_csv(os.path.join(args.output_dir, "gse25097_validation_contrasts.csv"), index=False)
    module_validation.to_csv(os.path.join(args.output_dir, "external_module_validation_summary.csv"), index=False)
    method_summary.to_csv(os.path.join(args.output_dir, "external_method_summary.csv"), index=False)
    pairwise.to_csv(os.path.join(args.output_dir, "external_pairwise_statistics.csv"), index=False)

    manifest = {
        "analysis": "GSE25097_external_validation_v1",
        "module_file": MODULE_FILE,
        "discovery_expression": DISCOVERY_EXPR,
        "discovery_sample_info": DISCOVERY_SAMPLE_INFO,
        "validation_expression": VALIDATION_EXPR,
        "validation_sample_info": VALIDATION_SAMPLE_INFO,
        "output_dir": args.output_dir,
        "bootstrap": args.bootstrap,
        "seed": args.seed,
        "module_count_by_method": pd.DataFrame(modules)["Method"].value_counts().to_dict(),
        "sample_count_by_dataset_group": {
            "GSE63898": discovery_info["group"].value_counts().to_dict(),
            "GSE25097": validation_info["group"].value_counts().to_dict(),
        },
        "primary_validation_contrast": "GSE25097_tumor_vs_cirrhosis",
        "secondary_validation_contrast": "GSE25097_tumor_vs_all_non_tumor",
        "replication_rule": "direction concordant with GSE63898 and GSE25097 tumor-vs-cirrhosis BH-FDR < 0.05",
        "input_sha256": {
            "module_file": sha256_file(MODULE_FILE),
            "discovery_expression": sha256_file(DISCOVERY_EXPR),
            "discovery_sample_info": sha256_file(DISCOVERY_SAMPLE_INFO),
            "validation_expression": sha256_file(VALIDATION_EXPR),
            "validation_sample_info": sha256_file(VALIDATION_SAMPLE_INFO),
        },
        "package_versions": {
            "python": "%d.%d.%d" % tuple(os.sys.version_info[:3]),
            "numpy": np.__version__,
            "pandas": pd.__version__,
            "scipy": scipy.__version__,
        },
    }
    with open(os.path.join(args.output_dir, "external_validation_manifest.json"), "w", encoding="utf-8") as handle:
        json.dump(manifest, handle, indent=2, sort_keys=True)

    print(method_summary.to_string(index=False))


if __name__ == "__main__":
    main()
