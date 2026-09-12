#!/usr/bin/env python
# -*- coding: utf-8 -*-

# --- K-MAD release: project-root resolution (added during packaging) -----------
import os as _os
PROJECT_ROOT = _os.environ.get(
    'KMAD_PROJECT_ROOT',
    _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')))
# -------------------------------------------------------------------------------
import os
import json
import warnings
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.stats import mannwhitneyu, spearmanr, kruskal

warnings.filterwarnings("ignore")

# =========================================
# 配置
# =========================================
EXPR_FILE = PROJECT_ROOT + "/LIHC/data/geo/process/GSE25097_processed/GSE25097_gene_expression_with_symbols.csv"
META_FILE = PROJECT_ROOT + "/LIHC/data/geo/process/GSE25097_processed/GSE25097_sample_info.csv"

OUTPUT_DIR = PROJECT_ROOT + "/runs/GSE25097/all_groups"
os.makedirs(OUTPUT_DIR, exist_ok=True)

GROUP_ORDER = ["healthy", "cirrhosis", "non_tumor", "tumor"]

GENE_SETS = {
    "Core19": [
        "ASPM", "AURKA", "BUB1", "CCNA2", "CCNB1", "CCNB2", "CDK1", "CDKN3",
        "CENPF", "HMMR", "KIF20A", "NDC80", "NUSAP1", "RRM2", "TOP2A",
        "TPX2", "TTK", "UBE2C", "ZWINT"
    ],
    "Shared8": [
        "ATAD2", "CDC6", "DTL", "GMNN", "PHLDA1", "PPP2R2A", "UBE2S", "UBE2T"
    ],
    "LeidenOnly7": [
        "CDKN1C", "CENPW", "FAM83D", "GADD45G", "PRIM1", "RNASEH2A", "TUBG1"
    ],
    "KG_Module11": [
        "CDKN1A", "CDKN1C", "CDKN2C", "CSRNP1", "GADD45B", "GADD45G"
    ]
}

# =========================================
# 工具函数
# =========================================
def normalize_gene(g):
    if pd.isna(g):
        return ""
    return str(g).replace("\ufeff", "").strip().upper()

def read_expression_matrix(expr_file):
    df = pd.read_csv(expr_file, encoding="utf-8-sig")
    df.columns = [str(c).replace("\ufeff", "").strip() for c in df.columns]
    first_col = df.columns[0]
    df[first_col] = df[first_col].map(normalize_gene)

    numeric_cols = [c for c in df.columns if c != first_col]
    for c in numeric_cols:
        df[c] = pd.to_numeric(df[c], errors="coerce")

    df = df.dropna(subset=[first_col]).copy()
    df = df[df[first_col] != ""].copy()
    df = df.groupby(first_col, as_index=False)[numeric_cols].mean()
    df = df.set_index(first_col)
    return df

def zscore_by_gene(expr_df):
    arr = expr_df.values.astype(float)
    mean = np.nanmean(arr, axis=1, keepdims=True)
    std = np.nanstd(arr, axis=1, keepdims=True)
    std[std == 0] = 1.0
    z = (arr - mean) / std
    return pd.DataFrame(z, index=expr_df.index, columns=expr_df.columns)

def compute_module_scores(expr_df, gene_sets):
    z_expr = zscore_by_gene(expr_df)
    score_dict = {}
    for set_name, genes in gene_sets.items():
        genes = [normalize_gene(g) for g in genes]
        genes = [g for g in genes if g in z_expr.index]
        score_dict[set_name] = z_expr.loc[genes].mean(axis=0) if len(genes) > 0 else pd.Series(np.nan, index=z_expr.columns)
    score_df = pd.DataFrame(score_dict)
    score_df.index.name = "sample"
    return score_df.reset_index()

def ensure_sample_col(score_df, meta_df):
    if "sample" in score_df.columns and "sample_id" not in score_df.columns:
        score_df = score_df.rename(columns={"sample": "sample_id"})
    if "sample_id" not in score_df.columns:
        raise ValueError("score_df 中没有 sample_id 列")
    if "sample_id" not in meta_df.columns:
        raise ValueError("meta_df 中没有 sample_id 列")
    return score_df, meta_df

def compare_groups_pairwise(score_df, meta_df, group_a="cirrhosis", group_b="tumor"):
    merged = pd.merge(score_df, meta_df, on="sample_id", how="inner")
    stats_rows = []

    for set_name in [c for c in score_df.columns if c != "sample_id"]:
        xa = merged.loc[merged["group"] == group_a, set_name].dropna().values
        xb = merged.loc[merged["group"] == group_b, set_name].dropna().values

        if len(xa) > 0 and len(xb) > 0:
            stat, p = mannwhitneyu(xa, xb, alternative="two-sided")
        else:
            stat, p = np.nan, np.nan

        stats_rows.append({
            "Gene_Set": set_name,
            f"Mean_{group_a}": np.mean(xa) if len(xa) > 0 else np.nan,
            f"Mean_{group_b}": np.mean(xb) if len(xb) > 0 else np.nan,
            "MannWhitneyU": stat,
            "P_value": p
        })

    stats_df = pd.DataFrame(stats_rows)
    stats_df.to_csv(
        os.path.join(OUTPUT_DIR, f"module_score_{group_a}_vs_{group_b}_stats.csv"),
        index=False,
        encoding="utf-8-sig"
    )
    return merged, stats_df

def summarize_all_groups(merged, group_order):
    rows = []
    module_cols = [c for c in merged.columns if c not in ["sample_id", "geo_accession", "title", "source_name", "group", "dataset"]]

    for set_name in module_cols:
        for g in group_order:
            vals = merged.loc[merged["group"] == g, set_name].dropna().values
            rows.append({
                "Gene_Set": set_name,
                "Group": g,
                "N": len(vals),
                "Mean": np.mean(vals) if len(vals) > 0 else np.nan,
                "Median": np.median(vals) if len(vals) > 0 else np.nan,
                "Std": np.std(vals) if len(vals) > 0 else np.nan
            })
    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(OUTPUT_DIR, "module_score_all_group_summary.csv"), index=False, encoding="utf-8-sig")
    return out

def kruskal_all_groups(merged, group_order):
    rows = []
    module_cols = [c for c in merged.columns if c not in ["sample_id", "geo_accession", "title", "source_name", "group", "dataset"]]

    for set_name in module_cols:
        data = []
        used_groups = []
        for g in group_order:
            vals = merged.loc[merged["group"] == g, set_name].dropna().values
            if len(vals) > 0:
                data.append(vals)
                used_groups.append(g)

        if len(data) >= 2:
            stat, p = kruskal(*data)
        else:
            stat, p = np.nan, np.nan

        rows.append({
            "Gene_Set": set_name,
            "Groups_Used": ";".join(used_groups),
            "Kruskal_H": stat,
            "P_value": p
        })

    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(OUTPUT_DIR, "module_score_all_group_kruskal.csv"), index=False, encoding="utf-8-sig")
    return out

def plot_all_groups_boxplot(merged, set_name, group_order):
    data = []
    labels = []
    for g in group_order:
        vals = merged.loc[merged["group"] == g, set_name].dropna().values
        if len(vals) > 0:
            data.append(vals)
            labels.append(g)

    plt.figure(figsize=(7, 5))
    bp = plt.boxplot(data, labels=labels, patch_artist=True)

    # 柔和填色
    colors = ["#CFE8F3", "#D9EAD3", "#FCE5CD", "#F4CCCC"]
    for patch, color in zip(bp["boxes"], colors[:len(bp["boxes"])]):
        patch.set_facecolor(color)

    # 加散点
    for i, vals in enumerate(data, start=1):
        x = np.random.normal(i, 0.05, size=len(vals))
        plt.scatter(x, vals, alpha=0.5, s=18)

    plt.ylabel("Module score")
    plt.title(f"{set_name} across disease progression groups")
    plt.tight_layout()
    plt.savefig(os.path.join(OUTPUT_DIR, f"{set_name}_all_groups_boxplot.png"), dpi=300)
    plt.close()

def plot_all_groups_mean_trend(summary_df, set_name, group_order):
    tmp = summary_df[summary_df["Gene_Set"] == set_name].copy()
    tmp["Group"] = pd.Categorical(tmp["Group"], categories=group_order, ordered=True)
    tmp = tmp.sort_values("Group")

    plt.figure(figsize=(6, 4))
    plt.plot(tmp["Group"], tmp["Mean"], marker="o")
    plt.ylabel("Mean module score")
    plt.title(f"{set_name} mean trend")
    plt.tight_layout()
    plt.savefig(os.path.join(OUTPUT_DIR, f"{set_name}_mean_trend.png"), dpi=300)
    plt.close()

def plot_core19_vs_module11_scatter(merged):
    tmp = merged[["Core19", "KG_Module11"]].dropna().copy()
    r, p = spearmanr(tmp["Core19"], tmp["KG_Module11"])

    plt.figure(figsize=(5.5, 5))
    plt.scatter(tmp["Core19"], tmp["KG_Module11"], alpha=0.7)
    plt.xlabel("Core19 score")
    plt.ylabel("KG_Module11 score")
    plt.title(f"GSE25097: Core19 vs KG_Module11\nSpearman r={r:.3f}, p={p:.3e}")
    plt.tight_layout()
    plt.savefig(os.path.join(OUTPUT_DIR, "Core19_vs_KG_Module11_scatter.png"), dpi=300)
    plt.close()

    return r, p

# =========================================
# 主流程
# =========================================
expr_df = read_expression_matrix(EXPR_FILE)
meta_df = pd.read_csv(META_FILE, encoding="utf-8-sig")
meta_df.columns = [str(c).replace("\ufeff", "").strip() for c in meta_df.columns]

score_df = compute_module_scores(expr_df, GENE_SETS)
score_df, meta_df = ensure_sample_col(score_df, meta_df)

score_df.to_csv(os.path.join(OUTPUT_DIR, "GSE25097_module_scores.csv"), index=False, encoding="utf-8-sig")

merged, pairwise_stats = compare_groups_pairwise(score_df, meta_df, group_a="cirrhosis", group_b="tumor")
merged.to_csv(os.path.join(OUTPUT_DIR, "GSE25097_module_scores_merged.csv"), index=False, encoding="utf-8-sig")

summary_df = summarize_all_groups(merged, GROUP_ORDER)
kruskal_df = kruskal_all_groups(merged, GROUP_ORDER)

for set_name in ["Core19", "Shared8", "LeidenOnly7", "KG_Module11"]:
    plot_all_groups_boxplot(merged, set_name, GROUP_ORDER)
    plot_all_groups_mean_trend(summary_df, set_name, GROUP_ORDER)

r, p = plot_core19_vs_module11_scatter(merged)

with open(os.path.join(OUTPUT_DIR, "run_summary.json"), "w", encoding="utf-8") as f:
    json.dump({
        "EXPR_FILE": EXPR_FILE,
        "META_FILE": META_FILE,
        "GROUP_ORDER": GROUP_ORDER,
        "core19_vs_module11_spearman_r": float(r),
        "core19_vs_module11_spearman_p": float(p)
    }, f, indent=2, ensure_ascii=False)

print("Done. Results saved to:", OUTPUT_DIR)