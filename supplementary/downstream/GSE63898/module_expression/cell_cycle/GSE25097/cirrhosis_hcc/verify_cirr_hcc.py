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
from scipy.stats import mannwhitneyu, spearmanr

warnings.filterwarnings("ignore")

# =========================================
# 配置
# =========================================
EXPR_FILE = PROJECT_ROOT + "/LIHC/data/geo/process/GSE25097_processed/GSE25097_gene_expression_with_symbols.csv"
META_FILE = PROJECT_ROOT + "/LIHC/data/geo/process/GSE25097_processed/GSE25097_sample_info.csv"

OUTPUT_DIR = PROJECT_ROOT + "/runs/GSE63898_verify/cell_cycle/GSE25097"
os.makedirs(OUTPUT_DIR, exist_ok=True)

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

def compare_groups(score_df, meta_df, group_a="cirrhosis", group_b="tumor"):
    merged = pd.merge(score_df, meta_df, on="sample_id", how="inner")
    stats_rows = []

    for set_name in [c for c in score_df.columns if c != "sample_id"]:
        xa = merged.loc[merged["group"] == group_a, set_name].dropna().values
        xb = merged.loc[merged["group"] == group_b, set_name].dropna().values

        stat, p = mannwhitneyu(xa, xb, alternative="two-sided")

        stats_rows.append({
            "Gene_Set": set_name,
            f"Mean_{group_a}": np.mean(xa),
            f"Mean_{group_b}": np.mean(xb),
            "MannWhitneyU": stat,
            "P_value": p
        })

        plt.figure(figsize=(5, 5))
        plt.boxplot([xa, xb], labels=[group_a, group_b])
        plt.ylabel("Module score")
        plt.title(set_name)
        plt.tight_layout()
        plt.savefig(os.path.join(OUTPUT_DIR, f"{set_name}_{group_a}_vs_{group_b}.png"), dpi=300)
        plt.close()

    stats_df = pd.DataFrame(stats_rows)
    stats_df.to_csv(os.path.join(OUTPUT_DIR, f"module_score_{group_a}_vs_{group_b}_stats.csv"), index=False, encoding="utf-8-sig")
    return merged, stats_df

# =========================================
# 主流程
# =========================================
expr_df = read_expression_matrix(EXPR_FILE)
meta_df = pd.read_csv(META_FILE, encoding="utf-8-sig")
meta_df.columns = [str(c).replace("\ufeff", "").strip() for c in meta_df.columns]

# 对齐列名
if "sample_id" not in meta_df.columns:
    raise ValueError("META_FILE 中需要 sample_id 列")
if "group" not in meta_df.columns:
    raise ValueError("META_FILE 中需要 group 列")

score_df = compute_module_scores(expr_df, GENE_SETS)
score_df = score_df.rename(columns={"sample": "sample_id"})

score_df.to_csv(os.path.join(OUTPUT_DIR, "GSE25097_module_scores.csv"), index=False, encoding="utf-8-sig")

merged, stats_df = compare_groups(score_df, meta_df, group_a="cirrhosis", group_b="tumor")

# Core19 vs Module11 的相关性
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

with open(os.path.join(OUTPUT_DIR, "run_summary.json"), "w", encoding="utf-8") as f:
    json.dump({
        "EXPR_FILE": EXPR_FILE,
        "META_FILE": META_FILE,
        "spearman_core19_vs_module11_r": float(r),
        "spearman_core19_vs_module11_p": float(p)
    }, f, indent=2, ensure_ascii=False)

print("Done. Results saved to:", OUTPUT_DIR)