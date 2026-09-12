#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
cell_cycle_module_layer_analysis.py

目的：
1. 固定 4 个细胞周期相关基因集
2. 做功能富集分析
3. 做 Core19 共表达热图
4. 比较外围基因集与 Core19 的表达耦合强度
5. 在 GSE63898 中计算模块得分并比较 HCC vs cirrhosis
6. 可选：在 TCGA-LIHC 中做外部验证和生存分析

作者建议：
- 先跑到 GSE63898 模块打分部分
- TCGA 部分等你本地准备好表达矩阵和临床表后再打开
"""
# --- K-MAD release: project-root resolution (added during packaging) -----------
import os as _os
PROJECT_ROOT = _os.environ.get(
    'KMAD_PROJECT_ROOT',
    _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')))
# -------------------------------------------------------------------------------

import os
import json
import math
import warnings
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.stats import spearmanr, mannwhitneyu

# 可选依赖
try:
    import gseapy as gp
except Exception:
    gp = None

try:
    from lifelines import KaplanMeierFitter
    from lifelines.statistics import logrank_test
except Exception:
    KaplanMeierFitter = None
    logrank_test = None

warnings.filterwarnings("ignore")


# =========================================================
# 0. 配置区：你需要先改这里
# =========================================================
OUTPUT_DIR = PROJECT_ROOT + "/runs/GSE63898_verify/cell_cycle"
os.makedirs(OUTPUT_DIR, exist_ok=True)

# -----------------------------
# GSE63898 表达矩阵
# 推荐格式：
# 第一列为基因名，后面每列为样本表达值
# 行 = gene, 列 = sample
# -----------------------------
GSE_EXPR_FILE = PROJECT_ROOT + "/LIHC/data/geo/process/GSE63898_processed/GSE63898_gene_expression_with_symbols.csv"

# -----------------------------
# GSE63898 样本分组信息
# 至少两列:
# sample, group
# group 例如: HCC / cirrhosis
# -----------------------------
GSE_META_FILE = PROJECT_ROOT + "/LIHC/data/geo/process/GSE63898_processed/GSE63898_sample_info.csv"

# -----------------------------
# 可选：TCGA-LIHC 本地表达矩阵与临床表
# 如果你暂时没有，就先设为 None
# 表达矩阵：第一列 gene，后面列为样本
# 临床表：至少包含 sample, OS_time, OS_event
# -----------------------------
TCGA_EXPR_FILE = None
TCGA_CLINICAL_FILE = None

# 富集参数
ADJ_P_CUTOFF = 0.05
TOP_N_TERMS = 10

GENESET_LIBRARIES = {
    "GO_BP": "GO_Biological_Process_2023",
    "KEGG": "KEGG_2021_Human",
    "Reactome": "Reactome_2022",
    "Hallmark": "MSigDB_Hallmark_2020",
}

# =========================================================
# 1. 固定四个基因集
# 请根据你最终确认的版本修改
# =========================================================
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


# =========================================================
# 2. 工具函数
# =========================================================
def ensure_dir(path: str):
    os.makedirs(path, exist_ok=True)
    return path


def normalize_gene(g: str) -> str:
    if pd.isna(g):
        return ""
    return str(g).replace("\ufeff", "").strip().upper()


def read_expression_matrix(expr_file: str) -> pd.DataFrame:
    """
    读取表达矩阵
    要求：
      - 第一列是 gene
      - 其余列是样本
      - 返回 index=gene, columns=samples
    """
    if expr_file is None or not os.path.exists(expr_file):
        raise FileNotFoundError(f"表达矩阵不存在: {expr_file}")

    if expr_file.endswith(".tsv") or expr_file.endswith(".txt"):
        df = pd.read_csv(expr_file, sep="\t", encoding="utf-8-sig")
    else:
        df = pd.read_csv(expr_file, encoding="utf-8-sig")

    df.columns = [str(c).replace("\ufeff", "").strip() for c in df.columns]
    first_col = df.columns[0]
    df[first_col] = df[first_col].map(normalize_gene)

    df = df.dropna(subset=[first_col]).copy()
    df = df[df[first_col] != ""].copy()

    # 去重：同名基因取均值
    numeric_cols = [c for c in df.columns if c != first_col]
    for c in numeric_cols:
        df[c] = pd.to_numeric(df[c], errors="coerce")

    df = df.groupby(first_col, as_index=False)[numeric_cols].mean()
    df = df.set_index(first_col)

    return df


def read_metadata(meta_file: str) -> pd.DataFrame:
    if meta_file is None or not os.path.exists(meta_file):
        raise FileNotFoundError(f"样本信息文件不存在: {meta_file}")

    if meta_file.endswith(".tsv") or meta_file.endswith(".txt"):
        meta = pd.read_csv(meta_file, sep="\t", encoding="utf-8-sig")
    else:
        meta = pd.read_csv(meta_file, encoding="utf-8-sig")

    meta.columns = [str(c).replace("\ufeff", "").strip() for c in meta.columns]
    return meta


def zscore_by_gene(expr_df: pd.DataFrame) -> pd.DataFrame:
    """
    按基因（行）做 z-score
    """
    arr = expr_df.values.astype(float)
    mean = np.nanmean(arr, axis=1, keepdims=True)
    std = np.nanstd(arr, axis=1, keepdims=True)
    std[std == 0] = 1.0
    z = (arr - mean) / std
    return pd.DataFrame(z, index=expr_df.index, columns=expr_df.columns)


def save_json(data: dict, path: str):
    with open(path, "w", encoding="utf-8") as f:
        json.dump(data, f, ensure_ascii=False, indent=2)


def fisher_z(r: float) -> float:
    r = max(min(r, 0.999999), -0.999999)
    return 0.5 * np.log((1 + r) / (1 - r))


def inverse_fisher_z(z: float) -> float:
    e = np.exp(2 * z)
    return (e - 1) / (e + 1)


# =========================================================
# 3. 保存基因集表
# =========================================================
def export_gene_sets(gene_sets: Dict[str, List[str]], outdir: str):
    rows = []
    for gs, genes in gene_sets.items():
        genes = [normalize_gene(g) for g in genes]
        genes = [g for g in genes if g]
        rows.append({
            "Gene_Set": gs,
            "Gene_Count": len(genes),
            "Genes": ";".join(genes)
        })
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(outdir, "cell_cycle_gene_sets.csv"), index=False, encoding="utf-8-sig")


# =========================================================
# 4. 功能富集分析
# =========================================================
def standardize_enrichr_result(df: pd.DataFrame) -> pd.DataFrame:
    if df is None or len(df) == 0:
        return pd.DataFrame()

    df = df.copy()

    if "Adjusted P-value" in df.columns:
        df["Adjusted_P_value"] = df["Adjusted P-value"]
    elif "Adjusted_P_value" not in df.columns:
        df["Adjusted_P_value"] = np.nan

    if "P-value" in df.columns:
        df["P_value"] = df["P-value"]
    elif "P_value" not in df.columns:
        df["P_value"] = np.nan

    keep_cols = [c for c in [
        "Term", "Overlap", "P_value", "Adjusted_P_value",
        "Odds Ratio", "Combined Score", "Genes"
    ] if c in df.columns]

    df = df[keep_cols].copy()

    if "Adjusted_P_value" in df.columns and "P_value" in df.columns:
        df = df.sort_values(by=["Adjusted_P_value", "P_value"], ascending=[True, True])

    return df.reset_index(drop=True)


def run_enrichr_for_gene_set(gene_list: List[str], outdir: str, set_name: str):
    if gp is None:
        raise ImportError("gseapy 未安装，请先安装: pip install gseapy")

    ensure_dir(outdir)

    summary_rows = []

    for lib_short, lib_name in GENESET_LIBRARIES.items():
        try:
            enr = gp.enrichr(
                gene_list=gene_list,
                gene_sets=lib_name,
                organism="Human",
                outdir=None,
                cutoff=1.0
            )

            if enr is None or enr.results is None or len(enr.results) == 0:
                df = pd.DataFrame()
            else:
                df = standardize_enrichr_result(enr.results)

            df.to_csv(
                os.path.join(outdir, f"{set_name}_{lib_short}.csv"),
                index=False,
                encoding="utf-8-sig"
            )

            sig_df = df[df["Adjusted_P_value"] < ADJ_P_CUTOFF].copy() if len(df) > 0 else pd.DataFrame()
            top_df = sig_df.head(TOP_N_TERMS) if len(sig_df) > 0 else df.head(TOP_N_TERMS)

            summary_rows.append({
                "Gene_Set": set_name,
                "Library": lib_short,
                "Sig_Term_Count": len(sig_df),
                "Top_Terms": " | ".join(top_df["Term"].tolist()) if len(top_df) > 0 else "",
                "Top_AdjPs": " | ".join(
                    [f"{x:.6e}" if pd.notna(x) else "nan" for x in top_df["Adjusted_P_value"].tolist()]
                ) if len(top_df) > 0 and "Adjusted_P_value" in top_df.columns else ""
            })

        except Exception as e:
            print(f"[WARN] enrichment failed: {set_name} - {lib_short}: {e}")
            summary_rows.append({
                "Gene_Set": set_name,
                "Library": lib_short,
                "Sig_Term_Count": 0,
                "Top_Terms": "",
                "Top_AdjPs": ""
            })

    return pd.DataFrame(summary_rows)


def run_all_enrichment(gene_sets: Dict[str, List[str]], outdir: str):
    enrich_dir = ensure_dir(os.path.join(outdir, "enrichment"))
    all_summary = []

    for set_name, genes in gene_sets.items():
        genes = [normalize_gene(g) for g in genes]
        genes = [g for g in genes if g]
        print(f"[Enrichment] {set_name}: {len(genes)} genes")

        set_outdir = ensure_dir(os.path.join(enrich_dir, set_name))
        summary_df = run_enrichr_for_gene_set(genes, set_outdir, set_name)
        all_summary.append(summary_df)

    summary = pd.concat(all_summary, axis=0, ignore_index=True)
    summary.to_csv(
        os.path.join(outdir, "cell_cycle_gene_set_enrichment_summary.csv"),
        index=False,
        encoding="utf-8-sig"
    )
    return summary


# =========================================================
# 5. Core19 共表达热图
# =========================================================
def plot_core_heatmap(expr_df: pd.DataFrame, core_genes: List[str], outdir: str):
    core_genes = [g for g in core_genes if g in expr_df.index]
    core_expr = expr_df.loc[core_genes]

    corr = core_expr.T.corr(method="spearman")

    plt.figure(figsize=(9, 8))
    plt.imshow(corr.values, aspect="auto")
    plt.colorbar(label="Spearman correlation")
    plt.xticks(range(len(core_genes)), core_genes, rotation=90, fontsize=8)
    plt.yticks(range(len(core_genes)), core_genes, fontsize=8)
    plt.title("Core19 expression correlation heatmap")
    plt.tight_layout()
    plt.savefig(os.path.join(outdir, "core19_correlation_heatmap.png"), dpi=300)
    plt.close()

    corr.to_csv(os.path.join(outdir, "core19_correlation_matrix.csv"), encoding="utf-8-sig")
    return corr


# =========================================================
# 6. 外围基因集到 Core19 的相关性
# =========================================================
def gene_to_core_mean_corr(expr_df: pd.DataFrame, target_genes: List[str], core_genes: List[str]) -> pd.DataFrame:
    """
    对 target_genes 中每个基因，计算它和 core_genes 所有基因的平均 Spearman 相关性
    """
    core_genes = [g for g in core_genes if g in expr_df.index]
    target_genes = [g for g in target_genes if g in expr_df.index]

    rows = []
    for tg in target_genes:
        vals = []
        for cg in core_genes:
            if tg == cg:
                continue
            r, _ = spearmanr(expr_df.loc[tg].values, expr_df.loc[cg].values)
            if pd.notna(r):
                vals.append(r)

        mean_corr = np.mean(vals) if len(vals) > 0 else np.nan
        rows.append({
            "Gene": tg,
            "MeanCorrToCore19": mean_corr
        })

    return pd.DataFrame(rows)


def compare_peripheral_to_core(expr_df: pd.DataFrame, outdir: str):
    core = GENE_SETS["Core19"]
    shared8 = GENE_SETS["Shared8"]
    leiden7 = GENE_SETS["LeidenOnly7"]
    kg11 = GENE_SETS["KG_Module11"]

    df1 = gene_to_core_mean_corr(expr_df, shared8, core)
    df1["Gene_Set"] = "Shared8"

    df2 = gene_to_core_mean_corr(expr_df, leiden7, core)
    df2["Gene_Set"] = "LeidenOnly7"

    df3 = gene_to_core_mean_corr(expr_df, kg11, core)
    df3["Gene_Set"] = "KG_Module11"

    all_df = pd.concat([df1, df2, df3], axis=0, ignore_index=True)
    all_df.to_csv(
        os.path.join(outdir, "peripheral_to_core_correlation.csv"),
        index=False,
        encoding="utf-8-sig"
    )

    # 统计比较
    stats_rows = []
    compare_pairs = [
        ("Shared8", "LeidenOnly7"),
        ("Shared8", "KG_Module11"),
        ("LeidenOnly7", "KG_Module11"),
    ]
    for a, b in compare_pairs:
        xa = all_df.loc[all_df["Gene_Set"] == a, "MeanCorrToCore19"].dropna().values
        xb = all_df.loc[all_df["Gene_Set"] == b, "MeanCorrToCore19"].dropna().values

        if len(xa) > 0 and len(xb) > 0:
            stat, p = mannwhitneyu(xa, xb, alternative="two-sided")
        else:
            stat, p = np.nan, np.nan

        stats_rows.append({
            "GroupA": a,
            "GroupB": b,
            "MeanA": np.mean(xa) if len(xa) > 0 else np.nan,
            "MeanB": np.mean(xb) if len(xb) > 0 else np.nan,
            "MannWhitneyU": stat,
            "P_value": p
        })

    pd.DataFrame(stats_rows).to_csv(
        os.path.join(outdir, "peripheral_to_core_correlation_stats.csv"),
        index=False,
        encoding="utf-8-sig"
    )

    # 画箱线图
    plot_order = ["Shared8", "LeidenOnly7", "KG_Module11"]
    data = [
        all_df.loc[all_df["Gene_Set"] == name, "MeanCorrToCore19"].dropna().values
        for name in plot_order
    ]

    plt.figure(figsize=(7, 5))
    plt.boxplot(data, labels=plot_order)
    plt.ylabel("Mean Spearman correlation to Core19")
    plt.title("Peripheral gene sets coupled to Core19")
    plt.tight_layout()
    plt.savefig(os.path.join(outdir, "peripheral_to_core_correlation_boxplot.png"), dpi=300)
    plt.close()

    return all_df


# =========================================================
# 7. 模块打分
# =========================================================
def compute_module_scores(expr_df: pd.DataFrame, gene_sets: Dict[str, List[str]]) -> pd.DataFrame:
    """
    对每个样本计算模块 score
    这里用按基因 z-score 后取均值
    """
    z_expr = zscore_by_gene(expr_df)

    score_dict = {}
    for set_name, genes in gene_sets.items():
        genes = [normalize_gene(g) for g in genes]
        genes = [g for g in genes if g in z_expr.index]
        if len(genes) == 0:
            score_dict[set_name] = pd.Series(np.nan, index=z_expr.columns)
        else:
            score_dict[set_name] = z_expr.loc[genes].mean(axis=0)

    score_df = pd.DataFrame(score_dict)
    score_df.index.name = "sample"
    score_df = score_df.reset_index()
    return score_df


def plot_module_scores_group_comparison(score_df: pd.DataFrame, meta_df: pd.DataFrame, outdir: str):
    """
    比较 HCC vs cirrhosis 的模块得分
    meta_df 至少包含: geo_accession, group
    """
    # 确保 meta_df 中有 geo_accession 列，并将其重命名为 sample
    if 'geo_accession' not in meta_df.columns:
        raise KeyError("meta_df 缺少 'geo_accession' 列，无法与表达矩阵样本匹配")
    meta_df = meta_df.rename(columns={'geo_accession': 'sample'})
    
    # 确保 score_df 的 sample 列存在（它来自表达矩阵的列名，应该是 GSM 编号）
    if 'sample' not in score_df.columns:
        raise KeyError("score_df 缺少 'sample' 列")
    
    # 合并
    merged = pd.merge(score_df, meta_df, on="sample", how="inner")
    
    if merged.empty:
        raise ValueError("合并后为空，请检查样本名是否匹配（score_df 的 sample 列应为 GSM 编号，与 meta_df 的 geo_accession 一致）")
    
    merged.to_csv(os.path.join(outdir, "module_scores_GSE63898.csv"), index=False, encoding="utf-8-sig")

    sets = [c for c in score_df.columns if c != "sample"]

    stats_rows = []
    for set_name in sets:
        g1 = merged.loc[merged["group"].astype(str).str.upper() == "HCC", set_name].dropna().values
        g2 = merged.loc[merged["group"].astype(str).str.lower().isin(["cirrhosis", "cirrhotic"]), set_name].dropna().values

        if len(g1) > 0 and len(g2) > 0:
            stat, p = mannwhitneyu(g1, g2, alternative="two-sided")
        else:
            stat, p = np.nan, np.nan

        stats_rows.append({
            "Gene_Set": set_name,
            "Mean_HCC": np.mean(g1) if len(g1) > 0 else np.nan,
            "Mean_Cirrhosis": np.mean(g2) if len(g2) > 0 else np.nan,
            "MannWhitneyU": stat,
            "P_value": p
        })

        plt.figure(figsize=(5, 5))
        data = [g1, g2]
        labels = ["HCC", "Cirrhosis"]
        plt.boxplot(data, labels=labels)
        plt.ylabel("Module score")
        plt.title(set_name)
        plt.tight_layout()
        plt.savefig(os.path.join(outdir, f"{set_name}_group_comparison.png"), dpi=300)
        plt.close()

    pd.DataFrame(stats_rows).to_csv(
        os.path.join(outdir, "module_score_group_comparison_stats.csv"),
        index=False,
        encoding="utf-8-sig"
    )

    return merged


# =========================================================
# 8. 可选：TCGA-LIHC 外部验证
# =========================================================
def run_tcga_validation(tcga_expr_file: str, tcga_clinical_file: str, gene_sets: Dict[str, List[str]], outdir: str):
    if tcga_expr_file is None or tcga_clinical_file is None:
        print("[TCGA] 跳过：未提供 TCGA_EXPR_FILE 或 TCGA_CLINICAL_FILE")
        return

    if KaplanMeierFitter is None or logrank_test is None:
        raise ImportError("lifelines 未安装，请先安装: pip install lifelines")

    tcga_expr = read_expression_matrix(tcga_expr_file)
    tcga_cli = read_metadata(tcga_clinical_file)

    score_df = compute_module_scores(tcga_expr, {
        "Core19": gene_sets["Core19"],
        "Shared8": gene_sets["Shared8"],
        "KG_Module11": gene_sets["KG_Module11"]
    })

    merged = pd.merge(score_df, tcga_cli, on="sample", how="inner")
    merged.to_csv(os.path.join(outdir, "TCGA_module_scores.csv"), index=False, encoding="utf-8-sig")

    # 生存分析：按中位数分组
    for set_name in ["Core19", "Shared8", "KG_Module11"]:
        tmp = merged[["sample", set_name, "OS_time", "OS_event"]].dropna().copy()
        if len(tmp) < 10:
            continue

        cutoff = tmp[set_name].median()
        tmp["Score_Group"] = np.where(tmp[set_name] >= cutoff, "High", "Low")

        high = tmp[tmp["Score_Group"] == "High"]
        low = tmp[tmp["Score_Group"] == "Low"]

        result = logrank_test(
            high["OS_time"], low["OS_time"],
            event_observed_A=high["OS_event"],
            event_observed_B=low["OS_event"]
        )

        plt.figure(figsize=(6, 5))
        kmf = KaplanMeierFitter()

        kmf.fit(high["OS_time"], high["OS_event"], label=f"{set_name} High")
        ax = kmf.plot(ci_show=False)

        kmf.fit(low["OS_time"], low["OS_event"], label=f"{set_name} Low")
        kmf.plot(ax=ax, ci_show=False)

        plt.title(f"TCGA-LIHC survival: {set_name}\nlog-rank p={result.p_value:.3e}")
        plt.xlabel("Time")
        plt.ylabel("Overall survival probability")
        plt.tight_layout()
        plt.savefig(os.path.join(outdir, f"TCGA_KM_{set_name}.png"), dpi=300)
        plt.close()


# =========================================================
# 9. 主流程
# =========================================================
def main():
    print("=" * 80)
    print("Cell cycle module layered analysis")
    print("=" * 80)

    save_json({
        "OUTPUT_DIR": OUTPUT_DIR,
        "GSE_EXPR_FILE": GSE_EXPR_FILE,
        "GSE_META_FILE": GSE_META_FILE,
        "TCGA_EXPR_FILE": TCGA_EXPR_FILE,
        "TCGA_CLINICAL_FILE": TCGA_CLINICAL_FILE,
        "GENESETS": GENESET_LIBRARIES,
        "ADJ_P_CUTOFF": ADJ_P_CUTOFF,
        "TOP_N_TERMS": TOP_N_TERMS,
        "GENE_SETS": GENE_SETS
    }, os.path.join(OUTPUT_DIR, "analysis_config.json"))

    # 0. 导出基因集
    export_gene_sets(GENE_SETS, OUTPUT_DIR)

    # 1. 富集分析
    if gp is not None:
        print("[Step 1] Running enrichment...")
        run_all_enrichment(GENE_SETS, OUTPUT_DIR)
    else:
        print("[Step 1] Skip enrichment because gseapy is not installed.")

    # 2. 读取 GSE63898 表达矩阵
    print("[Step 2] Loading GSE expression and metadata...")
    expr_df = read_expression_matrix(GSE_EXPR_FILE)
    meta_df = read_metadata(GSE_META_FILE)

    # 3. Core19 热图
    print("[Step 3] Plotting Core19 correlation heatmap...")
    plot_core_heatmap(expr_df, GENE_SETS["Core19"], OUTPUT_DIR)

    # 4. 外围到核心的相关性
    print("[Step 4] Comparing peripheral coupling to Core19...")
    compare_peripheral_to_core(expr_df, OUTPUT_DIR)

    # 5. 模块打分与组间比较
    print("[Step 5] Calculating module scores in GSE63898...")
    score_df = compute_module_scores(expr_df, GENE_SETS)
    plot_module_scores_group_comparison(score_df, meta_df, OUTPUT_DIR)

    # 6. 可选 TCGA
    print("[Step 6] Optional TCGA validation...")
    run_tcga_validation(TCGA_EXPR_FILE, TCGA_CLINICAL_FILE, GENE_SETS, OUTPUT_DIR)

    print("=" * 80)
    print("Done.")
    print(f"Results saved to: {OUTPUT_DIR}")
    print("=" * 80)


if __name__ == "__main__":
    main()