#!/usr/bin/env python
# -*- coding: utf-8 -*-

# --- K-MAD release: project-root resolution (added during packaging) -----------
import os as _os
PROJECT_ROOT = _os.environ.get(
    'KMAD_PROJECT_ROOT',
    _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')))
# -------------------------------------------------------------------------------
from pathlib import Path
import math
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Patch


# =========================================================
# 0. 路径设置
# =========================================================
DEA_DIR = Path(PROJECT_ROOT + "/GSE63898_cirrhosis_hcc/DEA/result")
ENRICH_DIR = DEA_DIR / "DEG_enrichment"

OUT_DIR = DEA_DIR / "figure2_corestyle_barplot"
OUT_DIR.mkdir(parents=True, exist_ok=True)

ALL_DEG_FILE = DEA_DIR / "GSE63898_gene_level_all.csv"

UP_FILES = {
    "GO": ENRICH_DIR / "Up_DEGs" / "Up_DEGs_GO_BP_enrichment_sig.csv",
    "KEGG": ENRICH_DIR / "Up_DEGs" / "Up_DEGs_KEGG_enrichment_sig.csv",
    "Reactome": ENRICH_DIR / "Up_DEGs" / "Up_DEGs_Reactome_enrichment_sig.csv",
    "Hallmark": ENRICH_DIR / "Up_DEGs" / "Up_DEGs_Hallmark_enrichment_sig.csv",
}

DOWN_FILES = {
    "GO": ENRICH_DIR / "Down_DEGs" / "Down_DEGs_GO_BP_enrichment_sig.csv",
    "KEGG": ENRICH_DIR / "Down_DEGs" / "Down_DEGs_KEGG_enrichment_sig.csv",
    "Reactome": ENRICH_DIR / "Down_DEGs" / "Down_DEGs_Reactome_enrichment_sig.csv",
    "Hallmark": ENRICH_DIR / "Down_DEGs" / "Down_DEGs_Hallmark_enrichment_sig.csv",
}


# =========================================================
# 1. 参数
# =========================================================
ADJ_P_CUTOFF = 0.05
TOP_N_TERMS = 10

P_CUTOFF = 0.001
LOGFC_CUTOFF = 1.0

CATEGORY_ORDER = ["GO", "KEGG", "Reactome", "Hallmark"]

LIB_COLORS = {
    "GO": "#66c2a5",
    "KEGG": "#8da0cb",
    "Reactome": "#fc8d62",
    "Hallmark": "#e78ac3",
}

VOLCANO_COLORS = {
    "Up": "#D73027",
    "Down": "#4575B4",
    "Not Sig": "#BDBDBD",
}


# =========================================================
# 2. 工具函数
# =========================================================
def standardize_enrichment_result(df: pd.DataFrame, category: str) -> pd.DataFrame:
    """
    标准化富集结果列名，使其兼容 enrich.py 输出。
    """
    if df is None or len(df) == 0:
        return pd.DataFrame()

    df = df.copy()

    if "Adjusted P-value" in df.columns:
        df["Adjusted_P_value"] = df["Adjusted P-value"]
    elif "Adjusted_P_value" not in df.columns:
        raise ValueError(f"{category} result missing Adjusted_P_value column")

    if "P-value" in df.columns:
        df["P_value"] = df["P-value"]
    elif "P_value" not in df.columns:
        df["P_value"] = np.nan

    if "Overlap" in df.columns and "Overlap_Ratio" not in df.columns:
        df["Overlap_Ratio"] = df["Overlap"]

    keep_cols = [
        c for c in [
            "Term",
            "Overlap_Ratio",
            "P_value",
            "Adjusted_P_value",
            "Odds Ratio",
            "Combined Score",
            "Genes",
        ]
        if c in df.columns
    ]

    df = df[keep_cols].copy()
    df["Category"] = category

    df["Adjusted_P_value"] = pd.to_numeric(df["Adjusted_P_value"], errors="coerce")
    df["P_value"] = pd.to_numeric(df["P_value"], errors="coerce")

    df = df.dropna(subset=["Adjusted_P_value"])
    df = df.sort_values(["Adjusted_P_value", "P_value"], ascending=[True, True])

    return df.reset_index(drop=True)


def select_terms_for_plot(df: pd.DataFrame, category: str) -> pd.DataFrame:
    """
    与 Core19 代码保持一致：
    1) 显著通路数 >= TOP_N_TERMS -> 取前 TOP_N_TERMS 个显著通路
    2) 显著通路数 1~9 -> 取所有显著通路
    3) 显著通路数 0 -> fallback 取总体前 TOP_N_TERMS
    """
    if df is None or len(df) == 0:
        return pd.DataFrame()

    df = df.copy()
    df["Category"] = category

    sig_df = df[df["Adjusted_P_value"] < ADJ_P_CUTOFF].copy()

    if len(sig_df) >= TOP_N_TERMS:
        selected = sig_df.head(TOP_N_TERMS).copy()
        selected["Selection_Status"] = f"top{TOP_N_TERMS}_significant"
    elif len(sig_df) > 0:
        selected = sig_df.copy()
        selected["Selection_Status"] = "all_significant"
    else:
        selected = df.head(TOP_N_TERMS).copy()
        selected["Selection_Status"] = f"fallback_top{TOP_N_TERMS}_overall"

    selected["Adjusted_P_value"] = selected["Adjusted_P_value"].clip(lower=1e-300)
    selected["neglog10_adjP"] = -np.log10(selected["Adjusted_P_value"])

    return selected.reset_index(drop=True)


def beautify_term(term: str) -> str:
    """
    尽量保持 Core19 图风格：保留 GO ID / Reactome ID，
    只对 Hallmark 名称做必要美化。
    """
    if pd.isna(term):
        return ""

    term = str(term).strip()

    if term.startswith("HALLMARK_"):
        term = term.replace("HALLMARK_", "")
        term = term.replace("_", " ")
        term = term.title()

    term = term.replace("G2M", "G2-M")
    term = term.replace("Tnfa", "TNF-alpha")
    term = term.replace("Nfkb", "NF-kB")
    term = term.replace("Uv", "UV")
    term = term.replace("Dna", "DNA")

    return term


def load_selected_enrichment(file_dict: dict, prefix: str) -> pd.DataFrame:
    """
    读取 Up 或 Down 的四数据库富集结果，并拼接为一个 combined dataframe。
    """
    all_selected = []

    for category in CATEGORY_ORDER:
        file_path = file_dict.get(category)

        if file_path is None or not file_path.exists():
            print(f"[WARN] missing {category}: {file_path}")
            continue

        raw_df = pd.read_csv(file_path)
        std_df = standardize_enrichment_result(raw_df, category)

        raw_out = OUT_DIR / f"{prefix}_{category}_raw.csv"
        std_df.to_csv(raw_out, index=False, encoding="utf-8-sig")

        selected = select_terms_for_plot(std_df, category)

        selected_out = OUT_DIR / f"{prefix}_{category}_selected.csv"
        selected.to_csv(selected_out, index=False, encoding="utf-8-sig")

        if len(selected) > 0:
            all_selected.append(selected)

    if len(all_selected) == 0:
        return pd.DataFrame()

    combined = pd.concat(all_selected, axis=0, ignore_index=True)
    combined.to_csv(
        OUT_DIR / f"{prefix}_enrichment_selected_for_plot.csv",
        index=False,
        encoding="utf-8-sig",
    )

    return combined


# =========================================================
# 3. 火山图
# =========================================================
def plot_volcano():
    df = pd.read_csv(ALL_DEG_FILE)
    df["adj.P.Val"] = df["adj.P.Val"].replace(0, 1e-300)

    def classify(row):
        if row["adj.P.Val"] < P_CUTOFF and row["logFC"] > LOGFC_CUTOFF:
            return "Up"
        elif row["adj.P.Val"] < P_CUTOFF and row["logFC"] < -LOGFC_CUTOFF:
            return "Down"
        else:
            return "Not Sig"

    df["Significance"] = df.apply(classify, axis=1)
    df["neglog10_adjP"] = -np.log10(df["adj.P.Val"])

    fig, ax = plt.subplots(figsize=(6.5, 5.8))

    for label, alpha, size in [
        ("Not Sig", 0.45, 8),
        ("Down", 0.75, 10),
        ("Up", 0.75, 10),
    ]:
        sub = df[df["Significance"] == label]
        ax.scatter(
            sub["logFC"],
            sub["neglog10_adjP"],
            c=VOLCANO_COLORS[label],
            alpha=alpha,
            s=size,
            label=label,
            edgecolors="none",
        )

    ax.axvline(LOGFC_CUTOFF, linestyle="--", linewidth=1, color="black")
    ax.axvline(-LOGFC_CUTOFF, linestyle="--", linewidth=1, color="black")
    ax.axhline(-math.log10(P_CUTOFF), linestyle="--", linewidth=1, color="black")

    ax.set_xlabel("log2 Fold Change", fontsize=12)
    ax.set_ylabel("-log10(adjusted P-value)", fontsize=12)
    ax.set_title("Volcano plot of DEGs", fontsize=15, fontweight="bold", pad=10)
    ax.legend(frameon=False, fontsize=10)

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    plt.tight_layout()

    png_out = OUT_DIR / "Figure2A_volcano.png"
    pdf_out = OUT_DIR / "Figure2A_volcano.pdf"

    plt.savefig(png_out, dpi=400, bbox_inches="tight")
    plt.savefig(pdf_out, bbox_inches="tight")
    plt.close()

    print(f"[Saved] {png_out}")
    print(f"[Saved] {pdf_out}")


# =========================================================
# 4. Core19 风格横向 barplot
# =========================================================
def plot_enrichment_barplot(df: pd.DataFrame, title: str, prefix: str):
    """
    风格对齐 Core19:
    - 横向条形图
    - 按数据库分块显示
    - 固定数据库顺序和配色
    - 每个数据库内部按 adjP 升序
    """
    if df is None or len(df) == 0:
        print(f"[WARN] no enrichment terms to plot for {prefix}")
        return

    df = df.copy()
    df["Category"] = pd.Categorical(
        df["Category"],
        categories=CATEGORY_ORDER,
        ordered=True,
    )
    df["Term"] = df["Term"].map(beautify_term)

    # 和 Core19 一致：先按数据库，再按显著性排序
    df = df.sort_values(
        ["Category", "Adjusted_P_value"],
        ascending=[True, True],
    ).reset_index(drop=True)

    plot_df = df.iloc[::-1].copy()

    n_terms = len(plot_df)
    fig_h = max(6, n_terms * 0.38)

    fig, ax = plt.subplots(figsize=(12, fig_h))

    y = np.arange(n_terms)
    colors = [LIB_COLORS[str(c)] for c in plot_df["Category"]]

    ax.barh(
        y,
        plot_df["neglog10_adjP"].values,
        color=colors,
        edgecolor="black",
        linewidth=0.25,
        height=0.75,
    )

    ax.set_yticks(y)
    ax.set_yticklabels(plot_df["Term"].tolist(), fontsize=8)
    ax.set_xlabel(r"$-\log_{10}(\mathrm{adj}P)$", fontsize=12, fontweight="bold")
    ax.set_title(title, fontsize=16, fontweight="bold", pad=10)

    legend_handles = [
        Patch(facecolor=LIB_COLORS[k], edgecolor="black", label=k)
        for k in CATEGORY_ORDER
    ]
    ax.legend(
        handles=legend_handles,
        title=None,
        loc="lower right",
        frameon=False,
        fontsize=10,
    )

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="x", linestyle="--", alpha=0.25)
    ax.tick_params(axis="x", labelsize=10)
    ax.tick_params(axis="y", length=0)

    plt.tight_layout()

    png_out = OUT_DIR / f"{prefix}_barplot.png"
    pdf_out = OUT_DIR / f"{prefix}_barplot.pdf"

    plt.savefig(png_out, dpi=400, bbox_inches="tight")
    plt.savefig(pdf_out, bbox_inches="tight")
    plt.close()

    print(f"[Saved] {png_out}")
    print(f"[Saved] {pdf_out}")


# =========================================================
# 5. 主流程
# =========================================================
def main():
    print("=" * 80)
    print("Plotting Figure 2 in Core19-style barplot format")
    print("=" * 80)

    plot_volcano()

    up_df = load_selected_enrichment(UP_FILES, prefix="Up_DEGs")
    plot_enrichment_barplot(
        up_df,
        title="Pathway enrichment profile of upregulated DEGs",
        prefix="Figure2B_up_DEGs_enrichment",
    )

    down_df = load_selected_enrichment(DOWN_FILES, prefix="Down_DEGs")
    plot_enrichment_barplot(
        down_df,
        title="Pathway enrichment profile of downregulated DEGs",
        prefix="Figure2C_down_DEGs_enrichment",
    )

    print("=" * 80)
    print("Done.")
    print(f"Output directory: {OUT_DIR}")
    print("=" * 80)


if __name__ == "__main__":
    main()