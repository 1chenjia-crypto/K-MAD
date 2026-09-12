#!/usr/bin/env python
# -*- coding: utf-8 -*-

# --- K-MAD release: project-root resolution (added during packaging) -----------
import os as _os
PROJECT_ROOT = _os.environ.get(
    'KMAD_PROJECT_ROOT',
    _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')))
# -------------------------------------------------------------------------------
import os
import warnings
from pathlib import Path
from typing import List

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

try:
    import gseapy as gp
except Exception:
    gp = None

warnings.filterwarnings("ignore")


# =========================================================
# 0. 配置区
# =========================================================

BASE_DIR = Path(PROJECT_ROOT + "/runs/GSE63898_verify/CYP_metabolism/main_module/coreCYP")

# 这里用你刚刚 Venn 输出的 CoreCYP 基因列表
CORECYP_GENE_FILE = Path(PROJECT_ROOT + "/runs/GSE63898_verify/CYP_metabolism/main_module/venn_output/CoreCYP_genes.txt")

OUTPUT_DIR = Path(PROJECT_ROOT + "/runs/GSE63898_verify/CYP_metabolism/main_module/coreCYP/corecyp_enrichment_barplot")
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

ADJ_P_CUTOFF = 0.05
TOP_N_TERMS = 10

GENESET_LIBRARIES = {
    "GO": "GO_Biological_Process_2023",
    "KEGG": "KEGG_2021_Human",
    "Reactome": "Reactome_2022",
    "Hallmark": "MSigDB_Hallmark_2020",
}

CATEGORY_ORDER = ["GO", "KEGG", "Reactome", "Hallmark"]

LIB_COLORS = {
    "GO": "#66c2a5",
    "KEGG": "#8da0cb",
    "Reactome": "#fc8d62",
    "Hallmark": "#e78ac3",
}


# =========================================================
# 1. 工具函数
# =========================================================

def normalize_gene(g: str) -> str:
    if pd.isna(g):
        return ""
    return str(g).replace("\ufeff", "").strip().upper()


def load_gene_list(gene_file: Path) -> List[str]:
    if not gene_file.exists():
        raise FileNotFoundError(f"CoreCYP gene file not found: {gene_file}")

    genes = []
    with open(gene_file, "r", encoding="utf-8") as f:
        for line in f:
            g = normalize_gene(line)
            if g:
                genes.append(g)

    # 去重，保留顺序
    seen = set()
    uniq = []
    for g in genes:
        if g not in seen:
            uniq.append(g)
            seen.add(g)

    return uniq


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

    keep_cols = [
        c for c in [
            "Term",
            "Overlap",
            "P_value",
            "Adjusted_P_value",
            "Odds Ratio",
            "Combined Score",
            "Genes",
        ]
        if c in df.columns
    ]

    df = df[keep_cols].copy()

    df["Adjusted_P_value"] = pd.to_numeric(df["Adjusted_P_value"], errors="coerce")
    df["P_value"] = pd.to_numeric(df["P_value"], errors="coerce")

    df = df.dropna(subset=["Adjusted_P_value"])
    df = df.sort_values(["Adjusted_P_value", "P_value"], ascending=[True, True])

    return df.reset_index(drop=True)


def select_terms_for_plot(df: pd.DataFrame, category: str) -> pd.DataFrame:
    """
    1) 显著通路数 >= TOP_N_TERMS -> 取前 TOP_N_TERMS 个显著通路
    2) 显著通路数 1~9 -> 取所有显著通路
    3) 显著通路数 0 -> fallback 取总体前 TOP_N_TERMS 个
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


def run_corecyp_enrichment(corecyp_genes: List[str], outdir: Path) -> pd.DataFrame:
    if gp is None:
        raise ImportError("gseapy 未安装，请先安装：pip install gseapy")

    results_all = []

    for lib_short, lib_name in GENESET_LIBRARIES.items():
        print(f"[Enrichment] CoreCYP - {lib_short}: {lib_name}")

        try:
            enr = gp.enrichr(
                gene_list=corecyp_genes,
                gene_sets=lib_name,
                organism="Human",
                outdir=None,
                cutoff=1.0,
            )

            if enr is None or enr.results is None or len(enr.results) == 0:
                df = pd.DataFrame()
            else:
                df = standardize_enrichr_result(enr.results)

            raw_out = outdir / f"CoreCYP_{lib_short}_raw.csv"
            df.to_csv(raw_out, index=False, encoding="utf-8-sig")

            selected = select_terms_for_plot(df, lib_short)
            selected_out = outdir / f"CoreCYP_{lib_short}_selected.csv"
            selected.to_csv(selected_out, index=False, encoding="utf-8-sig")

            if len(selected) > 0:
                results_all.append(selected)

        except Exception as e:
            print(f"[WARN] enrichment failed for {lib_short}: {e}")

    if len(results_all) == 0:
        return pd.DataFrame()

    combined = pd.concat(results_all, axis=0, ignore_index=True)
    combined.to_csv(
        outdir / "CoreCYP_enrichment_selected_for_plot.csv",
        index=False,
        encoding="utf-8-sig",
    )

    return combined


def beautify_term(term: str) -> str:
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


def plot_corecyp_enrichment_barplot(df: pd.DataFrame, outdir: Path):
    if df is None or len(df) == 0:
        print("[WARN] no enrichment terms to plot.")
        return

    df = df.copy()
    df["Category"] = pd.Categorical(
        df["Category"],
        categories=CATEGORY_ORDER,
        ordered=True,
    )
    df["Term"] = df["Term"].map(beautify_term)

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
    ax.set_title(
        "Pathway enrichment profile of CoreCYP",
        fontsize=16,
        fontweight="bold",
        pad=10,
    )

    from matplotlib.patches import Patch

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

    png_out = outdir / "CoreCYP_enrichment_barplot.png"
    pdf_out = outdir / "CoreCYP_enrichment_barplot.pdf"

    plt.savefig(png_out, dpi=400, bbox_inches="tight")
    plt.savefig(pdf_out, bbox_inches="tight")
    plt.close()

    print(f"[Saved] {png_out}")
    print(f"[Saved] {pdf_out}")


# =========================================================
# 2. 主流程
# =========================================================

def main():
    print("=" * 80)
    print("CoreCYP enrichment analysis and barplot")
    print("=" * 80)

    corecyp_genes = load_gene_list(CORECYP_GENE_FILE)

    print(f"[CoreCYP] loaded {len(corecyp_genes)} genes")
    print(corecyp_genes)

    with open(OUTPUT_DIR / "CoreCYP_gene_list.txt", "w", encoding="utf-8") as f:
        for g in corecyp_genes:
            f.write(g + "\n")

    enrich_df = run_corecyp_enrichment(corecyp_genes, OUTPUT_DIR)

    if enrich_df is not None and len(enrich_df) > 0:
        print("\nSelected enrichment terms:")
        print(enrich_df[["Category", "Term", "Adjusted_P_value", "neglog10_adjP"]].to_string(index=False))

    plot_corecyp_enrichment_barplot(enrich_df, OUTPUT_DIR)

    print("=" * 80)
    print("Done.")
    print(f"Output directory: {OUTPUT_DIR}")
    print("=" * 80)


if __name__ == "__main__":
    main()