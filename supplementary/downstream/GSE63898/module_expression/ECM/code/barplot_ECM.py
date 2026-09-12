#!/usr/bin/env python
# -*- coding: utf-8 -*-

# --- K-MAD release: project-root resolution (added during packaging) -----------
import os as _os
PROJECT_ROOT = _os.environ.get(
    'KMAD_PROJECT_ROOT',
    _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')))
# -------------------------------------------------------------------------------
import re
import warnings
from pathlib import Path
from typing import List, Dict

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

BASE_DIR = Path(
    PROJECT_ROOT + "/runs/GSE63898_verify/ECM"
)

MODULE_FILES = {
    "K-MAD ECM": BASE_DIR / "KMAD.txt",
    "PPI-Leiden ECM": BASE_DIR / "PPI-Leiden.txt",
}

OUTPUT_DIR = BASE_DIR / "enrichment_top10_per_database_barplot"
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

def safe_name(x: str) -> str:
    return (
        str(x)
        .replace(" ", "_")
        .replace("-", "_")
        .replace("/", "_")
        .replace("(", "")
        .replace(")", "")
    )


def normalize_gene(g: str) -> str:
    if pd.isna(g):
        return ""
    return str(g).replace("\ufeff", "").strip().upper()


def load_gene_list(gene_file: Path) -> List[str]:
    if not gene_file.exists():
        raise FileNotFoundError(f"Gene file not found: {gene_file}")

    text = gene_file.read_text(encoding="utf-8", errors="ignore")

    for sep in [",", ";", "\t", "\r", " "]:
        text = text.replace(sep, "\n")

    genes = []
    for line in text.split("\n"):
        g = normalize_gene(line)
        if g:
            genes.append(g)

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

    df = df.sort_values(
        ["Adjusted_P_value", "P_value"],
        ascending=[True, True],
    )

    return df.reset_index(drop=True)


def beautify_term(term: str) -> str:
    if pd.isna(term):
        return ""

    term = str(term).strip()

    term = term.replace("HALLMARK_", "")
    term = term.replace("_", " ")
    term = re.sub(r"\s+", " ", term)

    # 先 title，再修正常见缩写
    term = term.title()

    replacements = {
        "Tnfa": "TNF-alpha",
        "Nfkb": "NF-kB",
        "Il6": "IL-6",
        "Jak": "JAK",
        "Stat3": "STAT3",
        "Dna": "DNA",
        "Rna": "RNA",
        "Tgf": "TGF",
        "Tgfb": "TGFB",
        "Ecm": "ECM",
        "Emt": "EMT",
        "P53": "p53",
        "R-Hsa": "R-HSA",
        "Gpcr": "GPCR",
        "Hdac": "HDAC",
        "Jak-Stat": "JAK-STAT",
    }

    for old, new in replacements.items():
        term = term.replace(old, new)

    return term


def shorten_label(x: str, max_len: int = 78) -> str:
    x = str(x)
    if len(x) <= max_len:
        return x
    return x[:max_len] + "..."


# =========================================================
# 2. 每个数据库单独选择 top10
# =========================================================

def select_terms_for_plot(df: pd.DataFrame, category: str) -> pd.DataFrame:
    """
    参考 CoreChemo 代码逻辑：
    1) 显著通路数 >= TOP_N_TERMS -> 取前 TOP_N_TERMS 个显著通路
    2) 显著通路数 1~9 -> 取所有显著通路
    3) 显著通路数 0 -> fallback 取总体前 TOP_N_TERMS 个

    注意：
    - 每个数据库单独执行该函数
    - 不做 ECM keyword 筛选
    """
    if df is None or len(df) == 0:
        return pd.DataFrame()

    df = df.copy()
    df["Category"] = category

    sig_df = df[df["Adjusted_P_value"] < ADJ_P_CUTOFF].copy()

    if len(sig_df) >= TOP_N_TERMS:
        selected = sig_df.head(TOP_N_TERMS).copy()
        selected["Selection_Status"] = f"{category}_top{TOP_N_TERMS}_significant"
    elif len(sig_df) > 0:
        selected = sig_df.copy()
        selected["Selection_Status"] = f"{category}_all_significant"
    else:
        selected = df.head(TOP_N_TERMS).copy()
        selected["Selection_Status"] = f"{category}_fallback_top{TOP_N_TERMS}_overall"

    selected["Adjusted_P_value"] = selected["Adjusted_P_value"].clip(lower=1e-300)
    selected["neglog10_adjP"] = -np.log10(selected["Adjusted_P_value"])

    return selected.reset_index(drop=True)


def run_module_enrichment(module_name: str, genes: List[str], outdir: Path) -> pd.DataFrame:
    if gp is None:
        raise ImportError("gseapy 未安装，请先安装：pip install gseapy")

    results_selected = []
    results_raw = []

    for lib_short, lib_name in GENESET_LIBRARIES.items():
        print(f"[Enrichment] {module_name} - {lib_short}: {lib_name}")

        try:
            enr = gp.enrichr(
                gene_list=genes,
                gene_sets=lib_name,
                organism="Human",
                outdir=None,
                cutoff=1.0,
            )

            if enr is None or enr.results is None or len(enr.results) == 0:
                df = pd.DataFrame()
            else:
                df = standardize_enrichr_result(enr.results)

            df["Method"] = module_name
            df["Category"] = lib_short
            df["Gene_Count"] = len(genes)

            if len(df) > 0:
                df["Term_clean"] = df["Term"].map(beautify_term)
                df["Adjusted_P_value"] = df["Adjusted_P_value"].clip(lower=1e-300)
                df["neglog10_adjP"] = -np.log10(df["Adjusted_P_value"])

            raw_out = outdir / f"{safe_name(module_name)}_{lib_short}_raw.csv"
            df.to_csv(raw_out, index=False, encoding="utf-8-sig")

            if len(df) > 0:
                results_raw.append(df)

            selected = select_terms_for_plot(df, lib_short)

            selected_out = outdir / f"{safe_name(module_name)}_{lib_short}_selected_top{TOP_N_TERMS}.csv"
            selected.to_csv(selected_out, index=False, encoding="utf-8-sig")

            if len(selected) > 0:
                results_selected.append(selected)

        except Exception as e:
            print(f"[WARN] enrichment failed for {module_name} - {lib_short}: {e}")

    if len(results_raw) > 0:
        raw_combined = pd.concat(results_raw, axis=0, ignore_index=True)
        raw_combined.to_csv(
            outdir / f"{safe_name(module_name)}_all_enrichment_results.csv",
            index=False,
            encoding="utf-8-sig",
        )

        sig_combined = raw_combined[
            raw_combined["Adjusted_P_value"] < ADJ_P_CUTOFF
        ].copy()

        sig_combined.to_csv(
            outdir / f"{safe_name(module_name)}_all_significant_terms.csv",
            index=False,
            encoding="utf-8-sig",
        )

    if len(results_selected) == 0:
        return pd.DataFrame()

    selected_combined = pd.concat(results_selected, axis=0, ignore_index=True)
    selected_combined.to_csv(
        outdir / f"{safe_name(module_name)}_selected_top{TOP_N_TERMS}_per_database_for_plot.csv",
        index=False,
        encoding="utf-8-sig",
    )

    return selected_combined


# =========================================================
# 3. 作图：单个模块 barplot
# =========================================================

def plot_single_module_barplot(df: pd.DataFrame, module_name: str, outdir: Path):
    if df is None or len(df) == 0:
        print(f"[WARN] no enrichment terms to plot for {module_name}.")
        return

    df = df.copy()

    df["Category"] = pd.Categorical(
        df["Category"],
        categories=CATEGORY_ORDER,
        ordered=True,
    )

    df["Term_plot"] = df["Term_clean"].map(lambda x: shorten_label(x, 86))

    df = df.sort_values(
        ["Category", "Adjusted_P_value"],
        ascending=[True, True],
    ).reset_index(drop=True)

    plot_df = df.iloc[::-1].copy()

    n_terms = len(plot_df)
    fig_h = max(8, n_terms * 0.34)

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
    ax.set_yticklabels(plot_df["Term_plot"].tolist(), fontsize=7.8)

    ax.set_xlabel(
        r"$-\log_{10}(\mathrm{adj}P)$",
        fontsize=12,
        fontweight="bold",
    )

    ax.set_title(
        f"Pathway enrichment profile of {module_name}",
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

    png_out = outdir / f"Figure6b_{safe_name(module_name)}_top{TOP_N_TERMS}_per_database_barplot.png"
    pdf_out = outdir / f"Figure6b_{safe_name(module_name)}_top{TOP_N_TERMS}_per_database_barplot.pdf"

    plt.savefig(png_out, dpi=400, bbox_inches="tight")
    plt.savefig(pdf_out, bbox_inches="tight")
    plt.close()

    print(f"[Saved] {png_out}")
    print(f"[Saved] {pdf_out}")


# =========================================================
# 4. 作图：两个模块并排 barplot
# =========================================================

def plot_two_panel_barplot(selected_all: pd.DataFrame, outdir: Path):
    if selected_all is None or len(selected_all) == 0:
        return

    methods = ["K-MAD ECM", "PPI-Leiden ECM"]

    fig, axes = plt.subplots(
        1,
        2,
        figsize=(22, 13.5),
        sharex=False,
    )

    max_x = selected_all["neglog10_adjP"].max() * 1.08

    for ax, method in zip(axes, methods):
        df = selected_all[selected_all["Method"] == method].copy()

        df["Category"] = pd.Categorical(
            df["Category"],
            categories=CATEGORY_ORDER,
            ordered=True,
        )

        df["Term_plot"] = df["Term_clean"].map(lambda x: shorten_label(x, 58))

        df = df.sort_values(
            ["Category", "Adjusted_P_value"],
            ascending=[True, True],
        ).reset_index(drop=True)

        plot_df = df.iloc[::-1].copy()

        y = np.arange(len(plot_df))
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
        ax.set_yticklabels(plot_df["Term_plot"].tolist(), fontsize=6.8)

        ax.set_xlim(0, max_x)

        ax.set_xlabel(
            r"$-\log_{10}(\mathrm{adj}P)$",
            fontsize=11,
            fontweight="bold",
        )

        ax.set_title(
            method,
            fontsize=15,
            fontweight="bold",
            pad=8,
        )

        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

        ax.grid(axis="x", linestyle="--", alpha=0.25)

        ax.tick_params(axis="x", labelsize=9)
        ax.tick_params(axis="y", length=0)

    from matplotlib.patches import Patch

    legend_handles = [
        Patch(facecolor=LIB_COLORS[k], edgecolor="black", label=k)
        for k in CATEGORY_ORDER
    ]

    fig.legend(
        handles=legend_handles,
        loc="lower center",
        ncol=4,
        frameon=False,
        fontsize=11,
    )

    fig.suptitle(
        f"Top {TOP_N_TERMS} enriched pathways per database",
        fontsize=17,
        fontweight="bold",
        y=0.985,
    )

    plt.tight_layout(rect=[0, 0.06, 1, 0.955])

    png_out = outdir / f"Figure6b_ECM_top{TOP_N_TERMS}_per_database_two_panel_barplot.png"
    pdf_out = outdir / f"Figure6b_ECM_top{TOP_N_TERMS}_per_database_two_panel_barplot.pdf"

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
    print("Figure 6b: ECM enrichment top10 per database barplots")
    print("=" * 80)

    all_selected = []

    for module_name, gene_file in MODULE_FILES.items():
        module_dir = OUTPUT_DIR / safe_name(module_name)
        module_dir.mkdir(parents=True, exist_ok=True)

        genes = load_gene_list(gene_file)

        print("\n" + "=" * 80)
        print(f"[{module_name}] loaded {len(genes)} genes")
        print(genes)

        with open(module_dir / "gene_list.txt", "w", encoding="utf-8") as f:
            for g in genes:
                f.write(g + "\n")

        selected_df = run_module_enrichment(module_name, genes, module_dir)

        if selected_df is not None and len(selected_df) > 0:
            print(f"\nSelected enrichment terms for {module_name}:")
            print(
                selected_df[
                    [
                        "Category",
                        "Term_clean",
                        "Adjusted_P_value",
                        "neglog10_adjP",
                        "Genes",
                        "Selection_Status",
                    ]
                ].to_string(index=False)
            )

            plot_single_module_barplot(selected_df, module_name, module_dir)

            all_selected.append(selected_df)

    if len(all_selected) > 0:
        combined_selected = pd.concat(all_selected, axis=0, ignore_index=True)

        combined_selected.to_csv(
            OUTPUT_DIR / f"Figure6b_ECM_top{TOP_N_TERMS}_per_database_selected_terms_combined.csv",
            index=False,
            encoding="utf-8-sig",
        )

        plot_two_panel_barplot(combined_selected, OUTPUT_DIR)

    print("=" * 80)
    print("Done.")
    print(f"Output directory: {OUTPUT_DIR}")
    print("=" * 80)


if __name__ == "__main__":
    main()