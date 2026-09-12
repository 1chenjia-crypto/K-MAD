#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
Simplified Figure 4c:
K-MAD Module_11 / checkpoint-brake module enrichment barplot.

This script does NOT rerun enrichment.
It reads the selected enrichment results already generated from:

${KMAD_PROJECT_ROOT}/runs/GSE63898_verify/cell_cycle/other_gene/module11_checkpoint_brake_enrichment/KMAD_Module11_enrichment_selected_for_plot.csv

Then it keeps only manuscript-relevant terms related to:
- negative regulation of CDK activity
- cell-cycle regulation
- p53 signaling
- G1/S transition
- SASP / senescence
- apoptosis / inflammatory stress

Author: (K-MAD authors)
"""
# --- K-MAD release: project-root resolution (added during packaging) -----------
import os as _os
PROJECT_ROOT = _os.environ.get(
    'KMAD_PROJECT_ROOT',
    _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')))
# -------------------------------------------------------------------------------

from pathlib import Path
import re

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Patch


# =========================================================
# 0. Path settings
# =========================================================

BASE_DIR = Path(
    PROJECT_ROOT + "/runs/GSE63898_verify/cell_cycle/other_gene/module11_checkpoint_brake_enrichment"
)

INPUT_CSV = BASE_DIR / "KMAD_Module11_enrichment_selected_for_plot.csv"

OUTDIR = BASE_DIR / "simplified_main_figure"
OUTDIR.mkdir(parents=True, exist_ok=True)

PNG_OUT = OUTDIR / "Figure4c_KMAD_Module11_checkpoint_brake_enrichment_simplified.png"
PDF_OUT = OUTDIR / "Figure4c_KMAD_Module11_checkpoint_brake_enrichment_simplified.pdf"
CSV_OUT = OUTDIR / "Figure4c_KMAD_Module11_checkpoint_brake_enrichment_simplified_terms.csv"


# =========================================================
# 1. Plot style settings
# =========================================================

CATEGORY_ORDER = ["GO", "KEGG", "Reactome", "Hallmark"]

LIB_COLORS = {
    "GO": "#66c2a5",
    "KEGG": "#8da0cb",
    "Reactome": "#fc8d62",
    "Hallmark": "#e78ac3",
}

# 手动选择主文最值得展示的 term
# 注意：这里写的是“清理后的 term 名称”，不是原始带 ID 的名称
SELECTED_TERMS = [
    # GO
    "Regulation Of Cyclin-Dependent Protein Kinase Activity",
    "Negative Regulation Of Cyclin-Dependent Protein Kinase Activity",
    "Regulation Of Cell Cycle",

    # KEGG
    "Cell cycle",
    "p53 signaling pathway",

    # Reactome
    "Cyclin D Associated Events In G1",
    "Mitotic G1 Phase And G1/S Transition",
    "Senescence-Associated Secretory Phenotype (SASP)",

    # Hallmark
    "Apoptosis",
    "TNF-alpha Signaling via NF-kB",
    "TGF-beta Signaling",
]

# 控制展示顺序：从上到下
TERM_DISPLAY_ORDER = [
    "Regulation Of Cyclin-Dependent Protein Kinase Activity",
    "Negative Regulation Of Cyclin-Dependent Protein Kinase Activity",
    "Regulation Of Cell Cycle",
    "Cell cycle",
    "p53 signaling pathway",
    "Cyclin D Associated Events In G1",
    "Mitotic G1 Phase And G1/S Transition",
    "Senescence-Associated Secretory Phenotype (SASP)",
    "Apoptosis",
    "TNF-alpha Signaling via NF-kB",
    "TGF-beta Signaling",
]


# =========================================================
# 2. Helper functions
# =========================================================

def strip_database_id(term: str) -> str:
    """
    Remove GO IDs and Reactome IDs from term names.
    """
    if pd.isna(term):
        return ""

    term = str(term).strip()

    # Remove GO ID: (GO:xxxxxxx)
    term = re.sub(r"\s*\(GO:\d+\)", "", term)

    # Remove Reactome ID: R-HSA-xxxxxxx
    term = re.sub(r"\s*R-HSA-\d+", "", term)

    # Remove excessive spaces
    term = re.sub(r"\s+", " ", term).strip()

    return term


def beautify_term(term: str) -> str:
    """
    Improve readability of selected terms.
    Keep major biological names in manuscript-friendly format.
    """
    if pd.isna(term):
        return ""

    term = str(term).strip()

    replacements = {
        "Tnfa": "TNF-alpha",
        "Nfkb": "NF-kB",
        "Nf-Kb": "NF-kB",
        "Il-2": "IL-2",
        "Stat5": "STAT5",
        "P53": "p53",
        "p53 Signaling Pathway": "p53 signaling pathway",
        "G1 S": "G1/S",
        "G1/S": "G1/S",
        "Sasp": "SASP",
        "Dna": "DNA",
        "Rna": "RNA",
    }

    for old, new in replacements.items():
        term = term.replace(old, new)

    return term


def load_and_filter_terms(input_csv: Path) -> pd.DataFrame:
    if not input_csv.exists():
        raise FileNotFoundError(f"Input enrichment table not found: {input_csv}")

    df = pd.read_csv(input_csv)

    required_cols = {"Category", "Term", "Adjusted_P_value"}
    missing = required_cols - set(df.columns)
    if missing:
        raise ValueError(f"Missing required columns in {input_csv}: {missing}")

    df = df.copy()
    df["Category"] = df["Category"].astype(str)
    df["Term_raw"] = df["Term"].astype(str)
    df["Term_clean"] = df["Term_raw"].map(strip_database_id).map(beautify_term)
    df["Adjusted_P_value"] = pd.to_numeric(df["Adjusted_P_value"], errors="coerce")
    df = df.dropna(subset=["Adjusted_P_value"])

    df["Adjusted_P_value"] = df["Adjusted_P_value"].clip(lower=1e-300)
    df["neglog10_adjP"] = -np.log10(df["Adjusted_P_value"])

    # 只保留主文精选 term
    plot_df = df[df["Term_clean"].isin(SELECTED_TERMS)].copy()

    if plot_df.empty:
        print("[WARN] No selected terms matched. Available cleaned terms are:")
        print(df[["Category", "Term_clean", "Adjusted_P_value"]].to_string(index=False))
        raise ValueError("No selected terms matched. Please check SELECTED_TERMS.")

    # 如果同一个 term 因为不同来源重复，保留 adjP 最小的
    plot_df = (
        plot_df.sort_values("Adjusted_P_value", ascending=True)
        .drop_duplicates(subset=["Category", "Term_clean"], keep="first")
        .copy()
    )

    # 设置展示顺序
    plot_df["Term_clean"] = pd.Categorical(
        plot_df["Term_clean"],
        categories=TERM_DISPLAY_ORDER,
        ordered=True,
    )

    plot_df["Category"] = pd.Categorical(
        plot_df["Category"],
        categories=CATEGORY_ORDER,
        ordered=True,
    )

    plot_df = plot_df.sort_values(["Category", "Term_clean"]).reset_index(drop=True)

    return plot_df


def plot_simplified_barplot(plot_df: pd.DataFrame):
    """
    Horizontal barplot for selected checkpoint-brake enrichment terms.
    """
    # 反转顺序，让第一个 term 出现在最上方
    plot_df = plot_df.iloc[::-1].copy()

    n_terms = len(plot_df)
    fig_h = max(4.8, n_terms * 0.42)

    fig, ax = plt.subplots(figsize=(9.2, fig_h))

    y = np.arange(n_terms)
    colors = [LIB_COLORS[str(c)] for c in plot_df["Category"]]

    ax.barh(
        y,
        plot_df["neglog10_adjP"].values,
        color=colors,
        edgecolor="black",
        linewidth=0.3,
        height=0.72,
    )

    ax.set_yticks(y)
    ax.set_yticklabels(plot_df["Term_clean"].astype(str).tolist(), fontsize=9)

    ax.set_xlabel(
        r"$-\log_{10}(\mathrm{adjusted}\ P)$",
        fontsize=12,
        fontweight="bold",
    )

    # 如果作为多 panel Figure，不建议放很大的标题
    # 这里保留一个短标题，也可以设为空字符串
    ax.set_title(
        "K-MAD checkpoint-brake module",
        fontsize=14,
        fontweight="bold",
        pad=8,
    )

    legend_handles = [
        Patch(facecolor=LIB_COLORS[k], edgecolor="black", label=k)
        for k in CATEGORY_ORDER
        if k in set(plot_df["Category"].astype(str))
    ]

    ax.legend(
        handles=legend_handles,
        title=None,
        loc="lower right",
        frameon=False,
        fontsize=9.5,
    )

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    ax.grid(axis="x", linestyle="--", alpha=0.25)
    ax.set_axisbelow(True)

    ax.tick_params(axis="x", labelsize=10)
    ax.tick_params(axis="y", length=0)

    # 右侧留一点空间给 legend
    max_x = plot_df["neglog10_adjP"].max()
    ax.set_xlim(0, max_x * 1.22)

    plt.tight_layout()

    plt.savefig(PNG_OUT, dpi=400, bbox_inches="tight")
    plt.savefig(PDF_OUT, bbox_inches="tight")
    plt.close()

    print(f"[Saved] {PNG_OUT}")
    print(f"[Saved] {PDF_OUT}")


# =========================================================
# 3. Main
# =========================================================

def main():
    print("=" * 80)
    print("Simplified Figure 4c: K-MAD checkpoint-brake enrichment barplot")
    print("=" * 80)

    print(f"[Input] {INPUT_CSV}")

    plot_df = load_and_filter_terms(INPUT_CSV)

    plot_df.to_csv(CSV_OUT, index=False, encoding="utf-8-sig")

    print("\nSelected terms for simplified Figure 4c:")
    print(
        plot_df[
            ["Category", "Term_clean", "Adjusted_P_value", "neglog10_adjP"]
        ].to_string(index=False)
    )

    plot_simplified_barplot(plot_df)

    print("=" * 80)
    print("Done.")
    print(f"Output directory: {OUTDIR}")
    print("=" * 80)


if __name__ == "__main__":
    main()