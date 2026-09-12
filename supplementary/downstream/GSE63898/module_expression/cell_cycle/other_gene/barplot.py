#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
K-MAD Module_11 enrichment analysis and barplot

Purpose:
    Analyze the 6-gene K-MAD Module_11:
    CDKN1A, CDKN1C, CDKN2C, CSRNP1, GADD45B, GADD45G

    This module is interpreted as a checkpoint-brake module related to
    negative cell-cycle regulation and G1/S checkpoint control.

Outputs:
    1. Raw enrichment results for GO / KEGG / Reactome / Hallmark
    2. Selected enrichment terms for plotting
    3. Combined selected enrichment table
    4. Barplot PDF/PNG
"""
# --- K-MAD release: project-root resolution (added during packaging) -----------
import os as _os
PROJECT_ROOT = _os.environ.get(
    'KMAD_PROJECT_ROOT',
    _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')))
# -------------------------------------------------------------------------------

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
# 0. Configuration
# =========================================================

BASE_DIR = Path(
    PROJECT_ROOT + "/runs/GSE63898_verify/cell_cycle/module"
)

MODULE11_GENE_FILE = BASE_DIR / "KMAD_Module_11.txt"

OUTPUT_DIR = Path(
    PROJECT_ROOT + "/runs/GSE63898_verify/cell_cycle/other_gene/module11_checkpoint_brake_enrichment"
) 
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

ADJ_P_CUTOFF = 0.05

# Module_11 only has 6 genes, so too many terms will make the plot noisy.
# For manuscript main figure, 5-8 terms are usually enough.
TOP_N_TERMS = 8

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
# 1. Helper functions
# =========================================================

def normalize_gene(g: str) -> str:
    if pd.isna(g):
        return ""
    return str(g).replace("\ufeff", "").strip().upper()


def load_gene_list(gene_file: Path) -> List[str]:
    if not gene_file.exists():
        raise FileNotFoundError(f"Gene file not found: {gene_file}")

    genes = []
    with open(gene_file, "r", encoding="utf-8") as f:
        for line in f:
            # Support one gene per line or delimiter-separated genes
            line = line.replace(",", "\n").replace(";", "\n").replace("\t", "\n")
            for item in line.split("\n"):
                g = normalize_gene(item)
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

    df["Adjusted_P_value"] = pd.to_numeric(
        df["Adjusted_P_value"], errors="coerce"
    )
    df["P_value"] = pd.to_numeric(
        df["P_value"], errors="coerce"
    )

    df = df.dropna(subset=["Adjusted_P_value"])
    df = df.sort_values(
        ["Adjusted_P_value", "P_value"],
        ascending=[True, True],
    )

    return df.reset_index(drop=True)


def select_terms_for_plot(df: pd.DataFrame, category: str) -> pd.DataFrame:
    """
    Selection rule:
    1. If significant terms >= TOP_N_TERMS, select top TOP_N_TERMS significant terms.
    2. If significant terms are between 1 and TOP_N_TERMS - 1, select all significant terms.
    3. If no significant terms exist, fallback to top TOP_N_TERMS terms by adjusted P value.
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


def run_module11_enrichment(module_genes: List[str], outdir: Path) -> pd.DataFrame:
    if gp is None:
        raise ImportError("gseapy is not installed. Please install it first: pip install gseapy")

    results_all = []

    for lib_short, lib_name in GENESET_LIBRARIES.items():
        print(f"[Enrichment] KMAD_Module11 - {lib_short}: {lib_name}")

        try:
            enr = gp.enrichr(
                gene_list=module_genes,
                gene_sets=lib_name,
                organism="Human",
                outdir=None,
                cutoff=1.0,
            )

            if enr is None or enr.results is None or len(enr.results) == 0:
                df = pd.DataFrame()
            else:
                df = standardize_enrichr_result(enr.results)

            raw_out = outdir / f"KMAD_Module11_{lib_short}_raw.csv"
            df.to_csv(raw_out, index=False, encoding="utf-8-sig")

            selected = select_terms_for_plot(df, lib_short)
            selected_out = outdir / f"KMAD_Module11_{lib_short}_selected.csv"
            selected.to_csv(selected_out, index=False, encoding="utf-8-sig")

            if len(selected) > 0:
                results_all.append(selected)

        except Exception as e:
            print(f"[WARN] enrichment failed for {lib_short}: {e}")

    if len(results_all) == 0:
        return pd.DataFrame()

    combined = pd.concat(results_all, axis=0, ignore_index=True)
    combined.to_csv(
        outdir / "KMAD_Module11_enrichment_selected_for_plot.csv",
        index=False,
        encoding="utf-8-sig",
    )

    return combined


def beautify_term(term: str) -> str:
    if pd.isna(term):
        return ""

    term = str(term).strip()

    # Hallmark cleanup
    if term.startswith("HALLMARK_"):
        term = term.replace("HALLMARK_", "")
        term = term.replace("_", " ")
        term = term.title()

    # Reactome / GO readable cleanup
    replacements = {
        "Tnfa": "TNF-alpha",
        "Nfkb": "NF-kB",
        "Il6": "IL-6",
        "Jak": "JAK",
        "Stat3": "STAT3",
        "Dna": "DNA",
        "Rna": "RNA",
        "G1 S": "G1/S",
        "G1/S": "G1/S",
        "P53": "p53",
        "Mapk": "MAPK",
        "Rb1": "RB1",
        "Tfap2": "TFAP2",
    }

    for old, new in replacements.items():
        term = term.replace(old, new)

    return term


def prioritize_checkpoint_terms(df: pd.DataFrame) -> pd.DataFrame:
    """
    For manuscript figure, prioritize terms related to:
    - negative regulation of CDK activity
    - G1/S transition
    - p53 signaling
    - senescence
    - apoptosis / TNF / TGF-beta if present
    """
    if df is None or len(df) == 0:
        return df

    df = df.copy()

    keywords_priority = [
        "negative regulation of cyclin-dependent protein kinase activity",
        "regulation of cyclin-dependent protein kinase activity",
        "regulation of cell cycle g1/s phase transition",
        "regulation of cell cycle",
        "negative regulation of cell population proliferation",
        "cell cycle",
        "p53 signaling pathway",
        "cyclin d associated events in g1",
        "mitotic g1 phase and g1/s transition",
        "cellular senescence",
        "senescence",
        "apoptosis",
        "tnf-alpha signaling via nf-kb",
        "tgf-beta signaling",
    ]

    def priority_score(term):
        t = str(term).lower()
        for i, kw in enumerate(keywords_priority):
            if kw in t:
                return i
        return 999

    df["Priority"] = df["Term"].map(priority_score)

    # Keep selected terms but show checkpoint-related terms first within each category
    df = df.sort_values(
        ["Category", "Priority", "Adjusted_P_value"],
        ascending=[True, True, True],
    ).reset_index(drop=True)

    return df


def plot_module11_enrichment_barplot(df: pd.DataFrame, outdir: Path):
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

    # Prioritize biologically relevant checkpoint terms
    df = prioritize_checkpoint_terms(df)

    # For manuscript figure, avoid overly many terms.
    # Keep at most TOP_N_TERMS per category after priority sorting.
    df = (
        df.groupby("Category", group_keys=False)
        .head(TOP_N_TERMS)
        .reset_index(drop=True)
    )

    # Sort by category and adjusted P value for readable grouped barplot
    df = df.sort_values(
        ["Category", "Adjusted_P_value"],
        ascending=[True, True],
    ).reset_index(drop=True)

    plot_df = df.iloc[::-1].copy()

    n_terms = len(plot_df)
    fig_h = max(5.5, n_terms * 0.42)

    fig, ax = plt.subplots(figsize=(11, fig_h))

    y = np.arange(n_terms)
    colors = [LIB_COLORS[str(c)] for c in plot_df["Category"]]

    ax.barh(
        y,
        plot_df["neglog10_adjP"].values,
        color=colors,
        edgecolor="black",
        linewidth=0.25,
        height=0.72,
    )

    ax.set_yticks(y)
    ax.set_yticklabels(plot_df["Term"].tolist(), fontsize=8.5)

    ax.set_xlabel(
        r"$-\log_{10}(\mathrm{adjusted}\ P)$",
        fontsize=12,
        fontweight="bold",
    )

    ax.set_title(
        "Pathway enrichment profile of K-MAD checkpoint-brake module",
        fontsize=15,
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

    png_out = outdir / "KMAD_Module11_checkpoint_brake_enrichment_barplot.png"
    pdf_out = outdir / "KMAD_Module11_checkpoint_brake_enrichment_barplot.pdf"

    plt.savefig(png_out, dpi=400, bbox_inches="tight")
    plt.savefig(pdf_out, bbox_inches="tight")
    plt.close()

    print(f"[Saved] {png_out}")
    print(f"[Saved] {pdf_out}")


# =========================================================
# 2. Main workflow
# =========================================================

def main():
    print("=" * 80)
    print("K-MAD Module_11 checkpoint-brake enrichment analysis and barplot")
    print("=" * 80)

    module11_genes = load_gene_list(MODULE11_GENE_FILE)

    print(f"[KMAD_Module11] loaded {len(module11_genes)} genes")
    print(module11_genes)

    with open(OUTPUT_DIR / "KMAD_Module11_gene_list.txt", "w", encoding="utf-8") as f:
        for g in module11_genes:
            f.write(g + "\n")

    enrich_df = run_module11_enrichment(module11_genes, OUTPUT_DIR)

    if enrich_df is not None and len(enrich_df) > 0:
        print("\nSelected enrichment terms:")
        print(
            enrich_df[
                ["Category", "Term", "Adjusted_P_value", "neglog10_adjP"]
            ].to_string(index=False)
        )

    plot_module11_enrichment_barplot(enrich_df, OUTPUT_DIR)

    print("=" * 80)
    print("Done.")
    print(f"Output directory: {OUTPUT_DIR}")
    print("=" * 80)


if __name__ == "__main__":
    main()