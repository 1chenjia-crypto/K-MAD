#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
Figure 6b:
ECM/fibrosis/invasion enrichment comparison between K-MAD and PPI-Leiden modules.

Logic:
1. Run enrichment without restricting to representative themes.
2. Save all enrichment results.
3. Keep significant terms using adjusted P < 0.05.
4. Extract ECM/fibrosis/invasion-related terms from significant results.
5. Plot selected top ECM-related significant terms.
"""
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


# ============================================================
# 0. Path settings
# ============================================================

BASE_DIR = Path(PROJECT_ROOT + "/runs/GSE63898_verify/ECM")

KMAD_FILE = BASE_DIR / "KMAD.txt"
PPI_FILE = BASE_DIR / "PPI-Leiden.txt"

OUT_DIR = BASE_DIR / "enrichment_compare_python"
OUT_DIR.mkdir(parents=True, exist_ok=True)

RAW_DIR = OUT_DIR / "raw_enrichment"
RAW_DIR.mkdir(parents=True, exist_ok=True)

ALL_ENRICH_OUT = OUT_DIR / "all_enrichment_all_databases.csv"
SIG_ALL_OUT = OUT_DIR / "significant_enrichment_all_databases.csv"
ECM_SIG_OUT = OUT_DIR / "significant_ECM_fibrosis_invasion_terms.csv"
SELECTED_OUT = OUT_DIR / "Figure6b_selected_ECM_terms_for_plot.csv"

PNG_OUT = OUT_DIR / "Figure6b_ECM_enrichment_compare_bubbleplot.png"
PDF_OUT = OUT_DIR / "Figure6b_ECM_enrichment_compare_bubbleplot.pdf"


# ============================================================
# 1. Enrichment settings
# ============================================================

GENESET_LIBRARIES = {
    "GO": "GO_Biological_Process_2023",
    "KEGG": "KEGG_2021_Human",
    "Reactome": "Reactome_2022",
    "Hallmark": "MSigDB_Hallmark_2020",
}

METHOD_FILES = {
    "K-MAD ECM": KMAD_FILE,
    "PPI-Leiden ECM": PPI_FILE,
}

METHOD_ORDER = ["K-MAD ECM", "PPI-Leiden ECM"]
DATABASE_ORDER = ["GO", "KEGG", "Reactome", "Hallmark"]

ADJ_P_CUTOFF = 0.05
TOP_N_PER_DB_METHOD = 5

ECM_KEYWORDS = [
    "extracellular matrix",
    r"\becm\b",
    "collagen",
    "fibril",
    "basement membrane",
    "matrix organization",
    "matrix degradation",
    "cell adhesion",
    "cell-substrate adhesion",
    "cell matrix adhesion",
    "focal adhesion",
    "integrin",
    "laminin",
    "proteoglycan",
    "migration",
    "invasion",
    "motility",
    "epithelial mesenchymal",
    r"\bemt\b",
    "wound healing",
    "tissue remodeling",
    "fibrosis",
    "fibroblast",
    "myofibroblast",
    "tgf",
    "angiogenesis",
    "coagulation",
    "thrombin",
    "platelet",
    "inflammatory response",
    "cytokine",
    "leukocyte",
]


# ============================================================
# 2. Helper functions
# ============================================================

def normalize_gene(g: str) -> str:
    if pd.isna(g):
        return ""
    return str(g).replace("\ufeff", "").strip().upper()


def load_gene_list(path: Path) -> List[str]:
    if not path.exists():
        raise FileNotFoundError(f"Gene file not found: {path}")

    text = path.read_text(encoding="utf-8", errors="ignore")
    for sep in [",", ";", "\t", "\r", " "]:
        text = text.replace(sep, "\n")

    genes = []
    for line in text.split("\n"):
        g = normalize_gene(line)
        if g:
            genes.append(g)

    return sorted(set(genes))


def clean_term(term: str) -> str:
    term = str(term).strip()
    term = term.replace("HALLMARK_", "")
    term = term.replace("_", " ")
    term = re.sub(r"\s+", " ", term)
    return term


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


def is_ecm_related(term: str) -> bool:
    t = str(term).lower()
    for kw in ECM_KEYWORDS:
        if re.search(kw, t, flags=re.IGNORECASE):
            return True
    return False


def shorten_term(term: str, max_len: int = 58) -> str:
    term = str(term)
    if len(term) <= max_len:
        return term
    return term[:max_len] + "..."


# ============================================================
# 3. Run enrichment
# ============================================================

def run_enrichment():
    if gp is None:
        raise ImportError("gseapy is not installed. Please install it in protein_agent_clean.")

    all_results = []

    for method, gene_file in METHOD_FILES.items():
        genes = load_gene_list(gene_file)

        print("=" * 80)
        print(f"[Method] {method}")
        print(f"Genes ({len(genes)}): {genes}")

        for db_short, db_name in GENESET_LIBRARIES.items():
            print(f"  [Enrichment] {db_short}: {db_name}")

            try:
                enr = gp.enrichr(
                    gene_list=genes,
                    gene_sets=db_name,
                    organism="Human",
                    outdir=None,
                    cutoff=1.0,
                )

                if enr is None or enr.results is None or len(enr.results) == 0:
                    df = pd.DataFrame()
                else:
                    df = standardize_enrichr_result(enr.results)

                df["Method"] = method
                df["Database"] = db_short
                df["Gene_Count"] = len(genes)
                df["Term_clean"] = df["Term"].map(clean_term)
                df["Adjusted_P_value"] = df["Adjusted_P_value"].clip(lower=1e-300)
                df["neglog10_adjP"] = -np.log10(df["Adjusted_P_value"])

                safe_method = method.replace(" ", "_").replace("-", "_")
                raw_out = RAW_DIR / f"{safe_method}_{db_short}_raw.csv"
                df.to_csv(raw_out, index=False, encoding="utf-8-sig")

                if len(df) > 0:
                    all_results.append(df)

            except Exception as e:
                print(f"  [WARN] enrichment failed for {method} - {db_short}: {e}")

    if len(all_results) == 0:
        raise RuntimeError("No enrichment results generated.")

    enrich_all = pd.concat(all_results, axis=0, ignore_index=True)
    return enrich_all


# ============================================================
# 4. Select terms and plot
# ============================================================

def select_terms(enrich_all: pd.DataFrame):
    enrich_all.to_csv(ALL_ENRICH_OUT, index=False, encoding="utf-8-sig")

    sig_all = enrich_all[enrich_all["Adjusted_P_value"] < ADJ_P_CUTOFF].copy()
    sig_all = sig_all.sort_values(["Method", "Database", "Adjusted_P_value"])
    sig_all.to_csv(SIG_ALL_OUT, index=False, encoding="utf-8-sig")

    print("\nSignificant enrichment terms, adjusted P < 0.05:")
    print(
        sig_all.groupby(["Method", "Database"])
        .size()
        .reset_index(name="n_sig_terms")
        .to_string(index=False)
    )

    ecm_sig = sig_all[
        sig_all.apply(
            lambda r: is_ecm_related(
                " ".join([
                    str(r.get("Term", "")),
                    str(r.get("Term_clean", "")),
                    str(r.get("Genes", "")),
                ])
            ),
            axis=1,
        )
    ].copy()

    ecm_sig = ecm_sig.sort_values(["Method", "Database", "Adjusted_P_value"])
    ecm_sig.to_csv(ECM_SIG_OUT, index=False, encoding="utf-8-sig")

    print("\nECM/fibrosis/invasion-related significant terms:")
    if len(ecm_sig) > 0:
        print(
            ecm_sig.groupby(["Method", "Database"])
            .size()
            .reset_index(name="n_ecm_terms")
            .to_string(index=False)
        )
    else:
        print("No ECM-related terms found.")

    if len(ecm_sig) == 0:
        raise RuntimeError("No ECM/fibrosis/invasion-related significant terms selected.")

    selected = (
        ecm_sig.sort_values("Adjusted_P_value")
        .groupby(["Method", "Database"], group_keys=False)
        .head(TOP_N_PER_DB_METHOD)
        .copy()
    )

    selected["Method"] = pd.Categorical(
        selected["Method"],
        categories=METHOD_ORDER,
        ordered=True,
    )
    selected["Database"] = pd.Categorical(
        selected["Database"],
        categories=DATABASE_ORDER,
        ordered=True,
    )

    selected = selected.sort_values(["Database", "Method", "Adjusted_P_value"]).reset_index(drop=True)

    selected["Term_display"] = selected["Term_clean"].map(lambda x: shorten_term(x, 58))
    selected["Term_id"] = selected["Database"].astype(str) + "__" + selected["Term_display"]

    # Arrange y-axis by database and significance
    term_levels = (
        selected.sort_values(["Database", "neglog10_adjP"], ascending=[True, False])["Term_id"]
        .drop_duplicates()
        .tolist()
    )
    selected["Term_id"] = pd.Categorical(
        selected["Term_id"],
        categories=term_levels[::-1],
        ordered=True,
    )

    selected.to_csv(SELECTED_OUT, index=False, encoding="utf-8-sig")

    print("\nSelected terms for Figure 6b:")
    cols = ["Method", "Database", "Term_clean", "Adjusted_P_value", "neglog10_adjP"]
    print(selected[cols].to_string(index=False))

    return selected


def plot_bubble(selected: pd.DataFrame):
    plot_df = selected.copy()

    y_levels = list(plot_df["Term_id"].cat.categories)
    y_to_num = {y: i for i, y in enumerate(y_levels)}
    x_to_num = {m: i for i, m in enumerate(METHOD_ORDER)}

    plot_df["x"] = plot_df["Method"].map(x_to_num).astype(float)
    plot_df["y"] = plot_df["Term_id"].map(y_to_num).astype(float)

    fig_h = max(6.0, 0.32 * len(y_levels) + 1.8)
    fig_w = 8.6

    fig, ax = plt.subplots(figsize=(fig_w, fig_h))

    sc = ax.scatter(
        plot_df["x"],
        plot_df["y"],
        s=230,
        c=plot_df["neglog10_adjP"],
        cmap="YlOrRd",
        edgecolor="black",
        linewidth=0.35,
        alpha=0.95,
    )

    ax.set_xticks(range(len(METHOD_ORDER)))
    ax.set_xticklabels(METHOD_ORDER, fontsize=10.5, fontweight="bold")

    y_labels = [re.sub(r"^.*?__", "", str(y)) for y in y_levels]
    ax.set_yticks(range(len(y_levels)))
    ax.set_yticklabels(y_labels, fontsize=8.8)

    ax.set_xlim(-0.45, len(METHOD_ORDER) - 0.55)
    ax.set_ylim(-0.6, len(y_levels) - 0.4)

    ax.set_title(
        "ECM/fibrosis/invasion-related enrichment",
        fontsize=14,
        fontweight="bold",
        pad=10,
    )

    ax.grid(True, linestyle="--", alpha=0.22)
    ax.set_axisbelow(True)

    cbar = plt.colorbar(sc, ax=ax, fraction=0.045, pad=0.025)
    cbar.set_label(r"$-\log_{10}(\mathrm{adjusted}\ P)$", fontsize=10.5, fontweight="bold")
    cbar.ax.tick_params(labelsize=9)

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    plt.tight_layout()

    plt.savefig(PNG_OUT, dpi=400, bbox_inches="tight")
    plt.savefig(PDF_OUT, bbox_inches="tight")
    plt.close()

    print(f"\nSaved PNG: {PNG_OUT}")
    print(f"Saved PDF: {PDF_OUT}")


# ============================================================
# 5. Main
# ============================================================

def main():
    print("=" * 80)
    print("Figure 6b: ECM/fibrosis/invasion enrichment comparison")
    print("=" * 80)

    enrich_all = run_enrichment()
    selected = select_terms(enrich_all)
    plot_bubble(selected)

    print("=" * 80)
    print("Done.")
    print(f"Output directory: {OUT_DIR}")
    print("=" * 80)


if __name__ == "__main__":
    main()