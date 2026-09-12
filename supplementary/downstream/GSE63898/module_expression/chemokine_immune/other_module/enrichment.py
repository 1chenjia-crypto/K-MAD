#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
Figure 7a-b:
K-MAD immune-inflammatory sublayers enrichment analysis.

Modules:
1. K-MAD chemokine recruitment module
2. K-MAD stress-responsive transcription module

Analysis:
- Run Enrichr enrichment for GO BP, KEGG, Reactome, Hallmark.
- For each module and each database, retain significant terms with adjusted P < 0.05.
- Select top N terms per database.
- Plot two-panel barplot.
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
from typing import List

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

BASE_DIR = Path(PROJECT_ROOT + "/runs/GSE63898_verify/chemokine_immune")

MODULE_DIR = BASE_DIR / "other_module"

MODULE_FILES = {
    "Chemokine recruitment": MODULE_DIR / "kmadf-chemokine.txt",
    "Stress-responsive transcription": MODULE_DIR / "kmad-stress-responsive.txt",
}

OUT_DIR = Path(PROJECT_ROOT + "/runs/GSE63898_verify/chemokine_immune/other_module/enrichment")
OUT_DIR.mkdir(parents=True, exist_ok=True)

ADJ_P_CUTOFF = 0.05

# 主文建议 top5；如果你想看更全结果，改成 10
TOP_N_PER_DATABASE = 5

GENESET_LIBRARIES = {
    "GO": "GO_Biological_Process_2023",
    "KEGG": "KEGG_2021_Human",
    "Reactome": "Reactome_2022",
    "Hallmark": "MSigDB_Hallmark_2020",
}

DATABASE_ORDER = ["GO", "KEGG", "Reactome", "Hallmark"]

DB_COLORS = {
    "GO": "#66c2a5",
    "KEGG": "#8da0cb",
    "Reactome": "#fc8d62",
    "Hallmark": "#e78ac3",
}

PNG_OUT = OUT_DIR / f"Figure7_KMAD_immune_sublayers_top{TOP_N_PER_DATABASE}_barplot.png"
PDF_OUT = OUT_DIR / f"Figure7_KMAD_immune_sublayers_top{TOP_N_PER_DATABASE}_barplot.pdf"

ALL_ENRICH_OUT = OUT_DIR / "KMAD_immune_sublayers_all_enrichment_results.csv"
SIG_ENRICH_OUT = OUT_DIR / "KMAD_immune_sublayers_significant_terms.csv"
SELECTED_OUT = OUT_DIR / f"Figure7_selected_top{TOP_N_PER_DATABASE}_per_database_terms.csv"


# ============================================================
# 1. Helper functions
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

    # 去重但保留顺序
    seen = set()
    out = []
    for g in genes:
        if g not in seen:
            seen.add(g)
            out.append(g)

    return out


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


def beautify_term(term: str) -> str:
    if pd.isna(term):
        return ""

    term = str(term).strip()
    term = term.replace("HALLMARK_", "")
    term = term.replace("_", " ")
    term = re.sub(r"\s+", " ", term)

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
        "Ros": "ROS",
        "Mapk": "MAPK",
        "Keap1": "KEAP1",
        "Nfe2L2": "NFE2L2",
        "R-Hsa": "R-HSA",
        "Il-17": "IL-17",
        "Il-2": "IL-2",
        "Il-6": "IL-6",
    }

    for old, new in replacements.items():
        term = term.replace(old, new)

    return term


def shorten_label(x: str, max_len: int = 62) -> str:
    x = str(x)
    if len(x) <= max_len:
        return x
    return x[:max_len] + "..."


def safe_name(x: str) -> str:
    return (
        str(x)
        .replace(" ", "_")
        .replace("-", "_")
        .replace("/", "_")
        .replace("(", "")
        .replace(")", "")
    )


# ============================================================
# 2. Enrichment
# ============================================================

def run_enrichment_for_module(module_name: str, genes: List[str]) -> pd.DataFrame:
    if gp is None:
        raise ImportError("gseapy is not installed. Please install it first: pip install gseapy")

    module_out_dir = OUT_DIR / safe_name(module_name)
    module_out_dir.mkdir(parents=True, exist_ok=True)

    gene_out = module_out_dir / "gene_list.txt"
    with open(gene_out, "w", encoding="utf-8") as f:
        for g in genes:
            f.write(g + "\n")

    results = []

    for db_short, db_name in GENESET_LIBRARIES.items():
        print(f"[Enrichment] {module_name} - {db_short}: {db_name}")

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

            if len(df) > 0:
                df["Module"] = module_name
                df["Database"] = db_short
                df["Gene_Count"] = len(genes)
                df["Term_clean"] = df["Term"].map(beautify_term)
                df["Adjusted_P_value"] = df["Adjusted_P_value"].clip(lower=1e-300)
                df["neglog10_adjP"] = -np.log10(df["Adjusted_P_value"])

            raw_out = module_out_dir / f"{safe_name(module_name)}_{db_short}_raw.csv"
            df.to_csv(raw_out, index=False, encoding="utf-8-sig")

            if len(df) > 0:
                results.append(df)

        except Exception as e:
            print(f"[WARN] enrichment failed for {module_name} - {db_short}: {e}")

    if len(results) == 0:
        return pd.DataFrame()

    combined = pd.concat(results, axis=0, ignore_index=True)
    combined = combined.sort_values(["Database", "Adjusted_P_value"], ascending=[True, True])
    return combined


def select_top_per_database(enrich_df: pd.DataFrame) -> pd.DataFrame:
    selected_list = []

    for module in enrich_df["Module"].unique():
        for db in DATABASE_ORDER:
            sub = enrich_df[
                (enrich_df["Module"] == module) &
                (enrich_df["Database"] == db)
            ].copy()

            if len(sub) == 0:
                continue

            sub = sub.sort_values(["Adjusted_P_value", "P_value"], ascending=[True, True])
            sig = sub[sub["Adjusted_P_value"] < ADJ_P_CUTOFF].copy()

            if len(sig) >= TOP_N_PER_DATABASE:
                selected = sig.head(TOP_N_PER_DATABASE).copy()
                selected["Selection_Status"] = f"{db}_top{TOP_N_PER_DATABASE}_significant"
            elif len(sig) > 0:
                selected = sig.copy()
                selected["Selection_Status"] = f"{db}_all_significant"
            else:
                selected = sub.head(TOP_N_PER_DATABASE).copy()
                selected["Selection_Status"] = f"{db}_fallback_top{TOP_N_PER_DATABASE}"

            selected_list.append(selected)

    if len(selected_list) == 0:
        return pd.DataFrame()

    selected_df = pd.concat(selected_list, axis=0, ignore_index=True)
    selected_df["Database"] = pd.Categorical(
        selected_df["Database"],
        categories=DATABASE_ORDER,
        ordered=True,
    )
    return selected_df


# ============================================================
# 3. Plot
# ============================================================

def plot_two_panel_barplot(selected_df: pd.DataFrame):
    modules = list(MODULE_FILES.keys())

    fig, axes = plt.subplots(1, 2, figsize=(20, 9.5), sharex=False)

    max_x = selected_df["neglog10_adjP"].max() * 1.08

    for ax, module in zip(axes, modules):
        df = selected_df[selected_df["Module"] == module].copy()

        df["Database"] = pd.Categorical(
            df["Database"],
            categories=DATABASE_ORDER,
            ordered=True,
        )

        df["Term_plot"] = df["Term_clean"].map(lambda x: shorten_label(x, 58))

        df = df.sort_values(
            ["Database", "Adjusted_P_value"],
            ascending=[True, True],
        ).reset_index(drop=True)

        plot_df = df.iloc[::-1].copy()

        y = np.arange(len(plot_df))
        colors = [DB_COLORS[str(c)] for c in plot_df["Database"]]

        ax.barh(
            y,
            plot_df["neglog10_adjP"].values,
            color=colors,
            edgecolor="black",
            linewidth=0.25,
            height=0.72,
        )

        ax.set_yticks(y)
        ax.set_yticklabels(plot_df["Term_plot"].tolist(), fontsize=7.8)

        ax.set_xlim(0, max_x)

        ax.set_xlabel(
            r"$-\log_{10}(\mathrm{adjusted}\ P)$",
            fontsize=11,
            fontweight="bold",
        )

        ax.set_title(module, fontsize=14, fontweight="bold", pad=8)

        ax.grid(axis="x", linestyle="--", alpha=0.25)
        ax.tick_params(axis="x", labelsize=9)
        ax.tick_params(axis="y", length=0)

        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    from matplotlib.patches import Patch

    legend_handles = [
        Patch(facecolor=DB_COLORS[k], edgecolor="black", label=k)
        for k in DATABASE_ORDER
    ]

    fig.legend(
        handles=legend_handles,
        loc="lower center",
        ncol=4,
        frameon=False,
        fontsize=10.5,
    )

    fig.suptitle(
        f"K-MAD immune-inflammatory sublayers: top {TOP_N_PER_DATABASE} terms per database",
        fontsize=16,
        fontweight="bold",
        y=0.98,
    )

    plt.tight_layout(rect=[0, 0.06, 1, 0.94])

    plt.savefig(PNG_OUT, dpi=400, bbox_inches="tight")
    plt.savefig(PDF_OUT, bbox_inches="tight")
    plt.close()

    print(f"[Saved] {PNG_OUT}")
    print(f"[Saved] {PDF_OUT}")


# ============================================================
# 4. Main
# ============================================================

def main():
    print("=" * 80)
    print("Figure 7a-b: K-MAD immune-inflammatory sublayers enrichment")
    print("=" * 80)

    all_results = []

    for module_name, module_file in MODULE_FILES.items():
        genes = load_gene_list(module_file)

        print("\n" + "=" * 80)
        print(f"[{module_name}] loaded {len(genes)} genes")
        print(genes)

        res = run_enrichment_for_module(module_name, genes)

        if len(res) > 0:
            all_results.append(res)

    if len(all_results) == 0:
        raise RuntimeError("No enrichment results generated.")

    enrich_all = pd.concat(all_results, axis=0, ignore_index=True)
    enrich_all.to_csv(ALL_ENRICH_OUT, index=False, encoding="utf-8-sig")

    sig_all = enrich_all[enrich_all["Adjusted_P_value"] < ADJ_P_CUTOFF].copy()
    sig_all = sig_all.sort_values(["Module", "Database", "Adjusted_P_value"])
    sig_all.to_csv(SIG_ENRICH_OUT, index=False, encoding="utf-8-sig")

    selected_df = select_top_per_database(enrich_all)
    selected_df.to_csv(SELECTED_OUT, index=False, encoding="utf-8-sig")

    print("\nSelected terms for plotting:")
    print(
        selected_df[
            ["Module", "Database", "Term_clean", "Adjusted_P_value", "neglog10_adjP", "Genes", "Selection_Status"]
        ].to_string(index=False)
    )

    plot_two_panel_barplot(selected_df)

    print("=" * 80)
    print("Done.")
    print(f"Output directory: {OUT_DIR}")
    print("=" * 80)


if __name__ == "__main__":
    main()