#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
Figure 5a:
K-MAD hepatic metabolic sublayers enrichment summary bubble plot.

Final polished version:
    1. Runs enrichment for four K-MAD metabolic modules.
    2. Maps enrichment terms to representative functional themes.
    3. Keeps only significant terms.
    4. Uses a module-theme whitelist to avoid non-core weak/off-topic dots.
    5. Plots a clean manuscript-style bubble plot.
"""
# --- K-MAD release: project-root resolution (added during packaging) -----------
import os as _os
PROJECT_ROOT = _os.environ.get(
    'KMAD_PROJECT_ROOT',
    _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')))
# -------------------------------------------------------------------------------

import warnings
from pathlib import Path
from typing import Dict, List

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

try:
    import gseapy as gp
except Exception:
    gp = None

warnings.filterwarnings("ignore")


# =========================================================
# 0. Path configuration
# =========================================================

BASE_DIR = Path(
    PROJECT_ROOT + "/runs/GSE63898_verify/CYP_metabolism/other_module"
)

MODULE_FILES = {
    "CYP detoxification": BASE_DIR / "CYP_xenobiotic.txt",
    "Amino acid/one-carbon": BASE_DIR / "Amino_acid_metabolism.txt",
    "Bile acid/sterol": BASE_DIR / "Bile_acid_transport.txt",
    "Lipoprotein remodeling": BASE_DIR / "Lipoprotein_cholesterol_remodeling.txt",
}

OUT_DIR = Path(
    PROJECT_ROOT + "/runs/GSE63898_verify/CYP_metabolism/other_module/Figure5a_metabolic_sublayers"
)
OUT_DIR.mkdir(parents=True, exist_ok=True)

RAW_DIR = OUT_DIR / "raw_enrichment"
RAW_DIR.mkdir(parents=True, exist_ok=True)

SELECTED_OUT = OUT_DIR / "Figure5a_KMAD_metabolic_sublayers_selected_terms_final.csv"
ALL_ENRICH_OUT = OUT_DIR / "Figure5a_KMAD_metabolic_sublayers_all_enrichment_final.csv"

PNG_OUT = OUT_DIR / "Figure5a_KMAD_metabolic_sublayers_bubble_final.png"
PDF_OUT = OUT_DIR / "Figure5a_KMAD_metabolic_sublayers_bubble_final.pdf"


# =========================================================
# 1. Enrichment settings
# =========================================================

GENESET_LIBRARIES = {
    "GO": "GO_Biological_Process_2023",
    "KEGG": "KEGG_2021_Human",
    "Reactome": "Reactome_2022",
    "Hallmark": "MSigDB_Hallmark_2020",
}

ADJ_P_CUTOFF = 0.05

THEME_KEYWORDS = {
    "Xenobiotic metabolism": [
        "xenobiotic metabolism",
        "xenobiotic catabolic",
        "xenobiotics",
    ],
    "Drug metabolism": [
        "drug metabolism",
        "drug adme",
    ],
    "Biological oxidations": [
        "biological oxidations",
        "phase i",
        "functionalization of compounds",
        "cytochrome p450",
        "epoxygenase p450",
    ],
    "Steroid/retinol metabolism": [
        "steroid metabolic",
        "steroid hormone biosynthesis",
        "retinol metabolism",
        "retinoid",
    ],
    "Amino acid metabolism": [
        "metabolism of amino acids",
        "amino acid metabolic",
        "glutamate metabolic",
        "glutamine",
        "arginine biosynthesis",
        "alanine, aspartate and glutamate",
    ],
    "One-carbon/folate metabolism": [
        "one carbon",
        "folate",
        "folic acid",
    ],
    "Tryptophan/kynurenine metabolism": [
        "tryptophan",
        "kynurenine",
    ],
    "Bile acid metabolism": [
        "bile acid",
        "bile salt",
        "bile secretion",
        "primary bile acid biosynthesis",
    ],
    "Sterol/cholesterol metabolism": [
        "cholesterol",
        "sterol",
        "endogenous sterols",
    ],
    "Lipoprotein remodeling": [
        "lipoprotein",
        "ldl remodeling",
        "hdl remodeling",
        "plasma lipoprotein",
        "cholesterol transport",
    ],
}

THEME_ORDER = [
    "Xenobiotic metabolism",
    "Drug metabolism",
    "Biological oxidations",
    "Steroid/retinol metabolism",
    "Amino acid metabolism",
    "One-carbon/folate metabolism",
    "Tryptophan/kynurenine metabolism",
    "Bile acid metabolism",
    "Sterol/cholesterol metabolism",
    "Lipoprotein remodeling",
]

MODULE_ORDER = [
    "CYP detoxification",
    "Amino acid/one-carbon",
    "Bile acid/sterol",
    "Lipoprotein remodeling",
]

# 核心修改：
# 每个模块只展示它最能代表的功能主题，避免自动匹配产生弱相关小点。
MODULE_THEME_WHITELIST = {
    "CYP detoxification": {
        "Xenobiotic metabolism",
        "Drug metabolism",
        "Biological oxidations",
        "Steroid/retinol metabolism",
    },
    "Amino acid/one-carbon": {
        "Amino acid metabolism",
        "One-carbon/folate metabolism",
        "Tryptophan/kynurenine metabolism",
    },
    "Bile acid/sterol": {
        "Bile acid metabolism",
        "Sterol/cholesterol metabolism",
    },
    "Lipoprotein remodeling": {
        "Lipoprotein remodeling",
        "Sterol/cholesterol metabolism",
    },
}


# =========================================================
# 2. Helper functions
# =========================================================

def normalize_gene(g: str) -> str:
    if pd.isna(g):
        return ""
    return str(g).replace("\ufeff", "").strip().upper()


def load_gene_list(gene_file: Path) -> List[str]:
    if not gene_file.exists():
        raise FileNotFoundError(f"Gene file not found: {gene_file}")

    text = gene_file.read_text(encoding="utf-8", errors="ignore")
    text = text.replace(",", "\n").replace(";", "\n").replace("\t", "\n")

    genes = []
    for item in text.splitlines():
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
    df["Adjusted_P_value"] = pd.to_numeric(df["Adjusted_P_value"], errors="coerce")
    df["P_value"] = pd.to_numeric(df["P_value"], errors="coerce")

    df = df.dropna(subset=["Adjusted_P_value"])
    df = df.sort_values(["Adjusted_P_value", "P_value"], ascending=[True, True])

    return df.reset_index(drop=True)


def clean_term(term: str) -> str:
    term = str(term).strip()
    term = term.replace("HALLMARK_", "")
    term = term.replace("_", " ")
    term = term.replace("Tnfa", "TNF-alpha")
    term = term.replace("Nfkb", "NF-kB")
    term = term.replace("P53", "p53")
    return term


def match_theme(term: str) -> List[str]:
    t = str(term).lower()
    matched = []

    for theme, keywords in THEME_KEYWORDS.items():
        for kw in keywords:
            if kw.lower() in t:
                matched.append(theme)
                break

    return matched


def run_enrichment_for_modules(module_genes: Dict[str, List[str]]) -> pd.DataFrame:
    if gp is None:
        raise ImportError("gseapy is not installed. Please install it first: pip install gseapy")

    all_results = []

    for module_name, genes in module_genes.items():
        print("=" * 80)
        print(f"[Module] {module_name}")
        print(f"Genes ({len(genes)}): {genes}")

        for lib_short, lib_name in GENESET_LIBRARIES.items():
            print(f"  [Enrichment] {lib_short}: {lib_name}")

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

                df["Module"] = module_name
                df["Database"] = lib_short
                df["Gene_Count"] = len(genes)

                safe_module = (
                    module_name.replace("/", "_")
                    .replace("\n", "_")
                    .replace(" ", "_")
                    .replace("-", "_")
                )
                raw_out = RAW_DIR / f"{safe_module}_{lib_short}_raw.csv"
                df.to_csv(raw_out, index=False, encoding="utf-8-sig")

                if len(df) > 0:
                    all_results.append(df)

            except Exception as e:
                print(f"  [WARN] enrichment failed for {module_name} - {lib_short}: {e}")

    if len(all_results) == 0:
        return pd.DataFrame()

    combined = pd.concat(all_results, axis=0, ignore_index=True)
    combined["Term_clean"] = combined["Term"].map(clean_term)
    combined["Adjusted_P_value"] = combined["Adjusted_P_value"].clip(lower=1e-300)
    combined["neglog10_adjP"] = -np.log10(combined["Adjusted_P_value"])

    return combined


def build_theme_summary(enrich_df: pd.DataFrame) -> pd.DataFrame:
    """
    Convert enrichment terms into functional themes.
    For each Module × Theme, keep the most significant matched term.

    Final figure uses:
      - Adjusted_P_value < 0.05
      - module-theme whitelist
    """
    rows = []

    # 只纳入显著富集项
    enrich_df = enrich_df[enrich_df["Adjusted_P_value"] < ADJ_P_CUTOFF].copy()

    for _, r in enrich_df.iterrows():
        module_name = r["Module"]
        themes = match_theme(r["Term_clean"])

        for theme in themes:
            # 核心修改：只保留该模块对应的核心主题
            if theme not in MODULE_THEME_WHITELIST.get(module_name, set()):
                continue

            rows.append({
                "Module": module_name,
                "Theme": theme,
                "Database": r["Database"],
                "Matched_Term": r["Term_clean"],
                "Adjusted_P_value": r["Adjusted_P_value"],
                "neglog10_adjP": r["neglog10_adjP"],
                "Genes": r.get("Genes", ""),
                "Overlap": r.get("Overlap", ""),
            })

    if len(rows) == 0:
        return pd.DataFrame()

    theme_df = pd.DataFrame(rows)

    # 每个 Module × Theme 保留最显著 term
    theme_df = (
        theme_df.sort_values("Adjusted_P_value", ascending=True)
        .drop_duplicates(subset=["Module", "Theme"], keep="first")
        .reset_index(drop=True)
    )

    theme_df["Module"] = pd.Categorical(
        theme_df["Module"], categories=MODULE_ORDER, ordered=True
    )
    theme_df["Theme"] = pd.Categorical(
        theme_df["Theme"], categories=THEME_ORDER, ordered=True
    )

    theme_df = theme_df.sort_values(["Theme", "Module"]).reset_index(drop=True)

    return theme_df


def plot_bubble(theme_df: pd.DataFrame):
    if theme_df is None or len(theme_df) == 0:
        raise ValueError("No data to plot.")

    plot_df = theme_df.copy()

    # y 反向，使第一个 theme 在上方
    theme_to_y = {theme: i for i, theme in enumerate(THEME_ORDER[::-1])}
    module_to_x = {module: i for i, module in enumerate(MODULE_ORDER)}

    plot_df["x"] = plot_df["Module"].map(module_to_x).astype(float)
    plot_df["y"] = plot_df["Theme"].map(theme_to_y).astype(float)

    # 简化横轴标签，避免拥挤
    x_labels = [
        "CYP\n detoxification",
        "Amino acid /\none-carbon",
        "Bile acid /\nsterol",
        "Lipoprotein\nremodeling",
    ]

    # 增加图宽，给横轴标签更多空间
    fig_w = 10.6
    fig_h = 5.8

    fig, ax = plt.subplots(figsize=(fig_w, fig_h))

    # 固定点大小，只用颜色表示富集显著性
    sc = ax.scatter(
        plot_df["x"],
        plot_df["y"],
        s=260,
        c=plot_df["neglog10_adjP"],
        cmap="YlOrRd",
        edgecolor="black",
        linewidth=0.35,
        alpha=0.95,
    )

    ax.set_xticks(range(len(MODULE_ORDER)))
    ax.set_xticklabels(
        x_labels,
        fontsize=8.8,
        fontweight="bold",
        ha="center",
    )

    ax.set_yticks(range(len(THEME_ORDER)))
    ax.set_yticklabels(THEME_ORDER[::-1], fontsize=10)

    # 拉开横向间距
    ax.set_xlim(-0.75, len(MODULE_ORDER) - 0.25)
    ax.set_ylim(-0.7, len(THEME_ORDER) - 0.3)

    ax.set_xlabel("")
    ax.set_ylabel("")

    ax.set_title(
        "K-MAD hepatic metabolic sublayers",
        fontsize=15,
        fontweight="bold",
        pad=10,
    )

    ax.grid(True, linestyle="--", alpha=0.22)
    ax.set_axisbelow(True)

    # 只保留 colorbar，不保留 size legend
    cbar = plt.colorbar(sc, ax=ax, fraction=0.038, pad=0.025)
    cbar.set_label(
        r"$-\log_{10}(\mathrm{adjusted}\ P)$",
        fontsize=11,
        fontweight="bold",
    )
    cbar.ax.tick_params(labelsize=9)

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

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
    print("Figure 5a: K-MAD metabolic sublayers enrichment summary")
    print("=" * 80)

    module_genes = {}
    for module_name, fp in MODULE_FILES.items():
        genes = load_gene_list(fp)
        module_genes[module_name] = genes

    enrich_df = run_enrichment_for_modules(module_genes)

    if enrich_df is None or len(enrich_df) == 0:
        raise RuntimeError("No enrichment results generated.")

    enrich_df.to_csv(ALL_ENRICH_OUT, index=False, encoding="utf-8-sig")

    theme_df = build_theme_summary(enrich_df)

    if theme_df is None or len(theme_df) == 0:
        raise RuntimeError("No selected theme terms matched. Please adjust THEME_KEYWORDS or MODULE_THEME_WHITELIST.")

    theme_df.to_csv(SELECTED_OUT, index=False, encoding="utf-8-sig")

    print("\nSelected terms for final Figure 5a:")
    print(
        theme_df[
            ["Module", "Theme", "Database", "Matched_Term", "Adjusted_P_value", "neglog10_adjP"]
        ].to_string(index=False)
    )

    plot_bubble(theme_df)

    print("=" * 80)
    print("Done.")
    print(f"Output directory: {OUT_DIR}")
    print("=" * 80)


if __name__ == "__main__":
    main()