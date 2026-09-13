#!/usr/bin/env python3
"""Build the FINAL polished Figure 5 from frozen outputs.

Step 6 of the Figure 5 / Section 3.4 freeze. Nothing upstream is rerun: M-Agent, DEWR,
the 195-node/752-edge network, the frozen 12-module partition, the Leiden resolution and
seed, and the module selection are all untouched. Only frozen tables are read.

This script does not overwrite `build_revised_figure5.py` or any of its outputs; every
file it writes carries the `Figure5*_final` / `panel_*_final` prefix.
"""

import os
from pathlib import Path
import math
import re
import textwrap

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse
from matplotlib.lines import Line2D


ROOT = Path(os.environ.get("KMAD_PROJECT_ROOT", "."))
OUT = ROOT / "bib-kmad/revision_figures/figure5_cellcycle"

FROZEN = ROOT / "bib-kmad/revision_frozen_benchmark_r1_5_20260901"
A0 = FROZEN / "03_ablation_A0_A7/source_partitions/A0_original_ppi_leiden/all_modules.csv"
A6 = FROZEN / "03_ablation_A0_A7/source_partitions/A7_full_kmad/all_modules.csv"
OLD_DIR = ROOT / "runs/GSE63898_verify/cell_cycle/module"
ENRICH_DIR = ROOT / "runs/GSE63898/DEWR_result_main/leiden/resolution_1_5/module_validation_step1/enrichment_results"
C5 = ROOT / "bib-kmad/benchmark/revision_c5"
MINOR09 = ROOT / "bib-kmad/benchmark/revision_minor09"
STEP4 = OUT / "figure5_step4_all12_module_expression_wilcoxon.tsv"

# Original manuscript palette (style_manifest.md); Reactome kept for reference only.
COLORS = {
    "Hallmark": "#EABFBB",
    "Reactome": "#F5D18B",
    "GO BP": "#91AD5A",
    "KEGG": "#93BED9",
    "Cirrhosis": "#66C2E0",
    "HCC": "#F26B5B",
    "pvalue": "#B22222",
    "neutral": "#555555",
    "adjusted": "#78629A",
}

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "DejaVu Sans"],
    "font.size": 10,
    "axes.titlesize": 12,
    "axes.titleweight": "bold",
    "axes.labelsize": 10,
    "axes.labelweight": "bold",
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    "mathtext.default": "regular",
})

MOD_EXEC = "seed42_r1_5_module_03"
MOD_CHECK = "seed42_r1_5_module_11"
LAB_EXEC = "Cell-cycle execution"
LAB_CHECK = "Checkpoint regulation"


# ----------------------------------------------------------------------------- helpers

def read_gene_file(path):
    text = path.read_text(encoding="utf-8-sig")
    return {x.strip().upper() for x in re.split(r"[,;\s]+", text) if x.strip()}


def write_tsv(rows, path, columns=None):
    df = pd.DataFrame(rows)
    if columns is not None:
        df = df[columns]
    df.to_csv(path, sep="\t", index=False)
    return df


def save_figure(fig, stem, width, height):
    fig.set_size_inches(width, height)
    for ext in ("png", "pdf", "svg"):
        fig.savefig(OUT / (stem + "." + ext), dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def clean_term(term):
    term = re.sub(r"\s*\(GO:\d+\)", "", str(term))
    term = re.sub(r"^HALLMARK_", "", term)
    term = term.replace("_", " ")
    # Original manuscript term beautification (barplot_kong.R clean_term).
    for pat, rep in (("Tnfa", "TNF-alpha"), ("Nfkb", "NF-kB"), ("Tgfb", "TGF-beta"),
                     ("P53", "p53"), ("G1 S", "G1/S"), ("Dna", "DNA"), ("Rna", "RNA"),
                     ("Cdk", "CDK"), ("Sasp", "SASP")):
        term = re.sub(pat, rep, term, flags=re.IGNORECASE)
    return re.sub(r"\s+", " ", term).strip()


def token_set(term):
    stop = {"of", "the", "and", "in", "to", "by", "via", "process", "pathway", "regulation"}
    return {x for x in re.findall(r"[a-z0-9]+", clean_term(term).lower()) if x not in stop}


def token_jaccard(a, b):
    a, b = token_set(a), token_set(b)
    return len(a & b) / float(len(a | b)) if a or b else 1.0


def p_math(p, subscript=None, sig=2):
    """Italic capital P annotation with an upright mantissa/exponent."""
    lead = r"$\mathit{P}" + (r"_{\mathrm{%s}}$" % subscript if subscript else "$")
    if p <= 0:
        return lead + " < 1e-300"
    exp = int(math.floor(math.log10(p)))
    mant = p / (10.0 ** exp)
    if -2 <= exp <= 2:
        return lead + " = %.*g" % (sig + 1, p)
    return lead + (" = %.*f" % (sig, mant)) + r" $\times$ 10$^{%d}$" % exp


def panel_title(ax, letter, title, dx=-0.04, pad=12):
    ax.text(dx, 1.07, letter, transform=ax.transAxes, fontsize=16, fontweight="bold", va="top")
    ax.set_title(title, loc="left", pad=pad, fontsize=12, fontweight="bold")


# ------------------------------------------------------------------------ panel a data

def load_sets():
    a0 = pd.read_csv(A0, encoding="utf-8-sig")
    a6 = pd.read_csv(A6, encoding="utf-8-sig")
    ppi = set(a0.loc[a0["Module"] == MOD_EXEC, "Genes"].iloc[0].split(";"))
    kmad = set(a6.loc[a6["Module"] == MOD_EXEC, "Genes"].iloc[0].split(";"))
    check = set(a6.loc[a6["Module"] == MOD_CHECK, "Genes"].iloc[0].split(";"))
    mcode = read_gene_file(OLD_DIR / "MCODE.txt")
    old_ppi = read_gene_file(OLD_DIR / "PPI-Leiden.txt")

    regions = [
        ("K-MAD only", kmad - ppi - mcode),
        ("K-MAD and PPI-Leiden only", (kmad & ppi) - mcode),
        ("PPI-Leiden only", ppi - kmad - mcode),
        ("K-MAD and MCODE only", (kmad & mcode) - ppi),
        ("PPI-Leiden and MCODE only", (ppi & mcode) - kmad),
        ("All three: cross-method consensus core (CoreMitosis)", kmad & ppi & mcode),
        ("MCODE only", mcode - kmad - ppi),
    ]
    write_tsv([{"region": n, "gene_count": len(g), "genes": ";".join(sorted(g))} for n, g in regions],
              OUT / "panel_a_final_overlap_regions.tsv")

    summary = [
        {"item": "K-MAD corresponding module", "count": len(kmad), "genes": ";".join(sorted(kmad)), "source": str(A6)},
        {"item": "PPI-Leiden corresponding module", "count": len(ppi), "genes": ";".join(sorted(ppi)), "source": str(A0)},
        {"item": "MCODE corresponding module", "count": len(mcode), "genes": ";".join(sorted(mcode)), "source": str(OLD_DIR / "MCODE.txt")},
        {"item": "CoreMitosis (all three)", "count": len(kmad & ppi & mcode), "genes": ";".join(sorted(kmad & ppi & mcode)), "source": "set intersection"},
        {"item": "K-MAD-specific relative to MCODE", "count": len(kmad - mcode), "genes": ";".join(sorted(kmad - mcode)), "source": "set difference"},
        {"item": "  of which also in PPI-Leiden", "count": len((kmad - mcode) & ppi), "genes": ";".join(sorted((kmad - mcode) & ppi)), "source": "set operation"},
        {"item": "MCODE-specific relative to K-MAD", "count": len(mcode - kmad), "genes": ";".join(sorted(mcode - kmad)), "source": "set difference"},
        {"item": "K-MAD checkpoint-regulation genes inside PPI-Leiden cell-cycle module",
         "count": len(check & ppi), "genes": ";".join(sorted(check & ppi)), "source": "frozen A6 module 11 intersect frozen A0 module 03"},
        {"item": "  of which omitted by the legacy 35-gene PPI-Leiden file",
         "count": len(check & (ppi - old_ppi)), "genes": ";".join(sorted(check & (ppi - old_ppi))), "source": "frozen A0 module 03 minus legacy file"},
    ]
    write_tsv(summary, OUT / "panel_a_final_reconciliation.tsv")
    return kmad, ppi, mcode, check, old_ppi


# ------------------------------------------------------------------------ panel b data

def prepare_enrichment():
    """Deterministic representative-term subset of the complete frozen E1 tables.

    Rule (unchanged from the revised build, so shared terms are retained rather than pruned):
    within each module x database, keep terms with Adjusted_P_value < 0.05, sort by
    (Adjusted_P_value, Term), skip a term whose enriched-gene set is identical to an already
    selected term or whose term-token Jaccard to one is >= 0.60, take the first two.
    Reactome files are never opened.
    """
    module_info = [("Leiden_r1_5_Module_3", LAB_EXEC, 28), ("Leiden_r1_5_Module_11", LAB_CHECK, 6)]
    db_info = [("GO_BP", "GO BP"), ("KEGG", "KEGG"), ("Hallmark", "Hallmark")]
    selected, inventory = [], []
    for folder, label, size in module_info:
        for suffix, db in db_info:
            path = ENRICH_DIR / folder / (folder + "_" + suffix + ".csv")
            d = pd.read_csv(path, encoding="utf-8-sig")
            d["Adjusted_P_value"] = pd.to_numeric(d["Adjusted_P_value"], errors="coerce")
            d = d[np.isfinite(d["Adjusted_P_value"]) & (d["Adjusted_P_value"] < 0.05)].copy()
            d = d.sort_values(["Adjusted_P_value", "Term"])
            inventory.append({"module": label, "module_size": size, "database": db,
                              "complete_significant_term_count": len(d), "source_file": str(path)})
            chosen = []
            for _, row in d.iterrows():
                genes = str(row.get("Genes", ""))
                if any((genes and genes == x["overlap_genes"]) or token_jaccard(row["Term"], x["term"]) >= 0.60
                       for x in chosen):
                    continue
                chosen.append({"term": row["Term"], "overlap_genes": genes})
                selected.append({
                    "module": label, "module_size": size, "database": db,
                    "term": str(row["Term"]), "display_term": clean_term(row["Term"]),
                    "adjusted_p": float(row["Adjusted_P_value"]),
                    "raw_p": float(row["P_value"]),
                    "neg_log10_adjusted_p": -math.log10(max(float(row["Adjusted_P_value"]), 1e-300)),
                    "overlap": str(row.get("Overlap", "")), "overlap_genes": genes,
                    "rank_within_database_after_redundancy_filter": len(chosen),
                    "source_file": str(path)})
                if len(chosen) == 2:
                    break
    plot_df = write_tsv(selected, OUT / "panel_b_final_plot_data.tsv")
    write_tsv(inventory, OUT / "panel_b_final_complete_source_inventory.tsv")

    red = pd.read_csv(C5 / "functional_sublayer_term_redundancy.tsv", sep="\t").iloc[[0]].copy()
    # The frozen C5 table still carries the legacy label "Checkpoint-brake". The frozen file is
    # never edited; the copy gains explicit final display labels so no legacy term reaches the
    # figure or the manuscript, while the frozen columns stay verbatim for provenance.
    red["module_A_label_final"] = LAB_EXEC
    red["module_B_label_final"] = LAB_CHECK
    red["label_note"] = ("module_A_label/module_B_label are copied verbatim from the frozen C5 output; "
                         "module_A_label_final/module_B_label_final are the final manuscript labels")
    red.to_csv(OUT / "panel_b_final_term_redundancy.tsv", sep="\t", index=False)
    return plot_df, red


# ------------------------------------------------------------------------ panel c data

def prepare_scores():
    d = pd.read_csv(MINOR09 / "module_scores_gse63898.tsv", sep="\t")
    rows = []
    for _, r in d.iterrows():
        group = "Cirrhosis" if r["group"] == "cirrhosis" else "HCC"
        for mid, label in ((MOD_EXEC, "Cell-cycle execution (n=28)"),
                           (MOD_CHECK, "Checkpoint regulation (n=6)")):
            rows.append({"sample_id": r["sample_id"], "group": group, "module": label,
                         "module_id": mid, "module_expression_score": r[mid],
                         "source_file": str(MINOR09 / "module_scores_gse63898.tsv")})
    long = write_tsv(rows, OUT / "panel_c_final_plot_data.tsv")

    # BH-adjusted P values come from the Step 4 family of all 12 frozen modules.
    step4 = pd.read_csv(STEP4, sep="\t")
    stats = []
    for mid, label in ((MOD_EXEC, "Cell-cycle execution (n=28)"), (MOD_CHECK, "Checkpoint regulation (n=6)")):
        r = step4[step4["module_id"] == mid].iloc[0]
        stats.append({"module": label, "module_id": mid,
                      "test": "two-sided Mann-Whitney U / Wilcoxon rank-sum",
                      "n_cirrhosis": int(r["n_cirrhosis"]), "n_hcc": int(r["n_HCC"]),
                      "statistic_U": float(r["wilcoxon_statistic_U"]),
                      "raw_p": float(r["raw_P"]), "bh_adjusted_p": float(r["BH_adjusted_P"]),
                      "bh_family": "all 12 frozen K-MAD modules",
                      "median_cirrhosis": float(r["median_cirrhosis"]),
                      "median_hcc": float(r["median_HCC"]),
                      "source_file": str(STEP4)})
    stats_df = write_tsv(stats, OUT / "panel_c_final_statistics.tsv")
    return long, stats_df


def prepare_correlations():
    d = pd.read_csv(MINOR09 / "cellcycle_checkpoint_correlation_summary.tsv", sep="\t")
    d["source_file"] = str(MINOR09 / "cellcycle_checkpoint_correlation_summary.tsv")
    d.to_csv(OUT / "panel_d_final_plot_data.tsv", sep="\t", index=False)
    return d


# ----------------------------------------------------------------------------- panel a

def draw_panel_a(ax, kmad, ppi, mcode, check):
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 7.4)
    ax.axis("off")
    panel_title(ax, "a", "Cross-method cell-cycle overlap")
    ellipses = [
        (Ellipse((4.05, 4.75), 4.9, 3.35, angle=20, facecolor="#FFB6A3", edgecolor="white", lw=1.5, alpha=.58), "K-MAD", (1.95, 6.30)),
        (Ellipse((5.70, 4.75), 4.9, 3.35, angle=-20, facecolor="#A8DCD1", edgecolor="white", lw=1.5, alpha=.58), "PPI-Leiden", (6.95, 6.30)),
        (Ellipse((4.88, 3.65), 4.9, 3.35, angle=0, facecolor="#C9E6C9", edgecolor="white", lw=1.5, alpha=.58), "MCODE", (4.55, 1.82)),
    ]
    for patch, label, pos in ellipses:
        ax.add_patch(patch)
        ax.text(pos[0], pos[1], label, fontsize=10.5, fontweight="bold")
    for x, y, value in [(2.60, 4.95, len(kmad - ppi - mcode)),
                        (7.15, 4.95, len(ppi - kmad - mcode)),
                        (4.88, 2.50, len(mcode - kmad - ppi)),
                        (4.88, 5.50, len((kmad & ppi) - mcode)),
                        (3.42, 3.72, len((kmad & mcode) - ppi)),
                        (6.34, 3.72, len((ppi & mcode) - kmad))]:
        ax.text(x, y, str(value), ha="center", va="center", fontsize=11, fontweight="bold")
    # Consensus core: count and its name on two clearly separated lines.
    ax.text(4.88, 4.44, str(len(kmad & ppi & mcode)), ha="center", va="center", fontsize=12, fontweight="bold")
    ax.text(4.88, 4.05, "CoreMitosis", ha="center", va="center", fontsize=8.0, fontweight="bold", color="#333333")

    summary = [["Method", "Module size"], ["K-MAD", str(len(kmad))],
               ["PPI-Leiden", str(len(ppi))], ["MCODE", str(len(mcode))]]
    table = ax.table(cellText=summary[1:], colLabels=summary[0], bbox=[0.05, 0.005, 0.40, 0.205], cellLoc="center")
    table.auto_set_font_size(False)
    table.set_fontsize(8.2)
    for (row, _col), cell in table.get_celld().items():
        cell.set_linewidth(.6)
        cell.set_edgecolor("#777777")
        if row == 0:
            cell.set_text_props(fontweight="bold")

    kspec = kmad - mcode
    note = ("Cross-method consensus core (CoreMitosis): n = %d\n"
            "K-MAD-specific relative to MCODE: n = %d\n"
            "   (%d of %d also in the PPI-Leiden module)\n"
            "MCODE-specific relative to K-MAD: n = %d (%s)\n"
            "All %d K-MAD checkpoint-regulation genes fall\n"
            "inside the single PPI-Leiden cell-cycle module."
            % (len(kmad & ppi & mcode), len(kspec), len(kspec & ppi), len(kspec),
               len(mcode - kmad), ";".join(sorted(mcode - kmad)), len(check & ppi)))
    ax.text(.50, .125, note, transform=ax.transAxes, fontsize=8.0, va="center", linespacing=1.45)


# ----------------------------------------------------------------------------- panel b

def draw_enrichment_axis(fig, ax, d, title):
    """Horizontal enrichment bars in the original manuscript language.

    Term labels sit inside the bar as in the original figures; a label that would not fit
    inside its bar is moved just past the bar end instead, and the italic capital-P
    annotation always follows whichever element ends last, so nothing can collide.
    """
    d = d.sort_values(["database", "neg_log10_adjusted_p"], ascending=[True, False]).copy()
    d = d.iloc[::-1]
    y = np.arange(len(d))
    ax.barh(y, d["neg_log10_adjusted_p"], color=[COLORS[x] for x in d["database"]], alpha=.82, height=.72)
    xmax = max(d["neg_log10_adjusted_p"].max() * 1.42, 4.5)
    ax.set_xlim(0, xmax)
    ax.set_ylim(-.7, len(d) - .3)
    ax.set_yticks([])
    ax.set_title(title, fontsize=10.5, fontweight="bold", pad=6)
    ax.set_xlabel(r"$-\log_{10}$(adjusted $\mathit{P}$ value)", fontsize=8.5)
    ax.grid(axis="x", color="#D0D0D0", lw=.4)
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    ax.tick_params(axis="x", labelsize=7.5)

    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    inv = ax.transData.inverted()

    def data_width(txt):
        bb = txt.get_window_extent(renderer=renderer)
        return abs(inv.transform((bb.x1, bb.y0))[0] - inv.transform((bb.x0, bb.y0))[0])

    for yi, (_, row) in zip(y, d.iterrows()):
        bar = row["neg_log10_adjusted_p"]
        label = "\n".join(textwrap.wrap(row["display_term"], width=26))
        t = ax.text(bar * .43, yi, label, ha="center", va="center", fontsize=6.5,
                    fontstyle="italic", linespacing=.95, zorder=4)
        # Shrink, then re-wrap, then fall back to outside placement.
        fits = data_width(t) <= bar * .90
        if not fits:
            t.set_fontsize(5.8)
            fits = data_width(t) <= bar * .90
        if not fits:
            t.set_text("\n".join(textwrap.wrap(row["display_term"], width=17)))
            fits = data_width(t) <= bar * .90
        if fits:
            t.set_position((bar * .43, yi))
            pend = bar
        else:
            t.set_fontsize(6.5)
            t.set_text("\n".join(textwrap.wrap(row["display_term"], width=34)))
            t.set_ha("left")
            t.set_position((bar + xmax * .015, yi))
            pend = bar + xmax * .015 + data_width(t)
        ax.text(pend + xmax * .018, yi, p_math(row["adjusted_p"]), va="center", ha="left",
                fontsize=6.4, color=COLORS["pvalue"], fontstyle="italic", zorder=4)


def draw_panel_b(fig, spec, plot_df, redundancy, letter="b"):
    sub = spec.subgridspec(2, 2, height_ratios=[1.9, 9], hspace=.30, wspace=.22)
    title_ax = fig.add_subplot(sub[0, :])
    title_ax.axis("off")
    title_ax.set_xlim(0, 1)
    title_ax.set_ylim(0, 1)
    title_ax.text(-.02, 1.0, letter, fontsize=16, fontweight="bold", va="top")
    title_ax.text(.025, 1.0, "Functional profiles of cell-cycle subdivisions",
                  fontsize=12, fontweight="bold", va="top")
    r = redundancy.iloc[0]
    n_a, n_b = int(r["n_sig_terms_A"]), int(r["n_sig_terms_B"])
    line = ("Complete significant term sets (%d vs %d terms):   "
            "term-set Jaccard = %.4f   |   mean cross-term underlying gene-set Jaccard = %.4f"
            % (n_a, n_b, float(r["term_set_jaccard"]), float(r["mean_cross_term_underlying_geneset_jaccard"])))
    title_ax.text(.025, .52, line, fontsize=7.4, color="#444444", va="top")
    title_ax.text(.025, .20, "Bars show representative terms only; redundancy statistics use the complete term sets.",
                  fontsize=6.9, color="#777777", va="top", fontstyle="italic")

    a1 = fig.add_subplot(sub[1, 0])
    a2 = fig.add_subplot(sub[1, 1])
    draw_enrichment_axis(fig, a1, plot_df[plot_df["module"] == LAB_EXEC], "Cell-cycle execution (n=28)")
    draw_enrichment_axis(fig, a2, plot_df[plot_df["module"] == LAB_CHECK], "Checkpoint regulation (n=6)")
    handles = [Line2D([0], [0], color=COLORS[x], lw=7, alpha=.82, label=x) for x in ["Hallmark", "GO BP", "KEGG"]]
    a2.legend(handles=handles, frameon=False, fontsize=7.2, loc="lower right")
    return a1, a2


# ----------------------------------------------------------------------------- panel c

def draw_panel_c(ax, long, stats):
    panel_title(ax, "c", "Discovery-set module-expression patterns")
    modules = ["Cell-cycle execution (n=28)", "Checkpoint regulation (n=6)"]
    groups = ["Cirrhosis", "HCC"]
    rng = np.random.RandomState(42)
    positions, data, facecolors = [], [], []
    for mi, module in enumerate(modules):
        for gi, group in enumerate(groups):
            vals = long[(long["module"] == module) & (long["group"] == group)]["module_expression_score"].values
            pos = mi + (-.18 if gi == 0 else .18)
            positions.append(pos)
            data.append(vals)
            facecolors.append(COLORS[group])
            jitter = rng.uniform(-.075, .075, len(vals))
            ax.scatter(np.full(len(vals), pos) + jitter, vals, s=9, alpha=.45,
                       c=COLORS[group], edgecolors="none", zorder=1)
    boxes = ax.boxplot(data, positions=positions, widths=.30, patch_artist=True, showfliers=False,
                       medianprops={"color": "black", "linewidth": 1.1},
                       boxprops={"color": "black", "linewidth": .65},
                       whiskerprops={"color": "black", "linewidth": .65},
                       capprops={"color": "black", "linewidth": .65})
    for patch, color in zip(boxes["boxes"], facecolors):
        patch.set_facecolor(color)
        patch.set_alpha(.86)
        patch.set_zorder(2)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["Cell-cycle\nexecution (n=28)", "Checkpoint\nregulation (n=6)"], fontweight="bold")
    ax.set_ylabel("Module-expression score")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.set_xlim(-.55, 1.55)
    yr = long["module_expression_score"].max() - long["module_expression_score"].min()
    ax.set_ylim(long["module_expression_score"].min() - .05 * yr,
                long["module_expression_score"].max() + .22 * yr)
    for mi, module in enumerate(modules):
        q = float(stats.loc[stats["module"] == module, "bh_adjusted_p"].iloc[0])
        ax.text(mi, long.loc[long["module"] == module, "module_expression_score"].max() + .085 * yr,
                p_math(q, subscript="adj"), ha="center", fontsize=8.8)
    handles = [Line2D([0], [0], marker="s", color="none", markerfacecolor=COLORS[g],
                      markeredgecolor="black", label=g, markersize=8) for g in groups]
    ax.legend(handles=handles, frameon=False, loc="upper center", bbox_to_anchor=(.5, 1.01),
              ncol=2, fontsize=8.5)


# ----------------------------------------------------------------------------- panel d

ORDER_D = ["Overall (all samples)", "Cirrhosis only", "HCC only",
           "Disease-status adjusted (residual/partial)"]
SHORT_D = {"Overall (all samples)": "Pooled", "Cirrhosis only": "Cirrhosis", "HCC only": "HCC",
           "Disease-status adjusted (residual/partial)": "Disease-status\nadjusted"}


def draw_panel_d(fig, spec, d, letter="d"):
    """Compact forest plot; the numeric columns live on their own axis so the
    confidence intervals keep the full plotting width."""
    sub = spec.subgridspec(1, 2, width_ratios=[1.0, .82], wspace=.02)
    ax = fig.add_subplot(sub[0, 0])
    tx = fig.add_subplot(sub[0, 1])
    panel_title(ax, letter, "Cell-cycle/checkpoint correlation estimates", dx=-0.235)

    colors = [COLORS["neutral"], COLORS["Cirrhosis"], COLORS["HCC"], COLORS["adjusted"]]
    y = np.arange(4)[::-1]
    ax.axvline(0, color="#888888", ls="--", lw=.8, zorder=1)
    lo = min(float(d[d["analysis"] == n]["ci95_low"].iloc[0]) for n in ORDER_D)
    hi = max(float(d[d["analysis"] == n]["ci95_high"].iloc[0]) for n in ORDER_D)
    pad = .06 * (hi - lo)
    ax.set_xlim(min(lo - pad, -.05), max(hi + pad, .05))
    ax.set_ylim(-.7, 3.7)
    for yi, name, color in zip(y, ORDER_D, colors):
        row = d[d["analysis"] == name].iloc[0]
        ax.plot([row["ci95_low"], row["ci95_high"]], [yi, yi], color="#555555", lw=1.5, zorder=2,
                solid_capstyle="butt")
        for cap in ("ci95_low", "ci95_high"):
            ax.plot([row[cap], row[cap]], [yi - .10, yi + .10], color="#555555", lw=1.2, zorder=2)
        ax.scatter([row["r"]], [yi], s=46, color=color, edgecolor="black", linewidth=.45, zorder=3)
    ax.set_yticks(y)
    ax.set_yticklabels([SHORT_D[x] for x in ORDER_D], fontweight="bold")
    ax.set_xlabel("Pearson correlation coefficient (r)")
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    ax.tick_params(axis="y", length=0)

    tx.axis("off")
    tx.set_xlim(0, 1)
    tx.set_ylim(-.7, 3.7)
    tx.text(.02, 3.45, "Pearson r [95% CI]", fontsize=8.2, fontweight="bold", va="center")
    tx.text(.80, 3.45, r"BH-adjusted $\mathit{P}$", fontsize=8.2, fontweight="bold", va="center")
    for yi, name in zip(y, ORDER_D):
        row = d[d["analysis"] == name].iloc[0]
        tx.text(.02, yi, "%+.3f [%+.3f, %+.3f]" % (row["r"], row["ci95_low"], row["ci95_high"]),
                va="center", fontsize=8)
        tx.text(.80, yi, "%.2e" % row["p_bh_fdr"], va="center", fontsize=8, color=COLORS["pvalue"])
    return ax, tx


# ------------------------------------------------------------------------------- build

def main():
    kmad, ppi, mcode, check, old_ppi = load_sets()
    enrich, redundancy = prepare_enrichment()
    scores, score_stats = prepare_scores()
    corr = prepare_correlations()

    fig, ax = plt.subplots()
    draw_panel_a(ax, kmad, ppi, mcode, check)
    save_figure(fig, "Figure5a_final_cross_method_overlap", 7.6, 5.8)

    fig = plt.figure(figsize=(12.4, 6.4))
    draw_panel_b(fig, fig.add_gridspec(1, 1)[0, 0], enrich, redundancy)
    save_figure(fig, "Figure5b_final_functional_profiles", 12.4, 6.4)

    fig, ax = plt.subplots()
    draw_panel_c(ax, scores, score_stats)
    save_figure(fig, "Figure5c_final_module_expression", 7.6, 5.8)

    fig = plt.figure(figsize=(9.2, 5.0))
    draw_panel_d(fig, fig.add_gridspec(1, 1)[0, 0], corr)
    save_figure(fig, "Figure5d_final_pearson_forest", 9.2, 5.0)

    fig = plt.figure(figsize=(17.5, 12.2), facecolor="white")
    gs = fig.add_gridspec(2, 2, width_ratios=[.92, 1.34], height_ratios=[1.0, .90],
                          wspace=.20, hspace=.30)
    draw_panel_a(fig.add_subplot(gs[0, 0]), kmad, ppi, mcode, check)
    draw_panel_b(fig, gs[0, 1], enrich, redundancy)
    draw_panel_c(fig.add_subplot(gs[1, 0]), scores, score_stats)
    draw_panel_d(fig, gs[1, 1], corr)
    save_figure(fig, "Figure5_final_composite", 17.5, 12.2)

    step4 = pd.read_csv(STEP4, sep="\t")
    checks = {
        "ppi_leiden_final_gene_count": len(ppi),
        "legacy_ppi_leiden_gene_count": len(old_ppi),
        "ppi_genes_added_vs_legacy": ";".join(sorted(ppi - old_ppi)),
        "kmad_execution_gene_count": len(kmad),
        "kmad_checkpoint_gene_count": len(check),
        "mcode_gene_count": len(mcode),
        "coremitosis_gene_count": len(kmad & ppi & mcode),
        "kmad_specific_vs_mcode": len(kmad - mcode),
        "kmad_specific_vs_mcode_also_in_ppi": len((kmad - mcode) & ppi),
        "mcode_specific_vs_kmad": len(mcode - kmad),
        "checkpoint_genes_inside_ppi_cellcycle_module": len(check & ppi),
        "reactome_rows_panel_b": int(enrich.database.eq("Reactome").sum()),
        "panel_c_uses_bh_adjusted": bool("bh_adjusted_p" in score_stats.columns),
        "panel_c_bh_family_size": int(len(step4)),
        "pearson_rows_panel_d": len(corr),
        "all_checks_pass": bool(
            len(ppi) == 39 and len(old_ppi) == 35 and len(kmad) == 28 and len(check) == 6
            and len(mcode) == 20 and len(kmad & ppi & mcode) == 19
            and len(kmad - mcode) == 9 and len((kmad - mcode) & ppi) == 8
            and len(mcode - kmad) == 1 and len(check & ppi) == 6
            and int(enrich.database.eq("Reactome").sum()) == 0
            and len(step4) == 12 and len(corr) == 4),
    }
    write_tsv([checks], OUT / "figure5_final_build_checks.tsv")
    print(pd.Series(checks).to_string())


if __name__ == "__main__":
    main()
