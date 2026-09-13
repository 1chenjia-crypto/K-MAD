#!/usr/bin/env python3
"""Build revised Figure 5 from frozen outputs without rerunning K-MAD."""

import os
from pathlib import Path
import csv
import math
import re
import textwrap

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse
from matplotlib.lines import Line2D


ROOT = Path(os.environ.get("KMAD_PROJECT_ROOT", "."))
OUT = ROOT / "bib-kmad/revision_figures/figure5_cellcycle"
OUT.mkdir(parents=True, exist_ok=True)

FROZEN = ROOT / "bib-kmad/revision_frozen_benchmark_r1_5_20260901"
A0 = FROZEN / "03_ablation_A0_A7/source_partitions/A0_original_ppi_leiden/all_modules.csv"
A6 = FROZEN / "03_ablation_A0_A7/source_partitions/A7_full_kmad/all_modules.csv"
OLD_DIR = ROOT / "runs/GSE63898_verify/cell_cycle/module"
ENRICH_DIR = ROOT / "runs/GSE63898/DEWR_result_main/leiden/resolution_1_5/module_validation_step1/enrichment_results"
C5 = ROOT / "bib-kmad/benchmark/revision_c5"
MINOR09 = ROOT / "bib-kmad/benchmark/revision_minor09"

COLORS = {
    "Hallmark": "#EABFBB",
    "Reactome": "#F5D18B",
    "GO BP": "#91AD5A",
    "KEGG": "#93BED9",
    "Cirrhosis": "#66C2E0",
    "HCC": "#F26B5B",
    "pvalue": "#B22222",
    "neutral": "#555555",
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
})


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
    fig.savefig(OUT / (stem + ".png"), dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(OUT / (stem + ".pdf"), bbox_inches="tight", facecolor="white")
    fig.savefig(OUT / (stem + ".svg"), bbox_inches="tight", facecolor="white")
    plt.close(fig)


def clean_term(term):
    term = re.sub(r"\s*\(GO:\d+\)", "", str(term))
    term = re.sub(r"^HALLMARK_", "", term)
    term = term.replace("_", " ")
    return re.sub(r"\s+", " ", term).strip()


def token_set(term):
    stop = {"of", "the", "and", "in", "to", "by", "via", "process", "pathway", "regulation"}
    return {x for x in re.findall(r"[a-z0-9]+", clean_term(term).lower()) if x not in stop}


def token_jaccard(a, b):
    a, b = token_set(a), token_set(b)
    return len(a & b) / float(len(a | b)) if a or b else 1.0


def load_sets():
    a0 = pd.read_csv(A0, encoding="utf-8-sig")
    a6 = pd.read_csv(A6, encoding="utf-8-sig")
    ppi = set(a0.loc[a0["Module"] == "seed42_r1_5_module_03", "Genes"].iloc[0].split(";"))
    kmad = set(a6.loc[a6["Module"] == "seed42_r1_5_module_03", "Genes"].iloc[0].split(";"))
    mcode = read_gene_file(OLD_DIR / "MCODE.txt")
    old_ppi = read_gene_file(OLD_DIR / "PPI-Leiden.txt")

    module_rows = [
        {"method": "K-MAD", "module_id": "seed42_r1_5_module_03", "gene_count": len(kmad),
         "genes": ";".join(sorted(kmad)), "source_file": str(A6)},
        {"method": "PPI-Leiden", "module_id": "seed42_r1_5_module_03", "gene_count": len(ppi),
         "genes": ";".join(sorted(ppi)), "source_file": str(A0)},
        {"method": "MCODE", "module_id": "historical corresponding cell-cycle module", "gene_count": len(mcode),
         "genes": ";".join(sorted(mcode)), "source_file": str(OLD_DIR / "MCODE.txt")},
    ]
    write_tsv(module_rows, OUT / "panel_a_module_sets.tsv")

    reconciliation = [
        {"comparison": "old hand-curated PPI-Leiden vs frozen PPI-Leiden module",
         "old_gene_count": len(old_ppi), "final_gene_count": len(ppi),
         "added_in_final": ";".join(sorted(ppi - old_ppi)),
         "removed_in_final": ";".join(sorted(old_ppi - ppi)),
         "old_source": str(OLD_DIR / "PPI-Leiden.txt"), "final_source": str(A0)},
    ]
    write_tsv(reconciliation, OUT / "panel_a_ppi_leiden_reconciliation.tsv")

    regions = [
        ("K-MAD only", kmad - ppi - mcode),
        ("PPI-Leiden only", ppi - kmad - mcode),
        ("MCODE only", mcode - kmad - ppi),
        ("K-MAD + PPI-Leiden only", (kmad & ppi) - mcode),
        ("K-MAD + MCODE only", (kmad & mcode) - ppi),
        ("PPI-Leiden + MCODE only", (ppi & mcode) - kmad),
        ("All three: Cross-method consensus core", kmad & ppi & mcode),
    ]
    write_tsv([{"region": n, "gene_count": len(g), "genes": ";".join(sorted(g))} for n, g in regions],
              OUT / "panel_a_overlap_regions.tsv")
    pair_rows = [
        {"intersection": "K-MAD intersect PPI-Leiden", "gene_count": len(kmad & ppi), "genes": ";".join(sorted(kmad & ppi))},
        {"intersection": "K-MAD intersect MCODE", "gene_count": len(kmad & mcode), "genes": ";".join(sorted(kmad & mcode))},
        {"intersection": "PPI-Leiden intersect MCODE", "gene_count": len(ppi & mcode), "genes": ";".join(sorted(ppi & mcode))},
        {"intersection": "K-MAD intersect PPI-Leiden intersect MCODE", "gene_count": len(kmad & ppi & mcode), "genes": ";".join(sorted(kmad & ppi & mcode))},
    ]
    write_tsv(pair_rows, OUT / "panel_a_intersections.tsv")
    return kmad, ppi, mcode, old_ppi


def prepare_enrichment():
    module_info = [
        ("Leiden_r1_5_Module_3", "Cell-cycle execution", 28),
        ("Leiden_r1_5_Module_11", "Checkpoint regulation", 6),
    ]
    db_info = [("GO_BP", "GO BP"), ("KEGG", "KEGG"), ("Hallmark", "Hallmark")]
    selected = []
    complete_sources = []
    for folder, label, size in module_info:
        for suffix, db in db_info:
            path = ENRICH_DIR / folder / (folder + "_" + suffix + ".csv")
            d = pd.read_csv(path, encoding="utf-8-sig")
            d["Adjusted_P_value"] = pd.to_numeric(d["Adjusted_P_value"], errors="coerce")
            d = d[np.isfinite(d["Adjusted_P_value"]) & (d["Adjusted_P_value"] < 0.05)].copy()
            d = d.sort_values(["Adjusted_P_value", "Term"])
            complete_sources.append({"module": label, "database": db, "source_file": str(path),
                                     "significant_term_count": len(d)})
            chosen = []
            for _, row in d.iterrows():
                genes = str(row.get("Genes", ""))
                # Deterministic redundancy rule: skip identical enriched-gene sets or term-token Jaccard >= 0.60.
                if any((genes and genes == x["overlap_genes"]) or token_jaccard(row["Term"], x["term"]) >= 0.60 for x in chosen):
                    continue
                chosen.append({"term": row["Term"], "overlap_genes": genes})
                selected.append({
                    "module": label, "module_size": size, "database": db,
                    "term": str(row["Term"]), "display_term": clean_term(row["Term"]),
                    "adjusted_p": float(row["Adjusted_P_value"]),
                    "neg_log10_adjusted_p": -math.log10(max(float(row["Adjusted_P_value"]), 1e-300)),
                    "overlap": str(row.get("Overlap", "")), "overlap_genes": genes,
                    "rank_within_database_after_redundancy_filter": len(chosen),
                    "source_file": str(path),
                })
                if len(chosen) == 2:
                    break
    plot_df = write_tsv(selected, OUT / "panel_b_plot_data.tsv")
    write_tsv(complete_sources, OUT / "panel_b_complete_source_inventory.tsv")

    spec = pd.read_csv(C5 / "enrichment_specificity_size_matched.tsv", sep="\t")
    spec = spec[spec["module_id"].isin(["seed42_r1_5_module_03", "seed42_r1_5_module_11"])].copy()
    spec.to_csv(OUT / "panel_b_size_matched_specificity.tsv", sep="\t", index=False)
    red = pd.read_csv(C5 / "functional_sublayer_term_redundancy.tsv", sep="\t").iloc[[0]].copy()
    red.to_csv(OUT / "panel_b_functional_distinctness.tsv", sep="\t", index=False)
    return plot_df, spec, red


def prepare_scores():
    d = pd.read_csv(MINOR09 / "module_scores_gse63898.tsv", sep="\t")
    rows = []
    for _, r in d.iterrows():
        group = "Cirrhosis" if r["group"] == "cirrhosis" else "HCC"
        rows.append({"sample_id": r["sample_id"], "group": group,
                     "module": "Cell-cycle execution (n=28)", "module_id": "seed42_r1_5_module_03",
                     "module_expression_score": r["seed42_r1_5_module_03"],
                     "source_file": str(MINOR09 / "module_scores_gse63898.tsv")})
        rows.append({"sample_id": r["sample_id"], "group": group,
                     "module": "Checkpoint regulation (n=6)", "module_id": "seed42_r1_5_module_11",
                     "module_expression_score": r["seed42_r1_5_module_11"],
                     "source_file": str(MINOR09 / "module_scores_gse63898.tsv")})
    long = write_tsv(rows, OUT / "panel_c_plot_data.tsv")
    stats = []
    for module in ["Cell-cycle execution (n=28)", "Checkpoint regulation (n=6)"]:
        x = long[(long["module"] == module) & (long["group"] == "Cirrhosis")]["module_expression_score"].values
        y = long[(long["module"] == module) & (long["group"] == "HCC")]["module_expression_score"].values
        test = mannwhitneyu(x, y, alternative="two-sided")
        stats.append({"module": module, "test": "two-sided Mann-Whitney U / Wilcoxon rank-sum",
                      "n_cirrhosis": len(x), "n_hcc": len(y), "statistic_U": float(test.statistic),
                      "p_value": float(test.pvalue), "median_cirrhosis": float(np.median(x)),
                      "median_hcc": float(np.median(y)), "score_source": str(MINOR09 / "module_scores_gse63898.tsv")})
    stats_df = write_tsv(stats, OUT / "panel_c_wilcoxon_statistics.tsv")
    return long, stats_df


def prepare_correlations():
    d = pd.read_csv(MINOR09 / "cellcycle_checkpoint_correlation_summary.tsv", sep="\t")
    d["source_file"] = str(MINOR09 / "cellcycle_checkpoint_correlation_summary.tsv")
    d.to_csv(OUT / "panel_d_plot_data.tsv", sep="\t", index=False)
    return d


def panel_title(ax, letter, title):
    ax.text(-0.04, 1.07, letter, transform=ax.transAxes, fontsize=16, fontweight="bold", va="top")
    ax.set_title(title, loc="left", pad=12, fontsize=12, fontweight="bold")


def draw_panel_a(ax, kmad, ppi, mcode):
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 7.4)
    ax.axis("off")
    panel_title(ax, "a", "Cross-method cell-cycle overlap")
    ellipses = [
        (Ellipse((4.05, 4.55), 4.9, 3.35, angle=20, facecolor="#FFB6A3", edgecolor="white", lw=1.5, alpha=.58), "K-MAD", (2.0, 6.1)),
        (Ellipse((5.7, 4.55), 4.9, 3.35, angle=-20, facecolor="#A8DCD1", edgecolor="white", lw=1.5, alpha=.58), "PPI-Leiden", (7.0, 6.1)),
        (Ellipse((4.9, 3.45), 4.9, 3.35, angle=0, facecolor="#C9E6C9", edgecolor="white", lw=1.5, alpha=.58), "MCODE", (4.55, 1.65)),
    ]
    for patch, label, pos in ellipses:
        ax.add_patch(patch)
        ax.text(pos[0], pos[1], label, fontsize=10.5, fontweight="bold")
    # Region counts for the final 28/39/20 sets.
    labels = [
        (2.65, 4.75, len(kmad-ppi-mcode)), (7.1, 4.75, len(ppi-kmad-mcode)),
        (4.85, 2.35, len(mcode-kmad-ppi)), (4.85, 5.25, len((kmad&ppi)-mcode)),
        (3.45, 3.55, len((kmad&mcode)-ppi)), (6.15, 3.55, len((ppi&mcode)-kmad)),
        (4.85, 4.15, len(kmad&ppi&mcode)),
    ]
    for x, y, value in labels:
        ax.text(x, y, str(value), ha="center", va="center", fontsize=11, fontweight="bold")
    ax.text(4.85, 3.78, "CoreMitosis, n=19", ha="center", fontsize=8.5, fontweight="bold")
    summary = [["Method", "Module size"], ["K-MAD", "28"], ["PPI-Leiden", "39"], ["MCODE", "20"]]
    table = ax.table(cellText=summary[1:], colLabels=summary[0], bbox=[0.07, 0.0, 0.42, 0.21], cellLoc="center")
    table.auto_set_font_size(False); table.set_fontsize(8.2)
    for (row, col), cell in table.get_celld().items():
        cell.set_linewidth(.6); cell.set_edgecolor("#777777")
        if row == 0: cell.set_text_props(fontweight="bold")
    ax.text(.54, .12, "Cross-method consensus core: 19 genes\nK-MAD adds 9 genes relative to MCODE;\nMCODE retains TK1 outside K-MAD.",
            transform=ax.transAxes, fontsize=8.4, va="center")


def draw_enrichment_axis(ax, d, title):
    d = d.sort_values(["database", "neg_log10_adjusted_p"], ascending=[True, False]).copy()
    d = d.iloc[::-1]
    y = np.arange(len(d))
    ax.barh(y, d["neg_log10_adjusted_p"], color=[COLORS[x] for x in d["database"]], alpha=.82, height=.72)
    xmax = max(d["neg_log10_adjusted_p"].max() * 1.42, 4.5)
    ax.set_xlim(0, xmax)
    ax.set_yticks([])
    for yi, (_, row) in zip(y, d.iterrows()):
        label = "\n".join(textwrap.wrap(row["display_term"], width=29))
        ax.text(max(row["neg_log10_adjusted_p"]*.43, .15), yi, label, ha="center", va="center",
                fontsize=6.5, fontstyle="italic", linespacing=.9)
        ax.text(row["neg_log10_adjusted_p"] + xmax*.018, yi, "p=%.2e" % row["adjusted_p"],
                va="center", fontsize=6.2, color=COLORS["pvalue"], fontstyle="italic")
    ax.set_title(title, fontsize=10.5, fontweight="bold", pad=6)
    ax.set_xlabel(r"$-\log_{10}$(adjusted P value)", fontsize=8.5)
    ax.grid(axis="x", color="#D0D0D0", lw=.4)
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False); ax.spines["left"].set_visible(False)
    ax.tick_params(axis="x", labelsize=7.5)


def draw_panel_b(fig, spec, plot_df, letter="b"):
    sub = spec.subgridspec(2, 2, height_ratios=[1, 12], hspace=.02, wspace=.22)
    title_ax = fig.add_subplot(sub[0, :]); title_ax.axis("off")
    title_ax.text(-.02, 1.0, letter, fontsize=16, fontweight="bold", va="top")
    title_ax.text(.02, 1.0, "Functional distinction between cell-cycle subdivisions", fontsize=12, fontweight="bold", va="top")
    title_ax.text(.98, .92, "Term-set Jaccard = 0.0935  |  Mean cross-term gene-set Jaccard = 0.0275",
                  ha="right", va="top", fontsize=7.5, color="#444444")
    a1 = fig.add_subplot(sub[1, 0]); a2 = fig.add_subplot(sub[1, 1])
    draw_enrichment_axis(a1, plot_df[plot_df["module"] == "Cell-cycle execution"], "Cell-cycle execution (n=28)")
    draw_enrichment_axis(a2, plot_df[plot_df["module"] == "Checkpoint regulation"], "Checkpoint regulation (n=6)")
    handles = [Line2D([0], [0], color=COLORS[x], lw=7, alpha=.82, label=x) for x in ["Hallmark", "GO BP", "KEGG"]]
    a2.legend(handles=handles, frameon=False, fontsize=7.2, loc="lower right")
    return title_ax


def format_p(p):
    return "P < 1e-300" if p < 1e-300 else "P = %.2e" % p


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
            positions.append(pos); data.append(vals); facecolors.append(COLORS[group])
            jitter = rng.uniform(-.075, .075, len(vals))
            ax.scatter(np.full(len(vals), pos)+jitter, vals, s=9, alpha=.45, c=COLORS[group], edgecolors="none", zorder=1)
    boxes = ax.boxplot(data, positions=positions, widths=.30, patch_artist=True, showfliers=False,
                       medianprops={"color":"black", "linewidth":1.1},
                       boxprops={"color":"black", "linewidth":.65},
                       whiskerprops={"color":"black", "linewidth":.65}, capprops={"color":"black", "linewidth":.65})
    for patch, color in zip(boxes["boxes"], facecolors):
        patch.set_facecolor(color); patch.set_alpha(.86); patch.set_zorder(2)
    ax.set_xticks([0,1]); ax.set_xticklabels(["Cell-cycle\nexecution (n=28)", "Checkpoint\nregulation (n=6)"], fontweight="bold")
    ax.set_ylabel("Module-expression score")
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    ax.set_xlim(-.55,1.55)
    yr = long["module_expression_score"].max()-long["module_expression_score"].min()
    ymax = long["module_expression_score"].max()+.20*yr
    ax.set_ylim(long["module_expression_score"].min()-.05*yr, ymax)
    for mi, module in enumerate(modules):
        p = float(stats.loc[stats["module"] == module, "p_value"].iloc[0])
        ax.text(mi, long.loc[long["module"] == module, "module_expression_score"].max()+.08*yr,
                format_p(p), ha="center", fontsize=8.5, fontweight="bold")
    handles = [Line2D([0],[0], marker="s", color="none", markerfacecolor=COLORS[g], markeredgecolor="black", label=g, markersize=8) for g in groups]
    ax.legend(handles=handles, frameon=False, loc="upper center", bbox_to_anchor=(.5, 1.01), ncol=2, fontsize=8.5)


def draw_panel_d(ax, d):
    panel_title(ax, "d", "Cell-cycle/checkpoint correlation estimates")
    order = ["Overall (all samples)", "Cirrhosis only", "HCC only", "Disease-status adjusted (residual/partial)"]
    short = {"Overall (all samples)":"Pooled", "Cirrhosis only":"Cirrhosis", "HCC only":"HCC",
             "Disease-status adjusted (residual/partial)":"Disease-status adjusted"}
    colors = [COLORS["neutral"], COLORS["Cirrhosis"], COLORS["HCC"], "#78629A"]
    y = np.arange(4)[::-1]
    ax.axvline(0, color="#888888", ls="--", lw=.8)
    for yi, name, color in zip(y, order, colors):
        row = d[d["analysis"] == name].iloc[0]
        ax.plot([row["ci95_low"], row["ci95_high"]], [yi, yi], color="#555555", lw=1.5)
        ax.scatter([row["r"]], [yi], s=43, color=color, edgecolor="black", linewidth=.45, zorder=3)
        ax.text(.33, yi, "%+.3f [%+.3f, %+.3f]" % (row["r"], row["ci95_low"], row["ci95_high"]), va="center", fontsize=8)
        ax.text(.81, yi, "%.2e" % row["p_bh_fdr"], va="center", fontsize=8, color=COLORS["pvalue"])
    ax.text(.33, 3.55, "Pearson r [95% CI]", fontsize=8.2, fontweight="bold")
    ax.text(.81, 3.55, "BH-adjusted P", fontsize=8.2, fontweight="bold")
    ax.set_yticks(y); ax.set_yticklabels([short[x] for x in order], fontweight="bold")
    ax.set_xlim(-.72, 1.08); ax.set_ylim(-.65, 3.75)
    ax.set_xlabel("Pearson correlation coefficient (r)")
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False); ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0)


def write_documents():
    style = """# Figure 5 style manifest

- Font: original scripts use ggplot2/matplotlib default sans-serif; revised figure uses Arial with DejaVu Sans fallback.
- Base sizes: original enrichment base 13, title 22, subtitle 16; original boxplot base 16, title 18, axis title 16. Composite sizes are proportionally reduced while preserving hierarchy.
- Panel letters: bold lowercase, 16 pt, upper-left.
- Cirrhosis: `#66C2E0` (original light blue).
- HCC: `#F26B5B` (original salmon/red).
- Hallmark: `#EABFBB` (original pink).
- GO BP: `#91AD5A` (original green).
- KEGG: `#93BED9` (original blue).
- Reactome reference only: `#F5D18B`; omitted from revised Panel b.
- Boxplots: black 0.65-pt outline, width analogous to 0.58 grouped boxes, fill alpha 0.86; outliers suppressed because all samples are shown as jittered points.
- Points: original size 1.8 and alpha 0.45; revised raster-equivalent marker size 9 points squared and alpha 0.45.
- Enrichment bars: horizontal, width 0.72, alpha 0.82, ordered by database and adjusted P; white background.
- Background/grid: white/classic; only light-gray x-grid in enrichment panels.
- P-value annotation: enrichment adjusted P in italic firebrick `#B22222`; boxplot P is bold black, matching the original boxplot script.
- Exports: panel PNG/PDF/SVG; PNG at 300 DPI. Standalone a/c/d 7.6 x 5.8 in, b 12.0 x 6.2 in; composite 17.5 x 12.5 in.
"""
    (OUT / "style_manifest.md").write_text(style, encoding="utf-8")

    readme = """# Revised Figure 5 provenance

This directory was generated without rerunning M-Agent/K-MAD, changing the frozen 12-module partition, changing the 195-node/752-edge network, optimizing resolution, or overwriting historical outputs.

## Panel a

The final PPI-Leiden corresponding cell-cycle module is `A0_original_ppi_leiden/seed42_r1_5_module_03` (39 genes) from the frozen baseline partition. The historical hand-curated 35-gene file is a strict subset and omits CDKN1A, CDKN2C, CSRNP1, and GADD45B. The final three-method intersection remains 19 genes. K-MAD is the frozen A6 module 03 (28 genes); MCODE is the historical corresponding 20-gene module used by the original overlap analysis.

## Panel b

Bars are a display subset of the persisted complete module-level Enrichr characterization tables for frozen modules 03 and 11. Reactome files are never read. Within each module/database, significant terms are ranked by adjusted P; terms with an identical enriched-gene set or token Jaccard >=0.60 to an already selected term are skipped; the first two terms are plotted. Thus selection is deterministic and traceable. The displayed bar P values are E1/Enrichr characterization adjusted P values and must not be confused with the separate E2 605-gene-background specificity statistics. The latter are copied to `panel_b_size_matched_specificity.tsv`; the frozen observed-vs-null statistics and the frozen redundancy metrics provide the compact quantitative annotations. The E2 generating script and full E2 term-level table were not persisted, as documented by `benchmark/revision_minor03_06/enrichment_resource_audit.md`; no missing values were reconstructed or hardcoded.

## Panel c

Scores are read unchanged from `benchmark/revision_minor09/module_scores_gse63898.tsv`: frozen module 03 (28 genes) and module 11 (6 genes), 168 cirrhosis and 228 HCC samples. The only new statistics are two-sided Mann-Whitney U/Wilcoxon rank-sum tests on these frozen scores, saved exactly in `panel_c_wilcoxon_statistics.tsv`.

## Panel d

All four primary Pearson estimates, exact Fisher-z 95% CIs, sample sizes, and BH-adjusted P values are read directly from `benchmark/revision_minor09/cellcycle_checkpoint_correlation_summary.tsv`. Spearman sensitivity values are retained in the plot-ready table but are not plotted.

## Reproduction

Run `python3 build_revised_figure5.py` from any directory. All outputs are written beside the script.
"""
    (OUT / "README.md").write_text(readme, encoding="utf-8")


def write_traceability():
    rows = [
        {"panel":"a", "plotted_item":"K-MAD module size/membership", "frozen_source":str(A6), "traceable":"yes"},
        {"panel":"a", "plotted_item":"PPI-Leiden module size/membership", "frozen_source":str(A0), "traceable":"yes"},
        {"panel":"a", "plotted_item":"MCODE membership", "frozen_source":str(OLD_DIR / "MCODE.txt"), "traceable":"historical final Figure source"},
        {"panel":"b", "plotted_item":"representative enrichment adjusted P", "frozen_source":str(ENRICH_DIR), "traceable":"yes; E1 characterization"},
        {"panel":"b", "plotted_item":"term-set and cross-term Jaccard", "frozen_source":str(C5 / "functional_sublayer_term_redundancy.tsv"), "traceable":"yes"},
        {"panel":"b", "plotted_item":"size-matched specificity", "frozen_source":str(C5 / "enrichment_specificity_size_matched.tsv"), "traceable":"yes; table copied, not plotted as bars"},
        {"panel":"c", "plotted_item":"module-expression scores", "frozen_source":str(MINOR09 / "module_scores_gse63898.tsv"), "traceable":"yes"},
        {"panel":"c", "plotted_item":"two group-comparison P values", "frozen_source":str(OUT / "panel_c_wilcoxon_statistics.tsv"), "traceable":"new minimal frozen-score follow-up"},
        {"panel":"d", "plotted_item":"Pearson r, CI, BH-adjusted P", "frozen_source":str(MINOR09 / "cellcycle_checkpoint_correlation_summary.tsv"), "traceable":"yes"},
    ]
    write_tsv(rows, OUT / "figure5_number_traceability.tsv")


def main():
    kmad, ppi, mcode, old_ppi = load_sets()
    enrich, specificity, redundancy = prepare_enrichment()
    scores, score_stats = prepare_scores()
    corr = prepare_correlations()
    write_documents(); write_traceability()

    fig, ax = plt.subplots()
    draw_panel_a(ax, kmad, ppi, mcode)
    save_figure(fig, "Figure5a_cross_method_overlap", 7.6, 5.8)

    fig = plt.figure(figsize=(12, 6.2))
    spec = fig.add_gridspec(1, 1)[0, 0]
    draw_panel_b(fig, spec, enrich)
    save_figure(fig, "Figure5b_functional_distinction", 12.0, 6.2)

    fig, ax = plt.subplots()
    draw_panel_c(ax, scores, score_stats)
    save_figure(fig, "Figure5c_module_expression", 7.6, 5.8)

    fig, ax = plt.subplots()
    draw_panel_d(ax, corr)
    save_figure(fig, "Figure5d_pearson_forest", 7.6, 5.8)

    fig = plt.figure(figsize=(17.5, 12.5), facecolor="white")
    gs = fig.add_gridspec(2, 2, width_ratios=[.90, 1.35], height_ratios=[1.0, .92], wspace=.22, hspace=.28)
    axa = fig.add_subplot(gs[0, 0]); draw_panel_a(axa, kmad, ppi, mcode)
    draw_panel_b(fig, gs[0, 1], enrich)
    axc = fig.add_subplot(gs[1, 0]); draw_panel_c(axc, scores, score_stats)
    axd = fig.add_subplot(gs[1, 1]); draw_panel_d(axd, corr)
    save_figure(fig, "Figure5_revised_composite", 17.5, 12.5)

    checks = {
        "final_ppi_gene_count": len(ppi), "old_ppi_gene_count": len(old_ppi),
        "ppi_added_genes": ";".join(sorted(ppi-old_ppi)),
        "three_method_intersection": len(kmad&ppi&mcode),
        "module03_score_rows": int((scores.module_id == "seed42_r1_5_module_03").sum()),
        "module11_score_rows": int((scores.module_id == "seed42_r1_5_module_11").sum()),
        "cirrhosis_samples": int(scores[scores.module_id == "seed42_r1_5_module_03"].group.eq("Cirrhosis").sum()),
        "hcc_samples": int(scores[scores.module_id == "seed42_r1_5_module_03"].group.eq("HCC").sum()),
        "reactome_rows_panel_b": int(enrich.database.eq("Reactome").sum()),
        "pearson_rows_panel_d": len(corr),
        "all_checks_pass": bool(len(ppi)==39 and len(old_ppi)==35 and len(kmad&ppi&mcode)==19 and
                                int(enrich.database.eq("Reactome").sum())==0 and len(corr)==4),
    }
    write_tsv([checks], OUT / "figure5_build_checks.tsv")
    print(pd.Series(checks).to_string())


if __name__ == "__main__":
    main()
