#!/usr/bin/env python3
"""PHASE 2: Figure 7 — external expression-pattern replication of frozen K-MAD modules
in GSE25097.

Runs only after Phase 1 passes. Nothing is recomputed: sample-level scores are reused from
the audited historical matrix (which reproduces the current score definition to 5e-15) and
all statistics come from the frozen revision_c4 tables (Hedges' g + bootstrap 95% CI,
Wilcoxon P, BH across all 12 modules, seed 42).
"""

import os
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.transforms as mtransforms
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

ROOT = Path(os.environ.get("KMAD_PROJECT_ROOT", "."))
G25 = ROOT / "runs/GSE25097"
C4 = ROOT / "bib-kmad/benchmark/revision_c4"
OUT = Path(__file__).resolve().parent
LABELS = ROOT / "bib-kmad/revision_figures/figure5_cellcycle/module_id_to_final_label.tsv"
HIST_SCORES = G25 / "result/module_score_validation_final/GSE25097_module_scores.csv"

GROUPS = [("healthy", "Healthy", 6, "#9A93A6"),
          ("cirrhosis", "Cirrhosis", 40, "#6D9EC6"),
          ("non_tumor", "Adjacent\nnon-tumor", 243, "#67A9A0"),
          ("tumor", "HCC", 268, "#E08163")]

HIST_COL = {"seed42_r1_5_module_03": "Cell_cycle_execution",
            "seed42_r1_5_module_11": "checkpoint_brake",
            "seed42_r1_5_module_01": "CYP_detoxification",
            "seed42_r1_5_module_05": "ECM_fibrosis_invasion",
            "seed42_r1_5_module_04": "stress_responsive_transcription"}
# prespecified representative modules, in panel order a-e
FIVE = ["seed42_r1_5_module_03", "seed42_r1_5_module_11", "seed42_r1_5_module_01",
        "seed42_r1_5_module_05", "seed42_r1_5_module_04"]

# Panel f row order: biological grouping (identical scheme to Figure 6's categories),
# never sorted by P value or effect size.
BIO_ORDER = [
    ("Proliferation / checkpoint", ["seed42_r1_5_module_03", "seed42_r1_5_module_11"]),
    ("Immune / stress", ["seed42_r1_5_module_02", "seed42_r1_5_module_04"]),
    ("Stromal / epithelial", ["seed42_r1_5_module_05", "seed42_r1_5_module_08"]),
    ("Signaling / other", ["seed42_r1_5_module_06"]),
    ("Hepatic metabolism", ["seed42_r1_5_module_01", "seed42_r1_5_module_07",
                            "seed42_r1_5_module_09", "seed42_r1_5_module_10",
                            "seed42_r1_5_module_12"]),
]
SHORT = {"Amino acid/one-carbon/tryptophan metabolism module": "Amino acid/one-carbon metab.",
         "Glycerolipid/monoacylglycerol metabolism module": "Glycerolipid/monoacylglycerol metab."}

INK = "#1A1A1A"
MUTED = "#6E6E6E"
ACCENT = "#B22222"
JITTER_SEED = 42

plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "DejaVu Sans"],
    "font.size": 9, "axes.labelsize": 9, "axes.labelweight": "bold",
    "xtick.labelsize": 8, "ytick.labelsize": 8,
    "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
    "mathtext.default": "regular",
})


def p_sci(p):
    if p <= 0:
        return r"< 1 $\times$ 10$^{-300}$"
    e = int(np.floor(np.log10(p)))
    m = p / 10.0 ** e
    if -2 <= e <= 2:
        return "%.3g" % p
    return r"%.1f $\times$ 10$^{%d}$" % (m, e)


def load():
    lab = pd.read_csv(LABELS, sep="\t", float_precision="round_trip")
    labmap = dict(zip(lab.module_id, lab.authoritative_label))
    scores = pd.read_csv(HIST_SCORES, float_precision="round_trip")
    rep = pd.read_csv(C4 / "gse25097_module_replication_full.tsv", sep="\t",
                      float_precision="round_trip")
    rep["module_id"] = rep["module"].map(
        lambda s: "seed42_r1_5_module_%02d" % int(s.rsplit("_", 1)[1]))
    rep["module_label_final"] = rep["module_id"].map(labmap)
    assert len(rep) == 12 and rep.module_label_final.notna().all()
    return labmap, scores, rep


def panel_box(ax, scores, mid, labmap, rep, letter, ylim):
    col = HIST_COL[mid]
    rng = np.random.RandomState(JITTER_SEED)
    data, pos, cols = [], [], []
    for i, (key, _disp, n, c) in enumerate(GROUPS):
        v = scores.loc[scores.group == key, col].values.astype(float)
        assert len(v) == n, (mid, key, len(v), n)
        data.append(v)
        pos.append(i)
        cols.append(c)
        ax.scatter(np.full(len(v), i) + rng.uniform(-.20, .20, len(v)), v,
                   s=4.5, alpha=.40, c=c, edgecolors="none", zorder=1)
    bp = ax.boxplot(data, positions=pos, widths=.56, patch_artist=True, showfliers=False,
                    whis=1.5,
                    medianprops={"color": "black", "linewidth": 1.0},
                    boxprops={"color": "black", "linewidth": .6},
                    whiskerprops={"color": "black", "linewidth": .6},
                    capprops={"color": "black", "linewidth": .6})
    for patch, c in zip(bp["boxes"], cols):
        patch.set_facecolor(c)
        patch.set_alpha(.55)
        patch.set_zorder(2)

    ax.set_xticks(range(4))
    ax.set_xticklabels([g[1] for g in GROUPS], fontsize=7.4)
    ax.set_xlim(-.65, 3.65)
    ax.set_ylim(*ylim)
    ax.set_ylabel("Module-expression score", fontsize=8.4)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color("#B0B0B0")
    ax.tick_params(color="#B0B0B0", labelcolor=INK)
    ax.grid(axis="y", color="#EDEDED", lw=.5, zorder=0)
    ax.set_axisbelow(True)

    title = labmap[mid].replace(" module", "")
    ax.text(-.02, 1.16, letter, transform=ax.transAxes, fontsize=13, fontweight="bold",
            va="top", ha="right")
    ax.set_title(title, loc="left", fontsize=9.2, fontweight="bold", pad=13, color=INK)
    q = float(rep.loc[rep.module_id == mid, "wilcoxon_fdr_BH_all_modules"].iloc[0])
    ax.text(0, 1.015, r"HCC vs cirrhosis   BH-adjusted $\mathit{P}$ = " + p_sci(q),
            transform=ax.transAxes, fontsize=7.2, color=MUTED, va="bottom")


def panel_f(ax, rep, labmap):
    rows = []
    for cat, mids in BIO_ORDER:
        for m in mids:
            rows.append((cat, m))
    assert len(rows) == 12
    r = rep.set_index("module_id")
    y = np.arange(len(rows))[::-1]

    ax.axvline(0, color="#9A9A9A", ls="--", lw=.8, zorder=1)
    for yi, (cat, m) in zip(y, rows):
        d = r.loc[m]
        ax.plot([d.hedges_g_boot_ci_low, d.hedges_g_boot_ci_high], [yi, yi],
                color="#5F5F5F", lw=1.3, solid_capstyle="butt", zorder=2)
        for cap in (d.hedges_g_boot_ci_low, d.hedges_g_boot_ci_high):
            ax.plot([cap, cap], [yi - .16, yi + .16], color="#5F5F5F", lw=1.0, zorder=2)
        ax.scatter([d.hedges_g_HCC_vs_cirrhosis], [yi], s=34, color=ACCENT,
                   edgecolor="white", linewidth=.6, zorder=3)

    lo = min(r.hedges_g_boot_ci_low) - .35
    hi = max(r.hedges_g_boot_ci_high) + .35
    ax.set_xlim(lo, hi)
    ax.set_ylim(-.8, len(rows) - .2)
    ax.set_yticks(y)
    ax.set_yticklabels([SHORT.get(labmap[m], labmap[m].replace(" module", ""))
                        for _, m in rows], fontsize=7.6)
    ax.set_xlabel("Hedges' $\\it{g}$ (HCC minus cirrhosis)", fontsize=8.6)
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.spines["bottom"].set_color("#B0B0B0")
    ax.tick_params(axis="y", length=0)
    ax.tick_params(axis="x", color="#B0B0B0", labelcolor=INK)
    ax.text(.012, 1.012, "$\\leftarrow$ higher in cirrhosis", transform=ax.transAxes,
            fontsize=6.9, color=MUTED, ha="left", va="bottom")
    ax.text(.988, 1.012, "higher in HCC $\\rightarrow$", transform=ax.transAxes,
            fontsize=6.9, color=MUTED, ha="right", va="bottom")

    tr = mtransforms.blended_transform_factory(ax.transAxes, ax.transData)
    XD, XP, XS = 1.030, 1.150, 1.268
    ax.text(XD, len(rows) - .45, "Detected\ngenes", transform=tr, fontsize=7.4,
            fontweight="bold", ha="center", va="center", color=INK, linespacing=1.15)
    ax.text(XP, len(rows) - .45, "BH-adjusted $\\mathit{P}$", transform=tr, fontsize=7.4,
            fontweight="bold", ha="center", va="center", color=INK)
    ax.text(XS, len(rows) - .45, "Direction", transform=tr, fontsize=7.4,
            fontweight="bold", ha="center", va="center", color=INK)
    for yi, (cat, m) in zip(y, rows):
        d = r.loc[m]
        ax.text(XD, yi, "%d/%d" % (d.n_genes_detected_GSE25097, d.n_genes_original),
                transform=tr, fontsize=7.2, ha="center", va="center", color=INK)
        ax.text(XP, yi, p_sci(float(d.wilcoxon_fdr_BH_all_modules)), transform=tr,
                fontsize=7.2, ha="center", va="center", color=MUTED)
        same = bool(d.direction_concordant)
        ax.scatter([XS], [yi], transform=tr, s=26, zorder=4, clip_on=False,
                   facecolor=INK if same else "white",
                   edgecolor=INK, linewidth=.8)
    ax.text(-.02, 1.10, "f", transform=ax.transAxes, fontsize=13, fontweight="bold",
            va="top", ha="right")
    ax.set_title("All frozen modules: HCC versus cirrhosis", loc="left",
                 fontsize=9.6, fontweight="bold", pad=26, color=INK)
    return rows


def main():
    labmap, scores, rep = load()

    vals = np.concatenate([scores[HIST_COL[m]].values.astype(float) for m in FIVE])
    per = {m: (scores[HIST_COL[m]].min(), scores[HIST_COL[m]].max()) for m in FIVE}
    gmin, gmax = vals.min(), vals.max()
    spans = {m: (b - a) for m, (a, b) in per.items()}
    common_ok = min(spans.values()) / (gmax - gmin) >= 0.45
    pad = .07 * (gmax - gmin)
    ylim = (gmin - pad, gmax + pad)
    print("score range: global [%.3f, %.3f]; narrowest panel span %.3f of global %.3f -> %s"
          % (gmin, gmax, min(spans.values()), gmax - gmin,
             "COMMON y range" if common_ok else "panel-specific y ranges"))
    assert common_ok, "panel-specific ranges would be required; document before enabling"

    fig = plt.figure(figsize=(13.2, 11.4), facecolor="white")
    gs = fig.add_gridspec(3, 6, height_ratios=[1.0, 1.0, 1.85],
                          hspace=.44, wspace=.85,
                          left=.055, right=.985, top=.955, bottom=.055)
    axes = [fig.add_subplot(gs[0, 0:2]), fig.add_subplot(gs[0, 2:4]),
            fig.add_subplot(gs[0, 4:6]),
            fig.add_subplot(gs[1, 1:3]), fig.add_subplot(gs[1, 3:5])]
    for ax, mid, letter in zip(axes, FIVE, "abcde"):
        panel_box(ax, scores, mid, labmap, rep, letter, ylim)
    axf = fig.add_subplot(gs[2, 0:5])
    rows = panel_f(axf, rep, labmap)

    handles = [Line2D([0], [0], marker="o", color="none", markerfacecolor=INK,
                      markeredgecolor=INK, markersize=5.5,
                      label="same direction as GSE63898"),
               Line2D([0], [0], marker="o", color="none", markerfacecolor="white",
                      markeredgecolor=INK, markersize=5.5, label="opposite direction"),
               Line2D([0], [0], marker="_", color=INK, markersize=7, label="not assessable")]
    axf.legend(handles=handles, frameon=False, fontsize=6.9, loc="upper left",
               bbox_to_anchor=(1.02, -.02), handletextpad=.5, labelspacing=.45,
               title="Direction concordance", title_fontsize=7.2)

    for ext, kw in (("pdf", {}), ("svg", {})):
        fig.savefig(OUT / ("Figure7_external_expression_replication." + ext),
                    bbox_inches="tight", facecolor="white", **kw)
    fig.savefig(OUT / "Figure7_external_expression_replication_600dpi.png",
                dpi=600, bbox_inches="tight", facecolor="white")
    plt.close(fig)

    # ------------------------------------------------------------ source tables
    scores.to_csv(OUT / "figure7_module_scores_GSE25097.tsv", sep="\t", index=False,
                  float_format="%.17g")
    keep = ["module_id", "module_label_final", "module", "n_genes_original",
            "n_genes_detected_GSE25097", "coverage_fraction",
            "GSE25097_n_cirrhosis", "GSE25097_n_HCC",
            "hedges_g_HCC_vs_cirrhosis", "hedges_g_boot_ci_low", "hedges_g_boot_ci_high",
            "wilcoxon_p_HCC_vs_cirrhosis", "wilcoxon_fdr_BH_all_modules",
            "GSE63898_delta_HCC_minus_cirrhosis", "GSE63898_direction",
            "GSE25097_delta_HCC_minus_cirrhosis", "GSE25097_direction",
            "direction_concordant", "score_definition"]
    st = rep[keep].copy()
    st["effect_definition"] = ("Hedges' g, HCC minus cirrhosis, on module-expression scores; "
                              "nonparametric bootstrap 95% CI, seed 42 (frozen revision_c4)")
    st["BH_family"] = "all 12 frozen K-MAD modules"
    order = {m: i for i, (_c, m) in enumerate(rows)}
    st["panel_f_row"] = st.module_id.map(order) + 1
    st["biological_group"] = st.module_id.map({m: c for c, ms in BIO_ORDER for m in ms})
    st = st.sort_values("panel_f_row")
    st.to_csv(OUT / "figure7_all12_external_stats.tsv", sep="\t", index=False,
              float_format="%.17g")
    st.to_csv(OUT / "figure7_external_replication_source_data.tsv", sep="\t", index=False,
              float_format="%.17g")

    print("panel f row order (biological grouping):")
    for i, (c, m) in enumerate(rows, 1):
        d = rep.set_index("module_id").loc[m]
        print("  %2d. [%-26s] %-46s g=%+.3f [%+.3f, %+.3f]  BH P=%.3g  %d/%d  %s"
              % (i, c, labmap[m], d.hedges_g_HCC_vs_cirrhosis, d.hedges_g_boot_ci_low,
                 d.hedges_g_boot_ci_high, d.wilcoxon_fdr_BH_all_modules,
                 d.n_genes_detected_GSE25097, d.n_genes_original,
                 "same" if d.direction_concordant else "opposite"))


if __name__ == "__main__":
    main()
