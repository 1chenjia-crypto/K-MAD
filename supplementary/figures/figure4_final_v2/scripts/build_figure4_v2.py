#!/usr/bin/env python3
"""Figure 4 — publication redesign (v2).

VISUAL REDESIGN ONLY. Every number is read from the frozen Figure 4 v1 source tables and
the frozen module manifest. No enrichment is re-run, no membership, size, score, P value,
BH scope, module selection or label is changed. v1 outputs are not overwritten.
"""

import os
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Rectangle

ROOT = Path(os.environ.get("KMAD_PROJECT_ROOT", "."))
V1 = ROOT / "bib-kmad/revision_figures/figure4_final"
REV = ROOT / "bib-kmad/revision_figures/figure4_enrichment_revision"
M09 = ROOT / "bib-kmad/benchmark/revision_minor09"
OUT = Path(__file__).resolve().parent.parent
FIG = OUT / "figures"
rt = dict(sep="\t", float_precision="round_trip")

# ---- type + colour system ---------------------------------------------------
INK, SOFT, MUTED, HAIR = "#1B1B1B", "#3E3E3E", "#7A7A7A", "#DCDCDC"
CIRR, HCC = "#66C2E0", "#F26B5B"                    # manuscript group identities, unchanged
CAT4 = {"Proliferative / checkpoint": "#C4756C",
        "Hepatic metabolic": "#5B8FB4",
        "Immune / stress": "#7FA368",
        "Stromal / signalling / other": "#9585B5"}
CAT = {"seed42_r1_5_module_03": "Proliferative / checkpoint",
       "seed42_r1_5_module_11": "Proliferative / checkpoint",
       "seed42_r1_5_module_01": "Hepatic metabolic", "seed42_r1_5_module_07": "Hepatic metabolic",
       "seed42_r1_5_module_09": "Hepatic metabolic", "seed42_r1_5_module_10": "Hepatic metabolic",
       "seed42_r1_5_module_12": "Hepatic metabolic",
       "seed42_r1_5_module_02": "Immune / stress", "seed42_r1_5_module_04": "Immune / stress",
       "seed42_r1_5_module_05": "Stromal / signalling / other",
       "seed42_r1_5_module_06": "Stromal / signalling / other",
       "seed42_r1_5_module_08": "Stromal / signalling / other"}
DB = {"GO_BP": ("G", "#7FA368"), "KEGG": ("K", "#5B8FB4"), "Hallmark": ("H", "#C4756C")}
ACCENT, FINAL = "#5B8FB4", "#3F5E7A"

C_MODS = ["seed42_r1_5_module_03", "seed42_r1_5_module_01", "seed42_r1_5_module_07",
          "seed42_r1_5_module_10", "seed42_r1_5_module_09", "seed42_r1_5_module_02",
          "seed42_r1_5_module_04", "seed42_r1_5_module_05"]
D_TOP = ["seed42_r1_5_module_01", "seed42_r1_5_module_07", "seed42_r1_5_module_10",
         "seed42_r1_5_module_09"]
D_BOT = ["seed42_r1_5_module_02", "seed42_r1_5_module_04", "seed42_r1_5_module_05"]
SHORT = {"CYP/xenobiotic detoxification module": "CYP/xenobiotic detoxification",
         "Chemokine recruitment module": "Chemokine recruitment",
         "Cell-cycle execution module": "Cell-cycle execution",
         "Stress-responsive transcription module": "Stress-responsive transcription",
         "ECM/fibrosis/invasion module": "ECM/fibrosis/invasion",
         "GH-IGF/JAK-STAT signaling module": "GH-IGF/JAK-STAT signaling",
         "Amino acid/one-carbon/tryptophan metabolism module": "Amino acid/one-carbon/tryptophan",
         "Epithelial/ductular marker module": "Epithelial/ductular marker",
         "Lipoprotein/cholesterol remodeling module": "Lipoprotein/cholesterol remodeling",
         "Bile acid/sterol transport module": "Bile acid/sterol transport",
         "Checkpoint regulation module": "Checkpoint regulation",
         "Glycerolipid/monoacylglycerol metabolism module": "Glycerolipid/monoacylglycerol"}

plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "DejaVu Sans"],
    "font.size": 9, "axes.labelsize": 8.8, "axes.labelweight": "normal",
    "xtick.labelsize": 8.2, "ytick.labelsize": 8.2, "pdf.fonttype": 42,
    "ps.fonttype": 42, "svg.fonttype": "none", "mathtext.default": "regular"})

TITLE, SUB, MOD, ANN, STAT = 10.0, 7.6, 8.4, 8.0, 7.4


def p_sci(p):
    e = int(np.floor(np.log10(p)))
    return r"%.1f $\times$ 10$^{%d}$" % (p / 10.0 ** e, e)


def title(ax, text, sub=None, y=1.085):
    ax.text(0, y, text, transform=ax.transAxes, fontsize=TITLE, fontweight="bold",
            color=INK, va="bottom", ha="left")
    if sub:
        ax.text(0, y - .048, sub, transform=ax.transAxes, fontsize=SUB, color=MUTED,
                va="bottom", ha="left")


def load():
    lab = pd.read_csv(ROOT / "bib-kmad/revision_figures/figure5_cellcycle"
                             "/module_id_to_final_label.tsv", **rt)
    L = dict(zip(lab.module_id, lab.authoritative_label))
    sizes = pd.read_csv(V1 / "tables/figure4b_module_sizes.tsv", **rt)
    themes = pd.read_csv(V1 / "tables/figure4c_displayed_themes.tsv", **rt)
    expr = pd.read_csv(REV / "tables/figure4_module_expression_all12.tsv", **rt)
    sc = pd.read_csv(M09 / "module_scores_gse63898.tsv", **rt)
    return L, sizes, themes, expr, sc


# ------------------------------------------------------------------- panel a
STEPS = [("605", "candidate genes", None, 0),
         ("543 / 19,557", "STRING-mapped genes / associations", "STRING mapping", 0),
         ("352 / 1,070", "high-confidence candidate PPI", "combined score $\\geq$ 700", 0),
         ("213 / 864", "node-priority core", "node-priority filtering", 0),
         ("195 / 752", "topology-supported network", "alignment", 1),
         ("12 modules", "191 assigned  ·  4 unassigned", "DEWR + weighted Leiden", 2)]


def panel_a(ax):
    ax.set_xlim(0, 10); ax.set_ylim(0, 10); ax.axis("off")
    title(ax, "Network reduction", "candidate genes to frozen modules", y=1.02)
    top, bot = 8.60, 0.55
    step = (top - bot) / (len(STEPS) - 1)
    for i, (num, desc, edge, level) in enumerate(STEPS):
        y = top - i * step
        face = "white" if level == 0 else ("#EEF3F8" if level == 1 else "#DDE7F0")
        ec = HAIR if level == 0 else (ACCENT if level == 1 else FINAL)
        ax.add_patch(FancyBboxPatch((2.35, y - .40), 5.9, .80,
                     boxstyle="round,pad=0.10,rounding_size=0.18", facecolor=face,
                     edgecolor=ec, lw=1.5 if level == 2 else (1.1 if level == 1 else .8), zorder=3))
        ax.text(3.05, y + .11, num, fontsize=11.4 if level == 2 else 11.0,
                fontweight="bold", color=FINAL if level else INK, va="center", ha="left", zorder=4)
        ax.text(3.05, y - .21, desc, fontsize=7.1, color=MUTED, va="center", ha="left", zorder=4)
        if edge:
            ax.add_patch(FancyArrowPatch((5.3, y + step - .42), (5.3, y + .43),
                         arrowstyle="-|>", mutation_scale=8, color="#B4B4B4", lw=.9, zorder=1))
            ax.text(5.52, y + step / 2 - .02, edge, fontsize=6.7, color=MUTED,
                    va="center", ha="left", zorder=4)
    # K-Agent side input into the alignment step
    y_al = top - 4 * step
    ax.add_patch(FancyBboxPatch((.06, y_al + step / 2 - .42), 2.10, .82,
                 boxstyle="round,pad=0.08,rounding_size=0.16", facecolor="#FAFAFA",
                 edgecolor=HAIR, lw=.8, zorder=3))
    ax.text(1.11, y_al + step / 2 + .19, "368", fontsize=8.6, fontweight="bold",
            color=SOFT, ha="center", va="center", zorder=4)
    ax.text(1.11, y_al + step / 2 - .20, "K-Agent\nsemantic-valid", fontsize=5.9,
            color=MUTED, ha="center", va="center", linespacing=1.25, zorder=4)
    ax.add_patch(FancyArrowPatch((2.20, y_al + step / 2), (5.24, y_al + step / 2),
                 arrowstyle="-|>", mutation_scale=7, color="#C4C4C4", lw=.8,
                 linestyle=(0, (3, 2)), zorder=1))


# ------------------------------------------------------------------- panel b
def panel_b(ax, L, sizes):
    d = sizes.sort_values("size", ascending=False)
    y = np.arange(len(d))[::-1]
    for yi, (_, r) in zip(y, d.iterrows()):
        ax.barh(yi, r["size"], height=.74, color=CAT4[CAT[r.module_id]],
                edgecolor="none", zorder=2)
        ax.text(r["size"] + .45, yi, "%d" % r["size"], va="center", fontsize=STAT,
                color=SOFT, fontweight="bold")
    ax.set_yticks(y)
    ax.set_yticklabels([SHORT[L[m]] for m in d.module_id], fontsize=MOD, color=INK)
    ax.set_xlim(0, 33.5); ax.set_ylim(-.72, len(d) - .28)
    ax.set_xticks([0, 10, 20, 30])
    ax.set_xlabel("Genes in module", fontsize=8.4, color=SOFT)
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.spines["bottom"].set_color(HAIR)
    ax.tick_params(axis="y", length=0)
    ax.tick_params(axis="x", color=HAIR, labelcolor=MUTED, labelsize=7.8)
    ax.grid(axis="x", color="#F4F4F4", lw=.6); ax.set_axisbelow(True)
    title(ax, "Frozen 12-module partition",
          "12 retained modules  ·  191 assigned genes  ·  4 unassigned", y=1.115)
    lg = ax.legend(handles=[Line2D([0], [0], marker="s", color="none", markerfacecolor=c,
                                   markeredgecolor="none", markersize=6.4, label=k)
                            for k, c in CAT4.items()],
                   frameon=False, fontsize=6.8, loc="lower right",
                   bbox_to_anchor=(1.0, 1.004), ncol=4, handletextpad=.35,
                   columnspacing=1.15, borderpad=0, borderaxespad=0)
    for t in lg.get_texts():
        t.set_color(MUTED)


# ------------------------------------------------------------------- panel c
def panel_c(ax, L, themes):
    rows = []
    for mid in C_MODS:
        g = themes[themes.module_id == mid].sort_values("slot").head(3)
        rows.append((mid, list(g.itertuples(index=False))))
    ax.set_xlim(0, 1); ax.set_ylim(len(rows), -0.12); ax.axis("off")
    title(ax, "Representative functional annotation",
          "corrected over-representation analysis; GO Biological Process, KEGG and MSigDB "
          "Hallmark only (Reactome excluded)", y=1.055)
    XM, XS, XW = .012, .265, .245
    for i, (mid, terms) in enumerate(rows):
        if i % 2 == 0:
            ax.add_patch(Rectangle((0, i), 1, 1, facecolor="#FAFAFA", edgecolor="none", zorder=0))
        ax.plot([0, 1], [i, i], color=HAIR, lw=.5, zorder=1)
        ax.add_patch(Rectangle((0, i + .16), .0055, .68,
                     facecolor=CAT4[CAT[mid]], edgecolor="none", zorder=2))
        ax.text(XM + .014, i + .5, SHORT[L[mid]], fontsize=MOD, color=INK,
                fontweight="semibold", va="center", ha="left", zorder=3)
        for j, t in enumerate(terms):
            tag, col = DB[t.source_database]
            x = XS + j * XW
            ax.add_patch(FancyBboxPatch((x, i + .38), .0165, .24,
                         boxstyle="round,pad=0.002,rounding_size=0.004",
                         facecolor=col, edgecolor="none", alpha=.85, zorder=3))
            ax.text(x + .0083, i + .5, tag, fontsize=5.8, color="white", fontweight="bold",
                    va="center", ha="center", zorder=4)
            ax.text(x + .024, i + .5, "\n".join(__import__("textwrap").wrap(t.display_theme, 30)),
                    fontsize=ANN, color=SOFT, va="center", ha="left", linespacing=1.2, zorder=3)
    ax.plot([0, 1], [len(rows), len(rows)], color=HAIR, lw=.5, zorder=1)
    ax.text(1.0, 1.055, "G  GO BP      K  KEGG      H  Hallmark", transform=ax.transAxes,
            fontsize=6.9, color=MUTED, va="bottom", ha="right")
    return rows


# ------------------------------------------------------------------- panel d
def panel_d(axes, L, sc, expr, ylim):
    e = expr.set_index("module_id")
    rng = np.random.RandomState(42)
    g = sc.group.values
    for ax, mid in zip(axes, D_TOP + D_BOT):
        v = sc[mid].values.astype(float)
        a, b = v[g == "cirrhosis"], v[g == "HCC"]
        for k, (vals, c) in enumerate(((a, CIRR), (b, HCC))):
            ax.scatter(np.full(len(vals), k) + rng.uniform(-.17, .17, len(vals)), vals,
                       s=3.6, alpha=.35, c=c, edgecolors="none", zorder=1)
        bp = ax.boxplot([a, b], positions=[0, 1], widths=.52, patch_artist=True,
                        showfliers=False, whis=1.5,
                        medianprops={"color": "#141414", "linewidth": 1.2},
                        boxprops={"color": "#5A5A5A", "linewidth": .7},
                        whiskerprops={"color": "#5A5A5A", "linewidth": .7},
                        capprops={"color": "#5A5A5A", "linewidth": .7})
        for patch, c in zip(bp["boxes"], (CIRR, HCC)):
            patch.set_facecolor(c); patch.set_alpha(.50); patch.set_zorder(2)
        ax.set_xticks([0, 1]); ax.set_xticklabels(["Cirrhosis", "HCC"], fontsize=7.6, color=SOFT)
        ax.set_xlim(-.62, 1.62); ax.set_ylim(*ylim)
        ax.set_title(SHORT[L[mid]], fontsize=MOD, fontweight="semibold", color=INK, pad=13)
        ax.text(.5, 1.012, "BH-adjusted $\\mathit{P}$ = %s" % p_sci(float(e.loc[mid, "p_BH"])),
                transform=ax.transAxes, fontsize=6.9, color=MUTED, ha="center", va="bottom")
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        for s in ("left", "bottom"):
            ax.spines[s].set_color(HAIR)
        ax.tick_params(color=HAIR, labelcolor=MUTED)
        ax.grid(axis="y", color="#F5F5F5", lw=.6); ax.set_axisbelow(True)


def save(fig, stem, exts=("pdf", "png")):
    for ext in exts:
        fig.savefig(FIG / ("%s.%s" % (stem, ext)), bbox_inches="tight", facecolor="white",
                    **({"dpi": 600} if ext == "png" else {}))
    plt.close(fig)


def main():
    L, sizes, themes, expr, sc = load()
    allv = np.concatenate([sc[m].values.astype(float) for m in D_TOP + D_BOT])
    pad = .06 * (allv.max() - allv.min())
    ylim = (allv.min() - pad, allv.max() + pad)

    fig, ax = plt.subplots(figsize=(4.3, 6.0)); panel_a(ax)
    fig.text(.005, .995, "a", fontsize=14, fontweight="bold", va="top")
    save(fig, "Figure4a_network_reduction_v2")

    fig, ax = plt.subplots(figsize=(7.0, 4.6)); panel_b(ax, L, sizes)
    fig.text(.005, .995, "b", fontsize=14, fontweight="bold", va="top")
    save(fig, "Figure4b_complete_partition_v2")

    fig, ax = plt.subplots(figsize=(13.2, 4.3)); panel_c(ax, L, themes)
    fig.text(.005, .995, "c", fontsize=14, fontweight="bold", va="top")
    save(fig, "Figure4c_functional_annotation_v2")

    fig = plt.figure(figsize=(13.2, 6.2))
    gs = fig.add_gridspec(2, 24, hspace=.62, wspace=1.9, top=.86, bottom=.09,
                          left=.065, right=.985)
    axes = [fig.add_subplot(gs[0, i*6:(i+1)*6]) for i in range(4)]
    axes += [fig.add_subplot(gs[1, 3+i*6:9+i*6]) for i in range(3)]
    panel_d(axes, L, sc, expr, ylim)
    for a in axes[1:4] + axes[5:]:
        a.set_yticklabels([])
    fig.text(.012, .50, "Module-expression score", rotation=90, va="center", ha="center",
             fontsize=8.8, color=SOFT)
    fig.text(.005, .995, "d", fontsize=14, fontweight="bold", va="top")
    fig.text(.065, .965, "Discovery-cohort module-expression characterization",
             fontsize=TITLE, fontweight="bold", color=INK, va="top")
    fig.text(.065, .930, "Discovery cohort: cirrhosis n = 168; HCC n = 228",
             fontsize=SUB, color=MUTED, va="top")
    fig.legend(handles=[Line2D([0], [0], marker="s", color="none", markerfacecolor=CIRR,
                               markeredgecolor="none", markersize=7, label="Cirrhosis"),
                        Line2D([0], [0], marker="s", color="none", markerfacecolor=HCC,
                               markeredgecolor="none", markersize=7, label="HCC")],
               frameon=False, fontsize=7.8, loc="upper right", bbox_to_anchor=(.985, .995),
               ncol=2, handletextpad=.4, columnspacing=1.2)
    save(fig, "Figure4d_module_expression_v2")

    # -------------------------------------------------------------- combined
    fig = plt.figure(figsize=(15.2, 17.0), facecolor="white")
    outer = fig.add_gridspec(3, 1, height_ratios=[1.00, .72, 1.18], hspace=.26,
                             left=.055, right=.982, top=.955, bottom=.030)
    trow = outer[0].subgridspec(1, 2, width_ratios=[.62, 1.0], wspace=.32)
    axa = fig.add_subplot(trow[0, 0]); panel_a(axa)
    axb = fig.add_subplot(trow[0, 1]); panel_b(axb, L, sizes)
    axc = fig.add_subplot(outer[1]); panel_c(axc, L, themes)
    drow = outer[2].subgridspec(3, 24, height_ratios=[.34, 1, 1], hspace=.48, wspace=1.9)
    axh = fig.add_subplot(drow[0, :]); axh.axis("off")
    axh.text(0, .62, "Discovery-cohort module-expression characterization",
             transform=axh.transAxes, fontsize=TITLE, fontweight="bold", color=INK, va="bottom")
    axh.text(0, .12, "Discovery cohort: cirrhosis n = 168; HCC n = 228",
             transform=axh.transAxes, fontsize=SUB, color=MUTED, va="bottom")
    axh.legend(handles=[Line2D([0], [0], marker="s", color="none", markerfacecolor=CIRR,
                               markeredgecolor="none", markersize=7, label="Cirrhosis"),
                        Line2D([0], [0], marker="s", color="none", markerfacecolor=HCC,
                               markeredgecolor="none", markersize=7, label="HCC")],
               frameon=False, fontsize=8, loc="lower right", bbox_to_anchor=(1.0, .10),
               ncol=2, handletextpad=.4, columnspacing=1.2)
    axes = [fig.add_subplot(drow[1, i*6:(i+1)*6]) for i in range(4)]
    axes += [fig.add_subplot(drow[2, 3+i*6:9+i*6]) for i in range(3)]
    panel_d(axes, L, sc, expr, ylim)
    for a in axes[1:4] + axes[5:]:
        a.set_yticklabels([])
    fig.canvas.draw()
    ymid = (axes[0].get_position().y1 + axes[4].get_position().y0) / 2
    fig.text(.016, ymid, "Module-expression score", rotation=90, va="center", ha="center",
             fontsize=8.8, color=SOFT)
    for lbl, ax_ in (("a", axa), ("b", axb), ("c", axc), ("d", axh)):
        bb = ax_.get_position()
        fig.text(max(bb.x0 - .034, .004), bb.y1 + (.012 if lbl != "d" else .004), lbl,
                 fontsize=15, fontweight="bold", color=INK, va="top", ha="left")
    save(fig, "Figure4_main_v2", exts=("pdf", "png", "svg"))
    print("4c themes per module: %s"
          % {SHORT[L[m]]: len(themes[themes.module_id == m].head(3)) for m in C_MODS})
    print("4d layout: 4 + 3 facets; shared y range %.2f to %.2f" % ylim)


if __name__ == "__main__":
    main()
