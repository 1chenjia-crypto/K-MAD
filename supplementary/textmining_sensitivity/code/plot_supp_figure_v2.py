#!/usr/bin/env python3
"""Supplementary Figure Sx — STRING text-mining channel sensitivity.

Same visual language, palette and font sizes as the revised Figures 2 and 3, laid out at the
journal's double-column width (180 mm) with the printed font sizes set directly.
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

E = Path(__file__).resolve().parents[1] / "v2_floor"
OUT = E / "figure"
OUT.mkdir(exist_ok=True)

WIDTH = 7.087
FS = dict(tick=8, arm=8, title=9, value=7.5, star=9, axlab=8, foot=7, panel=11)
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": FS["tick"],
    "axes.spines.top": False, "axes.spines.right": False, "axes.spines.left": False,
    "axes.edgecolor": "#9a9a9a", "axes.linewidth": 0.8,
    "xtick.color": "#3a3a3a", "ytick.color": "#3a3a3a", "xtick.labelsize": FS["tick"],
    "text.color": "#2b2b2b", "axes.labelcolor": "#2b2b2b",
    "pdf.fonttype": 42, "ps.fonttype": 42,
})
FULL_C, NOTEXT_C = "#5B8CA8", "#C4926A"
SCEN = ["HCC", "colorectal adenocarcinoma", "melanoma"]
SHORT = {"HCC": "HCC", "colorectal adenocarcinoma": "Colorectal\nadenocarcinoma",
         "melanoma": "Melanoma"}
BLANK = False


def _t(ax, *a, **k):
    if not BLANK:
        ax.text(*a, **k)


def main():
    t1 = pd.read_csv(E / "tables" / "T1_branch_results.tsv", sep="\t")
    t2 = pd.read_csv(E / "tables" / "T2_pathway_set_decomposition.tsv", sep="\t")
    t4 = pd.read_csv(E / "tables" / "T4_partition_agreement.tsv", sep="\t")
    sig = pd.read_csv(E / "tables" / "T3_full_vs_notext_significance.tsv", sep="\t")
    # primary comparator only: Full recombined, which passes through the same score
    # reconstruction as the no-text branch
    t2 = t2[t2.comparator == "full_recombined"]
    t4 = t4[t4.comparator == "full_recombined"]
    sig = sig[sig.comparator == "full_recombined"]

    fig = plt.figure(figsize=(WIDTH, 7.6))
    gs = fig.add_gridspec(3, 2, height_ratios=[1.15, 1.0, 1.0], hspace=0.85, wspace=0.42,
                          left=0.135, right=0.975, top=0.905, bottom=0.200)

    # ---- a: supported fraction, Full vs no text mining ----------------------
    ax = fig.add_subplot(gs[0, :])
    y = np.arange(len(SCEN))[::-1]
    off = 0.19
    for k, sc in enumerate(SCEN):
        g = t1[t1.scenario == sc].set_index("branch")
        for br, c, dy in (("full_recombined", FULL_C, off), ("notext", NOTEXT_C, -off)):
            r = g.loc[br]
            ax.plot([r.wilson_low, r.wilson_high], [y[k] + dy] * 2, color=c, lw=1.5)
            for x in (r.wilson_low, r.wilson_high):
                ax.plot([x, x], [y[k] + dy - 0.07, y[k] + dy + 0.07], color=c, lw=1.5)
            ax.plot([r.supported_fraction], [y[k] + dy], "o", ms=5.5, color=c,
                    mec="white", mew=0.9)
            _t(ax, r.supported_fraction, y[k] + dy + 0.10,
               "%.3f (%d/%d)" % (r.supported_fraction, r.supported_pathways,
                                 r.significant_pathways),
               ha="center", va="bottom", fontsize=FS["value"], color="#3a3a3a")
    ax.set_yticks(y)
    ax.set_yticklabels([] if BLANK else [SHORT[s] for s in SCEN], fontsize=FS["arm"])
    ax.tick_params(axis="y", length=0)
    ax.grid(axis="x", color="#dcdcdc", lw=0.7)
    ax.set_axisbelow(True)
    ax.set_ylim(-0.65, len(SCEN) - 0.35)
    if not BLANK:
        ax.set_xlabel("Supported-pathway fraction (Wilson 95% CI)", fontsize=FS["axlab"],
                      labelpad=2)
        diffs = ", ".join("%+.3f" % float(sig[sig.scenario == sc].difference.iloc[0])
                          for sc in SCEN)
        ax.set_title("Supported-pathway recovery, Full versus no text mining\n"
                     "difference %s;  Fisher exact, BH = %.2f (all three)"
                     % (diffs, sig.p_bh.max()),
                     fontsize=FS["title"], fontweight="bold", loc="left", pad=6)
        ax.plot([], [], "o-", color=FULL_C, ms=5, lw=1.5, label="Full STRING (same reconstruction)")
        ax.plot([], [], "o-", color=NOTEXT_C, ms=5, lw=1.5, label="STRING without text mining")
        ax.legend(frameon=False, fontsize=FS["foot"], loc="upper center",
                  bbox_to_anchor=(0.5, -0.30), ncol=2, handlelength=1.6)
        fig.text(0.012, 0.955, "a", fontsize=FS["panel"], fontweight="bold")

    # ---- b: network and coverage shrinkage ---------------------------------
    ax = fig.add_subplot(gs[1, 0])
    x = np.arange(len(SCEN))
    w = 0.36
    fu = [t1[(t1.scenario == s) & (t1.branch == "full_recombined")].genes_assigned.iloc[0] for s in SCEN]
    nt = [t1[(t1.scenario == s) & (t1.branch == "notext")].genes_assigned.iloc[0] for s in SCEN]
    ax.bar(x - w / 2, fu, w, color=FULL_C, zorder=2)
    ax.bar(x + w / 2, nt, w, color=NOTEXT_C, zorder=2)
    for i in range(len(SCEN)):
        _t(ax, i - w / 2, fu[i] + 8, str(fu[i]), ha="center", fontsize=FS["value"])
        _t(ax, i + w / 2, nt[i] + 8, "%d\n−%.0f%%" % (nt[i], 100 * (1 - nt[i] / fu[i])),
           ha="center", fontsize=FS["value"], color="#8a5a3a", linespacing=1.1)
    ax.set_xticks(x)
    ax.set_xticklabels([] if BLANK else [SHORT[s] for s in SCEN], fontsize=FS["tick"])
    ax.set_ylim(0, max(fu) * 1.40)
    ax.grid(axis="y", color="#dcdcdc", lw=0.7, zorder=0)
    ax.set_axisbelow(True)
    ax.spines["left"].set_visible(True)
    if not BLANK:
        ax.set_ylabel("Genes assigned to modules", fontsize=FS["axlab"], labelpad=2)
        ax.set_title("Module gene coverage", fontsize=FS["title"], fontweight="bold",
                     loc="left", pad=6)
        fig.text(0.012, 0.612, "b", fontsize=FS["panel"], fontweight="bold")

    # ---- c: partition agreement --------------------------------------------
    ax = fig.add_subplot(gs[1, 1])
    m1 = [t4[t4.scenario == s].scope1_common_network_ARI.iloc[0] for s in SCEN]
    m2 = [t4[t4.scenario == s].scope2_assigned_both_ARI.iloc[0] for s in SCEN]
    n1 = [t4[t4.scenario == s].scope1_common_network_NMI.iloc[0] for s in SCEN]
    n2 = [t4[t4.scenario == s].scope2_assigned_both_NMI.iloc[0] for s in SCEN]
    ww = 0.19
    for j, (v, c, lab) in enumerate(((m1, "#7FA8C4", "ARI, common network"),
                                     (m2, "#3F6E8C", "ARI, assigned in both"),
                                     (n1, "#D9B48F", "NMI, common network"),
                                     (n2, "#A9723F", "NMI, assigned in both"))):
        ax.bar(x + (j - 1.5) * ww, v, ww, color=c, label=lab, zorder=2)
    ax.set_xticks(x)
    ax.set_xticklabels([] if BLANK else [SHORT[s] for s in SCEN], fontsize=FS["tick"])
    ax.set_ylim(0, 1.0)
    ax.grid(axis="y", color="#dcdcdc", lw=0.7, zorder=0)
    ax.set_axisbelow(True)
    ax.spines["left"].set_visible(True)
    if not BLANK:
        ax.set_ylabel("Agreement", fontsize=FS["axlab"], labelpad=2)
        ax.set_title("Partition agreement", fontsize=FS["title"], fontweight="bold",
                     loc="left", pad=6)
        ax.legend(frameon=False, fontsize=FS["foot"] - 0.6, loc="upper center",
                  bbox_to_anchor=(0.5, -0.20), ncol=2, handlelength=1.0, columnspacing=1.0)
        fig.text(0.545, 0.612, "c", fontsize=FS["panel"], fontweight="bold")

    # ---- d: pathway-set decomposition --------------------------------------
    ax = fig.add_subplot(gs[2, :])
    sets = ["shared", "full_only", "notext_only"]
    setlab = {"shared": "found by both", "full_only": "Full only", "notext_only": "no-text only"}
    cols = {"shared": "#9aa7ad", "full_only": FULL_C, "notext_only": NOTEXT_C}
    xs = np.arange(len(SCEN) * 3, dtype=float)
    xs += np.repeat(np.arange(len(SCEN)), 3) * 0.7
    for i, sc in enumerate(SCEN):
        for j, st in enumerate(sets):
            r = t2[(t2.scenario == sc) & (t2.pathway_set == st)].iloc[0]
            xp = xs[i * 3 + j]
            ax.bar(xp, r.supported, 0.72, color=cols[st], zorder=2)
            ax.bar(xp, r.unsupported, 0.72, bottom=r.supported, color=cols[st],
                   alpha=0.32, zorder=2)
            _t(ax, xp, r.n + 8, "%.0f%%" % (100 * r.supported_fraction), ha="center",
               fontsize=FS["value"], color="#3a3a3a")
            _t(ax, xp, -14, setlab[st], ha="right", va="top", fontsize=FS["foot"] - 0.8,
               rotation=32, color="#5a5a5a")
        _t(ax, xs[i * 3 + 1], max(t2.n) * 1.12, SHORT[sc].replace("\n", " "),
           ha="center", va="bottom", fontsize=FS["tick"], fontweight="bold")
    ax.set_xticks([])
    ax.set_ylim(0, max(t2.n) * 1.30)
    ax.grid(axis="y", color="#dcdcdc", lw=0.7, zorder=0)
    ax.set_axisbelow(True)
    ax.spines["left"].set_visible(True)
    if not BLANK:
        ax.set_ylabel("Significant pathways (n)", fontsize=FS["axlab"], labelpad=2)
        ax.set_title("Pathways found by each branch\nsolid = disease-supported, pale = "
                     "not; % is that set's supported fraction",
                     fontsize=FS["title"], fontweight="bold", loc="left", pad=6)
        fig.text(0.012, 0.318, "d", fontsize=FS["panel"], fontweight="bold")

    if not BLANK:
        fig.text(0.020, 0.135,
                 "Both branches recompute the STRING confidence score with the same "
                 "procedure (truncation, prior p = 0.041), so the contrast isolates\n"
                 "removal of the text-mining channel; the frozen main-analysis network is "
                 "carried as a control (Supplementary Table Sx3).  The no-text\n"
                 "branch uses the six non-text-mining channels, re-applies the >= 700 "
                 "filter, and re-runs node prioritisation, DEWR, GAT (seed 42)\n"
                 "and Leiden (seed 42, resolution 1.5).  K-Agent literature semantics are "
                 "kept in both branches, so this isolates one STRING evidence\n"
                 "channel and does not remove literature evidence from the framework.  BH "
                 "across these three comparisons only, separate from the\n"
                 "benchmark and ablation families.",
                 fontsize=FS["foot"], color="#4a4a4a", linespacing=1.55, va="top")

    stem = "FigureSx_textmining_sensitivity" + ("_blank" if BLANK else "")
    fig.savefig(OUT / (stem + ".pdf"))
    fig.savefig(OUT / (stem + ".svg"))
    fig.savefig(OUT / (stem + ".png"), dpi=600)
    plt.close(fig)
    print("%s written" % stem)


if __name__ == "__main__":
    main()
    globals()["BLANK"] = True
    main()
