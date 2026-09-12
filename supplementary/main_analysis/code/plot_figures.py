#!/usr/bin/env python3
"""Draw Figure 2 (benchmark) and Figure 3 (ablation) from the revised source data.

Both figures are laid out at the journal's double-column width (180 mm = 7.087 in) and the
font sizes below are the FINAL printed sizes: the figures are not meant to be scaled down.
Smallest text is 7 pt (footnotes); data labels are 7.5 pt and axis/tick labels 8 pt.

Style follows figure/raw_figure: horizontal dot-and-interval plots, muted palette, the value
and its counts printed with each point, lower-case panel letters, x-only gridlines.

Each figure is written twice: the labelled version, and a `_blank` version with identical
geometry, colours, limits, ticks and gridlines but no text, for manual labelling.

Reads only figure_source_data/*.tsv.  Writes to figure/new_figure/.
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import TwoSlopeNorm

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import arms_config as AC

SRC = HERE.parent / "figure_source_data"
OUT = HERE.parent / "figure" / "new_figure"
OUT.mkdir(parents=True, exist_ok=True)

WIDTH = 7.087                      # 180 mm, double column
FS = dict(tick=8, arm=8, title=9, value=7.5, star=9, axlab=8, foot=7, panel=11, head=7.5)

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": FS["tick"],
    "axes.spines.top": False, "axes.spines.right": False, "axes.spines.left": False,
    "axes.edgecolor": "#9a9a9a", "axes.linewidth": 0.8,
    "xtick.color": "#3a3a3a", "ytick.color": "#3a3a3a", "xtick.labelsize": FS["tick"],
    "text.color": "#2b2b2b", "axes.labelcolor": "#2b2b2b",
    "pdf.fonttype": 42, "ps.fonttype": 42,
})

METHOD_COL = {"K-MAD": "#5B8CA8", "PPI-Leiden": "#82B5A8", "Louvain": "#E5A05F",
              "MCODE": "#C4B98A", "MCL": "#B39BC8", "ClusterONE": "#D48FA8"}
ARM_COL = {"A0_baseline": "#82B5A8", "A1_node_priority": "#C4B98A",
           "A2_topology_only": "#E5A05F", "A3_semantic_prior": "#9CC6A0",
           "A4_topology_semantic": "#D48FA8", "A5_semantic_final": "#8FB0CF",
           "A7_full_no_gat": "#B39BC8", "A6_full_kmad": "#5B8CA8"}
PANELS = ["HCC", "colorectal adenocarcinoma", "melanoma"]
TITLE = {"HCC": "HCC", "colorectal adenocarcinoma": "Colorectal adenocarcinoma",
         "melanoma": "Melanoma"}
SIG_RED = "#B3402F"

BLANK = False


def _t(ax, *a, **k):
    if not BLANK:
        ax.text(*a, **k)


def draw_intervals(ax, values, lows, highs, colours, ms=5.5, lw=1.5):
    y = np.arange(len(values))[::-1]
    for i, (c, v, lo, hi) in enumerate(zip(colours, values, lows, highs)):
        ax.plot([lo, hi], [y[i], y[i]], color=c, lw=lw, solid_capstyle="butt", zorder=2)
        for x in (lo, hi):
            ax.plot([x, x], [y[i] - 0.15, y[i] + 0.15], color=c, lw=lw, zorder=2)
        ax.plot([v], [y[i]], "o", ms=ms, color=c, mec="white", mew=0.9, zorder=3)
    ax.grid(axis="x", color="#dcdcdc", lw=0.7, zorder=0)
    ax.set_axisbelow(True)
    ax.set_ylim(-0.75, len(values) - 0.25)
    ax.tick_params(axis="y", length=0)
    ax.tick_params(axis="x", length=2.5, pad=2)
    return y


# ============================================================= Figure 2
def figure2():
    d = pd.read_csv(SRC / "Fig2_benchmark_source.tsv", sep="\t")
    fig = plt.figure(figsize=(WIDTH, 8.9))
    gs = fig.add_gridspec(4, 2, height_ratios=[1, 1, 1, 1.55],
                          width_ratios=[1.0, 0.82],
                          hspace=0.62, wspace=0.55,
                          left=0.150, right=0.925, top=0.955, bottom=0.065)

    for k, sc in enumerate(PANELS):
        ax = fig.add_subplot(gs[k, :])
        g = d[d.panel == sc].sort_values("bar_value_supported_fraction", ascending=False)
        lo, hi = g.errorbar_low_wilson95.min(), g.errorbar_high_wilson95.max()
        span = hi - lo
        y = draw_intervals(ax, g.bar_value_supported_fraction.values,
                           g.errorbar_low_wilson95.values, g.errorbar_high_wilson95.values,
                           [METHOD_COL[m] for m in g.method])
        ax.set_yticks(y)
        ax.set_yticklabels([] if BLANK else list(g.method), fontsize=FS["arm"])
        if not BLANK:
            for t, b in zip(ax.get_yticklabels(), g.is_kmad):
                if b:
                    t.set_fontweight("bold")
        ax.set_xlim(lo - 0.05 * span, hi + 0.05 * span)
        tr = ax.get_yaxis_transform()
        # value printed above each point, as in the submitted figure; only the significance
        # column sits outside the axes, so the panel fits the double-column width
        for i, (_, r) in enumerate(g.iterrows()):
            _t(ax, r.bar_value_supported_fraction, y[i] + 0.28,
               "%.3f (%d/%d)" % (r.bar_value_supported_fraction, r.supported_pathways,
                                 r.significant_pathways),
               va="bottom", ha="center", fontsize=FS["value"],
               fontweight="bold" if r.is_kmad else "normal",
               color="#2b2b2b" if r.is_kmad else "#5a5a5a")
            if not r.is_kmad and r.annotation != "n.s.":
                _t(ax, 1.035, y[i], r.annotation, transform=tr, clip_on=False,
                   va="center", ha="center", fontsize=FS["star"], fontweight="bold",
                   color=SIG_RED)
        if BLANK:
            ax.set_xticklabels([])
        else:
            ax.set_title(TITLE[sc], fontsize=FS["title"], fontweight="bold", loc="left", pad=4)
            if k == 2:
                ax.set_xlabel("Supported-pathway fraction (Wilson 95% CI)",
                              fontsize=FS["axlab"], labelpad=2)
    if not BLANK:
        fig.text(0.012, 0.972, "a", fontsize=FS["panel"], fontweight="bold")

    # ---- b: BH-adjusted P heatmap ------------------------------------------
    ax = fig.add_subplot(gs[3, 0])
    base = ["PPI-Leiden", "Louvain", "MCL", "ClusterONE", "MCODE"]
    mat = np.array([[float(d[(d.panel == sc) & (d.method == b)].p_bh_vs_kmad.iloc[0])
                     for sc in PANELS] for b in base])
    v = -np.log10(np.clip(mat, 1e-12, 1))
    im = ax.imshow(v, cmap="RdBu_r",
                   norm=TwoSlopeNorm(vmin=0.0, vcenter=-np.log10(0.05), vmax=4.0),
                   aspect="auto")
    ax.set_xticks(range(3))
    ax.set_xticklabels([] if BLANK else ["HCC", "Colorectal\nadenocarcinoma", "Melanoma"],
                       fontsize=FS["tick"])
    ax.set_yticks(range(len(base)))
    ax.set_yticklabels([] if BLANK else base, fontsize=FS["arm"])
    ax.tick_params(length=0)
    for s in ax.spines.values():
        s.set_visible(False)
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            p = mat[i, j]
            _t(ax, j, i, "%.2g" % p, ha="center", va="center", fontsize=FS["value"],
               color="white" if v[i, j] > 2.9 else "#2b2b2b",
               fontweight="bold" if p < 0.05 else "normal")
    ax.set_xticks(np.arange(-0.5, 3, 1), minor=True)
    ax.set_yticks(np.arange(-0.5, len(base), 1), minor=True)
    ax.grid(which="minor", color="white", lw=1.8)
    ax.tick_params(which="minor", length=0)
    # Colour is on a log scale because adjusted P values bunch up near zero, but the colour
    # bar is ticked with the P values themselves so nothing has to be converted by eye.  The
    # black rule marks P = 0.05: warmer than the rule is significant, cooler is not.
    cb = fig.colorbar(im, ax=ax, fraction=0.05, pad=0.04)
    cb.ax.axhline(-np.log10(0.05), color="#2b2b2b", lw=1.1)
    if BLANK:
        cb.set_ticks([])
    else:
        ax.set_title("BH-adjusted Fisher $P$,\nK-MAD vs baseline", fontsize=FS["title"],
                     fontweight="bold", loc="left", pad=6)
        pticks = [1, 0.3, 0.1, 0.05, 0.01, 0.001, 0.0001]
        cb.set_ticks([-np.log10(t) for t in pticks])
        cb.set_ticklabels(["1", "0.3", "0.1", "0.05", "0.01", "0.001", "0.0001"])
        cb.set_label("BH-adjusted $P$  (log scale)", fontsize=FS["foot"])
        cb.ax.tick_params(labelsize=FS["foot"], length=2)
        fig.text(0.012, 0.283, "b", fontsize=FS["panel"], fontweight="bold")

    # ---- c: absolute recovery ----------------------------------------------
    ax = fig.add_subplot(gs[3, 1])
    w, x = 0.36, np.arange(3)
    km = [int(d[(d.panel == sc) & d.is_kmad].supported_pathways.iloc[0]) for sc in PANELS]
    sub = [d[(d.panel == sc) & (~d.is_kmad)].sort_values("supported_pathways") for sc in PANELS]
    bb = [int(s.supported_pathways.iloc[-1]) for s in sub]
    bn = [s.method.iloc[-1] for s in sub]
    ax.bar(x - w / 2, km, w, color="#5B8CA8", label="K-MAD", zorder=2)
    ax.bar(x + w / 2, bb, w, color="#C9C9C9", label="highest baseline", zorder=2)
    for i in range(3):
        _t(ax, i - w / 2, km[i] + 4, str(km[i]), ha="center", fontsize=FS["value"],
           fontweight="bold", color="#2b2b2b")
        _t(ax, i + w / 2, bb[i] + 4, "%d" % bb[i], ha="center", fontsize=FS["value"],
           color="#4a4a4a")
        _t(ax, i + w / 2, bb[i] + 26, bn[i], ha="center", fontsize=FS["foot"], color="#7a7a7a")
    ax.set_xticks(x)
    ax.set_xticklabels([] if BLANK else ["HCC", "Colorectal\nadenocarcinoma", "Melanoma"],
                       fontsize=FS["tick"])
    ax.set_ylim(0, max(bb) * 1.42)
    ax.grid(axis="y", color="#dcdcdc", lw=0.7, zorder=0)
    ax.set_axisbelow(True)
    ax.spines["left"].set_visible(True)
    if BLANK:
        ax.set_yticklabels([])
    else:
        ax.set_ylabel("Supported pathways (n)", fontsize=FS["axlab"], labelpad=2)
        ax.legend(frameon=False, fontsize=FS["foot"], loc="upper center",
                  bbox_to_anchor=(0.5, -0.16), ncol=2, handlelength=1.1, columnspacing=1.4)
        ax.set_title("Absolute recovery", fontsize=FS["title"], fontweight="bold",
                     loc="left", pad=6)
        fig.text(0.560, 0.283, "c", fontsize=FS["panel"], fontweight="bold")

    stem = "figure2_benchmark_blank" if BLANK else "figure2_benchmark"
    fig.savefig(OUT / (stem + ".pdf"))
    fig.savefig(OUT / (stem + ".png"), dpi=600)
    plt.close(fig)
    print("%s written  (%.0f mm wide)" % (stem, WIDTH * 25.4))


# ============================================================= Figure 3
def figure3():
    d = pd.read_csv(SRC / "Fig3_ablation_source.tsv", sep="\t")
    order = AC.PLOT_ORDER
    labels = {a: AC.ARMS[a]["plot_label"] +
              ("  ◆" if len(AC.ARMS[a]["changed"]) == 1 else "") for a in order}

    fig = plt.figure(figsize=(WIDTH, 9.3))
    gs = fig.add_gridspec(3, 1, hspace=0.42, left=0.255, right=0.845,
                          top=0.955, bottom=0.165)

    for k, sc in enumerate(PANELS):
        ax = fig.add_subplot(gs[k, 0])
        g = d[d.panel == sc].set_index("arm").reindex(order).reset_index()
        lo, hi = g.errorbar_low_wilson95.min(), g.errorbar_high_wilson95.max()
        span = hi - lo
        y = draw_intervals(ax, g.bar_value_supported_fraction.values,
                           g.errorbar_low_wilson95.values, g.errorbar_high_wilson95.values,
                           [ARM_COL[a] for a in g.arm])
        # the submitted figure prints the value above each point; kept, and it also keeps
        # the panel narrow enough for double-column width
        ax.set_xlim(lo - 0.06 * span, hi + 0.06 * span)
        ax.set_yticks(y)
        if BLANK:
            ax.set_yticklabels([])
            ax.set_xticklabels([])
        else:
            ax.set_yticklabels([labels[a] for a in g.arm], fontsize=FS["arm"])
            for t, b in zip(ax.get_yticklabels(), g.is_full_pipeline):
                if b:
                    t.set_fontweight("bold")
        tr = ax.get_yaxis_transform()
        xa, xb = 1.035, 1.135
        _t(ax, xa, len(order) - 0.30, "vs\nA0", transform=tr, clip_on=False, ha="center",
           va="bottom", fontsize=FS["head"], color="#6a6a6a", linespacing=0.95)
        _t(ax, xb, len(order) - 0.30, "vs\nA6", transform=tr, clip_on=False, ha="center",
           va="bottom", fontsize=FS["head"], color="#6a6a6a", linespacing=0.95)
        for i, (_, r) in enumerate(g.iterrows()):
            _t(ax, r.bar_value_supported_fraction, y[i] + 0.30,
               "%.3f (%d/%d)" % (r.bar_value_supported_fraction, r.supported_pathways,
                                 r.significant_pathways),
               va="bottom", ha="center", fontsize=FS["value"],
               fontweight="bold" if r.is_full_pipeline else "normal",
               color="#2b2b2b" if r.is_full_pipeline else "#5a5a5a")
            for xx, val in ((xa, r.familyA_annotation), (xb, r.familyB_annotation)):
                mark = {"base": "—", "full pipeline": "—",
                        "not in family B": "", "n.s.": "n.s."}.get(val, val)
                sig = mark not in ("n.s.", "—", "")
                _t(ax, xx, y[i], mark, transform=tr, clip_on=False, ha="center", va="center",
                   fontsize=FS["star"] if sig else FS["foot"] - 0.5,
                   color=SIG_RED if sig else "#9a9a9a",
                   fontweight="bold" if sig else "normal")
        if not BLANK:
            ax.set_title(TITLE[sc], fontsize=FS["title"], fontweight="bold", loc="left",
                         pad=12)
            ax.set_xlabel("Supported-pathway fraction (Wilson 95% CI)",
                          fontsize=FS["axlab"], labelpad=2)
            bb_ = ax.get_position()
            fig.text(0.012, bb_.y1 + 0.018, "abc"[k], fontsize=FS["panel"], fontweight="bold")

    if not BLANK:
        fig.text(0.030, 0.128,
                 "\u25c6  single-component ablation: exactly one term differs from A6 "
                 "\u2014 A4 removes the sparse semantic term, A7 removes the\n"
                 "graph-attention refinement.  The remaining arms are multi-component "
                 "contrasts; each arm is specified in full in Supplementary\n"
                 "Table S-config.\n"
                 "vs A0:  two-sided Fisher exact against A0, BH within scenario across 7 "
                 "comparisons.     vs A6:  against A6, BH across 6.\n"
                 "*** BH $P$ < 0.001    ** < 0.01    * < 0.05    n.s. not significant    "
                 "\u2014 reference arm of that comparison.\n"
                 "One run per scenario: GAT seed 42, Leiden seed 42, resolution 1.5.  "
                 "A0 is the PPI-Leiden partition of Figure 2.",
                 fontsize=FS["foot"], color="#4a4a4a", linespacing=1.55, va="top")

    stem = "figure3_ablation_blank" if BLANK else "figure3_ablation"
    fig.savefig(OUT / (stem + ".pdf"))
    fig.savefig(OUT / (stem + ".png"), dpi=600)
    plt.close(fig)
    print("%s written  (%.0f mm wide)" % (stem, WIDTH * 25.4))


if __name__ == "__main__":
    figure2()
    figure3()
    globals()["BLANK"] = True
    figure2()
    figure3()
