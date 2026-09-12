#!/usr/bin/env python3
"""Step 7: redraw Figure 5b from the corrected ORA, and rebuild the composite by
replacing panel b only.

Panels a, c and d are drawn by exactly the same functions, from exactly the same frozen
inputs, as the final figure. Only panel b's data source changes. Nothing overwrites the
Figure5_final_* files.
"""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

import build_final_figure5 as F

OUT = F.OUT
CORR = OUT / "corrected_internal_ORA"


def draw_enrichment_axis(fig, ax, d, title, nmax):
    """As F.draw_enrichment_axis, but with a shared row count so bar thickness matches
    across the two subpanels even when one has fewer significant terms."""
    d = d.sort_values(["database", "neg_log10_adjusted_p"], ascending=[True, False]).copy()
    d = d.iloc[::-1]
    # Offset so a subpanel with fewer terms stays top-aligned with the other, keeping the
    # database rows level across the two subpanels.
    y = np.arange(len(d)) + (nmax - len(d))
    ax.barh(y, d["neg_log10_adjusted_p"], color=[F.COLORS[x] for x in d["database"]],
            alpha=.82, height=.72)
    xmax = max(d["neg_log10_adjusted_p"].max() * 1.42, 4.5)
    ax.set_xlim(0, xmax)
    ax.set_ylim(-.7, nmax - .3)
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

    import textwrap
    for yi, (_, row) in zip(y, d.iterrows()):
        bar = row["neg_log10_adjusted_p"]
        t = ax.text(bar * .43, yi, "\n".join(textwrap.wrap(row["display_term"], width=26)),
                    ha="center", va="center", fontsize=6.5, fontstyle="italic",
                    linespacing=.95, zorder=4)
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
        ax.text(pend + xmax * .018, yi, F.p_math(row["adjusted_p"]), va="center", ha="left",
                fontsize=6.4, color=F.COLORS["pvalue"], fontstyle="italic", zorder=4)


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
    line = ("Complete significant term sets (%d vs %d terms):   "
            "term-set Jaccard = %.4f   |   mean cross-term underlying gene-set Jaccard = %.4f"
            % (int(r["n_sig_terms_A"]), int(r["n_sig_terms_B"]),
               float(r["term_set_jaccard"]),
               float(r["mean_cross_term_underlying_geneset_jaccard"])))
    title_ax.text(.025, .52, line, fontsize=7.4, color="#444444", va="top")
    title_ax.text(.025, .20, "Bars show representative terms only; redundancy statistics use the "
                             "complete term sets.",
                  fontsize=6.9, color="#777777", va="top", fontstyle="italic")

    exec_d = plot_df[plot_df["module"] == F.LAB_EXEC]
    check_d = plot_df[plot_df["module"] == F.LAB_CHECK]
    nmax = max(len(exec_d), len(check_d))
    a1 = fig.add_subplot(sub[1, 0])
    a2 = fig.add_subplot(sub[1, 1])
    draw_enrichment_axis(fig, a1, exec_d, "Cell-cycle execution (n=28)", nmax)
    draw_enrichment_axis(fig, a2, check_d, "Checkpoint regulation (n=6)", nmax)
    handles = [Line2D([0], [0], color=F.COLORS[x], lw=7, alpha=.82, label=x)
               for x in ["Hallmark", "GO BP", "KEGG"]]
    a2.legend(handles=handles, frameon=False, fontsize=7.2, loc="lower right")
    return a1, a2


def main():
    enrich = pd.read_csv(CORR / "panel_b_corrected_plot_data.tsv", sep="\t")
    redundancy = pd.read_csv(CORR / "corrected_functional_sublayer_term_redundancy.tsv", sep="\t")
    assert (enrich["database"] == "Reactome").sum() == 0, "Reactome must not appear"

    # Panels a/c/d: same functions, same frozen inputs, no recomputation.
    kmad, ppi, mcode, check, _old = F.load_sets()
    scores, score_stats = F.prepare_scores()
    corr = F.prepare_correlations()

    fig = plt.figure(figsize=(12.4, 6.4))
    draw_panel_b(fig, fig.add_gridspec(1, 1)[0, 0], enrich, redundancy)
    F.save_figure(fig, "Figure5b_corrected_functional_profiles", 12.4, 6.4)

    fig = plt.figure(figsize=(17.5, 12.2), facecolor="white")
    gs = fig.add_gridspec(2, 2, width_ratios=[.92, 1.34], height_ratios=[1.0, .90],
                          wspace=.20, hspace=.30)
    F.draw_panel_a(fig.add_subplot(gs[0, 0]), kmad, ppi, mcode, check)
    draw_panel_b(fig, gs[0, 1], enrich, redundancy)
    F.draw_panel_c(fig.add_subplot(gs[1, 0]), scores, score_stats)
    F.draw_panel_d(fig, gs[1, 1], corr)
    F.save_figure(fig, "Figure5_corrected_composite", 17.5, 12.2)

    print("panel b bars: execution %d, checkpoint %d"
          % ((enrich.module == F.LAB_EXEC).sum(), (enrich.module == F.LAB_CHECK).sum()))
    print("term-set Jaccard %.4f, mean cross-term underlying gene-set Jaccard %.4f"
          % (redundancy.iloc[0]["term_set_jaccard"],
             redundancy.iloc[0]["mean_cross_term_underlying_geneset_jaccard"]))
    print("written: Figure5b_corrected_functional_profiles.{png,pdf,svg}, "
          "Figure5_corrected_composite.{png,pdf,svg}")


if __name__ == "__main__":
    main()
