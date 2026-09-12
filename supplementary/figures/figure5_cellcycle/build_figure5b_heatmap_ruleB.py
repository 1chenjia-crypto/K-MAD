#!/usr/bin/env python3
"""Candidate comparative heatmap for Figure 5b, drawn from the frozen Rule B audit.

Plotting only. No ORA is rerun, no term-selection rule is touched, no term is added or
removed by hand: the sole input is figure5b_heatmap_ruleB_selection.tsv, filtered to
retained == "yes". Panels a, c and d are drawn by the frozen final functions.
Nothing overwrites the current corrected bar-plot Figure 5.
"""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.patches import Patch, Rectangle
from matplotlib.cm import ScalarMappable

import build_final_figure5 as F

OUT = F.OUT
CORR = OUT / "corrected_internal_ORA"

SHARED = "Shared significant terms"
EXEC_ONLY = "Significant only in cell-cycle execution"
CHECK_ONLY = "Significant only in checkpoint regulation"
ORDER = [SHARED, EXEC_ONLY, CHECK_ONLY]
COLS = ["Cell-cycle execution\n(n=28)", "Checkpoint regulation\n(n=6)"]

# Continuous scale anchored on the manuscript's neutral fourth tone (#78629A), so it
# cannot be confused with the database strip colours (pink / green / blue).
CMAP = LinearSegmentedColormap.from_list(
    "kmad_purple", ["#FBF9FC", "#DCD2E8", "#AE96C8", "#78629A", "#4A3663"])
GRAY = "#DDDDDD"
DAGGER = {"Thyroid cancer"}


def clean(term):
    import re
    t = re.sub(r"\s*\(GO:\d+\)", "", str(term))
    t = re.sub(r"^HALLMARK_", "", t).replace("_", " ")
    for pat, rep in (("Cdk", "CDK"), ("P53", "p53"), ("G1 S", "G1/S"), ("Dna", "DNA")):
        t = re.sub(pat, rep, t, flags=re.IGNORECASE)
    return re.sub(r"\s+", " ", t).strip()


def load_rows():
    d = pd.read_csv(CORR / "figure5b_heatmap_ruleB_selection.tsv", sep="\t")
    d = d[d["retained"] == "yes"].copy()
    assert len(d) == 16, len(d)
    d["display_rank"] = d["display_rank"].astype(int)
    rows = []
    for b in ORDER:
        blk = d[d.status_block == b].sort_values("display_rank")
        rows.append(("header", b, len(blk)))
        for _, r in blk.iterrows():
            rows.append(("term", r, None))
    return d, rows


def cell_state(r, side):
    return r["%s_state" % side]


def cell_value(r, side):
    p = r["%s_BH_adjusted_P" % side]
    return None if pd.isna(p) else -np.log10(max(float(p), 1e-300))


def draw_heatmap_panel_b(fig, spec, letter="b"):
    d, rows = load_rows()
    red = pd.read_csv(CORR / "corrected_functional_sublayer_term_redundancy.tsv", sep="\t").iloc[0]

    vals = [cell_value(r, s) for k, r, _ in rows if k == "term"
            for s in ("execution", "checkpoint")
            if cell_state(r, s) == "significant"]
    norm = Normalize(vmin=-np.log10(0.05), vmax=max(vals) * 1.02)

    sub = spec.subgridspec(2, 5, height_ratios=[1.75, 9],
                           width_ratios=[1.46, .05, 1.00, .26, .38],
                           hspace=.06, wspace=.04)
    tax = fig.add_subplot(sub[0, :])
    tax.axis("off"); tax.set_xlim(0, 1); tax.set_ylim(0, 1)
    tax.text(-.012, 1.0, letter, fontsize=16, fontweight="bold", va="top")
    tax.text(.022, 1.0, "Functional profiles of cell-cycle subdivisions",
             fontsize=12, fontweight="bold", va="top")
    tax.text(.022, .58, "Representative non-redundant terms selected using a fixed "
                        "overlap-based filtering rule.",
             fontsize=7.1, color="#777777", va="top", fontstyle="italic")
    tax.text(.022, .30, "Complete significant term sets: %d vs %d terms   |   "
                        "term-set Jaccard = %.4f   |   mean cross-term underlying "
                        "gene-set Jaccard = %.4f"
             % (int(red["n_sig_terms_A"]), int(red["n_sig_terms_B"]),
                float(red["term_set_jaccard"]),
                float(red["mean_cross_term_underlying_geneset_jaccard"])),
             fontsize=7.1, color="#444444", va="top")

    n = len(rows)
    axes = [fig.add_subplot(sub[1, i]) for i in range(5)]
    ax_lab, ax_db, ax_heat, ax_kk, ax_leg = axes
    for ax in axes:
        ax.set_ylim(n - .5, -1.55)
        ax.set_xticks([]); ax.set_yticks([])
        for s in ax.spines.values():
            s.set_visible(False)

    ax_lab.set_xlim(0, 1)
    ax_db.set_xlim(0, 1)
    ax_heat.set_xlim(0, 2)
    ax_kk.set_xlim(0, 1)
    ax_leg.set_xlim(0, 1)

    # column headers, auto-shrunk to fit their column at whatever scale the panel is drawn
    fig.canvas.draw()
    rend = fig.canvas.get_renderer()
    inv = ax_heat.transData.inverted()

    def wide(t):
        bb = t.get_window_extent(renderer=rend)
        return abs(inv.transform((bb.x1, 0))[0] - inv.transform((bb.x0, 0))[0])

    hdrs = []
    for j, c in enumerate(COLS):
        t = ax_heat.text(j + .5, -1.12, c, ha="center", va="center", fontsize=7.6,
                         fontweight="bold", linespacing=1.2)
        for fs in (7.6, 7.0, 6.5, 6.0, 5.6):
            t.set_fontsize(fs)
            fig.canvas.draw()
            if wide(t) <= 0.94:
                break
        hdrs.append(t)
    ax_kk.text(.5, -1.12, "k/K", ha="center", va="center",
               fontsize=hdrs[0].get_fontsize(), fontweight="bold")

    block_bounds = []
    for i, (kind, payload, cnt) in enumerate(rows):
        if kind == "header":
            ax_lab.text(0.0, i, payload, fontsize=7.6, fontweight="bold",
                        color="#333333", va="center", ha="left")
            block_bounds.append(i)
            continue
        r = payload
        name = clean(r["term"])
        if r["term"] in DAGGER:
            name += "$^{\\dagger}$"
        ax_lab.text(.995, i, name, fontsize=7.3, va="center", ha="right")

        ax_db.add_patch(Rectangle((.12, i - .40), .76, .80,
                                  facecolor=F.COLORS[{"GO_BP": "GO BP"}.get(r["database"],
                                                                            r["database"])],
                                  edgecolor="none"))
        for j, side in enumerate(("execution", "checkpoint")):
            st = cell_state(r, side)
            if st == "significant":
                v = cell_value(r, side)
                ax_heat.add_patch(Rectangle((j + .06, i - .40), .88, .80,
                                            facecolor=CMAP(norm(v)), edgecolor="white", lw=.6))
            elif st == "tested_nonsignificant":
                ax_heat.add_patch(Rectangle((j + .06, i - .40), .88, .80,
                                            facecolor=GRAY, edgecolor="white", lw=.6))
            else:
                ax_heat.add_patch(Rectangle((j + .06, i - .40), .88, .80, facecolor="white",
                                            edgecolor="#BBBBBB", lw=.5, hatch="////"))
        sig_side = ("execution" if r["execution_state"] == "significant" else "checkpoint")
        kk = (("%s / %s" % (r["execution_k_K"], r["checkpoint_k_K"]))
              if r["status_block"] == SHARED else r["%s_k_K" % sig_side])
        ax_kk.text(.5, i, kk, ha="center", va="center", fontsize=6.9, color="#333333")

    # thin separators between the three blocks
    for b in block_bounds[1:]:
        for ax in (ax_lab, ax_db, ax_heat, ax_kk):
            ax.axhline(b - .62, color="#BBBBBB", lw=.6, zorder=0)

    # ---- legends -----------------------------------------------------------
    ax_leg.axis("off")
    cax = ax_leg.inset_axes([.16, .60, .20, .34]) if hasattr(ax_leg, "inset_axes") else None
    if cax is None:                                   # matplotlib < 3.0 fallback
        bb = ax_leg.get_position()
        cax = fig.add_axes([bb.x0 + .006, bb.y0 + bb.height * .60,
                            bb.width * .18, bb.height * .34])
    sm = ScalarMappable(norm=norm, cmap=CMAP)
    sm.set_array([])
    cb = fig.colorbar(sm, cax=cax)
    cb.ax.tick_params(labelsize=6.2, length=2, pad=1.5)
    cb.outline.set_linewidth(.4)
    cb.set_label(r"$-\log_{10}$(BH-adjusted $\mathit{P}$)", fontsize=6.6, labelpad=3)

    handles = [Patch(facecolor=CMAP(norm(norm.vmax * .72)), edgecolor="white", label="significant"),
               Patch(facecolor=GRAY, edgecolor="white", label="tested, nonsignificant"),
               Patch(facecolor="white", edgecolor="#BBBBBB", hatch="////",
                     label="no overlap / not tested")]
    db_handles = [Patch(facecolor=F.COLORS[k], edgecolor="none", label=k)
                  for k in ("Hallmark", "GO BP", "KEGG")]
    ax_leg.legend(handles=handles + db_handles, frameon=False, fontsize=6.4,
                  loc="lower left", bbox_to_anchor=(.02, .01), handlelength=1.1,
                  handleheight=.9, labelspacing=.45, borderpad=0)
    return d, [ax_lab, ax_db, ax_heat, ax_kk, ax_leg]


def main():
    fig = plt.figure(figsize=(12.4, 6.9))
    d, axes = draw_heatmap_panel_b(fig, fig.add_gridspec(1, 1)[0, 0])
    F.save_figure(fig, "Figure5b_heatmap_ruleB_final", 12.4, 6.9)

    kmad, ppi, mcode, check, _ = F.load_sets()
    scores, score_stats = F.prepare_scores()
    corr = F.prepare_correlations()
    fig = plt.figure(figsize=(18.2, 12.6), facecolor="white")
    gs = fig.add_gridspec(2, 2, width_ratios=[.86, 1.42], height_ratios=[1.0, .88],
                          wspace=.20, hspace=.30)
    F.draw_panel_a(fig.add_subplot(gs[0, 0]), kmad, ppi, mcode, check)
    draw_heatmap_panel_b(fig, gs[0, 1])
    F.draw_panel_c(fig.add_subplot(gs[1, 0]), scores, score_stats)
    F.draw_panel_d(fig, gs[1, 1], corr)
    F.save_figure(fig, "Figure5_heatmap_candidate_composite", 18.2, 12.6)

    print("rows drawn: %d (4 shared / 6 execution-only / 6 checkpoint-only)" % len(d))
    print("written: Figure5b_heatmap_ruleB_final.{png,pdf,svg}")
    print("         Figure5_heatmap_candidate_composite.{png,pdf,svg}")


if __name__ == "__main__":
    main()
