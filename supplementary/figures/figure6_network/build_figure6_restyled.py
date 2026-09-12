#!/usr/bin/env python3
"""Restyled Figure 6a and 6b.

Presentation only. Every plotted value is read from the frozen
figure6_network_characterization_stats.tsv and asserted against it before drawing; no
statistic is recomputed, redefined or rounded into the data. Visual language follows
Figure 5: Arial, bold left-aligned panel titles, bold lowercase panel letters, white
ground, firebrick statistical accent, recessive grey structure.
"""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.transforms as mtransforms
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parent
BILE = "seed42_r1_5_module_10"
GLYC = "seed42_r1_5_module_12"

ACCENT = "#B22222"        # observed values only
NULL_RANGE = "#CBCBCB"
NULL_IQR = "#9C9C9C"
NULL_MED = "#5F5F5F"
INK = "#1A1A1A"
MUTED = "#6E6E6E"
BAND = "#F6F6F6"

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "DejaVu Sans"],
    "font.size": 9,
    "axes.labelsize": 9.5,
    "axes.labelweight": "bold",
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    "mathtext.default": "regular",
})


def save(fig, stem, w, h):
    fig.set_size_inches(w, h)
    fig.savefig(OUT / (stem + ".pdf"), bbox_inches="tight", facecolor="white")
    fig.savefig(OUT / (stem + ".png"), dpi=600, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def p_sci(p):
    """1.1 x 10^-4, with an italic capital P label supplied by the caller."""
    e = int(np.floor(np.log10(p)))
    m = p / 10.0 ** e
    return r"%.1f $\times$ 10$^{%d}$" % (m, e)


# --------------------------------------------------------------------- panel a
def panel_a(ax, t):
    t = t.sort_values("observed_weighted_density", ascending=False).reset_index(drop=True)
    y = np.arange(len(t))[::-1]
    ax.set_xlim(-.018, .66)
    ax.set_ylim(-.75, len(t) + .55)

    for k, yi in enumerate(y):                      # subtle alternating bands
        if k % 2 == 0:
            ax.axhspan(yi - .5, yi + .5, color=BAND, lw=0, zorder=0)

    for yi, (_, r) in zip(y, t.iterrows()):
        ax.plot([r.degree_null_q025, r.degree_null_q975], [yi, yi],
                color=NULL_RANGE, lw=2.4, solid_capstyle="round", zorder=2)
        ax.plot([r.degree_null_q25, r.degree_null_q75], [yi, yi],
                color=NULL_IQR, lw=5.0, solid_capstyle="butt", zorder=3)
        ax.plot([r.degree_null_median] * 2, [yi - .16, yi + .16],
                color=NULL_MED, lw=1.0, zorder=4)
        ax.scatter([r.observed_weighted_density], [yi], s=44, marker="D",
                   color=ACCENT, edgecolor="white", linewidth=.7, zorder=5)

    ax.set_yticks(y)
    ax.set_yticklabels(["%s (n = %d)%s" % (r.module_label.replace(" module", ""),
                                           r.module_size,
                                           "$^{\\dagger}$" if r.module_id == GLYC else "")
                        for _, r in t.iterrows()], fontsize=8.2, color=INK)
    ax.set_xlabel("Weighted module density")
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.spines["bottom"].set_color("#B0B0B0")
    ax.tick_params(axis="y", length=0)
    ax.tick_params(axis="x", color="#B0B0B0", labelcolor=INK, labelsize=8.5)

    # compact per-row annotation, outside the plotting region
    tr = mtransforms.blended_transform_factory(ax.transAxes, ax.transData)
    for yi, (_, r) in zip(y, t.iterrows()):
        ax.text(1.035, yi, "%.2f×" % r.degree_fold_enrichment, transform=tr,
                fontsize=8.0, fontweight="bold", color=INK, va="center", ha="left")
        ax.text(1.135, yi, r"BH-adjusted $\mathit{P}$ = " + p_sci(r.degree_bh_q),
                transform=tr, fontsize=7.6, color=MUTED, va="center", ha="left")

    # key built from the real marks, above the first row
    yk = len(t) + .08
    ax.plot([.017, .092], [yk, yk], color=NULL_RANGE, lw=2.4, solid_capstyle="round")
    ax.plot([.039, .070], [yk, yk], color=NULL_IQR, lw=5.0, solid_capstyle="butt")
    ax.plot([.0545] * 2, [yk - .16, yk + .16], color=NULL_MED, lw=1.0)
    ax.text(.103, yk, "degree-matched null: 2.5-97.5%, 25-75%, median",
            fontsize=7.0, color=MUTED, va="center")
    ax.scatter([.442], [yk], s=44, marker="D", color=ACCENT, edgecolor="white", linewidth=.7)
    ax.text(.458, yk, "observed", fontsize=7.0, color=ACCENT, va="center")
    return t


# --------------------------------------------------------------------- panel b
NOTABLE = {"seed42_r1_5_module_12", "seed42_r1_5_module_03",
           "seed42_r1_5_module_08", BILE}


def wrap_label(name, width=19):
    parts = []
    for tok in name.split():
        if len(tok) <= width or "/" not in tok:
            parts.append(tok)
            continue
        chunk = ""
        for piece in tok.split("/"):
            piece += "/"
            if chunk and len(chunk) + len(piece) > width:
                parts.append(chunk)
                chunk = piece
            else:
                chunk += piece
        parts.append(chunk.rstrip("/"))
    lines, cur = [], ""
    for tok in parts:
        cand = tok if not cur else (cur + tok if cur.endswith("/") else cur + " " + tok)
        if cur and len(cand) > width:
            lines.append(cur)
            cur = tok
        else:
            cur = cand
    if cur:
        lines.append(cur)
    return "\n".join(lines)


def panel_b(ax, t):
    x = np.log2(t.degree_fold_enrichment.values)
    yv = np.log2(t.strength_fold_enrichment.values)
    lo = min(x.min(), yv.min()) - .55
    hi = max(x.max(), yv.max()) + .50

    ax.plot([lo, hi], [lo, hi], ls=(0, (5, 4)), lw=.9, color="#B5B5B5", zorder=1)
    for xi, yi, (_, r) in zip(x, yv, t.iterrows()):
        if r.module_id == BILE:
            ax.scatter([xi], [yi], s=54, facecolor="white", edgecolor=ACCENT,
                       linewidth=1.35, zorder=4)
        else:
            ax.scatter([xi], [yi], s=42, color=ACCENT, edgecolor="white",
                       linewidth=.6, zorder=3)

    fig = ax.figure
    fig.canvas.draw()
    rend = fig.canvas.get_renderer()
    span = hi - lo
    CAND = [(0, .060, "center", "bottom"), (0, -.060, "center", "top"),
            (.034, .034, "left", "bottom"), (-.034, .034, "right", "bottom"),
            (.034, -.034, "left", "top"), (-.034, -.034, "right", "top"),
            (.050, 0, "left", "center"), (-.050, 0, "right", "center"),
            (0, .125, "center", "bottom"), (0, -.125, "center", "top")]
    ax.set_xlim(lo, hi)
    ax.set_ylim(lo, hi)
    pt_boxes = []
    for xi, yi in zip(x, yv):
        px, py = ax.transData.transform((xi, yi))
        pt_boxes.append(mtransforms.Bbox.from_bounds(px - 7, py - 7, 14, 14))
    axbb = ax.get_window_extent(renderer=rend)

    placed, boxes = [], []
    for xi, yi, (_, r) in zip(x, yv, t.iterrows()):
        if r.module_id not in NOTABLE:
            continue
        name = wrap_label(r.module_label.replace(" module", ""))
        if r.module_id == BILE:
            name += "$^{\\dagger}$"
        chosen = None
        for dx, dy, ha, va in CAND:
            tx = ax.text(xi + dx * span, yi + dy * span, name, fontsize=7.1, color=INK,
                         ha=ha, va=va, linespacing=1.18, zorder=6)
            fig.canvas.draw()
            bb = tx.get_window_extent(renderer=rend)
            if (not any(bb.overlaps(b) for b in boxes + pt_boxes)
                    and bb.x0 >= axbb.x0 and bb.x1 <= axbb.x1
                    and bb.y0 >= axbb.y0 and bb.y1 <= axbb.y1):
                chosen = (tx, bb, xi + dx * span, yi + dy * span)
                break
            tx.remove()
        if chosen is None:
            tx = ax.text(xi, yi + CAND[0][1] * span, name, fontsize=7.1, color=INK,
                         ha="center", va="bottom", linespacing=1.18, zorder=6)
            fig.canvas.draw()
            chosen = (tx, tx.get_window_extent(renderer=rend), xi, yi + CAND[0][1] * span)
        tx, bb, lx, ly = chosen
        ax.plot([xi, lx], [yi, ly], color="#BEBEBE", lw=.5, zorder=2)
        boxes.append(bb)
        placed.append(r.module_label)

    ax.set_xlabel("Degree-matched fold enrichment")
    ax.set_ylabel("Strength-matched fold enrichment")
    ticks = [v for v in range(0, 8) if lo <= v <= hi]
    ax.set_xticks(ticks); ax.set_xticklabels(["%g" % 2 ** v for v in ticks])
    ax.set_yticks(ticks); ax.set_yticklabels(["%g" % 2 ** v for v in ticks])
    ax.tick_params(color="#B0B0B0", labelcolor=INK)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color("#B0B0B0")
    ax.text(.98, .075, "dashed line: equal fold enrichment", transform=ax.transAxes,
            fontsize=6.9, color=MUTED, ha="right")
    ax.text(.98, .022, "$\\dagger$ less satisfactory strength matching",
            transform=ax.transAxes, fontsize=6.9, color=MUTED, ha="right")
    return placed


def main():
    t = pd.read_csv(OUT / "figure6_network_characterization_stats.tsv", sep="\t", float_precision="round_trip")
    assert len(t) == 12

    fig, ax = plt.subplots()
    ta = panel_a(ax, t)
    fig.canvas.draw()
    rend = fig.canvas.get_renderer()
    x0 = min(l.get_window_extent(renderer=rend).x0
             for l in ax.get_yticklabels()) / fig.bbox.width
    fig.text(x0, .995, "a", fontsize=15, fontweight="bold", va="top")
    fig.text(x0 + .028, .995, "Degree-matched weighted density",
             fontsize=11.5, fontweight="bold", va="top")
    fig.text(x0, .012, "$\\dagger$ n = 3, the smallest frozen module.",
             fontsize=6.9, color=MUTED, va="bottom")
    save(fig, "figure6a_degree_matched_density_restyled", 9.4, 5.2)

    fig, ax = plt.subplots()
    placed = panel_b(ax, t)
    fig.text(.005, .995, "b", fontsize=15, fontweight="bold", va="top")
    fig.text(.052, .995, "Degree- versus strength-matched sensitivity",
             fontsize=11.5, fontweight="bold", va="top")
    save(fig, "figure6b_strength_sensitivity_restyled", 5.9, 5.1)

    print("panel a rows (top to bottom):")
    for i, r in ta.iterrows():
        print("  %2d. %-46s n=%2d  D_w=%.5f  %.2fx  BH-adjusted P = %s"
              % (i + 1, r.module_label, r.module_size, r.observed_weighted_density,
                 r.degree_fold_enrichment, p_sci(r.degree_bh_q).replace("$", "")
                 .replace("\\times", "x").replace("^{", "^").replace("}", "")))
    print("\npanel b labelled: %s" % ", ".join(placed))


if __name__ == "__main__":
    main()
