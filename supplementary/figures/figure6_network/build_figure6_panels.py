#!/usr/bin/env python3
"""Figure 6a and 6b.

Plotting only: the sole input is figure6_network_characterization_stats.tsv, which was
assembled from the frozen degree-/strength-matched permutation outputs. No statistic is
recomputed here.

Panel a row order: descending observed weighted density. The x axis IS weighted density,
so ordering the rows by it puts the observed points on a monotone diagonal and makes the
observed-vs-null gap readable at a glance; ordering by fold enrichment scatters them
across the axis. The fold enrichment is carried in the right-hand annotation instead.
"""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.transforms
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parent
BILE = "seed42_r1_5_module_10"

ACCENT = "#B22222"        # manuscript statistical accent, used only for observed values
NULL_RANGE = "#C4C4C4"    # 2.5-97.5% of the matched null
NULL_IQR = "#9C9C9C"      # 25-75%
NULL_MED = "#5F5F5F"      # null median tick
INK = "#1A1A1A"
MUTED = "#6E6E6E"

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "DejaVu Sans"],
    "font.size": 9,
    "axes.titlesize": 12,
    "axes.titleweight": "bold",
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


def wrap_label(name, width=20):
    """Greedy wrap that treats a slash as a legal break point, so compound module
    names such as Glycerolipid/monoacylglycerol metabolism never split mid-word."""
    parts = []
    for tok in name.split():
        if len(tok) <= width or "/" not in tok:
            parts.append(tok)
            continue
        chunk = ""
        for piece in tok.split("/"):
            piece = piece + "/"
            if chunk and len(chunk) + len(piece) > width:
                parts.append(chunk)
                chunk = piece
            else:
                chunk += piece
        parts.append(chunk.rstrip("/") if tok[-1] != "/" else chunk)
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


def fmt_q(q):
    return "%.1e" % q if q < 1e-3 else "%.4f" % q


# --------------------------------------------------------------------- panel a
def panel_a(ax, t):
    t = t.sort_values("observed_weighted_density", ascending=False).reset_index(drop=True)
    y = np.arange(len(t))[::-1]

    for yi, (_, r) in zip(y, t.iterrows()):
        ax.plot([r.degree_null_q025, r.degree_null_q975], [yi, yi],
                color=NULL_RANGE, lw=2.6, solid_capstyle="round", zorder=1)
        ax.plot([r.degree_null_q25, r.degree_null_q75], [yi, yi],
                color=NULL_IQR, lw=5.4, solid_capstyle="butt", zorder=2)
        ax.plot([r.degree_null_median] * 2, [yi - .17, yi + .17],
                color=NULL_MED, lw=1.1, zorder=3)
        ax.scatter([r.observed_weighted_density], [yi], s=46, marker="D",
                   color=ACCENT, edgecolor="white", linewidth=.7, zorder=4)

    ax.set_yticks(y)
    ax.set_yticklabels(["%s (n = %d)" % (r.module_label.replace(" module", ""), r.module_size)
                        for _, r in t.iterrows()], fontsize=8.2)
    ax.set_xlabel("Weighted module density")
    ax.set_xlim(-.022, .88)
    ax.set_ylim(-.9, len(t) + .85)
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.spines["bottom"].set_color("#999999")
    ax.tick_params(axis="y", length=0)
    ax.tick_params(axis="x", color="#999999", labelcolor=INK)

    # right-hand annotation column
    xa, xb = .715, .825
    ax.text(xa, len(t) - .45, "Fold", fontsize=8, fontweight="bold", ha="center", color=INK)
    ax.text(xb, len(t) - .45, "BH $\\mathit{q}$", fontsize=8, fontweight="bold",
            ha="center", color=INK)
    for yi, (_, r) in zip(y, t.iterrows()):
        ax.text(xa, yi, "×%.2f" % r.degree_fold_enrichment, fontsize=7.8,
                ha="center", va="center", color=INK)
        ax.text(xb, yi, fmt_q(r.degree_bh_q), fontsize=7.8, ha="center", va="center",
                color=MUTED)

    # Key drawn from the real marks, in the reserved header band. Preferred over
    # leader-line labels here: the observed points span the full axis, so any anchored
    # label would sit on top of another module's mark.
    yk = len(t) + .35
    ax.plot([.020, .105], [yk, yk], color=NULL_RANGE, lw=2.6, solid_capstyle="round")
    ax.plot([.045, .080], [yk, yk], color=NULL_IQR, lw=5.4, solid_capstyle="butt")
    ax.plot([.0625] * 2, [yk - .17, yk + .17], color=NULL_MED, lw=1.1)
    ax.text(.118, yk, "degree-matched null: bar 25-75%, line 2.5-97.5%, tick median",
            fontsize=7.0, color=MUTED, va="center")
    ax.scatter([.545], [yk], s=46, marker="D", color=ACCENT, edgecolor="white", linewidth=.7)
    ax.text(.565, yk, "observed", fontsize=7.0, color=ACCENT, va="center")
    return t


# --------------------------------------------------------------------- panel b
def notable(t):
    """Deterministic outlier rule for labelling: the three largest |log2 degree fold
    - log2 strength fold| deviations, plus the smallest degree fold, plus the
    matching-flagged module."""
    d = t.assign(dev=(np.log2(t.degree_fold_enrichment)
                      - np.log2(t.strength_fold_enrichment)).abs())
    keep = set(d.nlargest(3, "dev").module_id)
    keep.add(d.nsmallest(1, "degree_fold_enrichment").module_id.iloc[0])
    keep.add(BILE)
    return keep


def panel_b(ax, t):
    x = np.log2(t.degree_fold_enrichment.values)
    yv = np.log2(t.strength_fold_enrichment.values)
    lo = min(x.min(), yv.min(), 0) - .55
    hi = max(x.max(), yv.max()) + .75

    ax.plot([lo, hi], [lo, hi], ls="--", lw=.9, color="#9A9A9A", zorder=1)
    ax.axhline(0, color="#D0D0D0", lw=.8, zorder=0)
    ax.axvline(0, color="#D0D0D0", lw=.8, zorder=0)

    lab = notable(t)
    for xi, yi, (_, r) in zip(x, yv, t.iterrows()):
        if r.module_id == BILE:
            ax.scatter([xi], [yi], s=52, facecolor="white", edgecolor=ACCENT,
                       linewidth=1.3, zorder=4)
        else:
            ax.scatter([xi], [yi], s=40, color=ACCENT, edgecolor="white",
                       linewidth=.6, zorder=3)

    # Deterministic collision-avoiding label placement: fixed candidate order, first
    # position whose rendered box clears every already-placed label, every data point
    # and the axes edge wins.
    fig = ax.figure
    fig.canvas.draw()
    rend = fig.canvas.get_renderer()
    span = hi - lo
    CAND = [(0, .055, "center", "bottom"), (0, -.055, "center", "top"),
            (.030, .030, "left", "bottom"), (-.030, .030, "right", "bottom"),
            (.030, -.030, "left", "top"), (-.030, -.030, "right", "top"),
            (.045, 0, "left", "center"), (-.045, 0, "right", "center"),
            (0, .115, "center", "bottom"), (0, -.115, "center", "top")]
    pt_boxes = []
    for xi, yi in zip(x, yv):
        px, py = ax.transData.transform((xi, yi))
        pt_boxes.append(matplotlib.transforms.Bbox.from_bounds(px - 7, py - 7, 14, 14))
    axbb = ax.get_window_extent(renderer=rend)

    placed, placed_boxes = [], []
    for xi, yi, (_, r) in zip(x, yv, t.iterrows()):
        if r.module_id not in lab:
            continue
        name = r.module_label.replace(" module", "")
        wrapped = wrap_label(name, 20) if len(name) > 22 else name
        if r.module_id == BILE:          # dagger appended after wrapping
            wrapped += "$^{\\dagger}$"
        chosen = None
        for dx, dy, ha, va in CAND:
            tx = ax.text(xi + dx * span, yi + dy * span, wrapped, fontsize=7.0,
                         color=INK, ha=ha, va=va, linespacing=1.15, zorder=5)
            fig.canvas.draw()
            bb = tx.get_window_extent(renderer=rend)
            clear = (not any(bb.overlaps(b) for b in placed_boxes + pt_boxes)
                     and bb.x0 >= axbb.x0 and bb.x1 <= axbb.x1
                     and bb.y0 >= axbb.y0 and bb.y1 <= axbb.y1)
            if clear:
                chosen = (tx, bb, xi + dx * span, yi + dy * span)
                break
            tx.remove()
        if chosen is None:
            dx, dy, ha, va = CAND[0]
            tx = ax.text(xi + dx * span, yi + dy * span, wrapped, fontsize=7.0,
                         color=INK, ha="center", va="bottom", linespacing=1.15, zorder=5)
            fig.canvas.draw()
            chosen = (tx, tx.get_window_extent(renderer=rend),
                      xi + dx * span, yi + dy * span)
        tx, bb, lx, ly = chosen
        ax.plot([xi, lx], [yi, ly], color="#AAAAAA", lw=.5, zorder=2)
        placed_boxes.append(bb)
        placed.append(name)

    ax.set_xlim(lo, hi); ax.set_ylim(lo, hi)
    ax.set_xlabel("Degree-matched fold enrichment (log$_2$ scale)")
    ax.set_ylabel("Strength-matched fold enrichment (log$_2$ scale)")
    ticks = [0, 1, 2, 3, 4, 5, 6, 7]
    for setter, fmt in ((ax.set_xticks, ax.set_xticklabels), (ax.set_yticks, ax.set_yticklabels)):
        setter([v for v in ticks if lo <= v <= hi])
        fmt(["%g" % (2.0 ** v) for v in ticks if lo <= v <= hi])
    ax.tick_params(color="#999999", labelcolor=INK)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color("#999999")
    ax.text(.985, .045, "$\\dagger$ less satisfactory strength matching",
            transform=ax.transAxes, fontsize=6.9, color=MUTED, ha="right")
    ax.text(.985, .12, "dashed line: equal fold enrichment", transform=ax.transAxes,
            fontsize=6.9, color=MUTED, ha="right")
    return placed


def main():
    t = pd.read_csv(OUT / "figure6_network_characterization_stats.tsv", sep="\t", float_precision="round_trip")
    assert len(t) == 12

    fig, ax = plt.subplots()
    ta = panel_a(ax, t)
    fig.canvas.draw()
    rend = fig.canvas.get_renderer()
    x0 = min(lb.get_window_extent(renderer=rend).x0
             for lb in ax.get_yticklabels()) / fig.bbox.width
    fig.text(x0, .995, "a", fontsize=15, fontweight="bold", va="top")
    fig.text(x0 + .028, .995, "Topology-matched weighted density of frozen K-MAD modules",
             fontsize=11.5, fontweight="bold", va="top")
    save(fig, "figure6a_degree_matched_density", 8.6, 5.4)

    fig, ax = plt.subplots()
    placed = panel_b(ax, t)
    fig.text(.005, .995, "b", fontsize=15, fontweight="bold", va="top")
    fig.text(.055, .995, "Degree- versus strength-matched sensitivity",
             fontsize=11.5, fontweight="bold", va="top")
    save(fig, "figure6b_strength_sensitivity", 6.4, 5.6)

    print("panel a row order (top to bottom), by descending observed weighted density:")
    for i, r in ta.iterrows():
        print("  %2d. %-46s n=%2d  D_w=%.5f  x%.2f  q=%s"
              % (i + 1, r.module_label, r.module_size, r.observed_weighted_density,
                 r.degree_fold_enrichment, fmt_q(r.degree_bh_q)))
    print("\npanel b labelled outliers (%d of 12): %s" % (len(placed), ", ".join(placed)))
    print("\nwrote figure6a_degree_matched_density.{pdf,png}")
    print("      figure6b_strength_sensitivity.{pdf,png}   (PNG at 600 dpi)")


if __name__ == "__main__":
    main()
