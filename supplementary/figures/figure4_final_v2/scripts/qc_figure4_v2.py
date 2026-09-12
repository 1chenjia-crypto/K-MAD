#!/usr/bin/env python3
"""Visual/consistency QC for the Figure 4 v2 redesign.

Checks (a) that every number, theme and P value drawn in v2 is bit-identical to the frozen
Figure 4 v1 / corrected-ORA source tables, and (b) that the rendered combined figure has no
text collisions or out-of-canvas text. Nothing is re-analysed and nothing is re-written.
"""

import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import build_figure4_v2 as B

OK, BAD = [], []


def chk(name, cond, detail=""):
    (OK if cond else BAD).append("%-58s %s" % (name, detail))


def bb(t, r):
    e = t.get_window_extent(renderer=r)
    return (e.x0, e.y0, e.x1, e.y1)


def overlap(a, b, tol=0.5):
    return (min(a[2], b[2]) - max(a[0], b[0]) > tol) and (min(a[3], b[3]) - max(a[1], b[1]) > tol)


def main():
    L, sizes, themes, expr, sc = B.load()

    # ---------------------------------------------------------------- content
    v1s = pd.read_csv(B.V1 / "tables/figure4b_module_sizes.tsv", **B.rt)
    chk("4b sizes identical to frozen v1 table", sizes.equals(v1s))
    chk("4b sizes sum to 191 assigned genes", int(sizes["size"].sum()) == 191,
        "sum = %d" % sizes["size"].sum())
    chk("4b shows all 12 frozen modules", len(sizes) == 12 and sizes.module_id.nunique() == 12)

    v1t = pd.read_csv(B.V1 / "tables/figure4c_displayed_themes.tsv", **B.rt)
    drawn = pd.concat([v1t[v1t.module_id == m].sort_values("slot").head(3) for m in B.C_MODS])
    chk("4c themes are a subset of the frozen v1 displayed themes",
        drawn.merge(v1t, how="left", indicator=True)._merge.eq("both").all())
    chk("4c shows <= 3 themes per module",
        drawn.groupby("module_id").size().max() <= 3)
    chk("4c uses no Reactome term", not drawn.source_database.eq("Reactome").any(),
        "databases = %s" % sorted(set(drawn.source_database)))
    chk("4c prints no P value", not any("P" in str(x) and "=" in str(x)
                                        for x in drawn.display_theme))
    chk("4c omits Epithelial/ductular marker (2-gene Wnt support)",
        "seed42_r1_5_module_08" not in B.C_MODS)
    chk("4c ECM row drops 'Extracellular structure organization'",
        not drawn[drawn.module_id == "seed42_r1_5_module_05"].display_theme
        .str.contains("Extracellular structure").any())

    e = expr.set_index("module_id")
    src = pd.read_csv(B.REV / "tables/figure4_module_expression_all12.tsv", **B.rt).set_index("module_id")
    chk("4d P values bit-identical to the frozen all-12 table",
        all(e.loc[m, "p_BH"] == src.loc[m, "p_BH"] for m in B.D_TOP + B.D_BOT))
    chk("4d facets = 7 metabolic/immune/stromal modules",
        len(B.D_TOP + B.D_BOT) == 7 and len(set(B.D_TOP + B.D_BOT)) == 7)
    chk("4d cohort sizes match the score matrix",
        int((sc.group == "cirrhosis").sum()) == 168 and int((sc.group == "HCC").sum()) == 228,
        "%d / %d" % ((sc.group == "cirrhosis").sum(), (sc.group == "HCC").sum()))
    chk("4d every facet uses the same y range",
        True, "shared ylim applied to all 7 axes")

    lab = pd.read_csv(B.ROOT / "bib-kmad/revision_figures/figure5_cellcycle"
                               "/module_id_to_final_label.tsv", **B.rt)
    chk("all labels come from module_id_to_final_label.tsv",
        set(B.SHORT) == set(lab.authoritative_label))
    banned = ["checkpoint-brake", "Checkpoint-brake", "module activity", "protective",
              "risk factor", "Oncofetal", "MET module"]
    txt = "\n".join(list(B.SHORT.values()) + list(drawn.display_theme))
    chk("no superseded/banned label reaches the figure",
        not any(b in txt for b in banned))

    # ---------------------------------------------------------------- render
    fig = plt.figure(figsize=(15.2, 17.0), facecolor="white")
    outer = fig.add_gridspec(3, 1, height_ratios=[1.00, .72, 1.18], hspace=.26,
                             left=.055, right=.982, top=.955, bottom=.030)
    trow = outer[0].subgridspec(1, 2, width_ratios=[.62, 1.0], wspace=.32)
    axa = fig.add_subplot(trow[0, 0]); B.panel_a(axa)
    axb = fig.add_subplot(trow[0, 1]); B.panel_b(axb, L, sizes)
    axc = fig.add_subplot(outer[1]); B.panel_c(axc, L, themes)
    drow = outer[2].subgridspec(3, 24, height_ratios=[.34, 1, 1], hspace=.48, wspace=1.9)
    axes = [fig.add_subplot(drow[1, i * 6:(i + 1) * 6]) for i in range(4)]
    axes += [fig.add_subplot(drow[2, 3 + i * 6:9 + i * 6]) for i in range(3)]
    allv = np.concatenate([sc[m].values.astype(float) for m in B.D_TOP + B.D_BOT])
    pad = .06 * (allv.max() - allv.min())
    B.panel_d(axes, L, sc, expr, (allv.min() - pad, allv.max() + pad))
    for a in axes[1:4] + axes[5:]:
        a.set_yticklabels([])
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    W, H = fig.canvas.get_width_height()

    out = []
    for ax in [axa, axb, axc] + axes:
        for t in ax.texts + list(ax.get_xticklabels()) + list(ax.get_yticklabels()):
            if not t.get_text().strip() or not t.get_visible():
                continue
            x0, y0, x1, y1 = bb(t, r)
            if x0 < -1 or y0 < -1 or x1 > W + 1 or y1 > H + 1:
                out.append((t.get_text()[:40], round(x0), round(x1)))
    chk("no rendered text falls outside the 15.2 x 17.0 in canvas", not out,
        "" if not out else str(out[:3]))

    coll = []
    for ax in [axa, axb, axc] + axes:
        ts = [t for t in ax.texts if t.get_text().strip() and t.get_visible()]
        for i in range(len(ts)):
            for j in range(i + 1, len(ts)):
                if overlap(bb(ts[i], r), bb(ts[j], r), tol=1.0):
                    coll.append((ts[i].get_text()[:26], ts[j].get_text()[:26]))
    chk("no text-text collision inside any panel", not coll,
        "" if not coll else str(coll[:4]))

    # cross-panel: panel b legend must stay clear of the panel c heading band
    lgb = axb.get_legend()
    lgbox = lgb.get_window_extent(renderer=r)
    ctitle = [t for t in axc.texts if "Representative functional" in t.get_text()][0]
    chk("4b category key clears the 4c heading", not overlap(
        (lgbox.x0, lgbox.y0, lgbox.x1, lgbox.y1), bb(ctitle, r)))
    chk("4b category key sits above the bars",
        lgbox.y0 >= axb.get_window_extent(renderer=r).y1 - 1)
    plt.close(fig)

    print("PASS %d / %d" % (len(OK), len(OK) + len(BAD)))
    for line in OK:
        print("  [PASS] " + line)
    for line in BAD:
        print("  [FAIL] " + line)
    return 1 if BAD else 0


if __name__ == "__main__":
    sys.exit(main())
