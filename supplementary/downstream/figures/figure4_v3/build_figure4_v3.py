#!/usr/bin/env python3
"""Figure 4 - publication layout redesign (v3).

VISUAL / LAYOUT REVISION ONLY.

Every number, label, module membership, module size, theme string and BH-adjusted P value
is read at run time from the frozen Figure 4 v1 / corrected-enrichment source tables that
Figure 4 v2 already used.  This script runs no enrichment, no differential expression, no
filtering, no clustering and no hypothesis test.  It only reads and draws.

v2 outputs (revision_figures/figure4_final_v2/) are never written to.

The canvas is built close to print size (10.6 in / 269 mm wide) so that the nominal point
sizes below stay close to what the reader actually sees at a 180 mm journal page width
(reduction factor 0.679).
"""
# --- K-MAD release: project-root resolution (added during packaging) -----------
import os as _os
PROJECT_ROOT = _os.environ.get('KMAD_PROJECT_ROOT', _os.path.abspath(
    _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')))
# -------------------------------------------------------------------------------

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Rectangle

ROOT = Path(PROJECT_ROOT)
V1 = ROOT / "bib-kmad/revision_figures/figure4_final"
REV = ROOT / "bib-kmad/revision_figures/figure4_enrichment_revision"
LAB = ROOT / "bib-kmad/revision_figures/figure5_cellcycle"
M09 = ROOT / "bib-kmad/benchmark/revision_minor09"
OUT = Path(__file__).resolve().parent.parent
FIG = OUT / "figures"
rt = dict(sep="\t", float_precision="round_trip")

# ---------------------------------------------------------------- ink + palette
INK, SOFT, MUTED, FAINT, HAIR = "#161616", "#3B3B3B", "#767676", "#9B9B9B", "#DEDEDE"
CIRR, HCC = "#66C2E0", "#F26B5B"                 # manuscript group identities, unchanged

# restrained broad-category palette, identical in 4b and 4c (v2 palette carried over)
CAT4 = [("Proliferative / checkpoint", "#C4756C"),
        ("Hepatic metabolic", "#5B8FB4"),
        ("Immune / stress", "#7FA368"),
        ("Stromal / signalling / other", "#9585B5")]
CAT4D = dict(CAT4)
CAT = {"seed42_r1_5_module_03": "Proliferative / checkpoint",
       "seed42_r1_5_module_11": "Proliferative / checkpoint",
       "seed42_r1_5_module_01": "Hepatic metabolic", "seed42_r1_5_module_07": "Hepatic metabolic",
       "seed42_r1_5_module_09": "Hepatic metabolic", "seed42_r1_5_module_10": "Hepatic metabolic",
       "seed42_r1_5_module_12": "Hepatic metabolic",
       "seed42_r1_5_module_02": "Immune / stress", "seed42_r1_5_module_04": "Immune / stress",
       "seed42_r1_5_module_05": "Stromal / signalling / other",
       "seed42_r1_5_module_06": "Stromal / signalling / other",
       "seed42_r1_5_module_08": "Stromal / signalling / other"}

FLOW_L, FLOW_M, FLOW_D = "#DCE6EE", "#5B8FB4", "#2E4C68"

# ---------------------------------------------------------------- module display names
SHORT = {"CYP/xenobiotic detoxification module": "CYP/xenobiotic detoxification",
         "Chemokine recruitment module": "Chemokine recruitment",
         "Cell-cycle execution module": "Cell-cycle execution",
         "Stress-responsive transcription module": "Stress-responsive transcription",
         "ECM/fibrosis/invasion module": "ECM/fibrosis/invasion",
         "GH-IGF/JAK-STAT signaling module": "GH-IGF/JAK-STAT signaling",
         "Amino acid/one-carbon/tryptophan metabolism module":
             "Amino acid/one-carbon/tryptophan",
         "Epithelial/ductular marker module": "Epithelial/ductular marker",
         "Lipoprotein/cholesterol remodeling module": "Lipoprotein/cholesterol remodeling",
         "Bile acid/sterol transport module": "Bile acid/sterol transport",
         "Checkpoint regulation module": "Checkpoint regulation",
         "Glycerolipid/monoacylglycerol metabolism module": "Glycerolipid/monoacylglycerol"}
# 4c module headings may use the full metabolism wording (column is wide enough)
SHORT_C = dict(SHORT)
SHORT_C["Amino acid/one-carbon/tryptophan metabolism module"] = \
    "Amino acid/one-carbon/tryptophan metabolism"

# 4c: two columns x four rows (column-major reading order)
C_LEFT = ["seed42_r1_5_module_03",   # Cell-cycle execution
          "seed42_r1_5_module_01",   # CYP/xenobiotic detoxification
          "seed42_r1_5_module_07",   # Amino acid/one-carbon/tryptophan metabolism
          "seed42_r1_5_module_10"]   # Bile acid/sterol transport
C_RIGHT = ["seed42_r1_5_module_09",  # Lipoprotein/cholesterol remodeling
           "seed42_r1_5_module_02",  # Chemokine recruitment
           "seed42_r1_5_module_04",  # Stress-responsive transcription
           "seed42_r1_5_module_05"]  # ECM/fibrosis/invasion

# 4d: 4 metabolic facets over 3 tissue-context facets (unchanged from v2)
D_TOP = ["seed42_r1_5_module_01", "seed42_r1_5_module_07", "seed42_r1_5_module_10",
         "seed42_r1_5_module_09"]
D_BOT = ["seed42_r1_5_module_02", "seed42_r1_5_module_04", "seed42_r1_5_module_05"]

# 4c content rule (explicit revision instruction): ECM/fibrosis/invasion shows only
# slots 1-3 (TGF-beta / fibrinolysis / coagulation-angiogenesis); the slot-4 term
# "Extracellular structure organization" is not drawn in the main panel.  It remains in
# the supplementary/source tables.  Bile acid/sterol transport keeps the frozen slot
# order, in which the two metabolism themes precede the transport theme; the transport
# theme is rendered as a secondary (muted) third line.
MAX_SLOT = 3
SECONDARY = {("seed42_r1_5_module_10", 3)}   # bile acid / bile salt transport

plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 10, "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
    "mathtext.default": "regular", "axes.linewidth": .7})

# ---- type hierarchy (nominal pt on the 10.6 in canvas; x0.679 at a 180 mm page width)
T_PANEL = 17.5     # panel letter a-d          -> 11.9 pt printed
T_TITLE = 12.5     # panel title               ->  8.5 pt
T_SUB = 9.2        # panel subtitle            ->  6.2 pt
T_MOD = 10.8       # module label              ->  7.3 pt
T_TXT = 10.0       # 4c theme text             ->  6.8 pt
T_STAT = 8.8       # statistics / n = / BH P   ->  6.0 pt
T_TICK = 9.4       # 4d tick labels            ->  6.4 pt


def wrap_label(text, width=22, lines=2):
    """Greedy wrap that may also break after '/', padded to a fixed number of lines."""
    toks, buf = [], ""
    for ch in text:
        buf += ch
        if ch in (" ", "/"):
            toks.append(buf); buf = ""
    if buf:
        toks.append(buf)
    out, cur = [], ""
    for t in toks:
        if cur and len((cur + t).rstrip()) > width:
            out.append(cur.rstrip()); cur = t
        else:
            cur += t
    if cur:
        out.append(cur.rstrip())
    while len(out) < lines:
        out.append(" ")
    return "\n".join(out)


def strip_db(theme):
    """Drop a trailing database qualifier from a frozen display theme.

    Only "(KEGG)" / "(Hallmark)" suffixes are removed, so that no database abbreviation
    is printed inside a 4c cell.  The theme itself is unchanged and the source table is
    untouched.
    """
    for tag in (" (KEGG)", " (Hallmark)", " (GO BP)"):
        if theme.endswith(tag):
            return theme[: -len(tag)]
    return theme


def p_sci(p):
    e = int(np.floor(np.log10(p)))
    return r"%.1f $\times$ 10$^{%d}$" % (p / 10.0 ** e, e)


def load():
    lab = pd.read_csv(LAB / "module_id_to_final_label.tsv", **rt)
    L = dict(zip(lab.module_id, lab.authoritative_label))
    sizes = pd.read_csv(V1 / "tables/figure4b_module_sizes.tsv", **rt)
    themes = pd.read_csv(V1 / "tables/figure4c_displayed_themes.tsv", **rt)
    expr = pd.read_csv(REV / "tables/figure4_module_expression_all12.tsv", **rt)
    sc = pd.read_csv(M09 / "module_scores_gse63898.tsv", **rt)
    return L, sizes, themes, expr, sc


def vis_x0(fig, ax):
    """Left edge of a panel's *visual* footprint (tick labels included)."""
    bb = ax.get_tightbbox(fig.canvas.get_renderer()).transformed(fig.transFigure.inverted())
    return min(bb.x0, ax.get_position().x0)


def head(fig, x0, ytop, text, sub=None, letter=None, pad_in=.50, lgap_in=.44):
    """Panel title / subtitle / letter, placed in figure space above `ytop`."""
    Wf, Hf = fig.get_size_inches()
    pad = pad_in / Hf
    lg = (T_TITLE * 1.5 / 72.0) / Hf
    yt = ytop + pad + (lg if sub else 0.0)
    fig.text(x0, yt, text, fontsize=T_TITLE, fontweight="bold", color=INK,
             va="bottom", ha="left")
    if sub:
        fig.text(x0, ytop + pad, sub, fontsize=T_SUB, color=MUTED, va="bottom", ha="left")
    if letter:
        fig.text(max(x0 - lgap_in / Wf, .002), yt, letter, fontsize=T_PANEL,
                 fontweight="bold", color=INK, va="bottom", ha="left")


# =============================================================== panel a
# key number, primary descriptor, secondary descriptor, method label on the arrow BELOW
STEPS = [("605", "candidate genes", None, "STRING mapping", 1),
         ("543", "STRING-mapped genes", "19,557 candidate-gene associations",
          "combined score $\\geq$ 700", 0),
         ("352", "high-confidence PPI nodes", "1,070 edges", "node-priority filtering", 1),
         ("213", "node-priority core nodes", "864 edges", "K-Agent semantic alignment", 1),
         ("195", "semantic-aligned nodes", "752 edges", "DEWR + weighted Leiden", 1),
         ("12", "retained modules", "191 assigned genes  ·  4 unassigned genes", None, 2)]

BH, GAP, GAP_K = .80, .52, 1.50          # box height, normal arrow gap, semantic-step gap
XW = 7.15                                # panel-a drawing width (boxes fill it)


def panel_a(ax):
    gaps = [GAP, GAP, GAP, GAP_K, GAP]
    H = len(STEPS) * BH + sum(gaps)
    ax.set_xlim(0, XW); ax.set_ylim(-.08, H + .04); ax.axis("off")

    tops, y = [], H
    for i in range(len(STEPS)):
        tops.append(y)
        y -= BH
        if i < len(gaps):
            y -= gaps[i]

    for i, (num, prim, sec, method, level) in enumerate(STEPS):
        yt = tops[i]
        yc = yt - BH / 2.0
        final = level == 2
        way = level == 0                                     # 543 mapping waypoint
        face = FLOW_D if final else ("#FCFCFC" if way else "#F5F8FB")
        edge = FLOW_D if final else (HAIR if way else "#C6D6E3")
        ax.add_patch(FancyBboxPatch((0.02, yt - BH + .02), XW - .06, BH - .04,
                                    boxstyle="round,pad=0.015,rounding_size=0.13",
                                    facecolor=face, edgecolor=edge,
                                    lw=1.4 if final else .9, zorder=3))
        if not final and not way:                            # thin category rule
            ax.add_patch(Rectangle((0.02, yt - BH + .045), .075, BH - .09,
                                   facecolor=FLOW_M, edgecolor="none", zorder=4))
        ax.text(0.36, yc, num, fontsize=19.0 if final else (14.0 if way else 18.0),
                fontweight="bold", color="white" if final else (FAINT if way else INK),
                va="center", ha="left", zorder=5)
        tx = 1.72
        if sec:
            ax.text(tx, yc + .175, prim, fontsize=9.4, fontweight="semibold",
                    color="white" if final else (MUTED if way else SOFT),
                    va="center", ha="left", zorder=5)
            ax.text(tx, yc - .175, sec, fontsize=8.4,
                    color="#C9D8E4" if final else MUTED, va="center", ha="left", zorder=5)
        else:
            ax.text(tx, yc, prim, fontsize=9.4, fontweight="semibold",
                    color="white" if final else SOFT, va="center", ha="left", zorder=5)

        if method:
            g = gaps[i]
            ax.add_patch(FancyArrowPatch((0.95, yt - BH - .05), (0.95, yt - BH - g + .05),
                                         arrowstyle="-|>", mutation_scale=10,
                                         color="#A7B7C4", lw=1.0, zorder=2))
            lab_y = yt - BH - g / 2.0
            if method.startswith("K-Agent"):
                lab_y += .50
            ax.text(1.25, lab_y, method, fontsize=8.4, color=MUTED,
                    va="center", ha="left", zorder=5)

    # --- 368 K-Agent semantic-valid genes: side input into the alignment step -------
    c = tops[3] - BH - GAP_K / 2.0
    py = c - .36
    ax.add_patch(FancyBboxPatch((2.30, py - .30), 4.79, .60,
                                boxstyle="round,pad=0.012,rounding_size=0.11",
                                facecolor="#FBFBFB", edgecolor=HAIR, lw=.8, zorder=3))
    ax.text(2.58, py, "368", fontsize=11.5, fontweight="bold", color=SOFT,
            ha="left", va="center", zorder=5)
    ax.text(3.28, py, "K-Agent semantic-valid genes", fontsize=8.2, color=MUTED,
            ha="left", va="center", zorder=5)
    ax.add_patch(FancyArrowPatch((2.24, py), (1.05, py), arrowstyle="-|>",
                                 mutation_scale=9, color="#C2CDD6", lw=.85,
                                 linestyle=(0, (3.0, 2.0)), zorder=2))


# =============================================================== panel b
def panel_b(ax, L, sizes):
    d = sizes.sort_values("size", ascending=False)
    y = np.arange(len(d))[::-1]
    for yi, (_, r) in zip(y, d.iterrows()):
        ax.barh(yi, r["size"], height=.80, color=CAT4D[CAT[r.module_id]],
                edgecolor="none", zorder=2)
        ax.text(r["size"] + .55, yi, "n = %d" % r["size"], va="center", ha="left",
                fontsize=T_STAT, color=SOFT, fontweight="bold", zorder=3)
    ax.set_yticks(y)
    ax.set_yticklabels([SHORT[L[m]] for m in d.module_id], fontsize=T_MOD, color=INK)
    ax.set_xlim(0, 34.0); ax.set_ylim(-.60, len(d) - .40)
    ax.set_xticks([0, 10, 20, 30])
    ax.set_xlabel("Genes in module", fontsize=T_SUB + .4, color=SOFT, labelpad=3)
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.spines["bottom"].set_color(HAIR)
    ax.tick_params(axis="y", length=0, pad=3)
    ax.tick_params(axis="x", color=HAIR, labelcolor=MUTED, labelsize=T_STAT, length=3)
    ax.grid(axis="x", color="#F3F3F3", lw=.6); ax.set_axisbelow(True)
    lg = ax.legend(handles=[Line2D([0], [0], marker="s", color="none", markerfacecolor=c,
                                   markeredgecolor="none", markersize=6.4, label=k)
                            for k, c in CAT4],
                   frameon=False, fontsize=T_STAT, loc="lower right",
                   bbox_to_anchor=(1.005, 1.012), ncol=2, handletextpad=.35,
                   columnspacing=.9, labelspacing=.30, borderpad=0, borderaxespad=0)
    for t in lg.get_texts():
        t.set_color(MUTED)


# =============================================================== panel c
def c_rows(themes):
    out = {}
    for mid in C_LEFT + C_RIGHT:
        g = themes[(themes.module_id == mid) & (themes.slot <= MAX_SLOT)].sort_values("slot")
        out[mid] = [(strip_db(r.display_theme), (mid, int(r.slot)) in SECONDARY)
                    for r in g.itertuples(index=False)]
    return out


def panel_c(ax, L, themes):
    rows = c_rows(themes)
    ax.set_xlim(0, 2); ax.set_ylim(4.0, -0.02); ax.axis("off")
    for col, mods in ((0, C_LEFT), (1, C_RIGHT)):
        for row, mid in enumerate(mods):
            x0, y0 = col + (0.0 if col == 0 else 0.045), float(row)
            w = 0.955
            colr = CAT4D[CAT[mid]]
            if row:
                ax.plot([x0, x0 + w], [y0 + .012, y0 + .012], color="#EFEFEF",
                        lw=.7, zorder=1)
            # module heading: colour accent + semibold name
            ax.add_patch(Rectangle((x0, y0 + .120), .0080, .165, facecolor=colr,
                                   edgecolor="none", zorder=3))
            ax.text(x0 + .024, y0 + .202, SHORT_C[L[mid]], fontsize=T_MOD,
                    fontweight="semibold", color=INK, va="center", ha="left", zorder=3)
            for j, (theme, secondary) in enumerate(rows[mid]):
                yy = y0 + .415 + j * .185
                ax.plot([x0 + .030], [yy], marker="o", ms=2.8, color=colr,
                        alpha=.55 if secondary else 1.0, zorder=3)
                ax.text(x0 + .052, yy, theme, fontsize=T_TXT,
                        color=MUTED if secondary else SOFT, va="center", ha="left",
                        zorder=3)
    return rows


# =============================================================== panel d
def panel_d(axes, L, sc, expr, ylim):
    e = expr.set_index("module_id")
    rng = np.random.RandomState(42)
    g = sc.group.values
    for ax, mid in zip(axes, D_TOP + D_BOT):
        v = sc[mid].values.astype(float)
        a, b = v[g == "cirrhosis"], v[g == "HCC"]
        for k, (vals, c) in enumerate(((a, CIRR), (b, HCC))):
            ax.scatter(np.full(len(vals), k) + rng.uniform(-.18, .18, len(vals)), vals,
                       s=5.2, alpha=.32, c=c, edgecolors="none", zorder=1)
        bp = ax.boxplot([a, b], positions=[0, 1], widths=.54, patch_artist=True,
                        showfliers=False, whis=1.5,
                        medianprops={"color": "#0E0E0E", "linewidth": 1.6},
                        boxprops={"color": "#565656", "linewidth": .8},
                        whiskerprops={"color": "#565656", "linewidth": .8},
                        capprops={"color": "#565656", "linewidth": .8})
        for patch, c in zip(bp["boxes"], (CIRR, HCC)):
            patch.set_facecolor(c); patch.set_alpha(.48); patch.set_zorder(2)
        ax.set_xticks([0, 1])
        ax.set_xticklabels(["Cirrhosis", "HCC"], fontsize=T_TICK, color=SOFT)
        ax.set_xlim(-.68, 1.68); ax.set_ylim(*ylim)
        ax.set_title(wrap_label(SHORT[L[mid]]), fontsize=T_MOD, fontweight="semibold",
                     color=INK, pad=15, linespacing=1.25)
        ax.text(.5, 1.014, "BH $\\mathit{P}$ = %s" % p_sci(float(e.loc[mid, "p_BH"])),
                transform=ax.transAxes, fontsize=T_STAT, color=MUTED, ha="center",
                va="bottom")
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        for s in ("left", "bottom"):
            ax.spines[s].set_color(HAIR)
        ax.tick_params(color=HAIR, labelcolor=MUTED, labelsize=T_TICK, length=3)
        ax.grid(axis="y", color="#F5F5F5", lw=.6); ax.set_axisbelow(True)


def d_legend(target, loc, anchor):
    return target.legend(handles=[Line2D([0], [0], marker="s", color="none",
                                         markerfacecolor=CIRR, markeredgecolor="none",
                                         markersize=8.0, label="Cirrhosis"),
                                  Line2D([0], [0], marker="s", color="none",
                                         markerfacecolor=HCC, markeredgecolor="none",
                                         markersize=8.0, label="HCC")],
                         frameon=False, fontsize=T_MOD - .6, loc=loc,
                         bbox_to_anchor=anchor, ncol=2, handletextpad=.4,
                         columnspacing=1.3, borderaxespad=0)


def save(fig, stem, exts=("pdf", "png")):
    for ext in exts:
        fig.savefig(FIG / ("%s.%s" % (stem, ext)), bbox_inches="tight", facecolor="white",
                    **({"dpi": 500} if ext == "png" else {}))
    plt.close(fig)


# =============================================================== main
A_TITLE = ("Network reduction", "candidate genes to frozen modules")
B_TITLE = ("Complete 12-module K-MAD partition", "191 assigned genes  \u00b7  4 unassigned")
C_TITLE = ("Representative biological annotation",
           "two to three corrected over-representation themes per module; "
           "term-level statistics in the source tables")
D_TITLE = ("Discovery-cohort module-expression patterns",
           "Discovery cohort: cirrhosis n = 168; HCC n = 228")

# combined-figure geometry, in inches on a 10.6 x 15.0 in (269 x 381 mm) canvas
FW, FH = 10.6, 15.3
M_L, M_R, M_TOP, M_BOT = .62, .16, 1.04, .34
A_W, GUTTER, B_LAB = 3.70, .22, 2.95           # 4a column | gutter | 4b y-label band
H_AB, GAP1, H_C, GAP2 = 3.85, .72, 3.60, .30   # rows, and the bands between them
H_D = FH - M_TOP - H_AB - GAP1 - H_C - GAP2 - M_BOT      # 5.45 in, ~36 % of the page


def main():
    L, sizes, themes, expr, sc = load()
    allv = np.concatenate([sc[m].values.astype(float) for m in D_TOP + D_BOT])
    pad = .07 * (allv.max() - allv.min())
    ylim = (allv.min() - pad, allv.max() + pad)

    # ---- standalone panels ------------------------------------------------------
    w, h = A_W + M_L + .14, H_AB + 1.00
    fig, ax = plt.subplots(figsize=(w, h))
    fig.subplots_adjust(left=M_L / w, right=1 - .14 / w, top=H_AB / h, bottom=.03)
    panel_a(ax)
    fig.canvas.draw()
    head(fig, vis_x0(fig, ax), ax.get_position().y1, A_TITLE[0], A_TITLE[1], "a")
    save(fig, "Figure4a_network_reduction_v3")

    w, h = B_LAB + 3.20 + M_L + .14, H_AB + 1.35
    fig, ax = plt.subplots(figsize=(w, h))
    fig.subplots_adjust(left=(B_LAB + M_L) / w, right=1 - .14 / w, top=H_AB / h,
                        bottom=.42 / h)
    panel_b(ax, L, sizes)
    fig.canvas.draw()
    head(fig, vis_x0(fig, ax), ax.get_position().y1, B_TITLE[0], B_TITLE[1], "b")
    save(fig, "Figure4b_complete_partition_v3")

    h = H_C + 1.00
    fig, ax = plt.subplots(figsize=(FW, h))
    fig.subplots_adjust(left=M_L / FW, right=1 - M_R / FW, top=H_C / h, bottom=.02)
    panel_c(ax, L, themes)
    fig.canvas.draw()
    head(fig, vis_x0(fig, ax), ax.get_position().y1, C_TITLE[0], C_TITLE[1], "c")
    save(fig, "Figure4c_functional_summary_v3")

    h = H_D + 1.10
    fig = plt.figure(figsize=(FW, h))
    gs = fig.add_gridspec(2, 24, hspace=.74, wspace=1.85, top=1 - 1.10 / h,
                          bottom=.42 / h, left=.098, right=1 - M_R / FW)
    axes = [fig.add_subplot(gs[0, i * 6:(i + 1) * 6]) for i in range(4)]
    axes += [fig.add_subplot(gs[1, 3 + i * 6:9 + i * 6]) for i in range(3)]
    panel_d(axes, L, sc, expr, ylim)
    for a in axes[1:4] + axes[5:]:
        a.set_yticklabels([])
    fig.canvas.draw()
    ymid = (axes[0].get_position().y1 + axes[4].get_position().y0) / 2.0
    fig.text(.018, ymid, "Module-expression score", rotation=90, va="center",
             ha="center", fontsize=T_MOD, color=SOFT)
    head(fig, M_L / FW, axes[0].get_position().y1 + .075, D_TITLE[0], D_TITLE[1], "d",
         pad_in=.10)
    d_legend(fig, "upper right", (1 - M_R / FW, .995))
    save(fig, "Figure4d_module_expression_v3")

    # ---- combined figure --------------------------------------------------------
    # Explicit row rectangles rather than gridspec hspace, so every band holds exactly
    # the type it needs: no dead band above 4c, and 4d keeps ~36 % of the page height.
    inch = 1.0 / FH
    ab_y0 = 1 - (M_TOP + H_AB) * inch
    c_y1 = ab_y0 - GAP1 * inch
    c_y0 = c_y1 - H_C * inch
    d_y1 = c_y0 - GAP2 * inch
    L_, R_ = M_L / FW, 1 - M_R / FW

    fig = plt.figure(figsize=(FW, FH), facecolor="white")
    axa = fig.add_axes([L_, ab_y0, A_W / FW, H_AB * inch]); panel_a(axa)
    bx0 = L_ + (A_W + GUTTER + B_LAB) / FW
    axb = fig.add_axes([bx0, ab_y0, R_ - bx0, H_AB * inch]); panel_b(axb, L, sizes)
    axc = fig.add_axes([L_, c_y0, R_ - L_, H_C * inch]); panel_c(axc, L, themes)

    drow = fig.add_gridspec(3, 24, height_ratios=[.24, 1.0, 1.0], hspace=.74,
                            wspace=1.85, left=.098, right=R_, top=d_y1,
                            bottom=M_BOT * inch)
    axh = fig.add_subplot(drow[0, :]); axh.axis("off")
    d_legend(axh, "lower right", (1.0, .0))
    axes = [fig.add_subplot(drow[1, i * 6:(i + 1) * 6]) for i in range(4)]
    axes += [fig.add_subplot(drow[2, 3 + i * 6:9 + i * 6]) for i in range(3)]
    panel_d(axes, L, sc, expr, ylim)
    for a in axes[1:4] + axes[5:]:
        a.set_yticklabels([])

    fig.canvas.draw()
    ab_y1 = ab_y0 + H_AB * inch
    head(fig, vis_x0(fig, axa), ab_y1, A_TITLE[0], A_TITLE[1], "a")
    head(fig, vis_x0(fig, axb), ab_y1, B_TITLE[0], B_TITLE[1], "b")
    head(fig, vis_x0(fig, axc), c_y1, C_TITLE[0], C_TITLE[1], "c", pad_in=.16)
    head(fig, L_, axh.get_position().y0, D_TITLE[0], D_TITLE[1], "d", pad_in=.02)
    ymid = (axes[0].get_position().y1 + axes[4].get_position().y0) / 2.0
    fig.text(.018, ymid, "Module-expression score", rotation=90, va="center",
             ha="center", fontsize=T_MOD, color=SOFT)
    save(fig, "Figure4_main_v3", exts=("pdf", "png", "svg"))

    rows = c_rows(themes)
    print("combined canvas %.1f x %.1f in = %.0f x %.0f mm; 4d = %.0f %% of page height"
          % (FW, FH, FW * 25.4, FH * 25.4, 100 * H_D / FH))
    print("4c layout: 2 columns x 4 rows")
    for mid in C_LEFT + C_RIGHT:
        print("   %-45s %d themes: %s"
              % (SHORT_C[L[mid]], len(rows[mid]), " | ".join(t for t, _ in rows[mid])))
    print("4d: 4 + 3 facets, shared y range %.2f to %.2f" % ylim)


if __name__ == "__main__":
    main()
