#!/usr/bin/env python3
"""Figure 4 - v4: panel 4c rebuilt as a compact 8 x 3 functional annotation matrix.

VISUAL REVISION ONLY.

Panels 4a / 4b / 4d are drawn by importing the frozen Figure 4 v3 builder and calling its
own panel functions, so their content and construction are unchanged; only the point sizes
are scaled uniformly with the larger canvas (the printed sizes at a 180 mm page width are
identical to v3).  Panel 4c is redesigned here.

No enrichment, differential expression, STRING filtering, node-priority filtering, DEWR,
Leiden, module scoring or hypothesis test is run.  Every number is read at run time from
the already audited / corrected frozen tables.  Nothing outside figure4_final_v4/ is
written.
"""
# --- K-MAD release: project-root resolution (added during packaging) -----------
import os as _os
PROJECT_ROOT = _os.environ.get(
    'KMAD_PROJECT_ROOT',
    _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')))
# -------------------------------------------------------------------------------

import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colorbar import ColorbarBase
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.patches import FancyBboxPatch, Rectangle

V3S = Path(PROJECT_ROOT + "/bib-kmad/revision_figures"
           "/figure4_final_v3/scripts")
sys.path.insert(0, str(V3S))
import build_figure4_v3 as V3                                    # noqa: E402

OUT = Path(__file__).resolve().parent.parent
FIG = OUT / "figures"

# ---------------------------------------------------------------- canvas + type scale
# The v4 canvas is wider than v3 (11.6 in vs 10.6 in) because panel 4c is now a tile
# matrix.  Every v3 point size is scaled by the same factor, so after reduction to a
# 180 mm journal page width the printed point sizes are exactly those of Figure 4 v3.
S = 11.6 / 10.6
for _k in ("T_PANEL", "T_TITLE", "T_SUB", "T_MOD", "T_TXT", "T_STAT", "T_TICK"):
    setattr(V3, _k, getattr(V3, _k) * S)

INK, SOFT, MUTED, HAIR = V3.INK, V3.SOFT, V3.MUTED, V3.HAIR

# 4c rows: the 8 representative modules, top to bottom
C_MODS = ["seed42_r1_5_module_03",   # Cell-cycle execution
          "seed42_r1_5_module_01",   # CYP/xenobiotic detoxification
          "seed42_r1_5_module_07",   # Amino acid/one-carbon/tryptophan metabolism
          "seed42_r1_5_module_10",   # Bile acid/sterol transport
          "seed42_r1_5_module_09",   # Lipoprotein/cholesterol remodeling
          "seed42_r1_5_module_02",   # Chemokine recruitment
          "seed42_r1_5_module_04",   # Stress-responsive transcription
          "seed42_r1_5_module_05"]   # ECM/fibrosis/invasion
MAX_SLOT = 3          # ECM slot 4 ("Extracellular structure organization") is not drawn

DB = {"GO_BP": ("GO BP", "#7FA368"),
      "KEGG": ("KEGG", "#5B8FB4"),
      "Hallmark": ("Hallmark", "#C4756C")}

# Significance colour scale: neutral light -> dark.  Categorical hue is reserved for the
# source-database strip, so the fill never competes with it.
CMAP = LinearSegmentedColormap.from_list(
    "sig", ["#FBFCFC", "#E2E7EA", "#B3BEC6", "#7C8B96", "#4A5A66", "#26333C"])
VMIN, VMAX = 0.0, 22.0
NORM = Normalize(VMIN, VMAX)
LIGHT_ON_DARK = 9.0           # -log10 BH P above which tile text is set in white

# Shortened display labels for the tiles.  Each is a shortening of the frozen
# `display_theme` string in figure4c_displayed_themes.tsv (words dropped or the trailing
# database qualifier removed, never words added).  QC asserts the containment.
SHORT_THEME = {
    ("seed42_r1_5_module_03", 1): "Mitotic cell-cycle\nprogression",
    ("seed42_r1_5_module_03", 2): "Cell cycle",
    ("seed42_r1_5_module_03", 3): "Spindle assembly\ncheckpoint",
    ("seed42_r1_5_module_01", 1): "Cytochrome P450\nxenobiotic metabolism",
    ("seed42_r1_5_module_01", 2): "Epoxygenase /\narachidonic acid pathway",
    ("seed42_r1_5_module_01", 3): "Xenobiotic metabolism",
    ("seed42_r1_5_module_07", 1): "Glutamate / dicarboxylic\nacid metabolism",
    ("seed42_r1_5_module_07", 2): "Cysteine, methionine,\nglycine/serine metabolism",
    ("seed42_r1_5_module_07", 3): "Kynurenine / tryptophan\ncatabolism",
    ("seed42_r1_5_module_10", 1): "Cholesterol and sterol\nmetabolism",
    ("seed42_r1_5_module_10", 2): "Bile secretion, primary\nbile-acid biosynthesis",
    ("seed42_r1_5_module_10", 3): "Bile acid and bile salt\ntransport",
    ("seed42_r1_5_module_09", 1): "Cholesterol metabolism",
    ("seed42_r1_5_module_09", 2): "Lipoprotein particle\nremodeling",
    ("seed42_r1_5_module_02", 1): "Chemokine-mediated\nsignalling",
    ("seed42_r1_5_module_02", 2): "Chemokine / cytokine\nreceptor signalling",
    ("seed42_r1_5_module_02", 3): "Inflammatory response",
    ("seed42_r1_5_module_04", 1): "TNF-alpha / NF-kB\nsignalling",
    ("seed42_r1_5_module_04", 2): "Positive regulation\nof transcription",
    ("seed42_r1_5_module_04", 3): "Stress-response\nsignalling",
    ("seed42_r1_5_module_05", 1): "TGF-beta signalling",
    ("seed42_r1_5_module_05", 2): "Fibrinolysis regulation",
    ("seed42_r1_5_module_05", 3): "Coagulation /\nangiogenesis",
}

T_TILE = 9.0 * S       # tile theme label      -> 6.0 pt at a 180 mm page width
T_TILEP = 7.8 * S      # tile BH P value        -> 5.2 pt
T_HDR = 9.4 * S        # "Theme 1 / 2 / 3" column headers

C_TITLE = ("Representative biological annotation",
           "Representative corrected over-representation themes per module")


def bh_text(p):
    """Compact BH-adjusted P label for a tile."""
    if p >= 0.01:
        return "BH $\\mathit{P}$ = %.3f" % p
    return "BH $\\mathit{P}$ = %s" % V3.p_sci(p)


def c_cells(themes):
    """(module_id, slot) -> (short label, BH P, source database), from the frozen table."""
    cells = {}
    for mid in C_MODS:
        g = themes[(themes.module_id == mid) & (themes.slot <= MAX_SLOT)].sort_values("slot")
        for r in g.itertuples(index=False):
            cells[(mid, int(r.slot))] = (SHORT_THEME[(mid, int(r.slot))],
                                         float(r.p_BH), r.source_database)
    return cells


# =============================================================== panel 4c
NX1, MX0, MX1 = .205, .218, .885          # name column edge | matrix left | matrix right
HDR = .052                                # column-header band, axes fraction


def panel_c(ax, L, themes):
    cells = c_cells(themes)
    ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis("off")
    colw = (MX1 - MX0) / 3.0
    top = 1.0 - HDR
    rowh = top / len(C_MODS)
    padx, pady = .006, .0075

    for j in range(3):
        ax.text(MX0 + (j + .5) * colw, top + .014, "Theme %d" % (j + 1),
                fontsize=T_HDR, fontweight="semibold", color=MUTED,
                ha="center", va="bottom")

    for i, mid in enumerate(C_MODS):
        y1 = top - i * rowh
        y0 = y1 - rowh
        ax.text(NX1, (y0 + y1) / 2.0, V3.wrap_label(V3.SHORT[L[mid]], 22, lines=1),
                fontsize=V3.T_MOD, fontweight="semibold", color=INK,
                ha="right", va="center", linespacing=1.22)
        for j in range(3):
            cell = cells.get((mid, j + 1))
            if cell is None:                      # intentionally blank (see summary)
                continue
            label, p, db = cell
            x0 = MX0 + j * colw + padx
            x1 = MX0 + (j + 1) * colw - padx
            b0, b1 = y0 + pady, y1 - pady
            val = -np.log10(p)
            fill = CMAP(NORM(val))
            dark = val > LIGHT_ON_DARK
            fg = "#FFFFFF" if dark else INK
            fgp = "#DDE3E7" if dark else MUTED
            ax.add_patch(FancyBboxPatch((x0, b0), x1 - x0, b1 - b0,
                                        boxstyle="round,pad=0,rounding_size=0.006",
                                        facecolor=fill, edgecolor="#DBE1E5",
                                        lw=.7, zorder=2))
            # source-database strip on the tile's leading edge
            ax.add_patch(Rectangle((x0, b0), .0042, b1 - b0, facecolor=DB[db][1],
                                   edgecolor="none", zorder=3))
            ylab = .635 if "\n" in label else .575
            ax.text((x0 + x1) / 2.0 + .004, b0 + ylab * (b1 - b0), label,
                    fontsize=T_TILE, color=fg, ha="center", va="center",
                    linespacing=1.18, zorder=4)
            ax.text((x0 + x1) / 2.0 + .004, b0 + .155 * (b1 - b0), bh_text(p),
                    fontsize=T_TILEP, color=fgp, ha="center", va="center", zorder=4)

    # source-database key, right-aligned on the panel's subtitle line
    cw = V3.T_SUB * .55 / 72.0 / (ax.get_window_extent().width / ax.figure.dpi)
    items = [(DB[d][0], DB[d][1]) for d in ("GO_BP", "KEGG", "Hallmark")]
    wid = [.010 + .007 + len(n) * cw for n, _ in items]
    block = sum(wid) + .020 * (len(items) - 1)
    x = 1.0 - block
    ky = 1.0 + .175 / (ax.get_window_extent().height / ax.figure.dpi)
    ax.text(x - .014, ky, "Source:", fontsize=V3.T_SUB, color=MUTED, ha="right",
            va="center", transform=ax.transAxes, clip_on=False)
    for (name, col), w in zip(items, wid):
        ax.add_patch(Rectangle((x, ky - .0068), .010, .0136, facecolor=col,
                               edgecolor="none", transform=ax.transAxes,
                               clip_on=False, zorder=5))
        ax.text(x + .017, ky, name, fontsize=V3.T_SUB, color=MUTED, ha="left",
                va="center", transform=ax.transAxes, clip_on=False)
        x += w + .020
    return cells


def colorbar(fig, rect):
    """Vertical -log10(BH P) key; `rect` is the 4c panel rectangle in figure coords."""
    x0, y0, w, h = rect
    cax = fig.add_axes([x0 + w * .906, y0 + h * .20, w * .0155, h * .58])
    cb = ColorbarBase(cax, cmap=CMAP, norm=NORM, orientation="vertical",
                      ticks=[0, 5, 10, 15, 20])
    cb.outline.set_edgecolor(HAIR); cb.outline.set_linewidth(.6)
    cax.tick_params(length=2.4, color=HAIR, labelcolor=MUTED, labelsize=V3.T_STAT, pad=2)
    cax.set_ylabel("$-$log$_{10}$(BH-adjusted $\\mathit{P}$)", fontsize=V3.T_SUB,
                   color=SOFT, labelpad=6)
    cax.yaxis.set_label_position("right")
    return cax


# =============================================================== geometry
FW = 11.6
M_L, M_R, M_TOP, M_BOT = .62 * S, .16 * S, 1.04 * S, .34 * S
A_W, GUTTER, B_LAB = 3.70 * S, .22 * S, 2.95 * S
H_AB, GAP1, GAP2 = 4.00, .72 * S, .30 * S
H_C = 4.98
H_D = 5.45
FH = M_TOP + H_AB + GAP1 + H_C + GAP2 + H_D + M_BOT


def save(fig, stem):
    for ext in ("pdf", "png", "svg"):
        fig.savefig(FIG / ("%s.%s" % (stem, ext)), bbox_inches="tight",
                    facecolor="white", **({"dpi": 450} if ext == "png" else {}))
    plt.close(fig)


def build_c_axes(fig, rect, L, themes):
    ax = fig.add_axes(rect)
    cells = panel_c(ax, L, themes)
    colorbar(fig, rect)
    return ax, cells


def main():
    L, sizes, themes, expr, sc = V3.load()
    allv = np.concatenate([sc[m].values.astype(float) for m in V3.D_TOP + V3.D_BOT])
    pad = .07 * (allv.max() - allv.min())
    ylim = (allv.min() - pad, allv.max() + pad)

    # ---- standalone panel 4c ----------------------------------------------------
    h = H_C + 1.05 * S
    fig = plt.figure(figsize=(FW, h), facecolor="white")
    rect = [M_L / FW, .03, 1 - (M_L + M_R) / FW, H_C / h]
    ax, _ = build_c_axes(fig, rect, L, themes)
    fig.canvas.draw()
    V3.head(fig, M_L / FW, rect[1] + rect[3], C_TITLE[0], C_TITLE[1], "c",
            pad_in=.46 * S)
    save(fig, "Figure4c_heatmap_withP")

    # ---- combined figure --------------------------------------------------------
    inch = 1.0 / FH
    ab_y0 = 1 - (M_TOP + H_AB) * inch
    c_y1 = ab_y0 - GAP1 * inch
    c_y0 = c_y1 - H_C * inch
    d_y1 = c_y0 - GAP2 * inch
    L_, R_ = M_L / FW, 1 - M_R / FW

    fig = plt.figure(figsize=(FW, FH), facecolor="white")
    axa = fig.add_axes([L_, ab_y0, A_W / FW, H_AB * inch])
    V3.panel_a(axa)
    for t in axa.texts:                       # panel 4a uses literal point sizes
        t.set_fontsize(t.get_fontsize() * S)
    bx0 = L_ + (A_W + GUTTER + B_LAB) / FW
    axb = fig.add_axes([bx0, ab_y0, R_ - bx0, H_AB * inch])
    V3.panel_b(axb, L, sizes)
    axc, cells = build_c_axes(fig, [L_, c_y0, R_ - L_, H_C * inch], L, themes)

    drow = fig.add_gridspec(3, 24, height_ratios=[.24, 1.0, 1.0], hspace=.74,
                            wspace=1.85, left=.098, right=R_, top=d_y1,
                            bottom=M_BOT * inch)
    axh = fig.add_subplot(drow[0, :]); axh.axis("off")
    V3.d_legend(axh, "lower right", (1.0, .0))
    axes = [fig.add_subplot(drow[1, i * 6:(i + 1) * 6]) for i in range(4)]
    axes += [fig.add_subplot(drow[2, 3 + i * 6:9 + i * 6]) for i in range(3)]
    V3.panel_d(axes, L, sc, expr, ylim)
    for a in axes[1:4] + axes[5:]:
        a.set_yticklabels([])

    fig.canvas.draw()
    ab_y1 = ab_y0 + H_AB * inch
    V3.head(fig, V3.vis_x0(fig, axa), ab_y1, *V3.A_TITLE, letter="a", pad_in=.50 * S)
    V3.head(fig, V3.vis_x0(fig, axb), ab_y1, *V3.B_TITLE, letter="b", pad_in=.50 * S)
    V3.head(fig, L_, c_y1, C_TITLE[0], C_TITLE[1], "c", pad_in=.16 * S)
    V3.head(fig, L_, axh.get_position().y0, *V3.D_TITLE, letter="d", pad_in=.02)
    ymid = (axes[0].get_position().y1 + axes[4].get_position().y0) / 2.0
    fig.text(.018, ymid, "Module-expression score", rotation=90, va="center",
             ha="center", fontsize=V3.T_MOD, color=SOFT)
    save(fig, "Figure4_main_v4_withP")

    print("canvas %.2f x %.2f in (%.0f x %.0f mm); aspect %.3f"
          % (FW, FH, FW * 25.4, FH * 25.4, FH / FW))
    print("4c matrix: %d rows x 3 columns, %d occupied cells, %d blank"
          % (len(C_MODS), len(cells), 3 * len(C_MODS) - len(cells)))
    for mid in C_MODS:
        got = [(s, cells[(mid, s)][0].replace("\n", " "), cells[(mid, s)][2])
               for s in (1, 2, 3) if (mid, s) in cells]
        print("   %-34s %s" % (V3.SHORT[L[mid]],
                               " | ".join("%s [%s]" % (t, d) for _, t, d in got)))


if __name__ == "__main__":
    main()
