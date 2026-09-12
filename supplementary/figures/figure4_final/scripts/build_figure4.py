#!/usr/bin/env python3
"""Revised main-text Figure 4.

Plotting only. Enrichment is NOT re-run: panels c and d read the audited corrected outputs
import os
from revision_figures/figure4_enrichment_revision/. Frozen module memberships are read-only.
No historical figure or frozen table is overwritten.
"""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

ROOT = Path(os.environ.get("KMAD_PROJECT_ROOT", "."))
REV = ROOT / "bib-kmad/revision_figures/figure4_enrichment_revision"
M09 = ROOT / "bib-kmad/benchmark/revision_minor09"
A6 = (ROOT / "bib-kmad/revision_frozen_benchmark_r1_5_20260901/03_ablation_A0_A6"
             "/source_partitions/A6_full_kmad/all_modules.csv")
LAB = ROOT / "bib-kmad/revision_figures/figure5_cellcycle/module_id_to_final_label.tsv"
OUT = Path(__file__).resolve().parent.parent
FIG, TAB = OUT / "figures", OUT / "tables"
rt = dict(sep="\t", float_precision="round_trip")

INK, MUTED, LINE = "#1A1A1A", "#6E6E6E", "#B0B0B0"
CIRR, HCC = "#66C2E0", "#F26B5B"          # identical to Figure 5c
DB_COLOR = {"GO_BP": "#91AD5A", "KEGG": "#93BED9", "Hallmark": "#EABFBB"}
DB_TAG = {"GO_BP": "G", "KEGG": "K", "Hallmark": "H"}
CAT_COLOR = {"Proliferation / checkpoint": "#C98A84", "Immune / stress": "#8FAE7E",
             "Stromal / epithelial": "#9E8CB8", "Signaling / other": "#C9AE72",
             "Hepatic metabolism": "#6F9EBF"}
CAT = {"seed42_r1_5_module_03": "Proliferation / checkpoint",
       "seed42_r1_5_module_11": "Proliferation / checkpoint",
       "seed42_r1_5_module_02": "Immune / stress", "seed42_r1_5_module_04": "Immune / stress",
       "seed42_r1_5_module_05": "Stromal / epithelial", "seed42_r1_5_module_08": "Stromal / epithelial",
       "seed42_r1_5_module_06": "Signaling / other",
       "seed42_r1_5_module_01": "Hepatic metabolism", "seed42_r1_5_module_07": "Hepatic metabolism",
       "seed42_r1_5_module_09": "Hepatic metabolism", "seed42_r1_5_module_10": "Hepatic metabolism",
       "seed42_r1_5_module_12": "Hepatic metabolism"}
SEQ = LinearSegmentedColormap.from_list("p", ["#FBF9FC", "#DFD6EA", "#B49FCC", "#7E68A0"])

SHORT = {"CYP/xenobiotic detoxification module": "CYP/xenobiotic detoxification",
         "Chemokine recruitment module": "Chemokine recruitment",
         "Cell-cycle execution module": "Cell-cycle execution",
         "Stress-responsive transcription module": "Stress-responsive transcription",
         "ECM/fibrosis/invasion module": "ECM/fibrosis/invasion",
         "GH-IGF/JAK-STAT signaling module": "GH-IGF/JAK-STAT signaling",
         "Amino acid/one-carbon/tryptophan metabolism module": "Amino acid/one-carbon/tryptophan metab.",
         "Epithelial/ductular marker module": "Epithelial/ductular marker",
         "Lipoprotein/cholesterol remodeling module": "Lipoprotein/cholesterol remodeling",
         "Bile acid/sterol transport module": "Bile acid/sterol transport",
         "Checkpoint regulation module": "Checkpoint regulation",
         "Glycerolipid/monoacylglycerol metabolism module": "Glycerolipid/monoacylglycerol metab."}
# Panel 4c modules, in display order. Epithelial/ductular is deliberately absent.
C_MODS = ["seed42_r1_5_module_03", "seed42_r1_5_module_01", "seed42_r1_5_module_07",
          "seed42_r1_5_module_10", "seed42_r1_5_module_09", "seed42_r1_5_module_02",
          "seed42_r1_5_module_04", "seed42_r1_5_module_05"]
# Panel 4d modules
D_MODS = ["seed42_r1_5_module_01", "seed42_r1_5_module_07", "seed42_r1_5_module_10",
          "seed42_r1_5_module_09", "seed42_r1_5_module_02", "seed42_r1_5_module_04",
          "seed42_r1_5_module_05"]

plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "DejaVu Sans"],
    "font.size": 9, "axes.labelsize": 8.6, "axes.labelweight": "bold",
    "xtick.labelsize": 7.8, "ytick.labelsize": 7.8, "pdf.fonttype": 42,
    "ps.fonttype": 42, "svg.fonttype": "none", "mathtext.default": "regular"})


def wrap(name, width):
    """Greedy wrap that treats "/" as a legal break point so compound module names
    never split mid-word."""
    parts = []
    for tok in name.split():
        if len(tok) <= width or "/" not in tok:
            parts.append(tok); continue
        chunk = ""
        for piece in tok.split("/"):
            piece += "/"
            if chunk and len(chunk) + len(piece) > width:
                parts.append(chunk); chunk = piece
            else:
                chunk += piece
        parts.append(chunk.rstrip("/") if not tok.endswith("/") else chunk)
    lines, cur = [], ""
    for tok in parts:
        cand = tok if not cur else (cur + tok if cur.endswith("/") else cur + " " + tok)
        if cur and len(cand) > width:
            lines.append(cur); cur = tok
        else:
            cur = cand
    if cur:
        lines.append(cur)
    return "\n".join(lines)


def p_sci(p):
    e = int(np.floor(np.log10(p)))
    return r"%.1f$\times$10$^{%d}$" % (p / 10.0 ** e, e) if e < -2 else "%.3g" % p


def load():
    part = pd.read_csv(A6, encoding="utf-8-sig")
    lab = pd.read_csv(LAB, **rt)
    L = dict(zip(lab.module_id, lab.authoritative_label))
    size = {r["Module"]: int(r["Num_Genes"]) for _, r in part.iterrows()}
    cand = pd.read_csv(REV / "tables/figure4c_candidate_annotations.tsv", **rt)
    expr = pd.read_csv(REV / "tables/figure4_module_expression_all12.tsv", **rt)
    sc = pd.read_csv(M09 / "module_scores_gse63898.tsv", **rt)
    allt = pd.read_csv(REV / "tables/figure4_enrichment_all12_corrected.tsv", **rt)
    return part, L, size, cand, expr, sc, allt


# ----------------------------------------------------------------- panel a
FLOW = [("605 candidate genes", None),
        ("543 STRING-mapped genes\n19,557 candidate-gene associations", "STRING mapping"),
        ("352 nodes / 1,070 edges\nhigh-confidence candidate PPI", "combined score $\\geq$ 700"),
        ("213 nodes / 864 edges", "node-priority filtering"),
        ("195 nodes / 752 edges\ntopology-supported network", "alignment with 368 K-Agent\nsemantic-valid genes"),
        ("12 retained modules\n191 assigned genes\n4 unassigned genes",
         "DEWR reweighting +\nweighted Leiden clustering")]


def panel_a(ax):
    ax.set_xlim(0, 10); ax.set_ylim(0, 10); ax.axis("off")
    n = len(FLOW)
    top, bot = 9.25, 0.75
    step = (top - bot) / (n - 1)
    for i, (txt, edge) in enumerate(FLOW):
        y = top - i * step
        last = (i == n - 1)
        ax.add_patch(FancyBboxPatch((1.55, y - .40), 6.9, .80,
                     boxstyle="round,pad=0.13,rounding_size=0.10",
                     facecolor="#F3F0F7" if last else "#F6F6F6",
                     edgecolor="#7E68A0" if last else "#C8C8C8",
                     lw=1.0 if last else .7, zorder=2))
        ax.text(5.0, y, txt, ha="center", va="center", fontsize=7.3,
                fontweight="bold" if last else "normal", color=INK, linespacing=1.35, zorder=3)
        if edge:
            ymid = y + step / 2
            ax.add_patch(FancyArrowPatch((5.0, ymid + .30), (5.0, y + .46),
                         arrowstyle="-|>", mutation_scale=9, color="#9A9A9A", lw=.9, zorder=1))
            ax.text(5.22, ymid + .04, edge, ha="left", va="center", fontsize=6.4,
                    color=MUTED, linespacing=1.25, zorder=3)


# ----------------------------------------------------------------- panel b
def panel_b(ax, L, size):
    d = sorted(size.items(), key=lambda kv: -kv[1])
    y = np.arange(len(d))[::-1]
    for yi, (mid, n) in zip(y, d):
        ax.barh(yi, n, height=.66, color=CAT_COLOR[CAT[mid]], edgecolor="white", lw=.6, zorder=2)
        ax.text(n + .55, yi, "n = %d" % n, va="center", fontsize=7.2, color=INK)
    ax.set_yticks(y)
    ax.set_yticklabels([SHORT[L[m]] for m, _ in d], fontsize=7.4)
    ax.set_xlabel("Genes in module")
    ax.set_xlim(0, 36); ax.set_ylim(-.75, len(d) - .25)
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.spines["bottom"].set_color(LINE)
    ax.tick_params(axis="y", length=0); ax.tick_params(axis="x", color=LINE, labelcolor=INK)
    ax.grid(axis="x", color="#EFEFEF", lw=.5); ax.set_axisbelow(True)
    seen, h = [], []
    for mid, _ in d:
        if CAT[mid] not in seen:
            seen.append(CAT[mid])
            h.append(Line2D([0], [0], marker="s", color="none", markerfacecolor=CAT_COLOR[CAT[mid]],
                            markeredgecolor="none", markersize=6, label=CAT[mid]))
    ax.legend(handles=h, frameon=False, fontsize=6.5, loc="lower right", handletextpad=.5,
              labelspacing=.35, borderpad=.2)
    ax.text(1.0, 1.015, "191 assigned genes; 4 network genes unassigned",
            transform=ax.transAxes, fontsize=6.6, color=MUTED, ha="right", va="bottom")


# ----------------------------------------------------------------- panel c
def panel_c(ax, L, cand):
    """Annotation matrix: columns = modules, rows = theme slots. Every cell is ONE exact
    corrected enrichment term; the display theme is a descriptive label and carries no
    synthetic P value."""
    cand = cand[cand.p_BH.notna() & (cand.p_BH.astype(str) != "")].copy()
    cand["p_BH"] = cand.p_BH.astype(float)
    best = cand.sort_values("p_BH").groupby(["module_id", "display_theme"], as_index=False).first()
    cols = []
    for mid in C_MODS:
        g = best[best.module_id == mid].sort_values("p_BH")
        cols.append((mid, list(g.itertuples(index=False))[:4]))
    nrow = max(len(v) for _, v in cols)
    vals = [float(t.p_BH) for _, v in cols for t in v]
    norm = Normalize(0, max(-np.log10(v) for v in vals))
    ax.set_xlim(0, len(cols)); ax.set_ylim(nrow + .05, -1.05); ax.axis("off")
    for j, (mid, terms) in enumerate(cols):
        ax.text(j + .5, -.92, wrap(SHORT[L[mid]], 20), ha="center",
                va="top", fontsize=6.9, fontweight="bold", color=INK, linespacing=1.25)
        for i, t in enumerate(terms):
            p = float(t.p_BH)
            ax.add_patch(FancyBboxPatch((j + .045, i + .06), .91, .88,
                         boxstyle="round,pad=0.0,rounding_size=0.06",
                         facecolor=SEQ(norm(-np.log10(p))), edgecolor="white", lw=1.2, zorder=1))
            dark = -np.log10(p) > .60 * norm.vmax
            tc = "white" if dark else INK
            ax.text(j + .5, i + .40, wrap(t.display_theme, 19),
                    ha="center", va="center", fontsize=6.3, color=tc, linespacing=1.2, zorder=3)
            ax.text(j + .5, i + .79, "%s   BH %s" % (DB_TAG[t.source_database], p_sci(p)),
                    ha="center", va="center", fontsize=5.6,
                    color="white" if dark else MUTED, zorder=3)
    h = [Line2D([0], [0], marker="s", color="none", markerfacecolor=DB_COLOR[d],
                markeredgecolor="none", markersize=6,
                label="%s  %s" % (DB_TAG[d], {"GO_BP": "GO BP", "KEGG": "KEGG",
                                              "Hallmark": "Hallmark"}[d]))
         for d in ("GO_BP", "KEGG", "Hallmark")]
    ax.legend(handles=h, frameon=False, fontsize=6.4, loc="upper left",
              bbox_to_anchor=(0.0, -0.045), ncol=3, handletextpad=.45, columnspacing=1.4)
    ax.text(1.0, -0.045, "cell shade = $-\\log_{10}$(BH-adjusted $\\mathit{P}$) of the exact "
                         "source term; themes are descriptive labels",
            transform=ax.transAxes, fontsize=6.2, color=MUTED, ha="right", va="top")
    return cols


# ----------------------------------------------------------------- panel d
def panel_d(axes, L, sc, expr):
    e = expr.set_index("module_id")
    rng = np.random.RandomState(42)
    for ax, mid in zip(axes, D_MODS):
        v = sc[mid].values.astype(float)
        g = sc.group.values
        a, b = v[g == "cirrhosis"], v[g == "HCC"]
        for k, (vals, c) in enumerate(((a, CIRR), (b, HCC))):
            ax.scatter(np.full(len(vals), k) + rng.uniform(-.19, .19, len(vals)), vals,
                       s=4.0, alpha=.38, c=c, edgecolors="none", zorder=1)
        bp = ax.boxplot([a, b], positions=[0, 1], widths=.55, patch_artist=True,
                        showfliers=False, whis=1.5,
                        medianprops={"color": "black", "linewidth": 1.0},
                        boxprops={"color": "black", "linewidth": .6},
                        whiskerprops={"color": "black", "linewidth": .6},
                        capprops={"color": "black", "linewidth": .6})
        for patch, c in zip(bp["boxes"], (CIRR, HCC)):
            patch.set_facecolor(c); patch.set_alpha(.55); patch.set_zorder(2)
        ax.set_xticks([0, 1]); ax.set_xticklabels(["Cirrhosis", "HCC"], fontsize=7.0)
        ax.set_xlim(-.6, 1.6)
        ax.set_title(SHORT[L[mid]], loc="center", fontsize=7.2, fontweight="bold", pad=12)
        q = float(e.loc[mid, "p_BH"])
        ax.text(.5, 1.005, "BH-adj. $\\mathit{P}$ = %s" % p_sci(q), transform=ax.transAxes,
                fontsize=6.3, color=MUTED, ha="center", va="bottom")
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        for s in ("left", "bottom"):
            ax.spines[s].set_color(LINE)
        ax.tick_params(color=LINE, labelcolor=INK)
        ax.grid(axis="y", color="#F0F0F0", lw=.5); ax.set_axisbelow(True)
    axes[0].set_ylabel("Module-expression score", fontsize=8.0)


def save(fig, stem, exts=("pdf", "png")):
    for ext in exts:
        fig.savefig(FIG / ("%s.%s" % (stem, ext)), bbox_inches="tight", facecolor="white",
                    **({"dpi": 600} if ext == "png" else {}))
    plt.close(fig)


def main():
    part, L, size, cand, expr, sc, allt = load()
    assert len(size) == 12 and sum(size.values()) == 191, (len(size), sum(size.values()))

    fig, ax = plt.subplots(figsize=(4.6, 6.4)); panel_a(ax)
    fig.text(.02, .985, "a", fontsize=13, fontweight="bold", va="top"); save(fig, "Figure4a_network_reduction")

    fig, ax = plt.subplots(figsize=(6.2, 4.6)); panel_b(ax, L, size)
    fig.text(.005, .985, "b", fontsize=13, fontweight="bold", va="top"); save(fig, "Figure4b_complete_partition")

    fig, ax = plt.subplots(figsize=(13.0, 4.4)); rows = panel_c(ax, L, cand)
    fig.text(.005, .985, "c", fontsize=13, fontweight="bold", va="top"); save(fig, "Figure4c_functional_annotation")

    fig, axes = plt.subplots(1, 7, figsize=(15.0, 3.0), sharey=True,
                             gridspec_kw={"wspace": .18})
    panel_d(axes, L, sc, expr)
    fig.text(.005, .985, "d", fontsize=13, fontweight="bold", va="top"); save(fig, "Figure4d_module_expression")

    # ---- combined
    fig = plt.figure(figsize=(16.4, 15.2), facecolor="white")
    gs = fig.add_gridspec(3, 2, width_ratios=[.72, 1.0], height_ratios=[1.06, .74, .58],
                          hspace=.40, wspace=.30, left=.045, right=.985, top=.955, bottom=.045)
    panel_a(fig.add_subplot(gs[0, 0]))
    panel_b(fig.add_subplot(gs[0, 1]), L, size)
    panel_c(fig.add_subplot(gs[1, :]), L, cand)
    sub = gs[2, :].subgridspec(1, 7, wspace=.18)
    axes = [fig.add_subplot(sub[0, i]) for i in range(7)]
    for a in axes[1:]:
        a.sharey(axes[0]) if hasattr(a, "sharey") else None
    panel_d(axes, L, sc, expr)
    for a in axes[1:]:
        a.set_ylim(axes[0].get_ylim()); a.set_yticklabels([])
    fig.text(.045, .972, "a", fontsize=14, fontweight="bold", va="top")
    fig.text(.352, .972, "b", fontsize=14, fontweight="bold", va="top")
    fig.text(.045, .612, "c", fontsize=14, fontweight="bold", va="top")
    fig.text(.045, .258, "d", fontsize=14, fontweight="bold", va="top")
    fig.text(.352, .258, "Discovery-cohort module-expression characterization "
                         "(GSE63898: cirrhosis n = 168, HCC n = 228)",
             fontsize=7.6, color=MUTED, va="top")
    save(fig, "Figure4_main", exts=("pdf", "png", "svg"))

    src = []
    for mid, terms in rows:
        for j, t in enumerate(terms, 1):
            src.append({"panel": "4c", "module_id": mid, "module": L[mid], "slot": j,
                        "display_theme": t.display_theme, "source_database": t.source_database,
                        "exact_source_term": t.exact_source_term, "overlap": t.overlap,
                        "fold_enrichment": t.fold_enrichment, "p_BH": t.p_BH})
    pd.DataFrame(src).to_csv(TAB / "figure4c_displayed_themes.tsv", sep="\t", index=False,
                             float_format="%.17g")
    expr[expr.module_id.isin(D_MODS)].to_csv(TAB / "figure4d_displayed_modules.tsv", sep="\t",
                                             index=False, float_format="%.17g")
    pd.DataFrame([{"module_id": m, "module": L[m], "size": size[m],
                   "category": CAT[m]} for m in sorted(size)]).to_csv(
        TAB / "figure4b_module_sizes.tsv", sep="\t", index=False)
    print("4b: %d modules, %d assigned genes" % (len(size), sum(size.values())))
    print("4c: %d modules, %d displayed themes" % (len(rows), len(src)))
    print("4d: %d modules" % len(D_MODS))


if __name__ == "__main__":
    main()
