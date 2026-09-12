#!/usr/bin/env python3
"""Supplementary descriptive network figure for the frozen DEWR graph.

Sx-a: the 195-node / 752-edge frozen network, nodes coloured by the 12 frozen K-MAD
      modules, edges weighted by W_final.
Sx-b: module-level connectivity map — summed W_final within and between modules.

DESCRIPTIVE ONLY. This is not independent validation, and no statistic is computed here
beyond summing frozen edge weights for display. The graph, its weights and the module
membership are read unchanged from the frozen sources named in
benchmark/revision_minor10/density_null_manifest.json. Node coordinates come from a
spring layout (seed 42) and carry no meaning beyond readability.
"""

import os
from pathlib import Path
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import networkx as nx
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.cm import ScalarMappable
from matplotlib.lines import Line2D

ROOT = Path(os.environ.get("KMAD_PROJECT_ROOT", "."))
M10 = ROOT / "bib-kmad/benchmark/revision_minor10"
OUT = Path(__file__).resolve().parent
LABELS = ROOT / "bib-kmad/revision_figures/figure5_cellcycle/module_id_to_final_label.tsv"

# 12 muted qualitative hues, assigned in fixed module order and never cycled; module
# identity is also carried by a direct label at each module centroid, so identity is
# never colour-alone.
MODULE_COLORS = ["#4C78A8", "#F58518", "#54A24B", "#E45756", "#72B7B2", "#B279A2",
                 "#EECA3B", "#9D755D", "#FF9DA6", "#8C6BB1", "#17BECF", "#BCBD22"]
UNASSIGNED = "#CFCFCF"
SEQ = LinearSegmentedColormap.from_list(
    "kmad_purple", ["#FBF9FC", "#DCD2E8", "#AE96C8", "#78629A", "#4A3663"])

plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "DejaVu Sans"],
    "font.size": 9, "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
    "mathtext.default": "regular",
})


def wrap_module(name, width=17):
    words, lines, cur = name.split(), [], ""
    for w in words:
        cand = w if not cur else cur + " " + w
        if cur and len(cand) > width:
            lines.append(cur); cur = w
        else:
            cur = cand
    if cur:
        lines.append(cur)
    return "\n".join(lines)


def load():
    man = json.load(open(M10 / "density_null_manifest.json"))
    e = pd.read_csv(man["frozen_network"]["path"], encoding="utf-8-sig")
    e = e[e.gene1 != e.gene2]
    e = (e.assign(a=np.minimum(e.gene1, e.gene2), b=np.maximum(e.gene1, e.gene2))
           .groupby(["a", "b"], as_index=False)["W_final"].max())
    G = nx.Graph()
    G.add_weighted_edges_from(e[["a", "b", "W_final"]].values, weight="W_final")
    assert G.number_of_nodes() == man["frozen_network"]["n_nodes"], G.number_of_nodes()
    assert G.number_of_edges() == man["frozen_network"]["n_edges"], G.number_of_edges()

    part = pd.read_csv(man["frozen_module_membership"]["path"], encoding="utf-8-sig")
    lab = dict(zip(*pd.read_csv(LABELS, sep="\t", float_precision="round_trip")[["module_id", "authoritative_label"]].values.T))
    mods, member = [], {}
    for _, r in part.sort_values("Module").iterrows():
        mods.append((r["Module"], lab[r["Module"]]))
        for g in r["Genes"].split(";"):
            member[g] = r["Module"]
    assert len(mods) == 12
    return G, mods, member


def module_layout(G, mods, member):
    """Cosmetic layout only: module centroids on a circle, nodes spring-laid within each
    module. A plain global spring layout collapses this graph into an unreadable blob
    because the modules differ enormously in internal density."""
    order = [m for m, _ in mods]
    ang = np.linspace(0, 2 * np.pi, len(order), endpoint=False) - np.pi / 2
    pos, centers = {}, {}
    for i, m in enumerate(order):
        genes = sorted(g for g in G.nodes() if member.get(g) == m)
        sub = G.subgraph(genes)
        if len(genes) > 2:
            sp = nx.spring_layout(sub, weight="W_final", seed=42, iterations=400)
            P = np.array([sp[g] for g in genes], dtype=float)
        else:
            P = np.array([[.5 * j - .25, 0.0] for j in range(len(genes))])
        P = P - P.mean(axis=0)
        mx = np.abs(P).max()
        rad = .075 * np.sqrt(len(genes)) + .035
        P = P / (mx if mx else 1.0) * rad
        c = np.array([np.cos(ang[i]), np.sin(ang[i])])
        centers[m] = (c, rad, ang[i])
        for g, q in zip(genes, P):
            pos[g] = c + q
    un = sorted(g for g in G.nodes() if member.get(g) is None)
    for j, g in enumerate(un):
        a = 2 * np.pi * j / max(len(un), 1)
        pos[g] = np.array([.12 * np.cos(a), .12 * np.sin(a)])
    return pos, centers


def panel_a(ax, G, mods, member, pos, centers):
    order = [m for m, _ in mods]
    cmap = {m: MODULE_COLORS[i] for i, m in enumerate(order)}
    w = np.array([d["W_final"] for _, _, d in G.edges(data=True)])
    wn = (w - w.min()) / (w.max() - w.min() + 1e-12)

    inter, intra = [], []
    for (u, v, d), s in zip(G.edges(data=True), wn):
        same = member.get(u) is not None and member.get(u) == member.get(v)
        (intra if same else inter).append((u, v, s, member.get(u) if same else None))

    for u, v, s, _ in inter:                       # between-module: very light
        ax.plot(*zip(pos[u], pos[v]), color="#E2E2E2", lw=.28, alpha=.55, zorder=1,
                solid_capstyle="round")
    for u, v, s, m in intra:                       # within-module: visible, W_final-scaled
        ax.plot(*zip(pos[u], pos[v]), color=cmap[m], lw=.35 + 1.5 * s,
                alpha=.30 + .45 * s, zorder=2, solid_capstyle="round")

    deg = dict(G.degree())
    for n in G.nodes():
        m = member.get(n)
        ax.scatter(*pos[n], s=9 + 1.5 * deg[n], color=cmap[m] if m else UNASSIGNED,
                   edgecolor="white", linewidth=.35, zorder=3)

    # one representative gene per module: highest degree in the frozen graph
    for m, label in mods:
        genes = [g for g in G.nodes() if member.get(g) == m]
        rep = max(genes, key=lambda g: (deg[g], g))
        c, rad, a = centers[m]
        inward = -np.array([np.cos(a), np.sin(a)])
        tip = c + inward * (rad + .075)
        ax.annotate(rep, xy=pos[rep], xytext=(tip[0], tip[1]),
                    fontsize=5.5, color="#1A1A1A", ha="center", va="center", zorder=5,
                    fontstyle="italic",
                    arrowprops=dict(arrowstyle="-", color="#BBBBBB", lw=.4,
                                    shrinkA=0, shrinkB=2))
    for m, label in mods:
        c, rad, a = centers[m]
        lp = c + np.array([np.cos(a), np.sin(a)]) * (rad + .105)
        ax.text(lp[0], lp[1], wrap_module(label.replace(" module", "")), fontsize=6.2,
                fontweight="bold", color=cmap[m], ha="center", va="center", zorder=6,
                linespacing=1.15,
                bbox=dict(boxstyle="round,pad=.16", fc="white", ec="none", alpha=.80))
    ax.axis("off")
    ax.set_xlim(-1.52, 1.52)
    ax.set_ylim(-1.46, 1.46)
    ax.set_aspect("equal")
    n_un = sum(1 for n in G.nodes() if member.get(n) is None)
    ax.legend(handles=[Line2D([0], [0], marker="o", color="none", markerfacecolor=UNASSIGNED,
                              markeredgecolor="white", markersize=6,
                              label="unassigned (n = %d)" % n_un)],
              frameon=False, fontsize=6.4, loc="lower left")


def panel_b(ax, G, mods, member, fig):
    order = [m for m, _ in mods]
    idx = {m: i for i, m in enumerate(order)}
    M = np.zeros((12, 12))
    for u, v, d in G.edges(data=True):
        a, b = member.get(u), member.get(v)
        if a is None or b is None:
            continue
        M[idx[a], idx[b]] += d["W_final"]
        if a != b:
            M[idx[b], idx[a]] += d["W_final"]

    im = ax.imshow(M, cmap=SEQ, norm=Normalize(0, M.max()), aspect="equal")
    names = [l.replace(" module", "") for _, l in mods]
    ax.set_xticks(range(12)); ax.set_yticks(range(12))
    ax.set_xticklabels(names, rotation=45, ha="right", fontsize=5.4)
    ax.set_yticklabels([wrap_module(n, 22) for n in names], fontsize=5.4, linespacing=1.05)
    ax.tick_params(length=0)
    for s in ax.spines.values():
        s.set_visible(False)
    ax.set_xticks(np.arange(-.5, 12, 1), minor=True)
    ax.set_yticks(np.arange(-.5, 12, 1), minor=True)
    ax.grid(which="minor", color="white", lw=.8)
    cb = fig.colorbar(im, ax=ax, fraction=.042, pad=.03)
    cb.ax.tick_params(labelsize=6)
    cb.outline.set_linewidth(.4)
    cb.set_label("Summed W$_{final}$", fontsize=6.6)
    return M


def main():
    G, mods, member = load()
    pos, centers = module_layout(G, mods, member)

    fig = plt.figure(figsize=(15.4, 7.8), facecolor="white")
    gs = fig.add_gridspec(1, 2, width_ratios=[1.18, 1.0], wspace=.34)
    axa = fig.add_subplot(gs[0, 0])
    panel_a(axa, G, mods, member, pos, centers)
    axb = fig.add_subplot(gs[0, 1])
    M = panel_b(axb, G, mods, member, fig)

    fig.text(.005, .985, "a", fontsize=14, fontweight="bold", va="top")
    fig.text(.030, .985, "Frozen DEWR network (195 nodes, 752 edges) coloured by the 12 "
                         "frozen K-MAD modules", fontsize=9.5, fontweight="bold", va="top")
    fig.text(.545, .985, "b", fontsize=14, fontweight="bold", va="top")
    fig.text(.567, .985, "Module-level DEWR connectivity", fontsize=9.5,
             fontweight="bold", va="top")
    fig.text(.005, .022, "Descriptive visualization of the frozen network; not an independent "
                         "validation. Module centroids are arranged on a circle and nodes are "
                         "spring-laid within each module (seed 42); position carries no "
                         "quantitative meaning. Node size scales with degree; within-module edge "
                         "opacity and width scale with W$_{final}$; between-module edges are "
                         "drawn in light grey. One highest-degree gene is labelled per module.",
             fontsize=6.4, color="#6E6E6E", va="bottom")

    for ext, kw in (("pdf", {}), ("png", {"dpi": 600})):
        fig.savefig(OUT / ("figureS_network_overview." + ext), bbox_inches="tight",
                    facecolor="white", **kw)
    plt.close(fig)

    pd.DataFrame(M, index=[m for m, _ in mods], columns=[m for m, _ in mods]).to_csv(
        OUT / "figureS_module_connectivity_matrix.tsv", sep="\t")
    intra = sum(d["W_final"] for u, v, d in G.edges(data=True)
                if member.get(u) is not None and member.get(u) == member.get(v))
    total = sum(d["W_final"] for _, _, d in G.edges(data=True))
    print("network: %d nodes / %d edges; assigned genes %d; unassigned %d"
          % (G.number_of_nodes(), G.number_of_edges(),
             sum(1 for n in G.nodes() if member.get(n)),
             sum(1 for n in G.nodes() if not member.get(n))))
    print("summed W_final: within-module %.2f / total %.2f (%.1f%%)"
          % (intra, total, 100 * intra / total))
    print("wrote figureS_network_overview.{pdf,png} and figureS_module_connectivity_matrix.tsv")


if __name__ == "__main__":
    main()
