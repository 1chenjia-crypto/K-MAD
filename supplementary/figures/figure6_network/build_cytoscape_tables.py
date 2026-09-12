#!/usr/bin/env python3
"""Cytoscape-ready node and edge tables for the 12-module module-level network.

Reads the frozen module manifest and the frozen module connectivity matrix only.
Module definitions, membership and edge weights are not recomputed. The only new
columns are presentation attributes (category, colour, shape, label) and a
display-only edge filter, which affects no statistic.
"""

import os
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(os.environ.get("KMAD_PROJECT_ROOT", "."))
OUT = Path(__file__).resolve().parent
LABELS = ROOT / "bib-kmad/revision_figures/figure5_cellcycle/module_id_to_final_label.tsv"
MATRIX = OUT / "figureS_module_connectivity_matrix.tsv"
STATS = OUT / "figure6_network_characterization_stats.tsv"

# Display-only edge filter for the main module-level figure. Chosen to leave a readable
# 12-node network; it is not used by, and cannot affect, any statistic.
VISUAL_THRESHOLD = 0.75

# frozen biological_axis -> broad human-readable class
CATEGORY = {
    "Cell cycle": "Proliferation / checkpoint",
    "Hepatic metabolism": "Hepatic metabolism",
    "Minor lipid metabolism": "Hepatic metabolism",
    "Immune-inflammatory": "Immune / stress",
    "Stress/inflammation": "Immune / stress",
    "Stromal remodeling": "Stromal / epithelial",
    "Progenitor-like signaling": "Stromal / epithelial",
    "Growth-factor signaling": "Signaling / other",
}

# Restrained pastel palette: one hue family per broad class, lightness varied within the
# class in frozen module order. Border is a darker step of the same hue.
PALETTE = {
    "Proliferation / checkpoint": [("#E8A19A", "#C97A72"), ("#F3C7C2", "#D79E97")],
    "Hepatic metabolism": [("#8FBBD9", "#6494B4"), ("#A7CBE3", "#7BA4C1"),
                           ("#BFDBED", "#93B5CB"), ("#D3E6F2", "#A6C3D6"),
                           ("#6FA6C9", "#4E80A3")],
    "Immune / stress": [("#9DC58C", "#769E66"), ("#BFD9B3", "#94B486")],
    "Stromal / epithelial": [("#B9A5D0", "#8F7CA9"), ("#D2C4E2", "#A695BC")],
    "Signaling / other": [("#E5CE9B", "#BFA772")],
}


def main():
    lab = pd.read_csv(LABELS, sep="\t", float_precision="round_trip")
    stats = pd.read_csv(STATS, sep="\t", float_precision="round_trip")
    M = pd.read_csv(MATRIX, sep="\t", index_col=0, float_precision="round_trip")
    assert M.shape == (12, 12), M.shape
    assert list(M.index) == list(M.columns) == sorted(lab.module_id), "module id mismatch"

    size = dict(zip(stats.module_id, stats.module_size))

    # ------------------------------------------------------------------ nodes
    used = {c: 0 for c in PALETTE}
    rows = []
    for _, r in lab.sort_values("module_id").iterrows():
        cat = CATEGORY[r.biological_axis]
        fill, border = PALETTE[cat][used[cat]]
        used[cat] += 1
        short = r.authoritative_label.replace(" module", "")
        assert int(r.module_size) == int(size[r.module_id]), r.module_id
        rows.append({
            "module_id": r.module_id,
            "module_label": r.authoritative_label,
            "module_size": int(r.module_size),
            "biological_category": cat,
            "assigned_gene_count": int(r.module_size),
            "color_hex": fill,
            "shape": "ellipse",
            "border_color": border,
            "suggested_label": "%s (n = %d)" % (short, int(r.module_size)),
        })
    nodes = pd.DataFrame(rows)
    nodes.to_csv(OUT / "cytoscape_module_nodes.tsv", sep="\t", index=False)

    # ------------------------------------------------------------------ edges
    name = dict(zip(lab.module_id, lab.authoritative_label))
    ids = list(M.index)
    A = M.values.copy()
    np.fill_diagonal(A, 0.0)
    mx = A.max()
    er = []
    for i in range(12):
        for j in range(i + 1, 12):
            w = float(A[i, j])
            if w <= 0:
                continue
            er.append({"source_module_id": ids[i], "source_module_label": name[ids[i]],
                       "target_module_id": ids[j], "target_module_label": name[ids[j]],
                       "summed_W_final": w, "edge_weight_normalized": w / mx})
    edges = pd.DataFrame(er).sort_values("summed_W_final", ascending=False).reset_index(drop=True)
    edges["rank_by_weight"] = np.arange(1, len(edges) + 1)
    edges.to_csv(OUT / "cytoscape_module_edges_full.tsv", sep="\t", index=False)

    vis = edges[edges.summed_W_final >= VISUAL_THRESHOLD].copy()
    vis["retained_for_visualization"] = "TRUE"
    vis[["source_module_id", "source_module_label", "target_module_id", "target_module_label",
         "summed_W_final", "edge_weight_normalized", "retained_for_visualization"]].to_csv(
        OUT / "cytoscape_module_edges_visual_main.tsv", sep="\t", index=False)

    intra = float(np.trace(M.values))
    print("nodes: %d" % len(nodes))
    print("full inter-module edges (nonzero): %d" % len(edges))
    print("visual-main edges (summed_W_final >= %.2f): %d" % (VISUAL_THRESHOLD, len(vis)))
    print("inter-module summed W_final: max %.3f, min nonzero %.3f"
          % (edges.summed_W_final.max(), edges.summed_W_final.min()))
    print("within-module summed W_final (matrix trace): %.2f" % intra)
    print("\ncategories:")
    print(nodes.groupby("biological_category").size().to_string())
    print("\nnode table:")
    print(nodes[["module_id", "module_label", "module_size", "biological_category",
                 "color_hex"]].to_string(index=False))
    print("\ntop 10 inter-module edges (all retained for visualization):")
    print(vis[["source_module_label", "target_module_label", "summed_W_final",
               "edge_weight_normalized", "rank_by_weight"]].to_string(index=False))
    return VISUAL_THRESHOLD, len(nodes), len(edges), len(vis)


if __name__ == "__main__":
    main()
