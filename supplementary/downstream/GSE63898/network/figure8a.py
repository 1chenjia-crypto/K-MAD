#!/usr/bin/env python
# -*- coding: utf-8 -*-

# --- K-MAD release: project-root resolution (added during packaging) -----------
import os as _os
PROJECT_ROOT = _os.environ.get(
    'KMAD_PROJECT_ROOT',
    _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')))
# -------------------------------------------------------------------------------
from pathlib import Path
import re
import numpy as np
import pandas as pd
import networkx as nx

# =========================================================
# 0. Path settings
# =========================================================

BASE_DIR = Path(PROJECT_ROOT + "/runs/PPI_verify/module")
EDGE_FILE = BASE_DIR / "dewr_main_reconstructed_edges.csv"

OUT_DIR = BASE_DIR / "Figure8a_cytoscape_input"
OUT_DIR.mkdir(parents=True, exist_ok=True)

NODES_OUT = OUT_DIR / "Figure8a_nodes.csv"
EDGES_FULL_OUT = OUT_DIR / "Figure8a_edges_full.csv"
EDGES_DISPLAY_OUT = OUT_DIR / "Figure8a_edges_display_optional.csv"
GRAPHML_OUT = OUT_DIR / "Figure8a_network.graphml"
STYLE_OUT = OUT_DIR / "Figure8a_style_mapping.csv"
README_OUT = OUT_DIR / "README_Cytoscape_Figure8a.txt"

# =========================================================
# 1. Module definition
# =========================================================

module_files = {
    "Cell-cycle execution": BASE_DIR / "Cell-cycle execution.txt",
    "Checkpoint-brake": BASE_DIR / "checkpoint-brake.txt",
    "CYP detoxification": BASE_DIR / "CYP-detoxification.txt",
    "Stress-responsive transcription": BASE_DIR / "stress-responsive-transcription.txt",
    "ECM/fibrosis/invasion": BASE_DIR / "ECM-fibrosis-invasion.txt",
}

module_order = [
    "Cell-cycle execution",
    "Checkpoint-brake",
    "CYP detoxification",
    "Stress-responsive transcription",
    "ECM/fibrosis/invasion",
]

module_colors = {
    "Cell-cycle execution": "#E74C3C",
    "Checkpoint-brake": "#3498DB",
    "CYP detoxification": "#27AE60",
    "Stress-responsive transcription": "#8E44AD",
    "ECM/fibrosis/invasion": "#E67E22",
}

module_short = {
    "Cell-cycle execution": "Cell-cycle",
    "Checkpoint-brake": "Checkpoint",
    "CYP detoxification": "CYP",
    "Stress-responsive transcription": "Stress",
    "ECM/fibrosis/invasion": "ECM",
}

label_hubs = {
    "Cell-cycle execution": ["CDK1", "CCNB1", "AURKA"],
    "Checkpoint-brake": ["CDKN1A"],
    "CYP detoxification": ["CYP1A2", "CYP3A4", "CYP2E1"],
    "Stress-responsive transcription": ["FOS", "JUN"],
    "ECM/fibrosis/invasion": ["THBS1", "SERPINE1"],
}

all_hubs = set()
for genes in label_hubs.values():
    all_hubs.update(genes)

# =========================================================
# 2. Helper functions
# =========================================================

def read_gene_list(path):
    genes = []
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            parts = re.split(r"[,\s;]+", line)
            parts = [x.strip() for x in parts if x.strip()]
            genes.extend(parts)
    return list(dict.fromkeys(genes))


def build_graph(edge_df, weight_col="W_final"):
    G = nx.Graph()
    for _, row in edge_df.iterrows():
        g1 = str(row["gene1"]).strip()
        g2 = str(row["gene2"]).strip()

        if not g1 or not g2 or g1 == g2:
            continue

        weight = float(row[weight_col])
        attrs = row.to_dict()
        attrs["W_final"] = weight
        attrs["weight"] = weight
        attrs["interaction"] = "DEWR_PPI"

        G.add_edge(g1, g2, **attrs)

    return G


def weighted_degree(G, node, weight_col="W_final"):
    return sum(
        float(d.get(weight_col, 0.0))
        for _, _, d in G.edges(node, data=True)
    )


def rescale(values, new_min, new_max):
    arr = np.array(list(values), dtype=float)
    if len(arr) == 0:
        return np.array([])
    vmin = np.nanmin(arr)
    vmax = np.nanmax(arr)
    if np.isclose(vmin, vmax):
        return np.repeat((new_min + new_max) / 2, len(arr))
    return new_min + (arr - vmin) * (new_max - new_min) / (vmax - vmin)


def quantile_clip(values, low_q=0.05, high_q=0.95):
    arr = np.array(list(values), dtype=float)
    lo = np.nanquantile(arr, low_q)
    hi = np.nanquantile(arr, high_q)
    return np.clip(arr, lo, hi)


# =========================================================
# 3. Read modules
# =========================================================

print("=" * 80)
print("Step 1: Reading module gene lists")
print("=" * 80)

modules = {}
for module_name, fp in module_files.items():
    genes = read_gene_list(fp)
    modules[module_name] = genes
    print(f"{module_name}: {len(genes)} genes")

# =========================================================
# 4. Read DEWR edge file
# =========================================================

print("\n" + "=" * 80)
print("Step 2: Reading DEWR reconstructed edges")
print("=" * 80)

edge_df = pd.read_csv(EDGE_FILE)

for col in ["gene1", "gene2"]:
    if col not in edge_df.columns:
        raise ValueError(f"Missing required column: {col}")

if "W_final" not in edge_df.columns:
    if "weight" in edge_df.columns:
        edge_df["W_final"] = edge_df["weight"]
    else:
        raise ValueError("Cannot find W_final or weight column.")

edge_df["W_final"] = pd.to_numeric(edge_df["W_final"], errors="coerce").fillna(0.0)

G = build_graph(edge_df, weight_col="W_final")

print(f"Full DEWR graph: {G.number_of_nodes()} nodes, {G.number_of_edges()} edges")
print(f"W_final range: {edge_df['W_final'].min():.4f} - {edge_df['W_final'].max():.4f}")

# =========================================================
# 5. Build five-module subnetwork
# =========================================================

print("\n" + "=" * 80)
print("Step 3: Building five-module PPI subnetwork")
print("=" * 80)

all_module_genes = set()
for genes in modules.values():
    all_module_genes.update([g for g in genes if g in G.nodes()])

big_subG = G.subgraph(all_module_genes).copy()

# Remove isolated nodes for Cytoscape network visualization.
# These nodes have no edge within the five-module subnetwork and cannot be shown through edge import.
isolated_nodes = list(nx.isolates(big_subG))
if len(isolated_nodes) > 0:
    print(f"Removing isolated nodes from display network: {len(isolated_nodes)}")
    big_subG.remove_nodes_from(isolated_nodes)

print(f"Figure 8a connected subnetwork: {big_subG.number_of_nodes()} nodes, {big_subG.number_of_edges()} edges")

# Node-module assignment
node_module = {}
for node in big_subG.nodes():
    assigned = "Unknown"
    for module_name in module_order:
        if node in modules[module_name]:
            assigned = module_name
            break
    node_module[node] = assigned

# =========================================================
# 6. Compute node visual attributes
# =========================================================

print("\n" + "=" * 80)
print("Step 4: Computing node attributes")
print("=" * 80)

node_rows = []

wd_dict = {
    node: weighted_degree(big_subG, node, weight_col="W_final")
    for node in big_subG.nodes()
}

wd_values = np.array([wd_dict[n] for n in big_subG.nodes()], dtype=float)

# Clip extreme values to avoid one node dominating the size scale.
wd_clipped = quantile_clip(wd_values, low_q=0.02, high_q=0.98)

# Cytoscape node size recommendation: 25-95.
# This is easier to see than the matplotlib area-based size.
node_size_values = rescale(np.sqrt(wd_clipped), 26, 95)

node_size_map = {
    node: node_size_values[i]
    for i, node in enumerate(big_subG.nodes())
}

for node in big_subG.nodes():
    module = node_module[node]
    is_hub = "Hub" if node in all_hubs else "Regular"

    # Only hub genes will be displayed as labels.
    show_label = node if node in all_hubs else ""

    node_rows.append({
        "id": node,
        "label": node,
        "show_label": show_label,
        "module": module,
        "module_short": module_short.get(module, module),
        "fill_color": module_colors.get(module, "#BDBDBD"),
        "weighted_degree": wd_dict[node],
        "raw_degree": big_subG.degree(node),
        "node_size": node_size_map[node],
        "is_hub": is_hub,
        "border_width": 3.0 if node in all_hubs else 1.2,
        "label_font_size": 22 if node in all_hubs else 0,
    })

nodes_df = pd.DataFrame(node_rows)
nodes_df.to_csv(NODES_OUT, index=False)

print(f"Saved nodes: {NODES_OUT}")
print(f"Total nodes: {len(nodes_df)}")
print(f"Hub genes in network: {(nodes_df['is_hub'] == 'Hub').sum()}")

# =========================================================
# 7. Compute edge visual attributes
# =========================================================

print("\n" + "=" * 80)
print("Step 5: Computing edge attributes")
print("=" * 80)

edge_rows = []

w_values = np.array([
    float(d.get("W_final", 0.0))
    for _, _, d in big_subG.edges(data=True)
], dtype=float)

w_clipped = quantile_clip(w_values, low_q=0.02, high_q=0.98)

# Cytoscape edge width recommendation.
edge_width_values = rescale(w_clipped, 0.35, 4.0)

# Cytoscape transparency is often 0-255:
# low value = more transparent, high value = more opaque.
edge_transparency_values = rescale(w_clipped, 35, 185)

edge_attr_map = {}
for i, (u, v, d) in enumerate(big_subG.edges(data=True)):
    source_module = node_module[u]
    target_module = node_module[v]

    if source_module == target_module:
        edge_type = "intra-module"
    else:
        edge_type = "inter-module"

    W_final = float(d.get("W_final", 0.0))

    edge_rows.append({
        "source": u,
        "target": v,
        "interaction": "DEWR_PPI",
        "W_final": W_final,
        "source_module": source_module,
        "target_module": target_module,
        "edge_type": edge_type,
        "edge_width": edge_width_values[i],
        "edge_transparency": edge_transparency_values[i],
        "edge_color": "#B0B7BA" if edge_type == "intra-module" else "#6F7A7D",
    })

edges_df = pd.DataFrame(edge_rows)
edges_df.to_csv(EDGES_FULL_OUT, index=False)

print(f"Saved full edges: {EDGES_FULL_OUT}")
print(f"Total edges: {len(edges_df)}")
print(f"Intra-module edges: {(edges_df['edge_type'] == 'intra-module').sum()}")
print(f"Inter-module edges: {(edges_df['edge_type'] == 'inter-module').sum()}")

# Optional display edge file:
# Keep all inter-module edges, and keep top 70% intra-module edges by W_final.
# This is only for optional visualization if the full edge set is too cluttered.
threshold_intra = edges_df.loc[edges_df["edge_type"] == "intra-module", "W_final"].quantile(0.30)

edges_display_df = edges_df[
    (edges_df["edge_type"] == "inter-module") |
    (edges_df["W_final"] >= threshold_intra)
].copy()

edges_display_df.to_csv(EDGES_DISPLAY_OUT, index=False)

print(f"Saved optional display edges: {EDGES_DISPLAY_OUT}")
print(f"Optional display edges: {len(edges_display_df)}")
print(f"Intra-module display threshold W_final >= {threshold_intra:.4f}")

# =========================================================
# 8. Export GraphML as an alternative
# =========================================================

print("\n" + "=" * 80)
print("Step 6: Exporting GraphML")
print("=" * 80)

# Add node attributes to graph for GraphML export
for _, row in nodes_df.iterrows():
    node = row["id"]
    if node in big_subG.nodes():
        for col in nodes_df.columns:
            if col != "id":
                big_subG.nodes[node][col] = row[col]

# Add simplified edge attributes for GraphML
for _, row in edges_df.iterrows():
    u = row["source"]
    v = row["target"]
    if big_subG.has_edge(u, v):
        for col in edges_df.columns:
            if col not in ["source", "target"]:
                big_subG.edges[u, v][col] = row[col]

nx.write_graphml(big_subG, GRAPHML_OUT)
print(f"Saved GraphML: {GRAPHML_OUT}")

# =========================================================
# 9. Export style mapping table
# =========================================================

style_rows = []
for module_name in module_order:
    style_rows.append({
        "module": module_name,
        "module_short": module_short[module_name],
        "color": module_colors[module_name],
    })

style_df = pd.DataFrame(style_rows)
style_df.to_csv(STYLE_OUT, index=False)
print(f"Saved style mapping: {STYLE_OUT}")

# =========================================================
# 10. Write README
# =========================================================

readme_text = f"""
Figure 8a Cytoscape input files
================================

Generated files:
1. {NODES_OUT.name}
   - Node attributes for genes.
   - Important columns:
     id: gene name, used as node identifier.
     module: functional module identity.
     show_label: hub gene label; empty for non-hub nodes.
     weighted_degree: weighted degree calculated using W_final.
     node_size: recommended Cytoscape node size.
     fill_color: module color.
     is_hub: Hub or Regular.

2. {EDGES_FULL_OUT.name}
   - Full five-module DEWR-PPI subnetwork.
   - Recommended for the main scientific network.
   - Important columns:
     source, target, interaction, W_final, edge_type, edge_width, edge_transparency.

3. {EDGES_DISPLAY_OUT.name}
   - Optional display-filtered edge file.
   - Keeps all inter-module edges and removes the weakest 30% intra-module edges.
   - Use only if the full network is visually too crowded.
   - If used in the paper, mention in the figure legend:
     "For visualization, the weakest intra-module edges were hidden."

4. {GRAPHML_OUT.name}
   - Alternative GraphML network file with node and edge attributes.

Recommended Cytoscape workflow:
1. Import {EDGES_FULL_OUT.name} as Network from File.
2. Import {NODES_OUT.name} as Node Table, using id as key.
3. Style:
   - Node fill color: discrete mapping by module.
   - Node size: passthrough mapping by node_size, or continuous mapping by weighted_degree.
   - Node label: passthrough mapping by show_label.
   - Edge width: passthrough mapping by edge_width, or continuous mapping by W_final.
   - Edge transparency: passthrough mapping by edge_transparency.
   - Edge color: light gray for intra-module edges, darker gray for inter-module edges.
4. Layout:
   - Start with yFiles Organic Layout or Prefuse Force Directed Layout.
   - Then manually move module groups:
       CYP detoxification: left
       Stress-responsive transcription: center
       Checkpoint-brake: right-upper/middle
       Cell-cycle execution: far right, close to checkpoint
       ECM/fibrosis/invasion: lower region
5. Export as SVG or PDF first, then edit final labels in Illustrator/Inkscape if needed.

Important:
- Do not modify node identities, module membership, edge existence, W_final, node size mapping, or edge width mapping manually.
- Manual adjustment of node positions and label positions is acceptable for network visualization.
"""

with open(README_OUT, "w", encoding="utf-8") as f:
    f.write(readme_text)

print(f"Saved README: {README_OUT}")

print("\n" + "=" * 80)
print("DONE. Cytoscape input files generated.")
print("=" * 80)
print(f"Output directory: {OUT_DIR}")
print(f"Nodes: {NODES_OUT}")
print(f"Full edges: {EDGES_FULL_OUT}")
print(f"Optional display edges: {EDGES_DISPLAY_OUT}")
print(f"GraphML: {GRAPHML_OUT}")
print("=" * 80)