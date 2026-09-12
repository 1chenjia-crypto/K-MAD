#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
Generate Cytoscape input files for Figure 8b:
Module-level interaction network among five K-MAD transition modules.

This script summarizes the DEWR-weighted PPI edges between five complete
K-MAD-derived transition modules:
    1. Cell-cycle execution
    2. Checkpoint-brake
    3. CYP detoxification
    4. Stress-responsive transcription
    5. ECM/fibrosis/invasion

Outputs:
    Figure8b_module_nodes.csv
    Figure8b_module_edges.csv
    Figure8b_module_network.graphml
    Figure8b_style_mapping.csv
    README_Cytoscape_Figure8b.txt
"""
# --- K-MAD release: project-root resolution (added during packaging) -----------
import os as _os
PROJECT_ROOT = _os.environ.get(
    'KMAD_PROJECT_ROOT',
    _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')))
# -------------------------------------------------------------------------------

from pathlib import Path
import re
import itertools
import numpy as np
import pandas as pd
import networkx as nx


# =========================================================
# 0. Path settings
# =========================================================

BASE_DIR = Path(PROJECT_ROOT + "/runs/PPI_verify/module")
EDGE_FILE = BASE_DIR / "dewr_main_reconstructed_edges.csv"

OUT_DIR = BASE_DIR / "Figure8b_cytoscape_input"
OUT_DIR.mkdir(parents=True, exist_ok=True)

NODES_OUT = OUT_DIR / "Figure8b_module_nodes.csv"
EDGES_OUT = OUT_DIR / "Figure8b_module_edges.csv"
GRAPHML_OUT = OUT_DIR / "Figure8b_module_network.graphml"
STYLE_OUT = OUT_DIR / "Figure8b_style_mapping.csv"
README_OUT = OUT_DIR / "README_Cytoscape_Figure8b.txt"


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

# Use soft/pastel colors to match the refined Figure 8a Cytoscape style.
# If you want to keep the original saturated colors, replace these with:
# Cell-cycle #E74C3C, Checkpoint #3498DB, CYP #27AE60, Stress #8E44AD, ECM #E67E22.
module_colors = {
    "Cell-cycle execution": "#FCC5C6",
    "Checkpoint-brake": "#9ECAE1",
    "CYP detoxification": "#C7E9C0",
    "Stress-responsive transcription": "#9E9AC8",
    "ECM/fibrosis/invasion": "#FED976",
}

module_short = {
    "Cell-cycle execution": "Cell-cycle",
    "Checkpoint-brake": "Checkpoint",
    "CYP detoxification": "CYP",
    "Stress-responsive transcription": "Stress",
    "ECM/fibrosis/invasion": "ECM",
}

# Labels shown inside Cytoscape nodes.
# Keep them short enough for circular nodes.
# You can manually split lines in Illustrator/Inkscape later.
module_labels = {
    "Cell-cycle execution": "Cell-cycle\nexecution",
    "Checkpoint-brake": "Checkpoint\nbrake",
    "CYP detoxification": "CYP\ndetoxification",
    "Stress-responsive transcription": "Stress-responsive\ntranscription",
    "ECM/fibrosis/invasion": "ECM/fibrosis\ninvasion",
}


# =========================================================
# 2. Helper functions
# =========================================================

def read_gene_list(path: Path):
    """Read gene list from txt file; supports whitespace/comma/semicolon separation."""
    genes = []
    if not path.exists():
        raise FileNotFoundError(f"Module file not found: {path}")

    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            parts = re.split(r"[,\s;]+", line)
            parts = [x.strip() for x in parts if x.strip()]
            genes.extend(parts)

    # Preserve order and remove duplicates.
    return list(dict.fromkeys(genes))


def rescale(values, new_min, new_max):
    """Linear rescale list/array to [new_min, new_max]."""
    arr = np.array(list(values), dtype=float)
    if len(arr) == 0:
        return np.array([])
    vmin = np.nanmin(arr)
    vmax = np.nanmax(arr)
    if np.isclose(vmin, vmax):
        return np.repeat((new_min + new_max) / 2, len(arr))
    return new_min + (arr - vmin) * (new_max - new_min) / (vmax - vmin)


def safe_pair_key(a, b):
    """Canonical unordered module-pair key."""
    return tuple(sorted([a, b]))


# =========================================================
# 3. Read module gene lists
# =========================================================

print("=" * 80)
print("Step 1: Reading five K-MAD transition module gene lists")
print("=" * 80)

modules = {}
gene_to_module = {}

for module_name in module_order:
    fp = module_files[module_name]
    genes = read_gene_list(fp)
    modules[module_name] = genes

    for g in genes:
        if g in gene_to_module:
            # This should not happen for complete K-MAD partition modules.
            # If it does, keep the first assignment according to module_order.
            print(
                f"Warning: gene {g} appears in both "
                f"{gene_to_module[g]} and {module_name}; keeping the first assignment."
            )
            continue
        gene_to_module[g] = module_name

    print(f"{module_name}: {len(genes)} genes")

print(f"Total assigned module genes: {len(gene_to_module)}")


# =========================================================
# 4. Read DEWR reconstructed edge file
# =========================================================

print("\n" + "=" * 80)
print("Step 2: Reading DEWR reconstructed PPI edges")
print("=" * 80)

if not EDGE_FILE.exists():
    raise FileNotFoundError(f"Edge file not found: {EDGE_FILE}")

edge_df = pd.read_csv(EDGE_FILE)

# Standardize gene columns.
if "gene1" not in edge_df.columns or "gene2" not in edge_df.columns:
    # Sometimes Cytoscape edge files use source/target.
    if "source" in edge_df.columns and "target" in edge_df.columns:
        edge_df = edge_df.rename(columns={"source": "gene1", "target": "gene2"})
    else:
        raise ValueError("Cannot find gene1/gene2 or source/target columns.")

# Standardize weight column.
if "W_final" not in edge_df.columns:
    if "weight" in edge_df.columns:
        edge_df["W_final"] = edge_df["weight"]
    elif "combined_weight" in edge_df.columns:
        edge_df["W_final"] = edge_df["combined_weight"]
    else:
        raise ValueError("Cannot find W_final, weight, or combined_weight column.")

edge_df["gene1"] = edge_df["gene1"].astype(str).str.strip()
edge_df["gene2"] = edge_df["gene2"].astype(str).str.strip()
edge_df["W_final"] = pd.to_numeric(edge_df["W_final"], errors="coerce").fillna(0.0)

edge_df = edge_df[
    (edge_df["gene1"] != "") &
    (edge_df["gene2"] != "") &
    (edge_df["gene1"] != edge_df["gene2"])
].copy()

print(f"Full DEWR edge table: {edge_df.shape[0]} edges")
print(f"W_final range: {edge_df['W_final'].min():.4f} - {edge_df['W_final'].max():.4f}")


# =========================================================
# 5. Keep edges whose both endpoints belong to the five modules
# =========================================================

print("\n" + "=" * 80)
print("Step 3: Extracting cross-module edges among the five transition modules")
print("=" * 80)

edge_df["source_module"] = edge_df["gene1"].map(gene_to_module)
edge_df["target_module"] = edge_df["gene2"].map(gene_to_module)

five_module_edges = edge_df.dropna(subset=["source_module", "target_module"]).copy()

# Only module-level interactions between different modules are used for Figure 8b.
inter_edges = five_module_edges[
    five_module_edges["source_module"] != five_module_edges["target_module"]
].copy()

print(f"Edges inside five-module gene universe: {five_module_edges.shape[0]}")
print(f"Inter-module edges: {inter_edges.shape[0]}")

if inter_edges.empty:
    raise ValueError("No inter-module edges found. Please check module gene lists and edge file.")


# =========================================================
# 6. Summarize inter-module connectivity
# =========================================================

print("\n" + "=" * 80)
print("Step 4: Summarizing module-level connectivity")
print("=" * 80)

summary = {}

for _, row in inter_edges.iterrows():
    m1 = row["source_module"]
    m2 = row["target_module"]
    key = safe_pair_key(m1, m2)

    if key not in summary:
        summary[key] = {
            "source": key[0],
            "target": key[1],
            "n_edges": 0,
            "sum_weight": 0.0,
            "mean_weight": 0.0,
            "genes_source_side": set(),
            "genes_target_side": set(),
            "example_edges": [],
        }

    summary[key]["n_edges"] += 1
    summary[key]["sum_weight"] += float(row["W_final"])

    # Store examples for checking.
    summary[key]["example_edges"].append(
        f"{row['gene1']}-{row['gene2']}:{float(row['W_final']):.3f}"
    )

    # Track connected genes.
    if row["source_module"] == key[0]:
        summary[key]["genes_source_side"].add(row["gene1"])
        summary[key]["genes_target_side"].add(row["gene2"])
    else:
        summary[key]["genes_source_side"].add(row["gene2"])
        summary[key]["genes_target_side"].add(row["gene1"])

edge_rows = []
for key, info in summary.items():
    n_edges = info["n_edges"]
    sum_weight = info["sum_weight"]
    mean_weight = sum_weight / n_edges if n_edges > 0 else 0.0

    edge_rows.append({
        "source": info["source"],
        "target": info["target"],
        "interaction": "module_interaction",
        "n_edges": int(n_edges),
        "sum_weight": float(sum_weight),
        "mean_weight": float(mean_weight),
        "source_short": module_short[info["source"]],
        "target_short": module_short[info["target"]],
        "edge_label": f"n={int(n_edges)}; Σw={sum_weight:.2f}",
        "edge_label_multiline": f"n={int(n_edges)}\nΣw={sum_weight:.2f}",
        "source_connected_genes": ";".join(sorted(info["genes_source_side"])),
        "target_connected_genes": ";".join(sorted(info["genes_target_side"])),
        "example_edges_top10": "; ".join(info["example_edges"][:10]),
    })

edges_out_df = pd.DataFrame(edge_rows)

# Preserve a biologically meaningful order for display.
# This order matches your current Figure 8b.
preferred_pairs = [
    safe_pair_key("Stress-responsive transcription", "CYP detoxification"),
    safe_pair_key("Stress-responsive transcription", "Checkpoint-brake"),
    safe_pair_key("Stress-responsive transcription", "Cell-cycle execution"),
    safe_pair_key("Stress-responsive transcription", "ECM/fibrosis/invasion"),
    safe_pair_key("Checkpoint-brake", "Cell-cycle execution"),
]

edges_out_df["pair_key"] = edges_out_df.apply(
    lambda r: safe_pair_key(r["source"], r["target"]),
    axis=1
)

order_map = {p: i for i, p in enumerate(preferred_pairs)}
edges_out_df["display_order"] = edges_out_df["pair_key"].map(order_map).fillna(999).astype(int)

edges_out_df = edges_out_df.sort_values(
    ["display_order", "source", "target"]
).drop(columns=["pair_key"])

# Edge width recommendation for Cytoscape.
# Keep strongest edge visibly thick but not overwhelming.
edges_out_df["edge_width"] = rescale(edges_out_df["sum_weight"], 1.2, 7.0)

# Edge transparency recommendation: 0 transparent, 255 opaque.
edges_out_df["edge_transparency"] = rescale(edges_out_df["sum_weight"], 150, 230)

# Uniform gray edge color.
edges_out_df["edge_color"] = "#5F6A6A"

# Save edges.
edges_out_df.to_csv(EDGES_OUT, index=False)

print(edges_out_df[[
    "source", "target", "n_edges", "sum_weight", "mean_weight", "edge_width"
]].to_string(index=False))

print(f"\nSaved Figure 8b edge table: {EDGES_OUT}")


# =========================================================
# 7. Build module node table
# =========================================================

print("\n" + "=" * 80)
print("Step 5: Building module node table")
print("=" * 80)

node_rows = []

# Optional: compute module-level degree and summed incident weight in Figure 8b.
module_incident_n = {m: 0 for m in module_order}
module_incident_weight = {m: 0.0 for m in module_order}

for _, row in edges_out_df.iterrows():
    s = row["source"]
    t = row["target"]
    n = int(row["n_edges"])
    w = float(row["sum_weight"])

    module_incident_n[s] += n
    module_incident_n[t] += n
    module_incident_weight[s] += w
    module_incident_weight[t] += w

for module_name in module_order:
    n_genes_total = len(modules[module_name])
    n_genes_in_network = sum(
        1 for g in modules[module_name]
        if g in set(five_module_edges["gene1"]).union(set(five_module_edges["gene2"]))
    )

    # For Figure 8b, node sizes are intentionally almost uniform.
    # Stress module is slightly larger to emphasize central bridging role.
    node_size = 100 if module_name == "Stress-responsive transcription" else 92

    node_rows.append({
        "id": module_name,
        "label": module_labels[module_name],
        "label_one_line": module_name,
        "module": module_name,
        "module_short": module_short[module_name],
        "fill_color": module_colors[module_name],
        "node_size": node_size,
        "n_genes_total": n_genes_total,
        "n_genes_in_dewr_edges": n_genes_in_network,
        "incident_inter_edges": module_incident_n[module_name],
        "incident_sum_weight": module_incident_weight[module_name],
        "border_width": 1.5,
        "label_font_size": 16,
    })

nodes_out_df = pd.DataFrame(node_rows)
nodes_out_df.to_csv(NODES_OUT, index=False)

print(nodes_out_df[[
    "id", "n_genes_total", "incident_inter_edges", "incident_sum_weight", "node_size"
]].to_string(index=False))

print(f"\nSaved Figure 8b node table: {NODES_OUT}")


# =========================================================
# 8. Export GraphML
# =========================================================

print("\n" + "=" * 80)
print("Step 6: Exporting GraphML")
print("=" * 80)

MG = nx.Graph()

for _, row in nodes_out_df.iterrows():
    node_id = row["id"]
    attrs = {col: row[col] for col in nodes_out_df.columns if col != "id"}
    MG.add_node(node_id, **attrs)

for _, row in edges_out_df.iterrows():
    s = row["source"]
    t = row["target"]
    attrs = {
        col: row[col]
        for col in edges_out_df.columns
        if col not in ["source", "target"]
    }
    MG.add_edge(s, t, **attrs)

nx.write_graphml(MG, GRAPHML_OUT)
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
        "recommended_node_size": 100 if module_name == "Stress-responsive transcription" else 92,
    })

style_df = pd.DataFrame(style_rows)
style_df.to_csv(STYLE_OUT, index=False)
print(f"Saved style mapping: {STYLE_OUT}")


# =========================================================
# 10. Write README
# =========================================================

readme_text = f"""
Figure 8b Cytoscape input files
================================

Generated files:
1. {NODES_OUT.name}
   - Module-level node attributes.
   - Important columns:
     id: module name, used as node identifier.
     label: display label for module node.
     fill_color: recommended module color.
     node_size: recommended Cytoscape node size.
     n_genes_total: total genes in the complete K-MAD module.
     incident_inter_edges: total number of cross-module gene-level edges involving this module.
     incident_sum_weight: summed DEWR edge weight involving this module.

2. {EDGES_OUT.name}
   - Module-level interaction edges.
   - Important columns:
     source, target, interaction
     n_edges: number of gene-level DEWR-PPI edges between two modules.
     sum_weight: summed W_final across these inter-module edges.
     mean_weight: mean W_final across these inter-module edges.
     edge_label: one-line label for Cytoscape.
     edge_label_multiline: two-line label for manual editing after SVG export.
     edge_width: recommended Cytoscape edge width.
     edge_transparency: recommended Cytoscape edge transparency.

3. {GRAPHML_OUT.name}
   - Optional GraphML network with node and edge attributes.

Recommended Cytoscape workflow:
1. Import {EDGES_OUT.name} as Network from File.
   Column mapping:
     source      -> Source Node
     target      -> Target Node
     interaction -> Interaction Type
     n_edges, sum_weight, mean_weight, edge_label, edge_width -> Edge Attributes

2. Import {NODES_OUT.name} as Node Table.
   Key column: id

3. Node style:
   - Fill Color: passthrough mapping by fill_color, or discrete mapping by module.
   - Height/Width: passthrough mapping by node_size.
   - Shape: Ellipse.
   - Label: passthrough mapping by label.
   - Label font size: 14-16.

4. Edge style:
   - Width: passthrough mapping by edge_width, or continuous mapping by sum_weight.
   - Color: {edges_out_df['edge_color'].iloc[0]}.
   - Transparency: passthrough mapping by edge_transparency.
   - Label: passthrough mapping by edge_label.
   - Arrow shape: None.

5. Manual layout:
   - Stress-responsive transcription: center.
   - CYP detoxification: left.
   - Checkpoint-brake: upper right.
   - Cell-cycle execution: right, close to checkpoint-brake.
   - ECM/fibrosis/invasion: bottom.
   This layout emphasizes that stress-responsive transcription bridges metabolic,
   proliferative, and stromal remodeling layers, while cell-cycle execution and
   checkpoint-brake have the strongest inter-module connection.

6. Export:
   - Prefer SVG/PDF.
   - If exporting PNG, use Zoom 300-400% or Width 4000-6000 px.
"""

with open(README_OUT, "w", encoding="utf-8") as f:
    f.write(readme_text)

print(f"Saved README: {README_OUT}")


# =========================================================
# 11. Final report
# =========================================================

print("\n" + "=" * 80)
print("DONE. Figure 8b Cytoscape input files generated.")
print("=" * 80)
print(f"Output directory: {OUT_DIR}")
print(f"Nodes: {NODES_OUT}")
print(f"Edges: {EDGES_OUT}")
print(f"GraphML: {GRAPHML_OUT}")
print(f"Style: {STYLE_OUT}")
print(f"README: {README_OUT}")
print("=" * 80)