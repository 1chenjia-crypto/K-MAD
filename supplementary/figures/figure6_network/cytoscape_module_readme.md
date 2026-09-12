# Cytoscape input tables — 12-module K-MAD module-level network

All statistics are **frozen**. These tables are derived from
`benchmark/revision_minor10/` (frozen 2026-09-03) and the frozen module connectivity
matrix; module definitions, membership, edge weights, the matching algorithm, the random
seed (42), the permutation count (10,000), the empirical-P definition and the BH families
are **not** recomputed or redefined here. The only new content is presentation attributes
(category, colour, shape, label) and one display-only edge filter.

## Files

### `cytoscape_module_nodes.tsv` — 12 rows, one per frozen module

| Column | Meaning |
|---|---|
| `module_id` | frozen id, e.g. `seed42_r1_5_module_03`; use as the Cytoscape node key |
| `module_label` | current standardized manuscript label (`module_id_to_final_label.tsv`) |
| `module_size` | frozen module size |
| `biological_category` | broad class, derived deterministically from the frozen `biological_axis` |
| `assigned_gene_count` | genes assigned to the module (equals `module_size`; all 191 assigned genes are present in the network) |
| `color_hex` | pastel fill |
| `shape` | `ellipse` for all nodes |
| `border_color` | darker step of the same hue |
| `suggested_label` | short display label with size, e.g. `Cell-cycle execution (n = 28)` |

Category mapping (from the frozen `biological_axis`, not reassigned by hand):

| Frozen axis | Broad category |
|---|---|
| Cell cycle | Proliferation / checkpoint |
| Hepatic metabolism, Minor lipid metabolism | Hepatic metabolism |
| Immune-inflammatory, Stress/inflammation | Immune / stress |
| Stromal remodeling, Progenitor-like signaling | Stromal / epithelial |
| Growth-factor signaling | Signaling / other |

Palette: one pastel hue family per category, lightness varied within the family in frozen
module order — Proliferation/checkpoint rose (`#E8A19A`, `#F3C7C2`), Hepatic metabolism blue
(`#8FBBD9`, `#A7CBE3`, `#BFDBED`, `#D3E6F2`, `#6FA6C9`), Immune/stress green (`#9DC58C`,
`#BFD9B3`), Stromal/epithelial violet (`#B9A5D0`, `#D2C4E2`), Signaling/other sand (`#E5CE9B`).

### `cytoscape_module_edges_full.tsv` — 21 rows

Every module pair with nonzero inter-module summed `W_final` (21 of the 66 possible pairs).
`edge_weight_normalized` = `summed_W_final` / maximum inter-module `summed_W_final` (7.483,
cell-cycle execution ↔ checkpoint regulation). `rank_by_weight` = 1 is the strongest.
**Use this table for any quantitative statement.**

### `cytoscape_module_edges_visual_main.tsv` — 10 rows

**For figure drawing only.** A fixed display threshold of `summed_W_final >= 0.75` is applied
to keep the 12-node network readable; it removes 11 faint edges (0.003–0.70). This threshold
is cosmetic: **it does not enter, and cannot affect, any statistic**, and no reported value
depends on it. Every row is a subset of the full table, with `retained_for_visualization = TRUE`.

### `cytoscape_module_readme.md`

This file.

## Suggested Cytoscape mappings

Import the node table first (**Node Table**, key = `module_id`), then the edge table
(**Edge Table**, `source_module_id` → Source, `target_module_id` → Target).

| Visual property | Column | Mapping type |
|---|---|---|
| Node label | `module_label` (or `suggested_label`) | Passthrough |
| Node size | `module_size` | Continuous, e.g. 3 → 30 px mapped to 30 → 90 px |
| Node fill colour | `color_hex` | Passthrough |
| Node border colour | `border_color` | Passthrough |
| Node shape | `shape` | Passthrough |
| Edge width | `summed_W_final` or `edge_weight_normalized` | Continuous, e.g. 0.75 → 1 px, 7.48 → 8 px |
| Edge colour | fixed light grey `#C8C8C8` | Discrete / default |

## Recommended manual styling

- Pastel module fills as supplied; darker same-hue borders at ~1.5 px.
- White canvas background, black node labels (Arial 9–10 pt), no drop shadows.
- Light grey edges; thicker edges for stronger inter-module connectivity, so the
  cell-cycle execution ↔ checkpoint regulation link (7.48, ~2.9× the next strongest)
  reads as the dominant connection.
- Prefer a layout that keeps the five biological categories spatially grouped;
  colour then reinforces grouping rather than carrying it alone.
- If the figure still looks busy, raise the display threshold rather than deleting edges by
  hand, and state the threshold in the legend.

## Context worth putting in the legend

93.2 % of the total summed `W_final` in the frozen network is **within** modules
(350.44 of 376.13); the inter-module edges shown here are the remaining 6.8 %. The
module-level network is therefore a sparse summary of between-module coupling, not a
representation of the network's bulk connectivity.
