# K-MAD Component Ablation

This directory contains independent revision experiments for Reviewer 2 Major
Concern 3. The scripts here do not modify the original `KMAP` or
`KMAP_multiagent` implementations.

## Script

`scripts/run_ablation_leiden.py`

Inputs are frozen manuscript-aligned files:

- Original DEG-PPI: `../GSE63898_cirrhosis_hcc/GSE63898_PPI_700.tsv`
- Node-priority core: `../runs/GSE63898/node_subnetwork_from_score700_result_main/core_score700_edges.csv`
- DEWR edges: `../runs/GSE63898/DEWR_result_main/dewr_main_reconstructed_edges.csv`
- DEWR config: `../runs/GSE63898/DEWR_result_main/dewr_main_config.json`

## Ablations

- `A0_original_ppi_leiden`: original DEG-PPI + Leiden.
- `A1_node_priority_only`: node-priority filtering only, original STRING weights.
- `A2_topology_only_dewr`: topology-only DEWR score, `S_topo_norm`.
- `A3_semantic_prior_only`: semantic prior only, `S_semantic_prior`.
- `A4_topology_semantic_no_propagation`: DEWR fusion using semantic prior instead of propagated semantics.
- `A5_semantic_propagation_only`: embedding-derived top-k semantic propagation only, `S_semantic_final`.
- `A6_full_kmad`: full manuscript-aligned K-MAD, `W_final`.

Note: The submitted implementation uses embedding-derived top-k semantic
propagation rather than a trainable GAT call. Therefore the reviewer-requested
GAT/no-GAT item is represented here as propagation/no-propagation and should be
explained transparently in the revision.

## Run

Use a Python environment with:

- `pandas`
- `numpy`
- `python-igraph`
- `leidenalg`

Example:

```bash
python scripts/run_ablation_leiden.py \
  --output-dir ${KMAD_PROJECT_ROOT}/bib-kmad/results/ablation \
  --resolutions 0.6,0.8,1.0,1.2,1.5,1.8,2.0,2.2,2.5 \
  --seeds 42 \
  --min-module-size 3
```

## Current Environment Note

On 2026-08-21, the available local Python/R environments lacked Leiden support:

- `/export/usr/python/3.6.8/bin/python3`: has pandas/numpy/networkx, missing `igraph`.
- `<python-env>`: missing pandas.
- `<python-env>`: missing pandas.
- R 3.6.2 has igraph 1.2.4.2 but no `cluster_leiden`.

Attempts to install an isolated Leiden environment under `bib-kmad` failed due
to SSL/proxy/mirror access issues. No original scripts were modified.
