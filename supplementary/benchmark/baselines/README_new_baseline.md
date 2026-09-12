# New Baseline Benchmark Workspace

Purpose: add reviewer-requested baseline methods for the cirrhosis-HCC K-MAD
revision without modifying the frozen A0-A6 ablation outputs.

All new baseline scripts, protocols, logs, and results should stay under:

`${KMAD_PROJECT_ROOT}/bib-kmad/new_baseline`

## Current Primary Benchmark Direction

The primary benchmark design is now:

`protocols/literature_aligned_benchmark_protocol_v2.0.md`

Machine-readable companion:

`protocols/literature_aligned_benchmark_protocol_v2.0.yaml`

This v2 design follows the DREAM Disease Module Identification Challenge,
Core&Peel, and GNN4DM evaluation logic:

- methods retain native module counts and granularities;
- valid modules are 3-100 genes;
- the primary background is the 352-gene GSE63898 candidate PPI universe;
- primary disease relevance is DisGeNET curated HCC gene enrichment by
  Fisher/hypergeometric test with BH-FDR control;
- primary method metrics are disease-associated module count and
  disease-associated module fraction;
- no composite median-rank score is used as the main benchmark.

Earlier outputs remain useful, but their roles are narrowed:

- `results/hcc_benchmark_v1`: structural characterization and reusable fixed
  six-method module table.
- `results/gse25097_external_v1`: independent expression replication, not
  method ranking.
- `results/functional_resolution_v1`: supplementary functional-resolution
  characterization.
- `results/ablation` outside this workspace: A0-A6 component attribution,
  separate from the six-method benchmark.

Primary disease-evidence scoring should not start until a frozen DisGeNET HCC
export is available and recorded with checksum and gene-symbol normalization.

## Boundary

Do not modify or rerun:

`${KMAD_PROJECT_ROOT}/bib-kmad/results/ablation`

The frozen ablation protocol remains:

`${KMAD_PROJECT_ROOT}/bib-kmad/protocols/ablation_protocol_v1.0.*`

## Primary HCC Input

First-pass end-to-end baseline benchmark should use the same original
cirrhosis-HCC candidate PPI:

`${KMAD_PROJECT_ROOT}/GSE63898_cirrhosis_hcc/GSE63898_PPI_700.tsv`

Expected graph scale after cleaning:

- 352 nodes
- 1070 undirected edges
- edge weight: `combined_score / 1000`

## Planned Baselines

Initial HCC baseline methods:

- Louvain
- MCL
- ClusterONE

Existing manuscript/reference methods to be integrated later:

- PPI-Leiden
- MCODE
- Full K-MAD

## Standard Output Contract

Each method should write to:

`new_baseline/results/<method_name>/`

Required files:

- `input_edges.csv`
- `all_modules.csv`
- `gene_membership.csv`
- `aggregate_metrics.csv`
- `run_manifest.json`

Minimum fields:

- method
- module id
- gene
- module size
- assigned/unassigned status where applicable
- parameter values
- package/software versions
- input file SHA256

## Matched-Network Supplement

After the first end-to-end baseline pass, prepare a matched-network benchmark
using the A2-A6 matched DEWR edge universe:

`${KMAD_PROJECT_ROOT}/runs/GSE63898/DEWR_result_main/dewr_main_reconstructed_edges.csv`

Expected matched graph scale:

- 195 nodes
- 752 edges

This benchmark is for separating algorithmic differences from node-selection
effects.
