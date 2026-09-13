# HCC Controlled Benchmark Protocol v1.0

Freeze date: 2026-08-21  
Status: protocol frozen; common evaluator not yet executed  
Scope: cirrhosis-HCC module-discovery benchmark for reviewer-response analyses

This protocol defines the HCC benchmark rules before running the unified
evaluator. It combines the frozen A0-A6 component-ablation outputs with the
newly completed Louvain, MCL, and ClusterONE baseline outputs. Existing results
must not be retrospectively tuned after viewing benchmark scores.

## Benchmark Type

Primary benchmark type: end-to-end workflow benchmark.

Common starting point:

```text
GSE63898 HCC vs cirrhosis DEGs
605 candidate genes
STRING-derived candidate PPI, score > 700
352 nodes / 1070 undirected edges
edge weight = combined_score / 1000
```

Fairness rule:

- Leiden, Louvain, MCODE, MCL, and ClusterONE are evaluated as conventional
  baseline workflows starting directly from the 352-node/1070-edge candidate
  PPI.
- K-MAD also starts from the same candidate PPI, but node-priority filtering and
  DEWR topology-semantic reconstruction are part of the K-MAD workflow. Its
  final module-detection graph is therefore 195 nodes / 752 edges.
- The frozen A0-A6 ablation protocol separately addresses component attribution
  and matched-graph comparisons. This benchmark should not be interpreted as a
  matched-final-graph benchmark.

## Method Sources

| Method | Status | Source |
|---|---|---|
| Leiden | available_standardized | `${KMAD_PROJECT_ROOT}/bib-kmad/results/ablation/A0_original_ppi_leiden` |
| Louvain | available_standardized | `${KMAD_PROJECT_ROOT}/bib-kmad/new_baseline/results/louvain` |
| MCODE | available_standardized_with_manual_parameter_verification | `${KMAD_PROJECT_ROOT}/bib-kmad/new_baseline/results/mcode` |
| MCL | available_standardized | `${KMAD_PROJECT_ROOT}/bib-kmad/new_baseline/results/mcl` |
| ClusterONE | available_standardized | `${KMAD_PROJECT_ROOT}/bib-kmad/new_baseline/results/clusterone` |
| K-MAD | available_standardized | `${KMAD_PROJECT_ROOT}/bib-kmad/results/ablation/A7_full_kmad` |

MCODE note: user-provided Cytoscape MCODE raw module gene lists were found under
`${KMAD_PROJECT_ROOT}/bib-kmad/benchmark/cirrhosis-hcc/mcode` and
were standardized into the required output contract under
`${KMAD_PROJECT_ROOT}/bib-kmad/new_baseline/results/mcode`.
The user reported that Cytoscape MCODE was run with default/recommended
settings. Exact Cytoscape version, MCODE plugin version, and exact parameter
values remain unresolved and require manual verification.

## Standard Output Contract

Every method entering the evaluator must have:

- `input_edges.csv`
- `all_modules.csv`
- `gene_membership.csv`
- `aggregate_metrics.csv`
- `run_manifest.json`

ClusterONE is allowed to be overlapping. Its `gene_membership.csv` may contain
multiple assigned rows per gene. Evaluator metrics must use unique-gene coverage
for method-level coverage and module-level rows for module-quality metrics.

## Available Method Summary

Current standardized method outputs:

| Method | Graph nodes | Graph edges | Valid modules | Assigned genes | Unique gene coverage | Notes |
|---|---:|---:|---:|---:|---:|---|
| Leiden | 352 | 1070 | 18 at resolution 1.5 | pending evaluator extraction | pending evaluator extraction | A0 original PPI Leiden; seed 42; resolution sweep available |
| Louvain | 352 | 1070 | 16 | 338 | 0.960227 | igraph `community_multilevel` |
| MCL | 352 | 1070 | 45 | 293 | 0.832386 | local Markov clustering; inflation 2.0 |
| ClusterONE | 352 | 1070 | 60 | 320 | 0.909091 | overlapping; 410 assigned rows, 80 multi-module genes |
| K-MAD | 195 | 752 | 12 at resolution 1.5 | pending evaluator extraction | pending evaluator extraction | Full K-MAD W_final; seed 42; resolution sweep available |

MCODE has been standardized from user-provided raw module files: 7 modules, 69 assigned genes, gene coverage 0.196023.

## Parameters Frozen for Existing Outputs

### Leiden

- Source: frozen A0 component-ablation output.
- Graph: 352 nodes / 1070 edges.
- Edge weight: `combined_score / 1000`.
- Implementation: `leidenalg.find_partition`.
- Objective: `RBConfigurationVertexPartition`.
- Resolutions available: 0.6, 0.8, 1.0, 1.2, 1.5, 1.8, 2.0, 2.2, 2.5.
- Primary benchmark resolution: 1.5 unless changed before evaluator execution.
- Seed: 42.
- Minimum module size: 3.

### Louvain

- Source: `new_baseline/results/louvain`.
- Graph: 352 nodes / 1070 edges.
- Edge weight: `combined_score / 1000`.
- Implementation: `igraph.Graph.community_multilevel`.
- Seed: not exposed by igraph `community_multilevel`.
- Minimum module size: 3.

### MCODE

- Source raw module directory:
  `${KMAD_PROJECT_ROOT}/bib-kmad/benchmark/cirrhosis-hcc/mcode`.
- Standardized source:
  `${KMAD_PROJECT_ROOT}/bib-kmad/new_baseline/results/mcode`.
- Graph: 352 nodes / 1070 edges.
- Evaluator edge weight: `combined_score / 1000`.
- Implementation: Cytoscape MCODE plugin.
- Parameter status: user reported default/recommended settings.
- Minimum module size for evaluator inclusion: 3.
- Valid modules: 7.
- Assigned genes: 69.
- Gene coverage: 0.196023.
- Unresolved/manual verification: Cytoscape version, MCODE plugin version,
  exact MCODE parameters, and whether MCODE used weighted or unweighted network
  in Cytoscape.

### MCL

- Source: `new_baseline/results/mcl`.
- Graph: 352 nodes / 1070 edges.
- Edge weight: `combined_score / 1000`.
- Implementation: local numpy Markov clustering implementation in
  `new_baseline/scripts/run_hcc_new_baselines.py`.
- Self-loop weight: 1.0.
- Expansion: 2.
- Inflation: 2.0.
- Max iterations: 100.
- Prune threshold: 1e-6.
- Convergence tolerance: 1e-6.
- Completed run converged: true.
- Completed run iterations: 16.
- Minimum module size: 3.

### ClusterONE

- Source: `new_baseline/results/clusterone`.
- Graph: 352 nodes / 1070 edges.
- Edge weight: `combined_score / 1000`.
- Implementation: official `cluster_one-1.0.jar`.
- Jar path:
  `${KMAD_PROJECT_ROOT}/bib-kmad/new_baseline/tools/cluster_one-1.0.jar`.
- Jar SHA256:
  `3344c954df388f5cfe9795e0db375ae7189334a1eacb5bd3121507b33765a16b`.
- Input format: `edge_list`.
- Output format: `csv`.
- Minimum module size: 3.
- Min density: ClusterONE default auto.
- Max overlap: ClusterONE default.
- Penalty: ClusterONE default.
- Overlap handling: preserve overlapping modules.

### K-MAD

- Source: frozen A6 component-ablation output.
- Starting graph: same 352-node/1070-edge candidate PPI.
- Final module graph: 195 nodes / 752 edges.
- Edge weight: `W_final`.
- Implementation: K-MAD node-priority + DEWR + Leiden.
- Leiden objective: `RBConfigurationVertexPartition`.
- Resolutions available: 0.6, 0.8, 1.0, 1.2, 1.5, 1.8, 2.0, 2.2, 2.5.
- Primary benchmark resolution: 1.5 unless changed before evaluator execution.
- Seed: 42.
- Minimum module size: 3.
- DEWR parameters are frozen in
  `${KMAD_PROJECT_ROOT}/bib-kmad/protocols/ablation_protocol_v1.0.md`.

## Benchmark Metrics

The first unified evaluator must report complete module collections, not
selected representative modules.

### Coverage and Granularity

Primary:

- Unique gene coverage.

Auxiliary:

- valid module count.
- median module size.
- unassigned genes.
- overlapping membership count for ClusterONE.

### Topology

Primary:

- module conductance.
- degree-matched density enrichment.

Auxiliary:

- internal density.
- weighted density.
- mean edge weight.
- modularity only for non-overlapping partition methods where applicable.

ClusterONE should not be forced into ordinary global modularity or ordinary
partition ARI/NMI because it is overlapping.

### Functional Coherence

Primary:

- functional-module rate: significant modules / all valid modules.
- functional specificity.

Auxiliary:

- best adjusted P value per module.
- nonredundant enriched term count.

Circularity note: GO/KEGG/Reactome/Hallmark enrichment can be used as common
functional characterization, but should not be described as fully independent
validation because related resources may overlap with E-Agent evaluation.
Held-out functional resources must be audited separately before use.

### Robustness

Planned but not executed under this protocol:

- seed stability for stochastic methods.
- resolution or method-specific parameter sensitivity.
- ClusterONE overlap-aware module stability using best-match Jaccard.

## Statistical Rules

These rules are frozen before evaluator execution:

- Module-level continuous metrics such as conductance, density enrichment, and
  functional specificity: report distributions by method.
- Overall comparison: Kruskal-Wallis test where appropriate.
- K-MAD vs each baseline: pairwise Wilcoxon/Mann-Whitney tests with BH-FDR
  correction.
- Functional-module rate: report proportions with confidence intervals; use
  Fisher exact or bootstrap CI depending on final evaluator table structure.
- Do not compute a weighted composite overall score. Report per-metric ranks and
  median rank only as descriptive summaries.
- Interpret results as association/benchmark evidence, not proof that K-MAD is
  universally superior.

## File Checksums

### Common Input

| File | SHA256 |
|---|---|
| `${KMAD_PROJECT_ROOT}/GSE63898_cirrhosis_hcc/GSE63898_PPI_700.tsv` | `f9930e121c33e608f05caecd1e2cf0e267e3fc169b75f36d9bab854e8e5f0953` |

### Standardized Existing Sources

| Method | File | SHA256 |
|---|---|---|
| Leiden | `A0_original_ppi_leiden/all_modules.csv` | `050c487d973b1922562bc04556f7664a5c5102a17b5ef0a673bf3e73094bfe23` |
| Leiden | `A0_original_ppi_leiden/gene_membership.csv` | `de77cb3515f81cc6c165ff4f158a03a28619e1f3f717adabbe474a59dcaf6bb8` |
| Leiden | `A0_original_ppi_leiden/aggregate_metrics.csv` | `4e8bcf74f4a6144fa0bb410d393b044c02432e9fc45fc6e9404c853be04f7faf` |
| K-MAD | `A7_full_kmad/all_modules.csv` | `6d466c7ece25943d4f6a7730acaab0d7d7921c4a12dae91a1f193f9a85f43192` |
| K-MAD | `A7_full_kmad/gene_membership.csv` | `e26d8b038da4e4c5635da606a5f1c1128fc38eaf729ffb130efb9c9838d73fb4` |
| K-MAD | `A7_full_kmad/aggregate_metrics.csv` | `1c66b10f25bdb3b83799f8b8c40c090bab19452b5c600a64dccef40c85d3a733` |
| Louvain | `new_baseline/results/louvain/all_modules.csv` | `41c076075352282d018dfcc3f3386de3f85cc2983c0b5d1f4fba902247207e2e` |
| MCL | `new_baseline/results/mcl/all_modules.csv` | `43befd4f35bb2286eff10ab0dd890e1623a4139788b7769cd84bc156f8e13603` |
| ClusterONE | `new_baseline/results/clusterone/all_modules.csv` | `5e5f64d21c56cc68a005929381f902b6bbee98fe32e866aa767f5e774f795542` |
| MCODE | `new_baseline/results/mcode/all_modules.csv` | `732db8362687fdc1d536af0868926d3150f9a6b5deb20c12ff603cd6225dbdff` |
| MCODE | `new_baseline/results/mcode/gene_membership.csv` | `f04874698acb3bfd98ae1d6392f9d773431b0848ea603877a7fdbbb6cf22aebc` |
| MCODE | `new_baseline/results/mcode/aggregate_metrics.csv` | `1379e64afbdb4b33216ec3bb8829b09137479da3950bf5ec2e0cff4a452ed44a` |
| MCODE | `new_baseline/results/mcode/run_manifest.json` | `a45edd77c6d4449311c8bd47722739fbca16fc2a4b3fc342e1eb9ca2adc06607` |

### New Baseline Global Outputs

| File | SHA256 |
|---|---|
| `new_baseline/results/new_baseline_aggregate_metrics.csv` | `9e10bbdd9cf754f2add7b7e195af6106d93a3ef5ab8023685d38ea4587db633b` |
| `new_baseline/results/new_baseline_all_modules.csv` | `45bf2d1c4010f458c8c8823ac273e0a038ff68390c30be42ee71488024688498` |
| `new_baseline/results/new_baseline_run_manifest.json` | `3281241c39fcb7aced3fc85af70df14b15fefff91b6956f90b76c0dd3014b550` |
| `new_baseline/scripts/run_hcc_new_baselines.py` | `2a89dfee2a7c4028d23ae5510aaa63d17e627b29134365daae8bf1ef9bc8c76e` |

## Prepared but Not Executed

The unified evaluator is not executed under this protocol-freeze step.

Planned evaluator output directory:

`${KMAD_PROJECT_ROOT}/bib-kmad/new_baseline/results/hcc_benchmark_v1`

Planned output files:

- `benchmark_all_modules.csv`
- `benchmark_module_metrics.csv`
- `benchmark_method_summary.csv`
- `benchmark_pairwise_statistics.csv`
- `benchmark_manifest.json`

Manual review required before execution:

- Manually verify Cytoscape version, MCODE plugin version, and exact default
  parameter values.
- Confirm whether Leiden and K-MAD primary resolution should be fixed at 1.5.
- Confirm degree-matched null details: number of permutations, random seed,
  degree-bin construction, and whether weighted strength should also be matched.
- Audit enrichment resources before functional benchmark execution.
