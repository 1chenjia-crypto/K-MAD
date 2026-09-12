# Literature-Aligned K-MAD Benchmark Protocol v2.0

Freeze date: 2026-08-21

Status: design frozen before DisGeNET-based module scoring.

Scope: primary six-method HCC module-discovery benchmark for the K-MAD revision.

This protocol supersedes the v1 topology/functional-resolution median-rank
benchmark as the main benchmark design. Earlier outputs remain useful as
secondary characterization, but the primary performance question is now:

> How many naturally produced modules are supported by independent HCC disease
> evidence, and what fraction of each method's modules are supported?

## Literature Basis

The benchmark follows the evaluation logic of:

- DREAM Disease Module Identification Challenge: allow native module
  granularity, filter modules by size, and score modules by independent
  disease/trait evidence rather than topological density alone.
- Core&Peel: evaluate cancer/DEG-derived modules by independent disease
  evidence and report disease-associated module counts; use an
  outcome-independent top-k sensitivity analysis when controlling module count.
- GNN4DM: summarize methods with disease coverage and relevant-module rate when
  algorithms produce different module counts and granularities.

The design deliberately does not compute a composite median-rank score.
Topology, functional enrichment, and expression replication are reported as
separate secondary evidence.

## Fixed Discovery Context

Discovery dataset:

```text
GSE63898 HCC vs cirrhosis
DEG-derived candidate genes
STRING high-confidence candidate PPI
352 candidate PPI genes / 1070 undirected edges
```

Common primary background:

```text
352 GSE63898 candidate PPI genes
```

Rationale: enrichment background is the tested network universe, not all human
genes.

Common module file:

`${KMAD_PROJECT_ROOT}/bib-kmad/new_baseline/results/hcc_benchmark_v1/benchmark_all_modules.csv`

The module collections in this file are fixed before disease-evidence scoring.

## Methods

Primary methods:

| Method | Native modules | Native behavior |
|---|---:|---|
| Leiden | 18 | non-overlapping |
| Louvain | 16 | non-overlapping |
| MCODE | 7 | non-overlapping standardized Cytoscape output |
| MCL | 45 | non-overlapping |
| ClusterONE | 60 | overlapping |
| K-MAD | 12 | non-overlapping |

Methods retain their natural module counts. No method is forced to match K-MAD
module count in the primary analysis.

## Module Validity Rule

Primary valid module size:

```text
3-100 genes after intersecting with the 352-gene background
```

Modules outside this range are excluded from primary disease-evidence scoring
and listed in a dropped-module table.

No post-hoc module merging, splitting, relabeling, or disease-evidence-based
module selection is allowed.

## Primary Disease Evidence

Primary resource:

```text
DisGeNET curated HCC disease-associated gene set
```

Required before scoring:

- a frozen DisGeNET HCC export,
- exact disease query string and/or disease identifier,
- export date,
- DisGeNET version if available,
- source URL or access route,
- SHA256 checksum,
- raw gene table,
- normalized official gene-symbol table,
- intersection with the 352-gene background.

Primary disease concept:

```text
hepatocellular carcinoma
```

Primary analysis must not use broad liver cancer, generic carcinoma, or parent
ontology propagation unless explicitly labeled as sensitivity analysis.

If a DisGeNET export is not available, primary scoring is blocked. Open Targets
direct genetic/somatic evidence may be reported as a supplemental fallback only,
not as the primary benchmark, unless the manuscript explicitly reframes the
resource limitation.

## Module-Level Test

For each valid module:

```text
module genes x DisGeNET curated HCC genes
```

Statistical test:

```text
one-sided Fisher exact test / hypergeometric over-representation
```

Background:

```text
352 candidate PPI genes
```

Multiple testing:

```text
BH-FDR across all valid modules from all six methods
```

Primary disease-associated module rule:

```text
BH-FDR < 0.05
overlap >= 2 DisGeNET HCC genes
```

The overlap >= 2 rule follows the cancer-pathway logic used by Core&Peel and
prevents single-gene hits in very small modules from dominating the result.

Required module-level output columns:

- `method`
- `module_id`
- `module_size`
- `valid_module`
- `dropped_reason`
- `hcc_gene_overlap_n`
- `hcc_gene_overlap_fraction`
- `hcc_overlap_genes`
- `odds_ratio`
- `fisher_p`
- `bh_fdr`
- `disease_associated_module`

## Primary Method-Level Metrics

Metric A: disease-associated module count

```text
N_HCC = number of valid modules with BH-FDR < 0.05 and overlap >= 2
```

Metric B: disease-associated module fraction

```text
R_HCC = N_HCC / number of valid modules
```

These two metrics are reported together. Count preserves the DREAM-style
"number of supported modules" interpretation; rate controls for different
native module counts following the relevant-module-rate logic used by GNN4DM.

Required method-level output columns:

- `method`
- `native_module_count`
- `valid_module_count`
- `dropped_module_count`
- `median_module_size`
- `unique_gene_coverage`
- `overlapping_method`
- `disease_associated_module_count`
- `disease_associated_module_fraction`
- `unique_disgenet_hcc_genes_captured`
- `fraction_disgenet_hcc_genes_captured_in_background`
- `median_odds_ratio`
- `median_minus_log10_fdr`

## Secondary: GSE25097 Expression Replication

GSE25097 is not a ranking benchmark.

It answers whether modules discovered in GSE63898 show consistent expression
behavior in an independent HCC cohort.

Report by method and module:

- direction concordance,
- replicated-module count,
- replicated-module fraction,
- signed module score/effect size,
- FDR for validation contrast.

Do not use GSE25097 to select modules, tune parameters, or decide the primary
winner.

Existing output directory:

`${KMAD_PROJECT_ROOT}/bib-kmad/new_baseline/results/gse25097_external_v1`

## Secondary: Structural Characterization

Topology is characterization, not the primary champion metric.

Report:

- conductance,
- internal density,
- weighted density,
- degree-matched density enrichment,
- gene coverage,
- module size distribution,
- overlap statistics for ClusterONE.

Do not combine these metrics into the primary score.

Existing output directory:

`${KMAD_PROJECT_ROOT}/bib-kmad/new_baseline/results/hcc_benchmark_v1`

## Supplementary: Top-k Sensitivity

Purpose: evaluate whether conclusions depend on native module counts.

Reference k:

```text
k = 12, the K-MAD valid module count
```

Top-k module sets:

| Method | Supplementary top-k rule |
|---|---|
| K-MAD | all 12 modules |
| Leiden | top 12 of 18 |
| Louvain | top 12 of 16 |
| MCODE | all 7 modules, because native count < 12 |
| MCL | top 12 of 45 |
| ClusterONE | top 12 of 60 |

Ranking must be outcome-independent and frozen before DisGeNET scoring.

Preferred ranking:

```text
CRank, following Core&Peel
```

If CRank cannot be executed in the local environment, the fallback intrinsic
ranking must be declared and frozen before disease scoring. It may use only
network-intrinsic quantities such as module cohesion, boundary separation,
module size, and edge weights. It must not use DisGeNET, Open Targets,
GSE25097, pathway enrichment, or manuscript interpretation.

Top-k sensitivity reports the same `N_HCC` and `R_HCC` metrics, clearly labeled
as supplementary.

## Supplementary: Ablation

A0-A6 remains a separate component-ablation analysis.

Do not merge A0-A6 into the six-method primary benchmark table.

Frozen ablation location:

`${KMAD_PROJECT_ROOT}/bib-kmad/results/ablation`

## Supplementary: Robustness

Planned robustness analyses:

- Leiden/K-MAD resolution sensitivity,
- stochastic seed sensitivity where applicable,
- module-set similarity by Jaccard, ARI, and NMI for non-overlapping methods,
- overlap-aware best-match Jaccard for ClusterONE,
- module size versus robustness plots,
- degree-preserving rewiring negative control.

These are supplementary and must not redefine the primary disease-evidence
metric after results are seen.

## Primary Output Directory

Planned output directory:

`${KMAD_PROJECT_ROOT}/bib-kmad/new_baseline/results/disgenet_hcc_disease_relevance_v2`

Required files:

- `disgenet_hcc_resource_manifest_v2.json`
- `disgenet_hcc_raw_export_v2.csv`
- `disgenet_hcc_supported_genes_v2.csv`
- `disgenet_hcc_supported_genes_in_352_background_v2.csv`
- `module_disease_relevance_v2.csv`
- `method_disease_relevance_summary_v2.csv`
- `topk_crank_sensitivity_module_relevance_v2.csv`
- `topk_crank_sensitivity_method_summary_v2.csv`
- `structural_characterization_secondary_v2.csv`
- `gse25097_replication_secondary_v2.csv`
- `benchmark_notes_v2.md`

## Manuscript Positioning

Suggested Methods language:

> Because no accepted ground truth exists for disease-context functional
> modules, we adopted an evaluation strategy following the DREAM Disease Module
> Identification Challenge and subsequent module-benchmarking studies. Methods
> retained their native module granularity, while module relevance was assessed
> using independent HCC disease evidence with FDR control. Module-count
> differences were additionally examined using an outcome-independent top-k
> sensitivity analysis following Core&Peel.

Suggested Results positioning:

- Primary result: DisGeNET HCC disease-associated module count and fraction.
- Replication result: GSE25097 direction/effect-size consistency.
- Structural result: topology explains algorithm behavior but does not define
  biological superiority.
- Ablation result: K-MAD component contribution, separate from baseline
  comparison.

## Locked Decisions After Scoring Starts

After DisGeNET module-level scoring begins, do not change:

- DisGeNET export,
- HCC disease concept,
- 352-gene background,
- valid module size range,
- overlap >= 2 rule,
- Fisher/hypergeometric test,
- BH-FDR threshold,
- all-method FDR correction scope,
- fixed module collections,
- primary count/rate metrics,
- no-composite-score rule.
