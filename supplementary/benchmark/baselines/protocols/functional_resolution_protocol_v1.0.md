# Functional-Resolution Evaluator Protocol v1.0

Freeze date: 2026-08-21

Scope: secondary benchmark analysis for Reviewer 1 Concern 1 and Reviewer 2 Major Concern 3. This protocol evaluates whether full module collections differ in functional redundancy and functional-theme resolution. It does not rerun module discovery, tune clustering parameters, or change the completed A0-A6 component-ablation outputs.

## Inputs

- Module-level benchmark metrics:
  `${KMAD_PROJECT_ROOT}/bib-kmad/new_baseline/results/hcc_benchmark_v1/benchmark_module_metrics.csv`
- Enrichment detail:
  `${KMAD_PROJECT_ROOT}/bib-kmad/new_baseline/results/hcc_benchmark_v1/benchmark_enrichment_detail.csv`
- A0-A6 ablation aggregate metrics:
  `${KMAD_PROJECT_ROOT}/bib-kmad/results/ablation/ablation_aggregate_metrics.csv`

These inputs were generated before this evaluator. The evaluator reuses the existing enrichment table and does not introduce new gene-set databases.

## Module Collections

The six HCC benchmark methods are evaluated as complete module collections:

- Leiden
- Louvain
- MCODE
- MCL
- ClusterONE
- K-MAD

The component-ablation summary uses the frozen A0-A6 variants at resolution 1.5:

- A0 original PPI + Leiden: 352 nodes / 1070 edges
- A1 node-priority only: 213 nodes / 864 edges
- A2-A6 matched DEWR graph: 195 nodes / 752 edges

## Functional-Resolution Metrics

Significant enrichment terms are defined as FDR <= 0.05. For each module, at most the top 10 significant terms are retained, ranked by FDR, nominal P value, and term name.

For each method, the evaluator reports:

- `Functional_Module_Rate`: fraction of modules with at least one significant term.
- `Unique_Term_Ratio`: number of unique top significant database-term keys divided by total retained top significant terms.
- `Unique_Functional_Tokens`: number of unique normalized tokens across retained top terms.
- `Median_Module_Functional_Specificity`: median of the existing `Functional_Specificity` field from the frozen HCC benchmark.
- `Median_TopTerm_MinusLog10FDR`: median enrichment strength among retained top terms.
- `Median_Pairwise_Term_Jaccard`: median pairwise Jaccard similarity of exact retained database-term keys between modules from the same method.
- `Median_Pairwise_Token_Jaccard`: median pairwise Jaccard similarity of tokenized enriched-term labels between modules from the same method.
- `High_Redundancy_ModulePair_Rate_TokenJaccard_ge_0_5`: fraction of same-method module pairs with token Jaccard >= 0.5.

## Interpretation Rules

This evaluator is not a composite superiority score. It is intended to separate the following questions:

1. Whether a method produces functionally annotated modules.
2. Whether its enriched functional labels are repeatedly reused across modules.
3. Whether K-MAD preserves functional support while avoiding excessive repeated top-term labels.

Because the evaluator relies on GO/KEGG/Reactome/Hallmark enrichment already used for characterization, it should be described as functional-resolution characterization rather than fully independent disease validation.

## Outputs

Output directory:
`${KMAD_PROJECT_ROOT}/bib-kmad/new_baseline/results/functional_resolution_v1`

Main outputs:

- `functional_resolution_method_summary.csv`
- `functional_resolution_module_terms.csv`
- `functional_resolution_pairwise_redundancy.csv`
- `functional_resolution_top_terms.csv`
- `functional_resolution_manifest.json`
- `ablation_r1_5_summary.csv`

## Unresolved Items

- This protocol does not yet include a held-out disease-resource evaluator. A separate protocol should be frozen before using any external disease resource such as DisGeNET, COSMIC Cancer Gene Census, Open Targets, or HCC-specific curated gene sets.
- Token-based term redundancy is a coarse lexical approximation and should not be overinterpreted as ontology semantic similarity.
