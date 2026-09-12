# Representative-module selection audit for Reviewer 2 Concern 5

## Scope
This audit uses existing frozen outputs only. No K-MAD discovery, clustering, module membership, covariate selection, or manuscript/response text was modified.

## Frozen primary partition
- Frozen K-MAD partition: `${KMAD_PROJECT_ROOT}/bib-kmad/revision_frozen_benchmark_r1_5_20260901/03_ablation_A0_A6/source_partitions/A6_full_kmad/all_modules.csv`
- Resolution: 1.5; seed: 42.
- Frozen DEWR/input network evidence: `${KMAD_PROJECT_ROOT}/bib-kmad/revision_frozen_benchmark_r1_5_20260901/03_ablation_A0_A6/source_partitions/A6_full_kmad/aggregate_metrics.csv`.
- Candidate universe: `${KMAD_PROJECT_ROOT}/GSE63898_cirrhosis_hcc/GSE63898_sig_genes_p0.01_logFC1.0.csv` with 605 unique genes.
- K-MAD network size: 195 nodes / 752 edges.
- K-MAD retained modules: 12; assigned genes: 191; unassigned genes: 414.

## Representative modules checked
The manuscript representative modules map to frozen r=1.5 modules as follows:

| Representative module | Frozen module | Axis check |
|---|---|---|
| Cell-cycle execution | seed42_r1_5_module_03 | proliferative/mitotic execution |
| Checkpoint-brake | seed42_r1_5_module_11 | cell-cycle restraint/checkpoint regulation |
| CYP detoxification | seed42_r1_5_module_01 | hepatic metabolic/detoxification loss |
| Stress-responsive transcription | seed42_r1_5_module_04 | stress/inflammatory remodeling |
| ECM/fibrosis/invasion | seed42_r1_5_module_05 | stromal/fibrotic remodeling |

## Evidence timeline
- Discovery-set functional annotation exists for the r=1.5 partition in `${KMAD_PROJECT_ROOT}/runs/GSE63898/DEWR_result_main/leiden/resolution_1_5/module_validation_step1/module_functional_labels.csv` and `${KMAD_PROJECT_ROOT}/runs/GSE63898/DEWR_result_main/leiden/resolution_1_5/module_validation_step1/module_enrichment_summary.csv`.
- External GSE25097 all-module replication results are in `${KMAD_PROJECT_ROOT}/bib-kmad/benchmark/revision_c4/gse25097_module_replication_full.tsv` and include all 12 frozen K-MAD modules, with a `figure9_representative` flag rather than filtering to representatives only.
- TCGA-LIHC all-module survival results are in `${KMAD_PROJECT_ROOT}/bib-kmad/benchmark/revision_c4/tcga_univariate_cox_all_modules.tsv` and `${KMAD_PROJECT_ROOT}/bib-kmad/benchmark/revision_c4/tcga_multivariable_cox_all_modules.tsv` and include all 12 frozen K-MAD modules.

## Selection-bias audit
I found no file evidence that the five representative modules were selected after inspecting GSE25097 or TCGA survival significance. However, because an explicit dated prespecification document for this exact five-module display set was not recovered, the word `prespecified` should be avoided.

The safest wording consistent with the recovered files is:

> Representative modules were selected for detailed visualization to span distinct biological programs identified from discovery-set functional annotation, rather than according to external-cohort or survival significance. These representative modules were illustrative examples; all frozen K-MAD modules were evaluated uniformly in GSE25097 and TCGA-LIHC.

## Confidence scores
Conventional baselines do not have a comparable K-MAD/E-Agent confidence score. Historical E-Agent confidence files exist, but they are not treated as valid revised r=1.5 frozen confidence scores here because the revised circularity strategy separates Reactome external benchmarking from internal E-Agent characterization.
