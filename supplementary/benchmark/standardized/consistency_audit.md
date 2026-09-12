# BIB-26-1116 pre-freeze consistency audit

Timestamp: 2026-09-03T18:01:20.329947

Scope: read existing files only; no module discovery rerun, no benchmark recomputation, no result-table edits.

## Executive status

| Item | Status | Short conclusion |
|---|---|---|
| 1. CRC benchmark manifest | NEEDS WORDING FIX | The current manuscript/main table uses `direct_reference/benchmark_C_direct.tsv` plus `final_adapted_corepeel/manifest.json`; the older scenario-local CRC manifest under `benchmark/colorectal-adenoma/` is a ge1/pan-cancer-reference re-evaluation and must not be cited as the direct-reference manuscript manifest. |
| 2. v2 terminology / metric consistency | NEEDS WORDING FIX | `v2` historically means pair-level module-Reactome association metrics; the current frozen manuscript table is unique pathway-level. The 195-node/12-module HCC partition is a discovery/partition fact and is not numerically expected to match pathway-level benchmark denominators. |
| 3. HCC-side MCODE | PASS with wording caveat | The frozen MCODE membership source is consistent, but complete partition reports 7 MCODE modules whereas final direct benchmark reports 6 modules entering Reactome ORA because one module has only 2 Reactome-universe genes and fails the min module size filter. Do not describe these as conflicting module counts. |

## 1. CRC benchmark manifest audit

### Current formal CRC benchmark main table

The current manuscript-facing table is in:

- `${KMAD_PROJECT_ROOT}/bib-kmad/benchmark/FINAL_MANUSCRIPT_TABLES.md`
- source stated at lines/section text: `direct_reference/benchmark_C_direct.tsv`, `direct_reference/significance_fisher_C.tsv`
- benchmark table file: `${KMAD_PROJECT_ROOT}/bib-kmad/benchmark/direct_reference/benchmark_C_direct.tsv`
- evaluator manifest: `${KMAD_PROJECT_ROOT}/bib-kmad/benchmark/final_adapted_corepeel/manifest.json`
- direct reference documentation: `${KMAD_PROJECT_ROOT}/bib-kmad/benchmark/direct_reference/README.md`

Evidence from `FINAL_MANUSCRIPT_TABLES.md`:

- Declares evaluator frozen in `final_adapted_corepeel/` and disease reference in `direct_reference/`.
- Primary direct-reference sizes: HCC 120, colorectal adenocarcinoma 82, cutaneous melanoma 30.
- CRC main row: K-MAD 55/158 = 0.348, rank by fraction 1; source `direct_reference/benchmark_C_direct.tsv`.

Evidence from `direct_reference/benchmark_C_direct.tsv`:

| scenario | reference | method | sig | supported | fraction | rank_frac |
|---|---|---:|---:|---:|---:|---:|
| colorectal-adenoma | colorectal_adenocarcinoma | K-MAD | 158 | 55 | 0.348101 | 1 |
| colorectal-adenoma | colorectal_adenocarcinoma | ClusterONE | 501 | 161 | 0.321357 | 2 |
| colorectal-adenoma | colorectal_adenocarcinoma | PPI-Leiden | 345 | 110 | 0.318841 | 3 |
| colorectal-adenoma | colorectal_adenocarcinoma | MCL | 398 | 121 | 0.304020 | 4 |
| colorectal-adenoma | colorectal_adenocarcinoma | Louvain | 334 | 100 | 0.299401 | 5 |
| colorectal-adenoma | colorectal_adenocarcinoma | MCODE | 263 | 72 | 0.273764 | 6 |

### Evaluator/manifest consistency

`final_adapted_corepeel/manifest.json` records:

- Reactome ORA with full Reactome annotated universe.
- BH FDR < 0.05.
- minGSSize = 10, maxGSSize = 500.
- per-module ORA + per-module BH.
- pathway-level evaluation.
- full-pathway disease support >= 2.
- supported_fraction = supported/significant as supplementary size-normalized metric.
- primary background = full Reactome annotated universe.

`_run_final_benchmark.py` confirms implementation:

- `MIN_GS, MAX_GS = 10, 500`.
- `evaluate_reactomepa()` tests Reactome pathways per module, BH-adjusts within each module, aggregates significant terms by method-level union/deduplication.
- `support = len(full_pathway ∩ reference_genes) >= 2`.
- `METHOD_ORDER = [K-MAD, PPI-Leiden, Louvain, MCL, ClusterONE, MCODE]` via `_run_reactome_full_universe.py`.
- bootstrap seed default = 42 inside `evaluate_reactomepa(..., boot_B=2000, seed=42)`.

### Old manifest / new result mixing risk

The scenario-local CRC file:

- `${KMAD_PROJECT_ROOT}/bib-kmad/benchmark/colorectal-adenoma/benchmark_manifest.json`

is not the manifest for the current direct-reference manuscript main table. It records:

- `open_targets_reference`: high-confidence ge1, not direct reference C.
- reference sizes: colorectal_adenoma = 506, colorectal_adenocarcinoma = 800.
- primary background: scenario-specific full DE candidate gene universe, not full Reactome annotated universe.
- eligible pathways min3 in U = 387.
- result file: `${KMAD_PROJECT_ROOT}/bib-kmad/benchmark/colorectal-adenoma/benchmark_primary_summary.tsv`, where MCODE ranks #1 and K-MAD ranks #2 on both CRC references.

This is a real documentation/path consistency hazard. It is not evidence that the direct-reference result is wrong, but any Response/Supplementary citation saying the CRC main result uses `benchmark/colorectal-adenoma/benchmark_manifest.json` would be incorrect.

Status: NEEDS WORDING FIX.

Recommended citation for current formal CRC benchmark:

- result: `bib-kmad/benchmark/direct_reference/benchmark_C_direct.tsv`
- evaluator manifest: `bib-kmad/benchmark/final_adapted_corepeel/manifest.json`
- reference audit/documentation: `bib-kmad/benchmark/direct_reference/README.md` and `ref_C_colorectal_adenocarcinoma.json`

## 2. v2 terminology / metric consistency audit

### Historical v2 / pair-level outputs

Files and actual unit:

| File | Terminology | Actual statistical unit / denominator | Status for current main benchmark |
|---|---|---|---|
| `${KMAD_PROJECT_ROOT}/bib-kmad/benchmark-v2/benchmark_protocol_v2.md` | v2; primary unit | significant module-Reactome pathway association; denominator `significant_pairs` | OLD / not current manuscript main metric |
| `${KMAD_PROJECT_ROOT}/bib-kmad/benchmark-v2/stage1_with_crc_mcode/benchmark_primary_summary.tsv` | v2 primary summary | `supported_pairs / significant_pairs` | OLD pair-level; do not mix with current pathway-level |
| `${KMAD_PROJECT_ROOT}/multi-disease/melanoma/six_method_benchmark_v2/benchmark_primary_summary.tsv` | six_method_benchmark_v2 | `supported_pairs / significant_pairs` | OLD pair-level; do not mix with current pathway-level |
| `${KMAD_PROJECT_ROOT}/additional_scenario_summary.tsv` | historical audit summary | preserves old pair-level fractions and marks compatible_with_current_corepeel = NO | audit-only |

Evidence: `benchmark-v2/benchmark_protocol_v2.md` states “Primary unit: significant module-Reactome pathway association.” The stage1 CRC summary columns include `significant_pairs`, `supported_pairs`, `unique_significant_pathways`, and `unique_supported_pathways`; its `supported_fraction` equals `supported_pairs/significant_pairs`, not unique pathway-level fraction.

### Current pathway-level outputs

Files and actual unit:

| File | Actual statistical unit / denominator | Notes |
|---|---|---|
| `${KMAD_PROJECT_ROOT}/bib-kmad/benchmark/direct_reference/benchmark_C_direct.tsv` | unique disease-supported Reactome pathways / unique significant Reactome pathways | Current manuscript-facing primary C direct table. |
| `${KMAD_PROJECT_ROOT}/bib-kmad/benchmark/final_adapted_corepeel/benchmark_disease_specific.tsv` | unique pathway-level, disease-specific/germline-clinical reference set B | Sensitivity/reference comparison; not current C direct main table. |
| `${KMAD_PROJECT_ROOT}/bib-kmad/benchmark/colorectal-adenoma/benchmark_primary_summary.tsv` | unique pathway-level but ge1/pan-cancer reference and DE candidate universe | Current evaluator family, but not current direct-reference manuscript main. |
| `${KMAD_PROJECT_ROOT}/bib-kmad/benchmark/melanoma/benchmark_primary_summary.tsv` | unique pathway-level but ge1/pan-cancer reference and DE candidate universe | Current evaluator family, but not current direct-reference manuscript main. |
| `${KMAD_PROJECT_ROOT}/bib-kmad/revision_frozen_benchmark_r1_5_20260901/05_corepeel_benchmark/corepeel_pathway_level_baseline_r1_5.tsv` | unique pathway-level with earlier HCC ge1/non-literature reference and 605 background | Intermediate; gives HCC K-MAD 113/151 and cirrhosis 69/151. Superseded by final direct-reference table according to `final_adapted_corepeel/manifest.json`. |

### Response / Methods consistency

`FINAL_MANUSCRIPT_TABLES.md` is internally careful in several places:

- It states the main metric as unique disease-supported Reactome pathways / unique significant Reactome pathways.
- It states older 842/240 figures belong to reference A and should not be mixed into main table.
- It states `final_adapted_corepeel/manifest.json` supersedes earlier DE-background/full-grid-BH numbers such as HCC 113/151.
- It states ranks are not uniformly significant and CRC is nominally first only under direct C.

Potential issue: any response/supplement table still using HCC 113/151 = 0.748 or CRC/melanoma pair-level fractions such as CRC 36/165 = 0.218 or melanoma 108/515 = 0.210 as the main table would mix old levels. Those values should be described only as historical/intermediate/sensitivity where retained.

### HCC 195-node / 12-module vs benchmark v2 numbers

No real numeric conflict.

- `revision_reference_freeze/FULL_KMAD_REFERENCE_FREEZE.md` and `revision_c5/complete_partition_summary.tsv` report HCC K-MAD discovery/partition facts: DEWR network 195 nodes / 752 edges; 12 K-MAD modules; 191 assigned genes.
- pathway-level benchmark denominators such as 237 significant pathways in `direct_reference/benchmark_C_direct.tsv` or 151 significant pathways in the intermediate `corepeel_pathway_level_baseline_r1_5.tsv` are counts of unique significant Reactome pathways after enrichment/deduplication.

These are different layers: network/module partition vs enrichment/pathway benchmark. They must not be forced to match.

Status: NEEDS WORDING FIX.

## 3. HCC-side MCODE audit

### Frozen MCODE source

Files:

- MCODE run manifest: `${KMAD_PROJECT_ROOT}/bib-kmad/new_baseline/results/mcode/run_manifest.json`
- MCODE all modules: `${KMAD_PROJECT_ROOT}/bib-kmad/new_baseline/results/mcode/all_modules.csv`
- MCODE aggregate metrics: `${KMAD_PROJECT_ROOT}/bib-kmad/new_baseline/results/mcode/aggregate_metrics.csv`
- Original raw Cytoscape module directory: `${KMAD_PROJECT_ROOT}/bib-kmad/benchmark/cirrhosis-hcc/mcode/`
- C5 partition report: `${KMAD_PROJECT_ROOT}/bib-kmad/benchmark/revision_c5/complete_partition_summary.tsv`
- Final direct benchmark table: `${KMAD_PROJECT_ROOT}/bib-kmad/benchmark/direct_reference/benchmark_C_direct.tsv`

`run_manifest.json` records:

- method: MCODE, Cytoscape MCODE plugin.
- input file: `${KMAD_PROJECT_ROOT}/GSE63898_cirrhosis_hcc/GSE63898_PPI_700.tsv`.
- input graph: 352 nodes / 1070 edges.
- raw module directory: `bib-kmad/benchmark/cirrhosis-hcc/mcode`.
- min module size: 3.
- valid modules: 7.
- unresolved manual verification: exact Cytoscape/plugin version and whether Cytoscape used weighted/unweighted network.

`new_baseline/results/mcode/all_modules.csv` reports 7 modules and 69 assigned genes:

- sizes: 20, 14, 12, 7, 6, 5, 5.

`revision_c5/complete_partition_summary.tsv` matches this source:

- MCODE input network 352 nodes / 1070 edges.
- module_count 7.
- assigned_genes 69 / 605.
- unassigned_genes 536.
- parameter: Cytoscape MCODE user_reported_default_recommended_settings.

### Final benchmark MCODE result

`direct_reference/benchmark_C_direct.tsv` reports HCC MCODE:

- module_count 6.
- unique significant pathways 112.
- unique supported pathways 39.
- supported_fraction 0.348214.
- rank by fraction 4; rank by absolute 6.

This uses the same membership source through `complete_module_level_benchmark.tsv` / `new_baseline/results/mcode/all_modules.csv`; no evidence of swapped membership source was found.

The 7 vs 6 difference is explained by the final evaluator's Reactome-universe module filter:

- `mcode_module_07` has 5 genes in the partition but only 2 genes in the full Reactome universe (`C8A;C8B`), so it fails the `min_module=3` evaluator filter and is not counted in final ORA `module_count`.
- The other six MCODE modules have >=5/6/11/14/16 Reactome-universe genes and enter ORA.

Therefore:

- complete partition reporting: 7 MCODE modules / 69 assigned genes.
- final pathway benchmark reporting: 6 MCODE modules entered ORA / 112 unique significant pathways / 39 supported pathways.

These are consistent but need clear wording.

Status: PASS with wording caveat.

### Separate HCC intermediate table warning

`${KMAD_PROJECT_ROOT}/bib-kmad/benchmark/revision_c5/complete_baseline_benchmark_reporting.tsv` reports the earlier HCC pathway-level benchmark:

- MCODE HCC = 62/96 = 0.645833.
- K-MAD HCC = 113/151 = 0.748344.

This is internally consistent with `${KMAD_PROJECT_ROOT}/bib-kmad/revision_frozen_benchmark_r1_5_20260901/05_corepeel_benchmark/corepeel_pathway_level_baseline_r1_5.tsv`, but it is not the current `FINAL_MANUSCRIPT_TABLES.md` direct-reference main result. If used as a supplementary historical/intermediate table, label it clearly. If used as the current main benchmark, that would be a real output mismatch against the direct-reference response table.

## Final checklist

| Check | Status | Required action before freeze |
|---|---|---|
| Current CRC manuscript result has a manifest | NEEDS WORDING FIX | Cite `final_adapted_corepeel/manifest.json` + `direct_reference/README.md`; do not cite `benchmark/colorectal-adenoma/benchmark_manifest.json` for direct C. |
| CRC disease reference consistent with current Response | PASS if using direct C only | Current Response table uses colorectal adenocarcinoma direct C size 82 and K-MAD 55/158 = 0.348. |
| CRC old ge1 manifest mixed with direct C result | NEEDS WORDING FIX | Avoid using `benchmark/colorectal-adenoma/benchmark_manifest.json` as evidence for Table 1. |
| Reactome universe / minGSSize / maxGSSize / per-module BH | PASS for final evaluator | `final_adapted_corepeel/manifest.json` and `_run_final_benchmark.py` agree: full Reactome universe, minGSSize 10, maxGSSize 500, per-module BH. |
| Method list | PASS | Six methods: K-MAD, PPI-Leiden, Louvain, MCL, ClusterONE, MCODE. |
| Seed/config | PASS with caveat | Bootstrap seed 42 is encoded; method-discovery seeds/parameters are inherited from frozen partitions/manifests. Do not imply re-tuning. |
| v2 terminology | NEEDS WORDING FIX | Use “historical v2 pair-level” for `significant_pairs/supported_pairs`; use “final pathway-level unique Reactome pathway” for direct C table. |
| HCC 195-node/12-module vs pathway denominators | PASS | Different layers, not a conflict. |
| HCC-side MCODE frozen source | PASS | Same frozen MCODE membership source; 7 partition modules, 6 final ORA-entering modules due Reactome min module filter. |
| Current C5 complete_baseline_benchmark_reporting vs final main table | NEEDS WORDING FIX | C5 file still reports intermediate 113/151 HCC evaluator; do not present it as final direct-reference main table. |

## Bottom line

No evidence was found that the final direct-reference manuscript benchmark table itself is internally inconsistent. The main risk before freeze is citation/wording: old `v2` pair-level results, older ge1 CRC/melanoma scenario-local manifests, and intermediate HCC 113/151 tables must not be described as the same metric as the final direct-reference pathway-level table.
