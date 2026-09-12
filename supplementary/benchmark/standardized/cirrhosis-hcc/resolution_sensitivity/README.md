# Leiden resolution sensitivity — HCC main analysis (Reviewer 2, Major Concern 3)

Only the Leiden `resolution_parameter` varies. DEWR coefficients (`dewr_main_config.json`),
K-Agent parameters, the candidate gene universe, the disease reference and the evaluator are
the frozen main-analysis objects, unchanged. seed = 42 (same convention as A0–A6 and GAT).

- Pipeline: K-Agent semantic prior → DEWR reconstruction (`W_final`) → Leiden
  (`RBConfigurationVertexPartition`, min module size 3) → `final_adapted_corepeel` evaluator.
- Reference: C direct disease-specific, HCC (MONDO_0007256), Open Targets 26.06, 120 genes.
- Network: 195 nodes / 752 edges (identical at all three resolutions; only the partition changes).
- Envs: clustering = python3.11 + `bib-kmad/pydeps` (igraph 0.11.6, leidenalg 0.10.2);
  evaluation = python3.6 + scipy 1.5.4 (the env the frozen benchmark was scored in).

## Sanity check (gate)

resolution 1.5 reproduces the frozen `A6_full_kmad` result **exactly**: 12 modules, and the
12 gene sets are set-identical to the frozen memberships in
`revision_frozen_benchmark_r1_5_20260901/09_tables/complete_module_level_benchmark.tsv`;
237 significant / 102 supported / fraction 0.4304. Modularity 0.694841 also matches
`results/ablation/ablation_aggregate_metrics.csv` to 6 dp. The 1.0 and 2.0 rows were only
produced after this gate passed.

## Result

| resolution | modules | coverage | unassigned | sig | supported | fraction | Wilson 95% CI |
|--:|--:|--:|--:|--:|--:|--:|--|
| 1.0 | 9 | 193/195 | 2 | 207 | 90 | 0.4348 | 0.3690–0.5029 |
| **1.5 (frozen main)** | 12 | 191/195 | 4 | 237 | 102 | **0.4304** | 0.3689–0.4940 |
| 2.0 | 13 | 191/195 | 4 | 234 | 98 | 0.4188 | 0.3574–0.4828 |

Range of supported_fraction across 1.0–2.0 = 0.016 (0.4188–0.4348); 1.5 is the middle value,
not the maximum. All three Wilson CIs overlap almost completely.

Reproduce with `benchmark/_res_sens_step1_leiden.py` then `benchmark/_res_sens_step2_eval.py`.
