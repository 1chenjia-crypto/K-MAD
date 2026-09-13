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

## Results

The finalized numbers for this analysis are reported in the manuscript and its
Supplementary Tables (component analysis: Table S4; sensitivity analyses: Table S5).
They are deliberately not duplicated here, so that this directory documents the
procedure only and cannot drift out of step with the submitted results.
