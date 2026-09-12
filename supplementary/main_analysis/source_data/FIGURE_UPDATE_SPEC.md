# Figure update specification — revised benchmark and ablation

Frozen pipeline: GAT version. Main test: two-sided Fisher exact on the 2×2 table of
supported / unsupported de-duplicated pathways, BH within each scenario — the test that
matches the supported-proportion metric the Methods define. The unique-pathway test and the
CMH pooling are supplementary exploratory analyses and must not be used for figure
annotations.

Source data: `Fig2_benchmark_source.tsv`, `Fig3_ablation_source.tsv`. One row per bar, with
the value, the Wilson 95% interval for the error bar, the counts behind it, and the
significance annotation already resolved.

---

## Figure 2 — cross-method benchmark

**Structure change:** three panels (HCC, colorectal adenocarcinoma, melanoma), six bars each.
Previously HCC lacked MCODE; it is now present (7 modules, 69 genes, 39/112).

**Plot:** `bar_value_supported_fraction`, error bars from `errorbar_low_wilson95` /
`errorbar_high_wilson95`. The submitted figure cropped the intervals — the full interval must
be visible; the widest here is MCODE in HCC (0.266–0.440).

**Annotations** (`annotation` column): significance is relative to K-MAD within that panel.

| panel | bars, high to low | annotation |
|---|---|---|
| HCC | K-MAD 0.4225 · Louvain 0.3668 · PPI-Leiden 0.3600 · MCODE 0.3482 · MCL 0.3333 · ClusterONE 0.3292 | **all n.s.** |
| colorectal adenocarcinoma | K-MAD 0.3636 · ClusterONE 0.3214 · PPI-Leiden 0.3188 · MCL 0.3040 · Louvain 0.2994 · MCODE 0.2738 | **all n.s.** |
| melanoma | K-MAD 0.2407 · PPI-Leiden 0.1632 · Louvain 0.1589 · MCODE 0.1471 · MCL 0.1466 · ClusterONE 0.1409 | ClusterONE \*\*\*, MCL \*\*\*, PPI-Leiden / Louvain / MCODE \*\* |

**Significance stars must be removed from the HCC and colorectal panels.** Any earlier
version marking ClusterONE or MCL in HCC, or MCODE in colorectal adenocarcinoma, is
superseded.

**Second panel row (recommended):** absolute supported-pathway counts, because K-MAD's
proportion is highest while its absolute recovery is lower than several baselines
(HCC 109 vs 159 for ClusterONE; melanoma 103 vs 157). Plotting only the proportion overstates
the result. Counts are in `supported_pathways` / `significant_pathways`.

**Caption must state:** single run per scenario (GAT seed 42, Leiden seed 42, resolution 1.5);
Fisher exact, BH within each scenario across five comparisons; the compared pathway sets
overlap, so the tests are descriptive.

---

## Figure 3 — component ablation

**Structure change, substantial.** The submitted figure showed seven bars (A0–A6) for HCC
only. It becomes three panels of nine bars. Identifiers changed because the configuration set
changed — do not relabel old bars.

| old | new | note |
|---|---|---|
| A0 | B0_ppi_leiden | same configuration |
| A1 | B1_node_priority | same |
| A2 | D1_topology_only | same |
| A3 | D2_prior_only | same (the 0.414 value in the submitted figure) |
| A4 | D3_no_sparse | same |
| A5 | — | **retired**: depended on the replaced sparse implementation |
| A6 | R_asrun | retained, renamed to say what it is |
| — | D4_sparse_raw | **new**: the GAT ablation |
| — | F_full | **new**: the frozen pipeline |
| — | D5_semantic_only | **new** |

**Two annotation rows, not one.** The figure now answers two questions and they must be drawn
separately:

* `familyA_annotation` — versus the base configuration B0. Family of 8 per panel.
* `familyB_annotation` — versus the full pipeline F_full. Family of 7 per panel.

| panel | family A (vs base) | family B (vs full pipeline) |
|---|---|---|
| HCC | all n.s. | all n.s. |
| colorectal adenocarcinoma | Topology-only DEWR \* (0.0136); rest n.s. | all n.s. |
| melanoma | **all eight significant**; Full K-MAD \*\*\* (0.0008) | all n.s. |

**Encode the component count.** Add a row or a marker for `n_terms_changed_vs_full`. Only two
arms are single-component ablations (`single_component_ablation = True`): No sparse term, and
Raw embeddings (no GAT). The others change five to ten terms and must not be drawn as if they
isolate one component. Submitted implementation is an implementation contrast, not an
ablation.

**Caption must state:** the two families and their sizes; that no component removal reached
significance in any scenario; and that this is an absence of detectable differences, not
evidence of equivalence.

---

## Supplementary figures / tables to add

| item | source |
|---|---|
| S1 GAT-seed spread (10 runs, per-run integers) | `tables/S1_sensitivity_gat_seed.tsv` |
| S2 Leiden-seed spread (5 runs) | `tables/S2_sensitivity_leiden_seed.tsv` |
| S3 resolution sweep 0.6–2.5 | `tables/S3_sensitivity_resolution.tsv` |
| S4 full benchmark statistics with counts and family sizes | `tables/T4_benchmark_significance.tsv` |
| S-config full configuration matrix | `tables/T1_ablation_configuration_matrix.tsv` |
| S7 threshold behaviour, directed entries and unique pairs | `tables/T7_threshold_diagnostics.tsv` |
| E1/E2 exploratory unique-pathway and CMH analyses | `tables/E1_*.tsv`, `tables/E2_*.tsv` |

E1/E2 must be labelled exploratory and their conclusions reported as differing from the main
analysis — under the unique-pathway test the melanoma ablation contrasts and the HCC baseline
comparisons do reach significance. Reporting only the main test without noting this would
misrepresent how sensitive the result is to the analysis choice.

---

## Figures that do NOT change

Figures 4–8 depend on the HCC module partition. Six of the twelve modules are identical under
the frozen pipeline, including cell-cycle execution (28 genes) and checkpoint regulation
(6 genes), so Section 3.4, Figure 5 and the TCGA-LIHC survival analysis stand unchanged.
Four modules require regeneration — see `tables/T8_hcc_downstream_update_list.tsv`.
