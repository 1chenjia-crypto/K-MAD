# Figure 5 Step 2 — Jaccard provenance audit

## Decision

Decision rule **A** applies. Both frozen values were calculated from the same complete Reactome-free E1 significant-term universe used as the source universe for revised Figure 5b. They were not calculated from the representative display subset and were not calculated from the E2 size-matched enrichment-specificity term universe. No recalculation or replacement of the frozen values is required.

## Source inputs

- Complete E1 enrichment tables: `${KMAD_PROJECT_ROOT}/runs/GSE63898/DEWR_result_main/leiden/resolution_1_5/module_validation_step1/enrichment_results/Leiden_r1_5_Module_{3,11}/Leiden_r1_5_Module_{3,11}_{GO_BP,KEGG,Hallmark}.csv`.
- GO Biological Process term memberships: `${KMAD_PROJECT_ROOT}/KMAP/resources/enrichment_db/GO_Biological_Process_2023.gmt`.
- KEGG term memberships: `${KMAD_PROJECT_ROOT}/KMAP/resources/enrichment_db/KEGG_2021_Human.gmt`.
- MSigDB Hallmark term memberships: `${KMAD_PROJECT_ROOT}/KMAP/resources/enrichment_db/MSigDB_Hallmark_2020.gmt`.
- Candidate-universe restriction: `${KMAD_PROJECT_ROOT}/GSE63898_cirrhosis_hcc/GSE63898_sig_genes_p0.01_logFC1.0.csv` (605 unique genes).
- Frozen reported output: `${KMAD_PROJECT_ROOT}/bib-kmad/benchmark/revision_c5/functional_sublayer_term_redundancy.tsv`.

Reactome is excluded throughout.

## Filtering and significance rule

Within each of the three E1 libraries, terms with the saved `Adjusted_P_value < 0.05` were retained. This yields 143 complete significant terms for cell-cycle execution (GO BP 121, KEGG 12, Hallmark 10) and 126 for checkpoint regulation (GO BP 88, KEGG 31, Hallmark 7). Term identity is the database plus the saved term name/identifier. There are 23 shared terms and 246 terms in the union.

## Exact definitions and verification

### Term-set Jaccard

Let *A* and *B* be the complete significant-term sets for modules 03 and 11. The statistic is

`|A ∩ B| / |A ∪ B| = 23 / (143 + 126 − 23) = 23 / 246 = 0.09349593495934959`.

The frozen stored value is `0.0934959349593`.

Recommended manuscript label: **Term-set Jaccard**.

### Mean cross-term underlying gene-set Jaccard

For every one of the `143 × 126 = 18,018` cross-module term pairs, the underlying annotation gene set for each term was read from its frozen GMT and intersected with the 605-gene candidate universe. For terms *i* and *j*, the pairwise value is

`J(i,j) = |(G_i ∩ U) ∩ (G_j ∩ U)| / |(G_i ∩ U) ∪ (G_j ∩ U)|`,

where `U` is the 605-gene candidate universe. The reported statistic is the arithmetic mean of `J(i,j)` across all 18,018 cross-module term pairs.

Exact independently reproduced value: `0.027540179212578363`.

Frozen stored value: `0.0275401792126`.

Recommended manuscript label: **Mean cross-term underlying gene-set Jaccard (605-gene universe)**. In compact figure text, **Mean cross-term gene-set Jaccard** is acceptable if the candidate-universe restriction is stated in the caption.

This is not the mean Jaccard of the module genes that overlap each enriched term. The frozen column `mean_cross_enriched_overlap_gene_jaccard` is a different quantity and equals `0` for this comparison. Therefore the historical label “mean cross-module enriched-gene Jaccard = 0.0275” is incorrect and must not be used.

## Display relationship

Figure 5b displays a deterministic representative subset of the complete E1 significant terms. The two Jaccard statistics were calculated from all 143 and 126 significant terms, not from the displayed subset. The caption must say this explicitly.
