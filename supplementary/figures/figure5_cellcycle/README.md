# Revised Figure 5 provenance

This directory was generated without rerunning M-Agent/K-MAD, changing the frozen 12-module partition, changing the 195-node/752-edge network, optimizing resolution, or overwriting historical outputs.

## Panel a

The final PPI-Leiden corresponding cell-cycle module is `A0_original_ppi_leiden/seed42_r1_5_module_03` (39 genes) from the frozen baseline partition. The historical hand-curated 35-gene file is a strict subset and omits CDKN1A, CDKN2C, CSRNP1, and GADD45B. The final three-method intersection remains 19 genes. K-MAD is the frozen A6 module 03 (28 genes); MCODE is the historical corresponding 20-gene module used by the original overlap analysis.

## Panel b

Bars are a display subset of the persisted complete module-level Enrichr characterization tables for frozen modules 03 and 11. Reactome files are never read. Within each module/database, significant terms are ranked by adjusted P; terms with an identical enriched-gene set or token Jaccard >=0.60 to an already selected term are skipped; the first two terms are plotted. Thus selection is deterministic and traceable. The displayed bar P values are E1/Enrichr characterization adjusted P values and must not be confused with the separate E2 605-gene-background specificity statistics. The latter are copied to `panel_b_size_matched_specificity.tsv`; the frozen observed-vs-null statistics and the frozen redundancy metrics provide the compact quantitative annotations. The E2 generating script and full E2 term-level table were not persisted, as documented by `benchmark/revision_minor03_06/enrichment_resource_audit.md`; no missing values were reconstructed or hardcoded.

## Panel c

Scores are read unchanged from `benchmark/revision_minor09/module_scores_gse63898.tsv`: frozen module 03 (28 genes) and module 11 (6 genes), 168 cirrhosis and 228 HCC samples. The only new statistics are two-sided Mann-Whitney U/Wilcoxon rank-sum tests on these frozen scores, saved exactly in `panel_c_wilcoxon_statistics.tsv`.

## Panel d

All four primary Pearson estimates, exact Fisher-z 95% CIs, sample sizes, and BH-adjusted P values are read directly from `benchmark/revision_minor09/cellcycle_checkpoint_correlation_summary.tsv`. Spearman sensitivity values are retained in the plot-ready table but are not plotted.

## Reproduction

Run `python3 build_revised_figure5.py` from any directory. All outputs are written beside the script.
