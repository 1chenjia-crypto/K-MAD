# Figure 5 — final freeze provenance

Final audit and polishing pass for Figure 5 and Results Section 3.4. Nothing upstream was rerun:
M-Agent, DEWR, the 195-node/752-edge network, the frozen 12-module K-MAD partition, the Leiden
resolution and seed, and the module selection are all untouched. Reactome was never opened for
internal E-Agent characterization. No historical script or output was overwritten — the earlier
`build_revised_figure5.py` and its `Figure5*_revised` / `panel_*` outputs remain exactly as they
were; every file produced by this pass carries a `*_final` or `figure5_step*` name.

## Final figure files

| File | Content |
|---|---|
| `Figure5_final_composite.{png,pdf,svg}` | Composite four-panel Figure 5 |
| `Figure5a_final_cross_method_overlap.{png,pdf,svg}` | Panel a standalone |
| `Figure5b_final_functional_profiles.{png,pdf,svg}` | Panel b standalone |
| `Figure5c_final_module_expression.{png,pdf,svg}` | Panel c standalone |
| `Figure5d_final_pearson_forest.{png,pdf,svg}` | Panel d standalone |
| `build_final_figure5.py` | Regenerates every one of the above from frozen inputs |

## Step outputs

| File | Step |
|---|---|
| `figure5_step1_ppileiden_35_to_39_audit.tsv` | 1 — project-wide audit of the legacy 35-gene PPI-Leiden set |
| `figure5_step1_definitive_reconciliation.tsv`, `figure5_step1_final_venn_decomposition.tsv` | 1 — reconciliation and verified Venn decomposition |
| `figure5_step2_jaccard_provenance.md` | 2 — provenance and exact definition of 0.0935 and 0.0275 |
| `figure5_step3_module_matching_rule.md` | 3 — the actual corresponding-module matching rule |
| `figure5_step4_all12_module_expression_wilcoxon.tsv` | 4 — Wilcoxon + BH across all 12 frozen modules |
| `figure5_step5_size_matched_statistics.tsv` | 5 — frozen C5 observed/null/P statistics |
| `figure5_step7_section_3_4_final.md` | 7 — final Section 3.4 text |
| `figure5_step8_caption_final.md` | 8 — final caption and alt text |
| `figure5_final_consistency_audit.tsv` | Final consistency audit (15/15 PASS) |
| `figure5_final_build_checks.tsv` | Build-time assertions on the plotted numbers |

Plot-ready tables: `panel_a_final_overlap_regions.tsv`, `panel_a_final_reconciliation.tsv`,
`panel_b_final_plot_data.tsv`, `panel_b_final_complete_source_inventory.tsv`,
`panel_b_final_term_redundancy.tsv`, `panel_c_final_plot_data.tsv`,
`panel_c_final_statistics.tsv`, `panel_d_final_plot_data.tsv`.

Reproduction scripts: `build_final_figure5.py`, `run_step4_all12_module_wilcoxon.py`,
`run_step5_size_matched_extract.py`, `run_figure5_final_consistency_audit.py`,
`verify_step2_jaccard_reproduction.py`, `verify_step3_reciprocal_best_match.py`.

## Panel a

The corresponding cell-cycle modules are the frozen A6 K-MAD `seed42_r1_5_module_03` (28 genes),
the frozen A0 PPI-Leiden `seed42_r1_5_module_03` (39 genes), and MCODE `Cluster_1` (20 genes;
`runs/GSE63898_verify/cell_cycle/module/MCODE.txt` is byte-identical to the MCODE source
`runs/GSE63898_HCC_vs_Cirrhosis/mcode/mcode_modules/Cluster_1.txt`). The legacy hand-curated
35-gene PPI-Leiden file is a strict subset of the frozen 39-gene module, omitting exactly
CDKN1A, CDKN2C, CSRNP1 and GADD45B; it is retained as a historical artefact and is not used.
The verified decomposition is K-MAD only 1, K-MAD∩PPI-Leiden only 8, PPI-Leiden only 11,
K-MAD∩MCODE only 0, PPI-Leiden∩MCODE only 1, all three 19, MCODE only 0 (sum 40 = union).
CoreMitosis remains n = 19. Panel wording is descriptive: "K-MAD-specific relative to MCODE:
n = 9" and "MCODE-specific relative to K-MAD: n = 1".

## Panel b

Bars come from the complete frozen E1 module-level enrichment tables under
`runs/GSE63898/DEWR_result_main/leiden/resolution_1_5/module_validation_step1/enrichment_results/`.
Reactome files are never read. The representative-term rule is unchanged from the earlier revised
build, so shared terms (E2F Targets, Cell cycle) are retained rather than pruned: within each
module and database, keep adjusted P < 0.05, sort by (adjusted P, term), skip a term whose
enriched-gene set is identical to an already selected term or whose term-token Jaccard to one is
>= 0.60, take the first two.

Layout fixes in this pass: the title/annotation collision is removed by giving the redundancy
statistics their own line in a dedicated title row; term labels are placed inside their bar only
when they measurably fit (checked against the rendered text extent), otherwise just past the bar
end, and the P annotation always follows whichever element ends last, so labels can no longer
overlap P values; annotations use italic capital P.

The two subpanels **use different x-axis ranges** — a shared range compresses the
checkpoint-regulation bars (maximum 8.67 against 23.65) to the point of illegibility. This is
stated explicitly in the caption.

Apoptosis and E2F Targets share adjusted P = 4.1184505540266e-03 in the checkpoint-regulation
module. This was verified as correct: their raw P values differ (9.45724991066156e-04 and
1.4535707837741e-03) and Benjamini-Hochberg step-up assigns a common adjusted value to the
leading tied block of six Hallmark terms.

The displayed bar P values are E1 characterization adjusted P values. They are a different
quantity from the E2 size-matched specificity statistics, which use a 605-gene background and are
reported in `figure5_step5_size_matched_statistics.tsv`. The two must not be conflated.

The frozen C5 redundancy table still labels module 11 "Checkpoint-brake". That frozen file was not
edited; the copy here adds `module_A_label_final` / `module_B_label_final` columns carrying the
final manuscript labels, so no legacy term reaches the figure or the text.

## Panel c

Scores are read unchanged from `benchmark/revision_minor09/module_scores_gse63898.tsv`
(168 cirrhosis, 228 HCC, 100% gene coverage). These frozen scores were independently reproduced
from the raw GSE63898 expression matrix as the mean per-gene z-score (Pearson r = 1.0000 for both
modules), which is also the definition quoted in the caption. Panel c now displays the
**BH-adjusted** P values from the Step 4 family of all 12 frozen modules
(cell-cycle execution 7.6527e-54; checkpoint regulation 9.1875e-45), not isolated raw P values.

## Panel d

All four Pearson estimates, Fisher-z 95% CIs, sample sizes and BH-adjusted P values are read
directly from `benchmark/revision_minor09/cellcycle_checkpoint_correlation_summary.tsv` and match
it to machine precision. The forest x-axis is tightened to the span of the confidence intervals
plus a small margin, and the numeric columns sit on a separate axis so the intervals keep the full
plotting width. Spearman values remain in the plot-ready table as a sensitivity analysis and are
not plotted.

## Known limitation carried forward

The E2 (size-matched enrichment specificity) generating script and its full term-level table were
not persisted, as already documented by
`benchmark/revision_minor03_06/enrichment_resource_audit.md`. Only the summary statistics in
`benchmark/revision_c5/enrichment_specificity_size_matched.tsv` are available; nothing was
reconstructed or back-filled, and quantities absent from the frozen output are recorded as
"not available in frozen output" in `figure5_step5_size_matched_statistics.tsv`.
