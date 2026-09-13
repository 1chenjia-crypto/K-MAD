# Figure 5 / Results Section 3.4 — Final Audit and Freeze Report

**Status: FROZEN.** All 15 final consistency checks pass (`figure5_final_consistency_audit.tsv`).

**Scope compliance.** M-Agent and DEWR were not rerun. The 195-node/752-edge network, the frozen
12-module K-MAD partition, the Leiden resolution and the seed are unchanged. No module was
reselected. Reactome was never opened for internal E-Agent characterization. No historical script
or output was overwritten — the earlier `build_revised_figure5.py` and all its outputs remain
byte-identical; every file produced by this pass carries a `*_final` or `figure5_step*` name. All
new outputs are under `agent_protein/bib-kmad/revision_figures/figure5_cellcycle/`.

**Provenance note.** The `figure5_step1_*` and `figure5_step2_*` outputs were produced by a
separate agent session at 21:00–21:02 on 2026-09-07. They were re-verified independently here
(both Jaccard statistics and the full Venn decomposition were recomputed from the frozen sources
and reproduce exactly) rather than accepted on trust. Steps 3–8 were produced in this pass.

---

## 1. Step 1 — The PPI-Leiden 35 → 39 correction

The final frozen corresponding PPI-Leiden cell-cycle module is
`A0_original_ppi_leiden / seed42_r1_5_module_03`, **39 genes**. The legacy hand-curated 35-gene
file is a **strict subset** of it, omitting exactly **CDKN1A, CDKN2C, CSRNP1, GADD45B** (nothing
was removed in the other direction).

### Files carrying the old 35-gene definition

19 locations were found; all are historical artefacts and none feeds a final output, so
**no final manuscript or revision file required correction**. Full table:
`figure5_step1_ppileiden_35_to_39_audit.tsv`. Principal entries:

| File | Old statement | Disposition |
|---|---|---|
| `runs/GSE63898_verify/cell_cycle/module/PPI-Leiden.txt` | 35-gene hand-curated list | legacy; excluded from final plotting |
| `runs/GSE63898/leiden/pure_leiden/modules/Leiden_r1_5_Module_3.txt` | 35-gene upstream dump | legacy; superseded by frozen A0 |
| `runs/GSE63898/leiden/pure_leiden/module_validation_step1/module_enrichment_summary.csv` | `Leiden_r1_5_Module_3,35` | legacy characterization |
| `cell_cycle/other_gene/upset_pretty/cell_cycle_set_sizes.csv` | `PPI-Leiden,35` | original figure artefact |
| `cell_cycle/other_gene/upset_pretty/cell_cycle_intersections.csv` | old PPI-only count 7 | superseded by final count 11 |
| `cell_cycle/module/venn_output{,_1}/venn_region_summary.{csv,txt}` | old Venn regions | historical output |
| `cell_cycle/plot/veen_plot.py`, `veen-plot.py`, `plot/upset.R` | read the 35-gene file | legacy scripts; not run |
| `cell_cycle/other_gene/enrichment_bubble_final/Figure4b_..._input.csv` | PPI-Leiden rows from the 35-gene module | original figure artefact |

Two files in the revision directory mention "35" in an explicit reconciliation context
(`README.md`, `panel_a_ppi_leiden_reconciliation.tsv`). That is a legitimate provenance statement,
not an operative module definition, and is retained.

**Unresolved integration target:** no authoritative manuscript draft, Response to Reviewers,
supplementary text or figure-caption file exists anywhere in the accessible workspace (searched
`.md`, `.txt`, `.tex`, `.docx`, `.odt`, `.rtf` plus full-text pattern search). The finalized
Section 3.4 and caption in §10 and §11 below must be pasted into the submission files by hand.

### Definitive reconciliation and Venn decomposition (verified, not assumed)

Module sizes: **K-MAD 28**, **PPI-Leiden 39**, **MCODE 20**.

MCODE source check: `runs/GSE63898_verify/cell_cycle/module/MCODE.txt` is byte-identical to the
MCODE origin file `runs/GSE63898_HCC_vs_Cirrhosis/mcode/mcode_modules/Cluster_1.txt`.

| Venn region | Expected | Verified | Genes |
|---|---|---|---|
| K-MAD only | 1 | **1** | NME1 |
| K-MAD ∩ PPI-Leiden only | 8 | **8** | ATAD2, CDC6, DTL, GMNN, PHLDA1, PPP2R2A, UBE2S, UBE2T |
| PPI-Leiden only | 11 | **11** | CDKN1A, CDKN1C, CDKN2C, CENPW, CSRNP1, FAM83D, GADD45B, GADD45G, PRIM1, RNASEH2A, TUBG1 |
| K-MAD ∩ MCODE only | 0 | **0** | — |
| PPI-Leiden ∩ MCODE only | 1 | **1** | TK1 |
| All three | 19 | **19** | ASPM, AURKA, BUB1, CCNA2, CCNB1, CCNB2, CDK1, CDKN3, CENPF, HMMR, KIF20A, NDC80, NUSAP1, RRM2, TOP2A, TPX2, TTK, UBE2C, ZWINT |
| MCODE only | 0 | **0** | — |

Region sum 40 = size of the union. **CoreMitosis remains exactly n = 19.**

- **Nine K-MAD genes absent from MCODE:** ATAD2, CDC6, DTL, GMNN, NME1, PHLDA1, PPP2R2A, UBE2S, UBE2T.
- **Eight of these nine are also recovered by PPI-Leiden** (all except NME1).
- **One MCODE gene absent from K-MAD:** TK1.

### Boundary observation — verified, and stronger than stated

CDKN1A, CDKN2C, CSRNP1 and GADD45B **are** four of the six genes in the K-MAD checkpoint-regulation
module (`seed42_r1_5_module_11` = CDKN1A, CDKN1C, CDKN2C, CSRNP1, GADD45B, GADD45G), and all four
**are** inside the final 39-gene PPI-Leiden module. In addition:

> **All six** K-MAD checkpoint-regulation genes lie inside that single 39-gene PPI-Leiden
> cell-cycle module.

The four named genes are specifically the ones the legacy 35-gene file had dropped — i.e. the old
file had accidentally deleted the very genes that make the boundary argument.

---

## 2. Step 2 — Provenance and exact definition of 0.0935 and 0.0275

**Decision rule A applies.** Both values were calculated from the same complete Reactome-free E1
significant-term universe that also sources the Figure 5b bars — not from the displayed
representative subset, and not from the E2 size-matched specificity universe. The frozen values
are retained; only terminology and provenance were corrected.

Independent reproduction from the frozen sources (`verify_step2_jaccard_reproduction.py`):

| Quantity | Frozen value | Reproduced value | Match |
|---|---|---|---|
| Term-set Jaccard | `0.0934959349593` | `0.0934959349593` | exact |
| Mean cross-term underlying gene-set Jaccard | `0.0275401792126` | `0.027540179212578` | exact |

**Source inputs.** Complete E1 tables
`runs/GSE63898/DEWR_result_main/leiden/resolution_1_5/module_validation_step1/enrichment_results/Leiden_r1_5_Module_{3,11}/*_{GO_BP,KEGG,Hallmark}.csv`;
GMTs `KMAP/resources/enrichment_db/{GO_Biological_Process_2023, KEGG_2021_Human, MSigDB_Hallmark_2020}.gmt`;
candidate universe `GSE63898_cirrhosis_hcc/GSE63898_sig_genes_p0.01_logFC1.0.csv` (605 unique genes).
Reactome excluded throughout.

**Filtering and significance rule.** `Adjusted_P_value < 0.05` within each of the three libraries.
Yields **143** significant terms for cell-cycle execution (GO BP 121, KEGG 12, Hallmark 10) and
**126** for checkpoint regulation (GO BP 88, KEGG 31, Hallmark 7); **23 shared**, **246 in union**.

**Definitions.**

- *Term-set Jaccard* = |A ∩ B| / |A ∪ B| = 23 / 246 = 0.09349593495934959.
- *Mean cross-term underlying gene-set Jaccard* = the arithmetic mean, over all
  143 × 126 = **18,018** cross-module term pairs, of
  J(i,j) = |(Gᵢ ∩ U) ∩ (Gⱼ ∩ U)| / |(Gᵢ ∩ U) ∪ (Gⱼ ∩ U)|, where Gᵢ is the term's annotation gene
  set from its frozen GMT and U is the 605-gene candidate universe.

**Recommended manuscript labels.**

- **Term-set Jaccard** = 0.0935
- **Mean cross-term underlying gene-set Jaccard** = 0.0275 (605-gene universe). In compact figure
  text, "mean cross-term gene-set Jaccard" is acceptable provided the caption states the
  universe restriction.

> ⚠ The historical label **"mean cross-module enriched-gene Jaccard"** is **incorrect and must not
> be used.** That is a different frozen column (`mean_cross_enriched_overlap_gene_jaccard`) whose
> value for this comparison is **0**.

---

## 3. Step 3 — The corresponding-module matching rule

**The rule actually used was manual biological matching anchored on discovery-set automatic
functional annotation. It was not an algorithmic maximum-overlap or maximum-Jaccard procedure.**

The three sets were hard-coded, one file per method, in
`runs/GSE63898/comparsion/cross.py` (dict `MODULE_FILES`): MCODE `Cluster_1.txt`, pure Leiden
`Leiden_r1_5_Module_3.txt`, KG-Leiden `Leiden_r1_5_Module_3.txt`. No matching code exists in that
script or in the later Venn/UpSet scripts, which read hand-curated copies of the same three sets.

Each method's own `module_functional_labels.csv` assigns the selected module the label
"cell cycle / mitosis module" with top GO BP term *Mitotic Cell Cycle Phase Transition (GO:0044772)*.
This is unique within MCODE and within PPI-Leiden, but **not** within the K-MAD partition — the
automatic labeller also assigns "cell cycle / mitosis module" to `Leiden_r1_5_Module_9`
(lipoprotein/cholesterol) and `Leiden_r1_5_Module_11` (checkpoint regulation). Identifying module 03
as the *execution* module therefore required expert interpretation, and must be reported as manual
biological matching.

**Post-hoc verification (a check, not the rule).** The selected triple is the unique reciprocal
best-Jaccard match in all six directions, by an absolute margin — the second-best partner in every
direction shares **zero** genes:

| Query | Best K-MAD | Best PPI-Leiden | Best MCODE |
|---|---|---|---|
| K-MAD module_03 (n=28) | — | module_03, J = 0.6750 (27 shared) | Cluster_1, J = 0.6552 (19 shared) |
| PPI-Leiden module_03 (n=39) | module_03, J = 0.6750 | — | Cluster_1, J = 0.5128 (20 shared) |
| MCODE Cluster_1 (n=20) | module_03, J = 0.6552 | module_03, J = 0.5128 | — |

K-MAD module_11 (n=6) has no MCODE counterpart (J = 0 against every cluster); its best PPI-Leiden
match is the same module_03 (J = 0.1538, all six genes contained).

**Wording for Methods / Results:**

> Corresponding cell-cycle modules were matched across methods by their discovery-set functional
> annotation: for each method the module whose automatic functional label and top GO Biological
> Process term identified the mitotic cell-cycle program was taken as the corresponding module.
> The assignment was made by biological interpretation rather than by an automated matching
> algorithm; post hoc, the three selected modules are each other's reciprocal maximum-Jaccard
> partners (K-MAD/PPI-Leiden J = 0.675, K-MAD/MCODE J = 0.655, PPI-Leiden/MCODE J = 0.513, with
> the next-best partner sharing no genes in every direction).

---

## 4. Step 4 — Cirrhosis vs HCC across all 12 frozen modules

Two-sided Mann-Whitney U / Wilcoxon rank-sum on the frozen module-expression scores
(`benchmark/revision_minor09/module_scores_gse63898.tsv`), cirrhosis n = 168, HCC n = 228,
Benjamini-Hochberg across the full family of **12** module comparisons. K-MAD modules were **not**
recomputed. Full table: `figure5_step4_all12_module_expression_wilcoxon.tsv`.

Independent validation: the frozen scores were reproduced from the raw GSE63898 expression matrix
as the mean per-gene z-score, **Pearson r = 1.0000** for both Figure 5 modules; gene coverage is
100% for all 12 modules.

| Module | Label | n | U | raw *P* | BH-adjusted *P* | Direction |
|---|---|---|---|---|---|---|
| `module_06` | GH-IGF/JAK-STAT signaling | 16 | 37998.0 | 6.5890e-63 | 7.9068e-62 | higher in cirrhosis |
| `module_07` | Amino acid/one-carbon/tryptophan metabolism | 12 | 37002.0 | 1.2735e-56 | 7.6412e-56 | higher in cirrhosis |
| **`module_03`** | **Cell-cycle execution** | **28** | **1660.0** | **1.9132e-54** | **7.6527e-54** | **higher in HCC** |
| `module_02` | Chemokine recruitment | 28 | 36492.0 | 1.5586e-53 | 4.6758e-53 | higher in cirrhosis |
| `module_04` | Stress-responsive transcription | 24 | 35989.0 | 1.4162e-50 | 3.3988e-50 | higher in cirrhosis |
| `module_05` | ECM/fibrosis/invasion | 21 | 35350.0 | 6.0938e-47 | 1.2188e-46 | higher in cirrhosis |
| `module_09` | Lipoprotein/cholesterol remodeling | 8 | 35007.0 | 4.7639e-45 | 8.1667e-45 | higher in cirrhosis |
| **`module_11`** | **Checkpoint regulation** | **6** | **34987.0** | **6.1250e-45** | **9.1875e-45** | **higher in cirrhosis** |
| `module_01` | CYP/xenobiotic detoxification | 30 | 34701.0 | 2.1526e-43 | 2.8701e-43 | higher in cirrhosis |
| `module_08` | Oncofetal/progenitor-MET/Wnt | 8 | 33831.0 | 7.3105e-39 | 8.7726e-39 | higher in cirrhosis |
| `module_10` | Bile acid/sterol transport | 7 | 30748.0 | 7.0019e-25 | 7.6384e-25 | higher in cirrhosis |
| `module_12` | Glycerolipid/monoacylglycerol metabolism | 3 | 26267.0 | 2.6155e-10 | 2.6155e-10 | higher in cirrhosis |

**Figure 5c now displays the BH-adjusted values:** cell-cycle execution ***P*** **= 7.65 × 10⁻⁵⁴**,
checkpoint regulation ***P*** **= 9.19 × 10⁻⁴⁵**.

---

## 5. Step 5 — Frozen C5 size-matched statistics

10,000 permutations, random seed 42, size-matched random gene sets. Reactome excluded from the
enrichment-specificity analysis. Full table: `figure5_step5_size_matched_statistics.tsv`.

| Module | Statistic | Observed | Null mean ± SD | Fold / z | Empirical *P* | BH-adjusted *P* |
|---|---|---|---|---|---|---|
| Cell-cycle execution (n=28) | mean pairwise semantic similarity | 0.98545 | 0.36191 ± 0.04675 | 2.723× / z = 13.34 | 9.9990e-05 | 1.9998e-04 |
| Cell-cycle execution (n=28) | −log10(min adjusted *P*) | 18.2756 | 0.24290 ± 0.38411 | z = 46.95 | 9.9990e-05 | 1.4999e-04 |
| Cell-cycle execution (n=28) | total significant terms (FDR<0.05) | 31 | 0.0433 ± 0.37688 | z = 82.14 | 9.9990e-05 | 2.9997e-04 |
| Checkpoint regulation (n=6) | mean pairwise semantic similarity | 1.00000 | 0.36102 ± 0.14374 | 2.770× / z = 4.45 | 3.9996e-04 | 5.3328e-04 |
| Checkpoint regulation (n=6) | −log10(min adjusted *P*) | 5.4955 | 0.20427 ± 0.36745 | z = 14.40 | 9.9990e-05 | 1.4999e-04 |
| Checkpoint regulation (n=6) | total significant terms (FDR<0.05) | 27 | 0.0630 ± 0.85971 | z = 31.33 | 4.9995e-04 | 8.5706e-04 |

Strongest observed terms: execution → Hallmark *G2-M Checkpoint*, adjusted *P* = 5.30e-19;
checkpoint regulation → KEGG *Cell cycle*, adjusted *P* = 3.20e-06. BH family in both cases is all
12 frozen K-MAD modules.

**Not available in frozen output:** null percentiles / null intervals were never stored (only null
mean and SD). Nothing was reconstructed or estimated.

Supporting caveat, still valid: the lipoprotein/cholesterol remodeling module
(`seed42_r1_5_module_09`) yields **0** significant Reactome-free terms and does **not** exceed its
size-matched null (empirical *P* = 0.1840, BH-adjusted *P* = 0.2007).

> ⚠ **These E2 statistics use a 605-gene background and are a different quantity from the E1
> adjusted *P* values shown on the Figure 5b bars.** The two must never be conflated. The E2
> significant-term counts (31 / 27) are correspondingly different from the E1 counts (143 / 126).

---

## 6. Numerical values that changed in Figure 5

**One change only:** Panel c now reports **BH-adjusted** *P* values
(7.6527e-54 and 9.1875e-45) in place of the isolated raw *P* values (1.9132e-54 and 6.1250e-45).

Every other plotted number in Figure 5 is unchanged: all Panel a counts, all Panel b bar lengths
and adjusted *P* values, both Jaccard annotations, and all four Panel d Pearson estimates,
confidence intervals and BH-adjusted *P* values.

---

## 7. Manuscript wording changes

| Before | After |
|---|---|
| "K-MAD adds 9 genes relative to MCODE" | "K-MAD-specific relative to MCODE: n = 9" (+ "MCODE-specific relative to K-MAD: n = 1") |
| Panel b title "Functional distinction between cell-cycle subdivisions" | **"Functional profiles of cell-cycle subdivisions"** |
| "Mean cross-term gene-set Jaccard" (unqualified) | **"Mean cross-term underlying gene-set Jaccard"** (605-gene universe stated in caption) |
| lowercase `p=` annotations | italic capital ***P*** throughout panels b, c, d |
| "Checkpoint-brake" | **"Checkpoint regulation"** (absent from every manuscript-facing deliverable) |
| "module activity" / bare "module score" | **"Module-expression score"** |
| raw *P* reported in Panel c | BH-adjusted *P*, family = all 12 frozen modules, stated in caption |

Additional caption content now mandatory and included: the representative-term selection rule; the
statement that redundancy statistics come from the complete term sets while only representative
terms are displayed; and the explicit statement that **x-axis ranges differ between the two
enrichment subpanels for readability**.

---

## 8. All final Figure 5 output paths

Base directory: `agent_protein/bib-kmad/revision_figures/figure5_cellcycle/`

**Figure files** (PNG + PDF + SVG each)

```
Figure5_final_composite.{png,pdf,svg}
Figure5a_final_cross_method_overlap.{png,pdf,svg}
Figure5b_final_functional_profiles.{png,pdf,svg}
Figure5c_final_module_expression.{png,pdf,svg}
Figure5d_final_pearson_forest.{png,pdf,svg}
```

**Step deliverables**

```
figure5_step1_ppileiden_35_to_39_audit.tsv
figure5_step1_definitive_reconciliation.tsv
figure5_step1_final_venn_decomposition.tsv
figure5_step2_jaccard_provenance.md
figure5_step3_module_matching_rule.md
figure5_step4_all12_module_expression_wilcoxon.tsv
figure5_step5_size_matched_statistics.tsv
figure5_step7_section_3_4_final.md
figure5_step8_caption_final.md
figure5_final_consistency_audit.tsv
figure5_final_build_checks.tsv
```

**Plot-ready tables**

```
panel_a_final_overlap_regions.tsv          panel_a_final_reconciliation.tsv
panel_b_final_plot_data.tsv                panel_b_final_complete_source_inventory.tsv
panel_b_final_term_redundancy.tsv          panel_c_final_plot_data.tsv
panel_c_final_statistics.tsv               panel_d_final_plot_data.tsv
```

**Provenance and reproduction**

```
README_FINAL.md                            style_manifest_final.md
figure5_number_traceability_final.tsv
build_final_figure5.py                     run_step4_all12_module_wilcoxon.py
run_step5_size_matched_extract.py          run_figure5_final_consistency_audit.py
verify_step2_jaccard_reproduction.py       verify_step3_reciprocal_best_match.py
```

**Preserved untouched:** `build_revised_figure5.py`, `Figure5*_revised*`,
`Figure5{a,b,c,d}_*` (non-final), `panel_{a,b,c,d}_*` (non-final), `README.md`,
`style_manifest.md`, `figure5_number_traceability.tsv`, `figure5_build_checks.tsv`.

### Figure-polish changes applied in Step 6

- **Panel a** — descriptive wording replaces promotional wording; the consensus-core count and the
  "CoreMitosis" label are on separate lines so they no longer overlap; the boundary observation is
  stated in the panel note.
- **Panel b** — title/annotation collision removed by giving the redundancy statistics a dedicated
  title row; term labels are measured against the rendered text extent and placed inside the bar
  only when they fit, otherwise just past the bar end, with the *P* annotation always following
  whichever element ends last, so labels can no longer overlap *P* values; italic capital *P*;
  Hallmark pink / GO BP green / KEGG blue retained, Reactome simply absent; shared terms
  (E2F Targets, Cell cycle) deliberately **not** removed.
- **Panel c** — unchanged style; BH-adjusted *P* substituted; y-axis label "Module-expression score".
- **Panel d** — forest x-axis tightened to the span of the confidence intervals plus a small margin;
  numeric columns moved onto a separate axis so the intervals keep full plotting width; interval
  end caps added; italic capital *P*.

### Two verifications requested in Step 6

1. **Tied adjusted *P* in the checkpoint module is correct.** Apoptosis and E2F Targets both show
   adjusted *P* = 4.1184505540266e-03 while their raw *P* values differ
   (9.45724991066156e-04 and 1.4535707837741e-03): Benjamini-Hochberg step-up assigns a common
   adjusted value to the leading tied block of six Hallmark terms. Both are retained.
2. **A shared x-axis was rejected.** The checkpoint subpanel's maximum is 8.67 against 23.65 for
   the execution subpanel; a shared scale compresses its bars to illegibility. Separate ranges are
   retained and are stated explicitly in the caption.

---

## 9. Traceability

Every plotted number traces to a frozen output. Mapping table:
`figure5_number_traceability_final.tsv`. Summary:

| Panel | Item | Frozen source | Traceable |
|---|---|---|---|
| a | K-MAD / PPI-Leiden module membership | `revision_frozen_benchmark_r1_5_20260901/03_ablation_A0_A7/source_partitions/{A7_full_kmad,A0_original_ppi_leiden}/all_modules.csv` | yes |
| a | MCODE membership | `runs/GSE63898_HCC_vs_Cirrhosis/mcode/mcode_modules/Cluster_1.txt` | yes |
| a | all region counts and gene-difference statements | set operations, recorded in `panel_a_final_*.tsv` | yes |
| b | bar adjusted *P* values | frozen E1 enrichment tables | yes |
| b | 0.0935 and 0.0275 | `benchmark/revision_c5/functional_sublayer_term_redundancy.tsv` | yes, independently reproduced |
| c | module-expression scores | `benchmark/revision_minor09/module_scores_gse63898.tsv` | yes, reproduced from raw expression at r = 1.0000 |
| c | BH-adjusted *P* values | `figure5_step4_all12_module_expression_wilcoxon.tsv` | new statistic on frozen scores |
| d | r, 95% CI, BH-adjusted *P* | `benchmark/revision_minor09/cellcycle_checkpoint_correlation_summary.tsv` | yes, exact to machine precision |
| text | size-matched statistics | `benchmark/revision_c5/{semantic_coherence,enrichment_specificity}_size_matched.tsv` | yes |

**New statistics calculated in this pass (the only ones):** the 12-module cirrhosis-vs-HCC
Wilcoxon family with BH correction, computed on the frozen scores without touching any upstream
K-MAD component.

### Final consistency audit — 15/15 PASS

| Check | Status |
|---|---|
| PPI-Leiden corresponding cell-cycle module = 39 genes in all final outputs | PASS |
| CoreMitosis = 19 genes everywhere | PASS |
| K-MAD cell-cycle execution = 28 genes | PASS |
| Checkpoint regulation = 6 genes | PASS |
| No "checkpoint-brake" terminology in manuscript-facing deliverables | PASS |
| No "module activity" terminology | PASS |
| Panel b contains no Reactome | PASS |
| 0.0935 and 0.0275 use one exact verified definition/provenance | PASS |
| Panel c reports BH-adjusted rather than isolated raw *P* values | PASS |
| Panel d numbers match the frozen correlation output exactly | PASS |
| Cirrhosis correlation described as essentially absent / nonsignificant | PASS |
| GSE63898 expression analysis called discovery-set characterization | PASS |
| CoreMitosis a cross-method reference, not a substitute for the complete module | PASS |
| No claim of universal/superior finer resolution introduced | PASS |
| Figure 5 style consistent with the original manuscript | PASS |

---

## 10. Final Results Section 3.4

### 3.4 Selected biological axes show functionally distinct K-MAD subdivisions

We used the cell-cycle axis as the primary quantitative example because it combined a clearly
matched cross-method consensus core with an adjacent K-MAD subdivision that could be evaluated
directly. Using the previously defined 19-gene CoreMitosis consensus core as a cross-method
reference, the complete K-MAD cell-cycle execution module contained 28 genes, the corresponding
PPI-Leiden module 39 genes, and the corresponding MCODE module 20 genes (Figure 5a). Relative to
MCODE, nine genes were specific to the K-MAD module (ATAD2, CDC6, DTL, GMNN, NME1, PHLDA1,
PPP2R2A, UBE2S, UBE2T) and eight of these nine were also recovered by the corresponding
PPI-Leiden module, so the difference reflects a shared network signal that MCODE's denser-core
criterion excluded rather than an idiosyncratic K-MAD artefact; conversely, one gene (TK1) was
retained by MCODE outside the K-MAD module. The clearest boundary difference concerned checkpoint
genes: the corresponding 39-gene PPI-Leiden module contained all six genes that K-MAD assigned to
a separate checkpoint-regulation module (CDKN1A, CDKN1C, CDKN2C, CSRNP1, GADD45B, GADD45G),
whereas K-MAD resolved cell-cycle execution and checkpoint regulation as two adjacent modules.
This is a direct example of how one biological axis was partitioned differently by the two
approaches, and we do not extend it to a claim of systematically finer resolution.

Three distinct evidence streams support the functional separation of the two K-MAD subdivisions,
and they should not be conflated. First, ordinary Reactome-free characterization: GO Biological
Process, KEGG, and MSigDB Hallmark enrichment showed partially shared broad cell-cycle annotations
but largely distinct complete enrichment profiles for the two modules (Figure 5b). Second,
size-matched specificity: against 10,000 size-matched random gene sets drawn from the 605-gene
candidate background (seed 42), the cell-cycle execution module reached
−log10(minimum adjusted *P*) = 18.28 versus a null mean of 0.24 (SD 0.38;
empirical *P* = 9.9990 × 10⁻⁵, BH-adjusted *P* = 1.4999 × 10⁻⁴) and 31 significant terms versus a
null mean of 0.04 (SD 0.38; empirical *P* = 9.9990 × 10⁻⁵, BH-adjusted *P* = 2.9997 × 10⁻⁴), and
the checkpoint-regulation module reached −log10(minimum adjusted *P*) = 5.50 versus a null mean of
0.20 (SD 0.37; empirical *P* = 9.9990 × 10⁻⁵, BH-adjusted *P* = 1.4999 × 10⁻⁴) and 27 significant
terms versus a null mean of 0.06 (SD 0.86; empirical *P* = 4.9995 × 10⁻⁴,
BH-adjusted *P* = 8.5706 × 10⁻⁴). Disease-context semantic coherence was likewise above
size-matched random expectation for both modules (execution: observed mean pairwise similarity
0.985 versus null mean 0.362, SD 0.045, 2.72-fold, empirical *P* = 9.9990 × 10⁻⁵,
BH-adjusted *P* = 1.9998 × 10⁻⁴; checkpoint regulation: observed 1.000 versus null mean 0.361,
SD 0.144, 2.77-fold, empirical *P* = 3.9996 × 10⁻⁴, BH-adjusted *P* = 5.3328 × 10⁻⁴). Third,
redundancy of the complete significant term sets: across all 143 and 126 significant terms
respectively, the term-set Jaccard index was 0.0935 and the mean cross-term underlying gene-set
Jaccard, computed over all 18,018 cross-module term pairs restricted to the 605-gene candidate
universe, was 0.0275. The bars in Figure 5b are a deterministic representative subset shown for
readability and were not themselves the input to the size-matched or redundancy statistics.

The two modules also showed opposing expression patterns in GSE63898 (168 cirrhosis, 228 HCC): the
cell-cycle execution module was higher in HCC and the checkpoint-regulation module higher in
cirrhosis (Wilcoxon rank-sum, BH-adjusted across all 12 frozen K-MAD modules; execution
BH-adjusted *P* = 7.65 × 10⁻⁵⁴, checkpoint regulation BH-adjusted *P* = 9.19 × 10⁻⁴⁵; Figure 5c).
Because these modules were derived from the same GSE63898 contrast, these expression differences
are treated as discovery-set characterization rather than independent replication. The
corresponding module-score correlation behaved consistently with that reading (Figure 5d). The
pooled inverse association was strong (Pearson r = −0.583, 95% CI [−0.644, −0.514],
BH-adjusted *P* = 3.75 × 10⁻³⁷), but it was essentially absent within cirrhosis (r = −0.026,
95% CI [−0.177, +0.126], BH-adjusted *P* = 0.773) and only modest within HCC (r = −0.242,
95% CI [−0.361, −0.116], BH-adjusted *P* = 3.22 × 10⁻⁴). After adjustment for disease status, a
modest inverse association remained (r = −0.210, 95% CI [−0.302, −0.114],
BH-adjusted *P* = 4.07 × 10⁻⁵). We therefore interpret the strong pooled correlation primarily as
reflecting opposing disease-associated expression shifts rather than a uniformly strong
within-state relationship.

Additional metabolic, stromal, and immune modules are reported as supplementary characterization
(Supplementary Figure [Sx], Supplementary Table [Sx]), and that evidence is heterogeneous rather
than uniform. Not every module behaved like the cell-cycle axis: the lipoprotein/cholesterol
remodeling module, for instance, yielded no significant Reactome-free enrichment terms and did not
exceed its size-matched null (empirical *P* = 0.184, BH-adjusted *P* = 0.201), so its
interpretation rests on co-expression evidence rather than enrichment specificity. We therefore
present the cell-cycle axis as an illustrative quantitative example of a resolvable functional
boundary, not as evidence that K-MAD resolves every module more finely than existing methods.

---

## 11. Final Figure 5 caption and alt text

### Caption

**Figure 5. Cross-method comparison and functional characterization of the cell-cycle axis.**
**(a)** Overlap of the corresponding cell-cycle modules recovered by three methods from the same
GSE63898 differential-expression input: K-MAD (frozen partition `A7_full_kmad`,
`seed42_r1_5_module_03`, n = 28), PPI-Leiden (frozen baseline partition `A0_original_ppi_leiden`,
`seed42_r1_5_module_03`, n = 39), and MCODE (`Cluster_1`, n = 20). Corresponding modules were
matched across methods by their discovery-set functional annotation: for each method, the module
whose automatic functional label and top GO Biological Process term identified the mitotic
cell-cycle program was taken as the corresponding module (Methods; post hoc, the three modules are
each other's reciprocal maximum-Jaccard partners, K-MAD/PPI-Leiden J = 0.675, K-MAD/MCODE
J = 0.655, PPI-Leiden/MCODE J = 0.513, with the next-best partner in every direction sharing no
genes). CoreMitosis denotes the 19-gene intersection of all three modules, as defined earlier in
the text. Venn regions give the number of genes recovered by exactly that combination of methods:
nine genes are K-MAD-specific relative to MCODE (eight of them also in the PPI-Leiden module) and
one gene (TK1) is MCODE-specific relative to K-MAD. All six genes that K-MAD assigns to the
separate checkpoint-regulation module lie inside the single 39-gene PPI-Leiden cell-cycle module.
**(b)** Reactome-free functional profiles of the two K-MAD cell-cycle subdivisions: the complete
cell-cycle execution module (n = 28) and the checkpoint-regulation module (n = 6). Only GO
Biological Process (green), KEGG (blue), and MSigDB Hallmark (pink) were used; Reactome is excluded
from internal characterization and is reserved for the standardized pathway benchmark. Bar length
is −log10(Benjamini-Hochberg-adjusted *P*) from the frozen module-level enrichment tables, and the
italic annotation gives the same adjusted *P*. Displayed terms are a deterministic representative
subset: within each module and database, significant terms (adjusted *P* < 0.05) are ordered by
adjusted *P* and then term name, a term is skipped if its enriched-gene set is identical to an
already displayed term or its term-token Jaccard to one is ≥ 0.60, and the first two surviving
terms are shown. Apoptosis and E2F Targets share an adjusted *P* of 4.12 × 10⁻³ in the
checkpoint-regulation module because Benjamini-Hochberg step-up assigns a common adjusted value to
the leading tied block, although their raw *P* values differ (9.46 × 10⁻⁴ and 1.45 × 10⁻³). The
redundancy statistics annotated above the panel were calculated from the complete significant term
sets (143 and 126 terms), not from the displayed representative terms; the mean cross-term
underlying gene-set Jaccard averages the Jaccard index of the annotation gene sets, restricted to
the 605-gene candidate universe, over all 18,018 cross-module term pairs. The x-axis ranges differ
between the two enrichment subpanels for readability.
**(c)** Module-expression scores in the GSE63898 discovery cohort (cirrhosis n = 168, HCC n = 228)
for the same two complete modules. The module-expression score is the mean of the per-gene z-scores
of a module's genes across samples (Methods). Boxes show the median and interquartile range with
whiskers at 1.5× IQR; every sample is overlaid as a jittered point. *P* values are two-sided
Wilcoxon rank-sum (Mann-Whitney U) tests, Benjamini-Hochberg-adjusted across the family of all 12
frozen K-MAD modules. Because both modules were derived from this same GSE63898 contrast, this
panel is discovery-set characterization and not independent validation.
**(d)** Pearson correlation between the cell-cycle execution and checkpoint-regulation
module-expression scores, shown pooled across all samples, separately within cirrhosis and within
HCC, and after adjustment for disease status. Points are the point estimates and horizontal lines
the Fisher-z 95% confidence intervals; the dashed vertical line marks r = 0. *P* values are
Benjamini-Hochberg-adjusted across the 66 pairwise module correlations of the corresponding
analysis family. Spearman estimates are retained as a sensitivity analysis
(Supplementary Table [Sx]) and are not plotted.

### Alt text

Four-panel figure. Panel a: a three-circle Venn diagram of the corresponding cell-cycle modules
from K-MAD (28 genes), PPI-Leiden (39 genes), and MCODE (20 genes), with 19 genes shared by all
three, 8 shared by K-MAD and PPI-Leiden only, 11 unique to PPI-Leiden, 1 unique to K-MAD, 1 shared
by PPI-Leiden and MCODE only, and none unique to MCODE. Panel b: two side-by-side horizontal bar
charts of enrichment significance for the 28-gene cell-cycle execution module and the 6-gene
checkpoint-regulation module, coloured by database (Hallmark pink, GO Biological Process green,
KEGG blue); the execution module is dominated by mitotic and G2-M terms reaching adjusted *P* near
1e-24, the checkpoint module by negative-regulation and cell-cycle-arrest terms reaching adjusted
*P* near 1e-9. Panel c: grouped box plots with jittered points showing that the cell-cycle
execution score is higher in HCC while the checkpoint-regulation score is higher in cirrhosis, both
differences highly significant. Panel d: a forest plot of four Pearson correlations between the two
module scores; the pooled estimate is about −0.58, the cirrhosis-only estimate is near zero, the
HCC-only estimate is about −0.24, and the disease-status-adjusted estimate is about −0.21.

### Supplementary identifiers to assign

Numbering is not yet frozen in this workspace, so explicit placeholders are used:

| Placeholder | Intended content | Backing file |
|---|---|---|
| Supplementary Table [Sx] | Cross-method corresponding-module reconciliation and full Venn decomposition | `figure5_step1_definitive_reconciliation.tsv`, `figure5_step1_final_venn_decomposition.tsv`, `panel_a_final_overlap_regions.tsv` |
| Supplementary Table [Sx] | Complete Reactome-free significant enrichment terms for modules 03 and 11 | `panel_b_final_complete_source_inventory.tsv` + frozen E1 tables |
| Supplementary Table [Sx] | Size-matched semantic-coherence and enrichment-specificity statistics, all 12 modules | `figure5_step5_size_matched_statistics.tsv`, `benchmark/revision_c5/*_size_matched.tsv` |
| Supplementary Table [Sx] | Cirrhosis vs HCC module-expression comparison, all 12 frozen modules | `figure5_step4_all12_module_expression_wilcoxon.tsv` |
| Supplementary Figure [Sx] | Metabolic/stromal/immune module characterization | existing supplementary characterization outputs |

---

## 12. Remaining unresolved items

1. **No manuscript file exists in the workspace.** No authoritative manuscript draft, Response to
   Reviewers, or supplementary text file was found. Section 3.4 (§10) and the caption (§11) must be
   inserted into the submission files manually. Until that happens, Figure 5 is frozen but the
   manuscript is not yet synchronized with it.

2. **Supplementary numbering is not frozen.** Five `[Sx]` placeholders remain, listed above.

3. **The E2 term-level workflow remains unrecoverable.** Pre-existing and already documented in
   `benchmark/revision_minor03_06/enrichment_resource_audit.md`: the generating script and the full
   E2 term-level table were not persisted, so only the summary statistics are available. Null
   percentiles are therefore unavailable and are recorded as such; nothing was back-filled.

4. **Label bug in a frozen C5 file — outside Figure 5's scope but worth fixing before any other
   freeze.** In `benchmark/revision_c5/semantic_coherence_size_matched.tsv` the `module_label`
   values for modules 06, 07 and 08 are **permuted** relative to
   `kmad_complete_module_characterization.tsv` and `enrichment_specificity_size_matched.tsv`:

   | module_id | size | label in `semantic_coherence_size_matched.tsv` | correct label |
   |---|---|---|---|
   | `seed42_r1_5_module_06` | 16 | Amino acid / one-carbon metabolism | **GH-IGF/JAK-STAT** |
   | `seed42_r1_5_module_07` | 12 | Oncofetal-MET | **Amino acid/one-carbon/tryptophan metabolism** |
   | `seed42_r1_5_module_08` | 8 | GH-IGF/JAK-STAT | **Oncofetal/progenitor-MET/Wnt** |

   Module ids, sizes and all statistics are correct, so **Figure 5 and Section 3.4 are unaffected**
   (modules 03 and 11 are labelled correctly). The frozen file was not edited. However, if any
   manuscript or supplementary text quotes semantic-coherence values for those three modules *by
   label*, those attributions will be wrong.
