# Corrected internal ORA — final report

**Status: internally consistent and traceable. 18/18 final consistency checks pass**
(`corrected_internal_ORA/corrected_internal_ORA_final_consistency_audit.tsv`).

Scope honoured: no differential expression, STRING filtering, K-Agent, node-priority filtering,
DEWR, weighted Leiden, network, partition, resolution, seed, Reactome benchmark, Open Targets
reference, GSE63898 module-expression score, correlation, survival or external-validation analysis
was rerun or modified. Figures 5a, 5c and 5d are unchanged. No historical file was overwritten.
All new outputs are under `revision_figures/figure5_cellcycle/corrected_internal_ORA/`.

## 1. Derived backgrounds

| Database | Frozen GMT | Terms | Background = complete gene union |
|---|---|---|---|
| GO Biological Process | `GO_Biological_Process_2023.gmt` | 5,406 | **14,697** |
| KEGG | `KEGG_2021_Human.gmt` | 320 | **8,078** |
| MSigDB Hallmark | `MSigDB_Hallmark_2020.gmt` | 50 | **4,383** |

Derived directly from the GMT files, not hardcoded; all three reproduce the expected values exactly,
and the script aborts otherwise. SHA-256 per file in `corrected_background_manifest.tsv`.

## 2. Implementation validation

| Check | Result |
|---|---|
| R `phyper` vs `scipy.stats.hypergeom.sf`, 400 sampled terms | max relative difference **7.10 × 10⁻¹¹** |
| Independent E-Agent implementation, all 36 module × database families | background **36/36**, terms tested **36/36**, significant counts **36/36** |
| Max relative difference in minimum BH-adjusted *P* vs E-Agent | 4.27 × 10⁻⁶ (stored-file rounding) |

## 3. Legacy vs corrected significant terms, all 12 modules

| Module | Label | Legacy | Corrected | Δ | % |
|---|---|---|---|---|---|
| `module_01` | CYP/xenobiotic detoxification module | 91 | 81 | −10 | −11.0% |
| `module_02` | Chemokine recruitment module | 379 | 278 | −101 | −26.6% |
| `module_03` | Cell-cycle execution module | 143 | 113 | −30 | −21.0% |
| `module_04` | Stress-responsive transcription module | 311 | 144 | −167 | −53.7% |
| `module_05` | ECM/fibrosis/invasion module | 305 | 163 | −142 | −46.6% |
| `module_06` | GH-IGF/JAK-STAT signaling module | 229 | 170 | −59 | −25.8% |
| `module_07` | Amino acid/one-carbon/tryptophan metabolism module | 88 | 69 | −19 | −21.6% |
| `module_08` | Epithelial/ductular marker module | 51 | 42 | −9 | −17.6% |
| `module_09` | Lipoprotein/cholesterol remodeling module | 84 | 70 | −14 | −16.7% |
| `module_10` | Bile acid/sterol transport module | 74 | 57 | −17 | −23.0% |
| `module_11` | Checkpoint regulation module | 126 | 95 | −31 | −24.6% |
| `module_12` | Glycerolipid/monoacylglycerol metabolism module | 33 | 27 | −6 | −18.2% |
| **Total** | | **1,914** | **1,309** | **−605** | **−31.6%** |

Corrected significant terms are a **strict subset** of legacy in all 36 families. The strongest term
is unchanged in **35 of 36**; the exception is module 08 Hallmark (1 → 0 significant).

## 4. Modules 03 and 11 in detail

| Module | Database | N | Tested | Significant | Min adjusted *P* | Strongest term |
|---|---|---|---|---|---|---|
| Cell-cycle execution (28) | GO BP | 14,697 | 251 | 102 | 2.000 × 10⁻⁹ | Mitotic Cell Cycle Phase Transition |
| | KEGG | 8,078 | 34 | 7 | 3.348 × 10⁻⁸ | Cell cycle |
| | Hallmark | 4,383 | 15 | 4 | **5.432 × 10⁻¹⁶** | **G2-M Checkpoint** |
| | **total** | | | **113** | | |
| Checkpoint regulation (6) | GO BP | 14,697 | 107 | 69 | 4.600 × 10⁻⁶ | Negative Regulation Of Phosphate Metabolic Process |
| | KEGG | 8,078 | 42 | 26 | **3.303 × 10⁻⁸** | **Cell cycle** |
| | Hallmark | 4,383 | 17 | **0** | 5.358 × 10⁻² | (none significant) |
| | **total** | | | **95** | | |

## 5. Redundancy statistics

| Statistic | Legacy | Corrected | Δ | Relative |
|---|---|---|---|---|
| Significant terms, execution / checkpoint | 143 / 126 | **113 / 95** | | |
| Shared terms | 23 | **14** | −9 | |
| Cross-term pairs | 18,018 | **10,735** | | |
| Term-set Jaccard | 0.0934959349593 | **0.0721649484536** | −0.02133 | **−22.8%** |
| Mean cross-term underlying gene-set Jaccard | 0.0275401792126 | **0.0294278601894** | +0.00189 | **+6.9%** |

Both changed; **neither legacy value is retained**. The opposite directions are coherent: the
corrected background drops the weakest terms, which were disproportionately shared broad
annotations (term overlap falls), leaving stronger, larger, slightly more gene-overlapping terms
(mean pairwise gene-set Jaccard rises marginally). Both remain far below any level suggesting a
shared functional profile. Rationale and definitions: `corrected_jaccard_reproduction.md`.

## 6. Figure 5b representative terms

The deterministic selection rule was reapplied unchanged. **5 of 6 module × database groups are
identical to the legacy figure.** The single change: checkpoint regulation Hallmark, where Apoptosis
and E2F Targets are no longer significant (min adjusted *P* = 0.0536), so that pair of bars is
dropped. Panel b now shows **6 + 4 bars** instead of 6 + 6. No term was added or removed by hand;
E2F Targets and Cell cycle remain in the execution panel.

Side effect: the tied-adjusted-*P* caption note is now moot and has been removed.

## 7. Output paths

Figure: `Figure5b_corrected_functional_profiles.{png,pdf,svg}`,
`Figure5_corrected_composite.{png,pdf,svg}` (built by `build_corrected_figure5.py`).

Under `corrected_internal_ORA/`: `corrected_background_manifest.tsv`,
`corrected_internal_ORA_all_terms.tsv`, `corrected_internal_ORA_significant_terms.tsv`,
`corrected_internal_ORA_testing_family.tsv`, `corrected_vs_legacy_ORA_comparison.tsv`,
`corrected_ORA_R_phyper_validation.tsv`, `corrected_ORA_vs_independent_eagent_crosscheck.tsv`,
`corrected_ORA_validation.md`, `panel_b_corrected_plot_data.tsv`,
`panel_b_corrected_complete_source_inventory.tsv`, `panel_b_corrected_vs_legacy_terms.tsv`,
`corrected_functional_sublayer_term_redundancy.tsv`, `corrected_jaccard_reproduction.md`,
`corrected_ORA_manuscript_impact_audit.tsv`, `corrected_internal_ORA_final_consistency_audit.tsv`,
plus five reproduction scripts.

Text: `figure5_step10_section_3_4_corrected.md`,
`figure5_step11_caption_and_methods_corrected.md`.

## 8. Authoritative module labels

`module_id_to_final_label.tsv` — join by `module_id` only. Two supersessions, both recorded in
`historical_label_superseded`:

| module_id | Authoritative label | Superseded |
|---|---|---|
| `module_08` | **Epithelial/ductular marker module** | Oncofetal/progenitor-MET/Wnt module |
| `module_11` | **Checkpoint regulation module** | Checkpoint-brake module |

Module 08 justification: the corrected Reactome-free ORA returns **0 MET terms** (the historical MET
evidence was Reactome-only), and Wnt support is 3 terms driven by GPC3 + SULF2 at adjusted
*P* ≥ 0.020. Its strongest corrected terms are Negative Regulation Of Cell-Cell Adhesion
(EPCAM, SPINT2; 1.10 × 10⁻²) and Intermediate Filament Organization (KRT19, KRT7; 1.59 × 10⁻²).
The label is descriptive of gene composition and is **not** a claim of histological ductular
reaction. Modules 06/07/08 semantic-coherence rows are corrected by `module_id` join in
`semantic_coherence_size_matched_RELABELLED.tsv`; the frozen file is untouched.

## 9. Module 10 recommendation (not applied)

Corrected evidence, `seed42_r1_5_module_10` (CH25H, CYP7A1, NR0B2, PTGIS, SLC10A1, SLCO1B3, SQLE):

| Theme | Terms | Best adjusted *P* |
|---|---|---|
| Metabolism / biosynthesis | 12 + 2 | **6.22 × 10⁻⁷** (Cholesterol & Sterol Metabolic Process) |
| Secretion | 1 | 3.93 × 10⁻⁶ (KEGG Bile secretion) |
| Transport | 5 | 7.43 × 10⁻⁴ (Bile Acid And Bile Salt Transport) |
| Homeostasis | 1 | 3.85 × 10⁻² |

**Recommendation: "Bile acid/sterol metabolism and transport module".** Metabolism is better
supported than transport by roughly three orders of magnitude, but both gene classes are genuinely
present, so dropping "transport" would lose real content. **"Homeostasis" is not better supported**
— a single significant term at adjusted *P* = 0.0385 — and should not be adopted. Not renamed in
this pass, as instructed.

## 10. Manuscript outputs affected

`corrected_ORA_manuscript_impact_audit.tsv`, 33 rows: **23 require update, 3 flagged as
incompatible with the revised design, 1 partial, 6 explicitly unaffected.**

Requiring update: `kmad_complete_module_characterization.tsv` (legacy E1 counts for **all 12
modules**, plus the module 08 and 11 labels), `functional_sublayer_term_redundancy.tsv`
(the three secondary metabolic comparisons are equally stale and were **not** recomputed),
`semantic_coherence_size_matched.tsv` (label join), `panel_b_final_*.tsv` ×3,
`Figure5_final_composite.*`, `figure5_step7_section_3_4_final.md`,
`figure5_step8_caption_final.md`, `FIGURE5_FINAL_REPORT.md`.

Flagged incompatible: the `Reactome_note` column of the characterization table if read as internal
characterization; `module_functional_labels.csv` (Reactome-derived auto labels on the legacy
background — also unreliable, module 08 was auto-labelled "drug metabolism / cytochrome p450");
the original Figure 4b bubble inputs.

Explicitly unaffected: E2 size-matched specificity and semantic coherence, `revision_minor09/*`,
and the panel a/c/d data.

## 11-13. Text deliverables

Section 3.4: `figure5_step10_section_3_4_corrected.md`.
Caption and replacement Methods paragraph: `figure5_step11_caption_and_methods_corrected.md`.

## 14. Response-to-Reviewers synchronization

The revised design claim is unchanged and is now genuinely implemented; it must **not** be weakened
back to the Enrichr background. Numbers to update: 143/126 → 113/95; 0.0935 → 0.0722;
0.0275 → 0.0294; all 12 per-module counts; the module 08 and 11 labels. A short factual disclosure
should be added stating that the internal characterization has been recomputed offline against the
database-specific backgrounds specified in the Methods, that the result is more conservative
(1,914 → 1,309 significant terms), that the corrected terms are a strict subset of the previous
ones, and that the strongest term is unchanged in 35 of 36 families.

## 15. Unresolved

1. **No manuscript file exists in the workspace** — Section 3.4, the caption and the Methods
   paragraph must be inserted by hand.
2. **`kmad_complete_module_characterization.tsv` not regenerated.** Its significant-term counts and
   top-term columns are stale for all 12 modules. Regenerating it is a separate, larger pass.
3. **Three secondary redundancy comparisons not recomputed** (CYP vs bile acid, CYP vs lipoprotein,
   bile acid vs lipoprotein) — recompute if cited, or drop them.
4. **Module 10 label undecided** — recommendation in §9, awaiting sign-off.
5. **Supplementary numbering not frozen** — `[Sx]` placeholders remain.
6. **E2 term-level workflow still unrecoverable** (pre-existing, documented in
   `enrichment_resource_audit.md`).
