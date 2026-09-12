# Revised Section 3.3 / Figure 4 — enrichment reanalysis summary

Frozen 12-module memberships unchanged. No historical enrichment output was overwritten.
The corrected ORA was **not recomputed for this task**: it was already produced and validated
in `revision_figures/figure5_cellcycle/corrected_internal_ORA/` under exactly the design
requested here (database-specific GMT-union universes, hypergeometric test, BH within each
module × database family, Reactome excluded), and is reused. Its validation stands: agreement
with R `phyper` to 7 × 10⁻¹¹ and with an independently written E-Agent implementation on 36/36
module × database families.

---

## A. GO BP, KEGG and Hallmark universes

| Database | GMT file | Gene sets | Raw gene entries | **N = unique genes** | Sets with internal duplicates | Empty/invalid | Set size min/median/max |
|---|---|---|---|---|---|---|---|
| GO Biological Process | `GO_Biological_Process_2023.gmt` | 5,406 | 305,325 | **14,697** | 0 | 0 | 5 / 21 / 1,984 |
| KEGG | `KEGG_2021_Human.gmt` | 320 | 26,258 | **8,078** | 0 | 0 | 10 / 55 / 553 |
| MSigDB Hallmark | `MSigDB_Hallmark_2020.gmt` | 50 | 8,631 | **4,383** | 0 | 0 | 32 / 200 / 200 |

Identifiers are HGNC gene symbols throughout. No GMT carries an internal release field; the
frozen manifest records the Enrichr download as 2026-04-12 (Hallmark 2026-04-24), so the library
*name* is the version of record. Full detail: `audit/figure4_gmt_audit.md`.

`Reactome_2022.gmt` sits in the same directory and is **never read** — Reactome remains reserved
for the standardized pathway benchmark.

All four hypergeometric quantities live in the same universe: N = |universe_DB|; K = pathway
genes in universe_DB; n = module genes in universe_DB; k = overlap. These replace the historical
fixed ~20,000-gene background.

## B. Historical vs corrected enrichment

**1,914 significant terms under the historical background → 1,309 corrected (−31.6 %).**

**Zero terms become newly significant.** All three corrected universes are smaller than 20,000,
which raises every hypergeometric P value, so the corrected significant set is a strict subset of
the historical one. Per-module/database counts and the largest adjusted-P shifts are in
`audit/figure4_enrichment_change_summary.md`; the term-level join is
`tables/figure4_enrichment_old_vs_corrected.tsv`.

Practical consequence: **no historical biological theme is contradicted, but several are now
supported only weakly** — see section D.

## C. Final BH correction scope

**Benjamini–Hochberg applied independently within each module × database family** — 36 families
(12 modules × 3 databases), correcting across all terms of that database with at least one
overlapping gene. Reactome is never pooled with these. Significance threshold: adjusted P < 0.05.

## D. Module-label audit (all 12)

Evidence table: `tables/figure4_label_support_evidence.tsv` (top 5 corrected terms per module ×
database).

| Module label | Class | Supporting corrected evidence |
|---|---|---|
| CYP/xenobiotic detoxification | **STRONGLY SUPPORTED** | KEGG Metabolism of xenobiotics by cytochrome P450 15/76 BH = 2.6 × 10⁻²²; GO Epoxygenase P450 Pathway 9/17 BH = 4.0 × 10⁻²⁰; Hallmark Xenobiotic Metabolism BH = 3.9 × 10⁻¹¹ |
| Chemokine recruitment | **STRONGLY SUPPORTED** | GO Chemokine-Mediated Signaling 9/57 BH = 1.9 × 10⁻¹³; KEGG Chemokine signaling BH = 2.2 × 10⁻¹³ |
| Cell-cycle execution | **STRONGLY SUPPORTED** | Hallmark G2-M Checkpoint 16/200 BH = 5.4 × 10⁻¹⁶; GO Mitotic Cell Cycle Phase Transition BH = 2.0 × 10⁻⁹; KEGG Cell cycle BH = 3.3 × 10⁻⁸ |
| GH-IGF/JAK-STAT signaling | **STRONGLY SUPPORTED** | KEGG JAK-STAT signaling BH = 1.1 × 10⁻⁷; KEGG Growth hormone synthesis, secretion and action BH = 4.2 × 10⁻⁷; GO Regulation Of IGF Receptor Signaling BH = 1.2 × 10⁻⁴ |
| Amino acid/one-carbon/tryptophan metabolism | **STRONGLY SUPPORTED** | all three components present: GO Glutamate Metabolic BH = 1.1 × 10⁻⁷; KEGG Glycine, serine and threonine metabolism BH = 2.6 × 10⁻⁴ (one-carbon); GO Kynurenine Metabolic Process BH = 3.8 × 10⁻⁴ (tryptophan) |
| Checkpoint regulation | **SUPPORTED** | GO Negative Regulation Of Phosphate Metabolic BH = 4.6 × 10⁻⁶; GO Regulation Of CDK Activity BH = 4.7 × 10⁻⁵; KEGG Cell cycle BH = 3.3 × 10⁻⁸. No significant Hallmark term |
| Stress-responsive transcription | **SUPPORTED** | Hallmark TNF-alpha Signaling via NF-kB BH = 3.2 × 10⁻¹⁶ carries the "stress-responsive" half. The "transcription" half rests on very broad GO terms (Positive Regulation Of Transcription By RNA Pol II, 13/938) — accurate but low-specificity |
| Glycerolipid/monoacylglycerol metabolism | **SUPPORTED** | KEGG Glycerolipid metabolism 3/61 BH = 3.7 × 10⁻⁶; GO Monoacylglycerol Catabolic Process BH = 9.5 × 10⁻³ (1-gene overlap; module has only 3 genes) |
| Bile acid/sterol transport | **PARTIALLY SUPPORTED — review "transport"** | metabolism dominates: GO Cholesterol/Sterol Metabolic Process BH = 6.2 × 10⁻⁷, KEGG Bile secretion BH = 3.9 × 10⁻⁶. Transport is present but ~3 orders weaker: GO Bile Acid And Bile Salt Transport BH = 7.4 × 10⁻⁴. Consistent with the same flag raised in the Figure 6 audit |
| Lipoprotein/cholesterol remodeling | **PARTIALLY SUPPORTED** | KEGG Cholesterol metabolism BH = 5.6 × 10⁻⁴ supports "cholesterol". "Remodeling" rests on three 1-gene GO terms at BH = 2.75 × 10⁻² (VLDL/HDL/triglyceride-rich particle remodeling). No significant Hallmark term |
| Epithelial/ductular marker | **PARTIALLY SUPPORTED — review "ductular"** | 42 significant GO terms, **0 KEGG, 0 Hallmark**; strongest BH = 1.1 × 10⁻² on 2-gene overlaps (Negative Regulation Of Cell-Cell Adhesion: EPCAM, SPINT2; Intermediate Filament Organization: KRT19, KRT7). "Epithelial" is evidenced; **"ductular" is not supported by any enrichment term** and rests on marker interpretation |
| ECM/fibrosis/invasion | **NEEDS RELABELING REVIEW** | strongest corrected terms are **fibrinolysis and coagulation**, not ECM: GO Negative Regulation Of Fibrinolysis BH = 1.9 × 10⁻⁴; KEGG TGF-beta signaling BH = 2.2 × 10⁻⁶; Hallmark Coagulation BH = 1.2 × 10⁻³. ECM terms survive only marginally (GO Extracellular Structure Organization 2/109 BH = 4.3 × 10⁻²) and **no term supports "invasion"** |

Nothing was renamed. Three labels are flagged for your review: **ECM/fibrosis/invasion**
(strongest), **Epithelial/ductular marker**, **Bile acid/sterol transport**.

## E. Recommended Figure 4c annotations

`tables/figure4c_candidate_annotations.tsv` — 37 rows across 8 modules, 2–3 themes each.
**Every proposed theme is backed by at least one corrected significant term; 0 unsupported.**
Display themes are descriptive annotations; the BH-adjusted P on each row belongs to the exact
source term named on that row, and **no P value is assigned to a merged theme**.

Two cautions for drawing: the ECM/fibrosis/invasion themes are deliberately named
"TGF-beta signalling", "Fibrinolysis regulation" and "Coagulation / angiogenesis" rather than
"ECM" or "invasion", because those are what the corrected data support. The
Epithelial/ductular module is **not** proposed for Figure 4c — its evidence is too thin to
annotate (0 KEGG, 0 Hallmark, best BH ≈ 0.011 on 2-gene overlaps).

## F. All-12 module-expression comparison (GSE63898)

`tables/figure4_module_expression_all12.tsv`. Cirrhosis n = 168, HCC n = 228; two-sided
Mann-Whitney U on the frozen module-expression scores; **BH across all 12 modules**. Effect =
mean(HCC) − mean(cirrhosis) with a bootstrap 95 % CI (2,000 resamples, seed 42), newly computed
for display and labelled as such.

**All 12 modules are BH-significant** (7.9 × 10⁻⁶² to 2.6 × 10⁻¹⁰). Cell-cycle execution is the
only module higher in HCC (+1.085); the other eleven are higher in cirrhosis. The seven modules
proposed for Figure 4d are all significant, but the correction family is all 12, not the
displayed seven.

## G. Lipoprotein specificity statement (P = 0.201) — **do not retain as written**

The value comes from `benchmark/revision_c5/enrichment_specificity_size_matched.tsv`,
`seed42_r1_5_module_09`, column `BH_FDR_empirical_min_FDR_all_modules` = 0.200707. It is a
size-matched specificity analysis: observed −log10(min adjusted P) = 0.379 versus 10,000
size-matched random gene sets, empirical P = 0.184, BH = 0.201.

**It is not independent of the enrichment background.** That analysis uses its own
**605-gene candidate background** — a third framework, neither the historical 20,000 nor the
corrected GMT unions. Under that background the module has **0 significant terms** (min adjusted
P = 0.418). Under the corrected GMT-union ORA the same module has **70 significant terms**
(69 GO BP, 1 KEGG, min BH = 5.6 × 10⁻⁴).

Placing "did not exceed its size-matched null … BH-adjusted P = 0.201" next to corrected
enrichment results that report 70 significant terms would be internally contradictory.

**It cannot be re-run consistently.** The E2 generating script and its term-level output were
never persisted (documented in `benchmark/revision_minor03_06/enrichment_resource_audit.md`), so
the size-matched permutation procedure cannot be reproduced under the corrected universes without
reconstructing an unpersisted workflow — which the audit rules forbid.

Recommended options, in order of preference:
1. **Drop the sentence** from Section 3.3 and state the module's status directly from the
   corrected ORA (cholesterol metabolism supported; lipoprotein remodeling weak, 1-gene overlaps).
2. Retain it **only** with an explicit framework statement: "in a separate size-matched
   specificity analysis using the 605-gene differential-expression candidate background".
   Do not present it as a property of the corrected enrichment.

## H. Section 3.3 sentences needing revision

1. Any enrichment P value, adjusted P value or significant-term count carried over from the
   historical analysis — **all are superseded** (1,914 → 1,309 significant terms). Replace from
   `tables/figure4_enrichment_all12_corrected.tsv`.
2. Any statement or Methods text implying a genome-wide or ~20,000-gene background → replace with
   the database-specific universes (14,697 / 8,078 / 4,383) and state that the background is
   per-database.
3. The lipoprotein specificity sentence (section G).
4. **"ECM/fibrosis/invasion"** wherever the label is used as an enrichment-derived claim — the
   corrected top terms are fibrinolysis, coagulation and TGF-β signalling; "invasion" has no
   supporting term.
5. **"ductular"** in the Epithelial/ductular marker label, if presented as enrichment-supported.
6. **"transport"** in Bile acid/sterol transport, if presented as the dominant theme.
7. The BH scope must be stated as **within each module × database family**, and Reactome must be
   stated as excluded from this characterization.

## I. Recommendation

**PASS — proceed to draw Figure 4**, with two conditions:

- Figure 4c must use the corrected annotations in `tables/figure4c_candidate_annotations.tsv`,
  not historical themes. Do not annotate the Epithelial/ductular module.
- The three flagged labels (ECM/fibrosis/invasion, Epithelial/ductular marker, Bile acid/sterol
  transport) need your decision **before** they appear as figure text. I have not renamed
  anything.

The lipoprotein specificity statement (G) blocks Section 3.3 text but not the figure.
