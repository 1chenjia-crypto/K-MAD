# Step 10 — Authoritative module label map, 06/07/08 correction, and Module 8 audit

## 1. Scope of the problem

A sweep of every per-module label column in `bib-kmad/benchmark/**` and
`bib-kmad/revision_figures/**` found **34 distinct label strings across the 12 frozen modules**.
Classification (`build_module_label_correction.py`, fuzzy token-Jaccard against every module's
authoritative label):

| Class | Count | Meaning |
|---|---|---|
| **MISATTRIBUTION** | **3** | the string is another module's label — a real scientific error |
| legacy terminology | 2 | "Checkpoint-brake" for module 11 |
| cosmetic variant / identical | 26 | "… module" suffix, hyphenation, abbreviation |
| divergent wording | 3 | same module, materially different phrasing (see §4) |

**All three misattributions are confined to a single file:**
`benchmark/revision_c5/semantic_coherence_size_matched.tsv`. Every other file in the benchmark tree
— including `enrichment_specificity_size_matched.tsv` and the whole density/null family — carries
the correct assignment.

## 2. The authoritative map

`module_id_to_final_label.tsv` — one row per frozen module, the single string to use everywhere.

Source of truth: `benchmark/revision_c5/kmad_complete_module_characterization.tsv`, which agrees
with `enrichment_specificity_size_matched.tsv` and all six density/null tables. One amendment:
module 11 takes the revised terminology.

| module_id | n | Authoritative final label | Biological axis |
|---|---|---|---|
| `seed42_r1_5_module_01` | 30 | CYP/xenobiotic detoxification module | Hepatic metabolism |
| `seed42_r1_5_module_02` | 28 | Chemokine recruitment module | Immune-inflammatory |
| `seed42_r1_5_module_03` | 28 | Cell-cycle execution module | Cell cycle |
| `seed42_r1_5_module_04` | 24 | Stress-responsive transcription module | Stress/inflammation |
| `seed42_r1_5_module_05` | 21 | ECM/fibrosis/invasion module | Stromal remodeling |
| `seed42_r1_5_module_06` | 16 | GH-IGF/JAK-STAT signaling module | Growth-factor signaling |
| `seed42_r1_5_module_07` | 12 | Amino acid/one-carbon/tryptophan metabolism module | Hepatic metabolism |
| `seed42_r1_5_module_08` | 8 | Oncofetal/progenitor-MET/Wnt module ⚠ **see §5** | Progenitor-like signaling |
| `seed42_r1_5_module_09` | 8 | Lipoprotein/cholesterol remodeling module | Hepatic metabolism |
| `seed42_r1_5_module_10` | 7 | Bile acid/sterol transport module ⚠ **see §4** | Hepatic metabolism |
| `seed42_r1_5_module_11` | 6 | **Checkpoint regulation module** (retires "Checkpoint-brake") | Cell cycle |
| `seed42_r1_5_module_12` | 3 | Glycerolipid/monoacylglycerol metabolism module | Minor lipid metabolism |

Full variant-by-variant record with file provenance: `module_label_authoritative_map.tsv`.

## 3. The 06/07/08 correction

The error is a **cyclic shift by one position**: module N carries module N+1's label, and module 08
wraps back to module 06's. Module ids, sizes and all statistics are correct — only the
`module_label` strings are wrong.

| module_id | n | Label in the frozen semantic file | Authoritative label |
|---|---|---|---|
| `seed42_r1_5_module_06` | 16 | Amino acid / one-carbon metabolism | **GH-IGF/JAK-STAT signaling module** |
| `seed42_r1_5_module_07` | 12 | Oncofetal-MET | **Amino acid/one-carbon/tryptophan metabolism module** |
| `seed42_r1_5_module_08` | 8 | GH-IGF/JAK-STAT | **Oncofetal/progenitor-MET/Wnt module** |

**Correction applied:** `semantic_coherence_size_matched_RELABELLED.tsv` in this directory. The
frozen file was **not** edited. The corrected copy adds three columns —
`frozen_module_label_AS_RECORDED`, `authoritative_label`, `label_status` — so the original strings
remain auditable. Four rows are marked: three `CORRECTED`, plus module 11 as
`legacy terminology replaced`. Cite the relabelled copy in any manuscript or supplementary text
that reports semantic-coherence values by module name.

### Impact on Figure 5 and Section 3.4: none

Section 3.4 quotes semantic coherence only for modules 03 and 11, whose frozen labels are
`Cell-cycle execution` (correct) and `Checkpoint-brake` (legacy terminology only, not
misattributed — already replaced in all manuscript-facing text). The frozen Figure 5 and the
frozen Section 3.4 text therefore need no change.

**Where the error would bite:** any supplementary table or text that reports the semantic-coherence
observed value, fold-over-null, z-score or empirical *P* for modules 06, 07 or 08 **by label**.
Using the frozen file directly would attribute, for example, fold = 2.16 / *P* = 9.999 × 10⁻⁵ to
"Amino acid / one-carbon metabolism" when those numbers belong to the GH-IGF/JAK-STAT module.

## 4. Module 10 — divergent wording, not a misattribution

Two families of files disagree on the *noun*: "Bile acid/sterol **transport**"
(`kmad_complete_module_characterization.tsv`, density/null tables) versus
"Bile acid/sterol **metabolism**" (`enrichment_specificity_size_matched.tsv`,
`semantic_coherence_size_matched.tsv`).

Genes: CH25H, CYP7A1, NR0B2, PTGIS, SLC10A1, SLCO1B3, SQLE — genuinely both, with two transporters
(SLC10A1, SLCO1B3) and four biosynthetic/metabolic enzymes (CH25H, CYP7A1, SQLE, PTGIS) plus one
nuclear receptor (NR0B2). The E1 evidence leans metabolic: top GO BP term *Sterol Metabolic
Process*, top KEGG term *Bile secretion*, top Hallmark *Bile Acid Metabolism*.

**Recommendation:** adopt a form that carries both, e.g. **"Bile acid/sterol metabolism and
transport module"**, or keep "transport" and state the metabolic component in the supplement. This
is a wording choice, not an error; it needs one decision, applied consistently.

## 5. Module 8 — dedicated audit

**Frozen label: "Oncofetal/progenitor-MET/Wnt module".
Verdict: not supportable as written. Relabel recommended.**

Genes (n = 8): AFP, EPCAM, GPC3, HGFAC, KRT19, KRT7, SPINT2, SULF2.

### 5.1 The label's three components each fail a different test

**"MET" — rests entirely on Reactome, which the revision excludes from internal characterization.**
The only MET evidence is E1 Reactome: *MET Receptor Activation* (R-HSA-6806942, 2/6,
adjusted *P* = 7.97 × 10⁻⁵) and *Signaling By MET* (2/63, adjusted *P* = 5.13 × 10⁻³). Both are
driven by the same two genes, **SPINT2 and HGFAC** — and those two act in *opposite* directions on
the pathway: HGFAC (HGF activator) activates pro-HGF, SPINT2/HAI-2 inhibits it. There is **no MET
gene in the module**. Under the revision's own rule
(`"reactome_excluded_from_internal_specificity": true`), this evidence is inadmissible for the
label. GO BP, KEGG and Hallmark contribute no MET term.

**"Wnt" — 2-gene, marginal, and not canonical-Wnt machinery.** The Wnt evidence is four E1 GO BP
terms, all driven by the same pair **GPC3 + SULF2** (e.g. *Positive Regulation Of Wnt Signaling
Pathway*, 2/109, adjusted *P* = 0.0149). Both are heparan-sulfate proteoglycan genes that modulate
morphogen availability; neither is a WNT ligand, receptor or transducer. A 2-of-109 overlap at
*P* ≈ 0.015 is thin support for a name.

**"Oncofetal/progenitor" — contradicted by the direction of the data.** Gene-level comparison in
GSE63898 (168 cirrhosis vs 228 HCC):

| Gene | median cirrhosis | median HCC | Δ (log2) | Direction | raw *P* |
|---|---|---|---|---|---|
| AFP | 4.456 | 4.616 | **+0.160** | higher in HCC | 2.98 × 10⁻³ |
| GPC3 | 6.327 | 9.956 | **+3.629** | higher in HCC | 6.73 × 10⁻²⁶ |
| EPCAM | 7.849 | 3.983 | −3.866 | higher in cirrhosis | 2.47 × 10⁻⁴³ |
| HGFAC | 9.468 | 6.366 | −3.102 | higher in cirrhosis | 3.23 × 10⁻³⁰ |
| KRT19 | 6.669 | 4.294 | −2.376 | higher in cirrhosis | 2.61 × 10⁻⁴⁴ |
| KRT7 | 7.051 | 4.475 | −2.576 | higher in cirrhosis | 4.26 × 10⁻²⁷ |
| SPINT2 | 7.313 | 4.785 | −2.528 | higher in cirrhosis | 1.21 × 10⁻⁴¹ |
| SULF2 | 9.807 | 7.589 | −2.218 | higher in cirrhosis | 4.44 × 10⁻²⁹ |

**Only 2 of 8 genes are higher in HCC**, and AFP's effect is negligible (+0.16 log2) despite a
significant *P*. Six genes are higher in cirrhosis by 2.2–3.9 log2 units. The module-expression
score is correspondingly **higher in cirrhosis** (median +0.407 vs −0.397, BH-adjusted
*P* = 8.77 × 10⁻³⁹; `figure5_step4_all12_module_expression_wilcoxon.tsv`). An
"oncofetal/progenitor" module whose score falls in tumour is a naming contradiction: a reader will
expect the opposite sign.

### 5.2 The module also fails the revision's own specificity test

Under E2 (605-gene background), module 08 has **0 significant terms**, observed
−log10(min FDR) = 0.203 against a null mean of 0.208, size-adjusted
*z* = **−0.012**, empirical *P* = 0.290, and empirical *P* = **1.000** for the term-count statistic
(`enrichment_specificity_size_matched.tsv`). It is the only module besides
lipoprotein/cholesterol that does not exceed its size-matched null. The 50 "significant" GO BP terms
seen under E1 are a consequence of the 20,000-gene Enrichr background quantified in
`figure5_step9_e1_background_verification.md`; they do not survive the revision's own background.

For completeness, the automatic labeller in
`DEWR_result_main/.../module_functional_labels.csv` assigns module 8
"drug metabolism / cytochrome p450 module" — also wrong, and further evidence that no automatic
label for this module is trustworthy.

### 5.3 What the module actually is

EPCAM + KRT19 + KRT7, all strongly up in cirrhosis, are the standard markers of the **ductular
reaction / biliary-epithelial expansion** that characterises cirrhotic liver. SPINT2 and HGFAC are
epithelial/HGF-axis genes with the same direction. GPC3 (and marginally AFP) are the two
HCC-oncofetal members, running opposite to the rest — which is why the module has no coherent
enrichment signal under a proper background.

**Recommended primary label:**

> **Biliary/ductular epithelial module**

**Maximally conservative alternative,** if a mechanistic name is felt to over-claim for eight genes
with no background-corrected enrichment:

> **Epithelial/oncofetal marker module (AFP-EPCAM-GPC3-KRT)**

Either is preferable to the current label. Whichever is chosen, the module's role in Section 3.4's
final paragraph should note that it, like lipoprotein/cholesterol remodeling, does **not** exceed
its size-matched null — it is currently listed among "additional metabolic, stromal, and immune
modules" without that caveat.

> ⚠ **This is a recommendation, not an applied change.** Renaming a module is a biological
> judgment, so `module_id_to_final_label.tsv` still carries the frozen label for module 08 with a
> `review_flag`. Confirm the choice and I will propagate it through the map, the relabelled table,
> and the Section 3.4 final paragraph.

## 6. Files produced

| File | Content |
|---|---|
| `module_id_to_final_label.tsv` | The authoritative map — 12 rows, one label each |
| `module_label_authoritative_map.tsv` | All 34 variants, classified, with file provenance |
| `semantic_coherence_size_matched_RELABELLED.tsv` | Corrected copy; frozen labels preserved in `frozen_module_label_AS_RECORDED` |
| `build_module_label_correction.py` | Regenerates all three |

No frozen file was edited.
