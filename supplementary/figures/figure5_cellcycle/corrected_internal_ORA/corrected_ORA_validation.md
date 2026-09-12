# Corrected internal ORA — implementation and validation

## What was wrong

The historical E1 internal characterization was produced by `gseapy.enrichr()` against the
Enrichr web API with no `background=` argument. Enrichr therefore applied **its own implicit
fixed background of approximately 20,000 genes**, identically to every library. Reverse-solving
the background from the frozen raw *P* values recovered **B = 20,000 exactly** for all four
libraries and both Figure 5 modules, reproducing 688 stored *P* values to within 1.6 × 10⁻³
relative (`figure5_step9_e1_background_verification.md`).

That is not what the revised Methods specify. The revised design — recorded in
`results/e_agent/manifest/e_agent_manifest.json`
(`"per-database background = the complete gene union of the corresponding local GMT collection"`)
— requires **database-specific backgrounds**.

## What the corrected analysis does

`run_corrected_internal_ORA.py`, offline, from the frozen local GMT files only. No remote service
is contacted. Reactome is never opened.

- **Background** `U_db` = complete gene union of the frozen local GMT collection, per database.
- **N** = |U_db|; **n** = module genes present in U_db; **K** = term genes present in U_db;
  **k** = overlap.
- **Test** one-sided hypergeometric, `P = hypergeom.sf(k − 1, N, K, n)`.
- **Correction** Benjamini–Hochberg within each module × database family.
- **Significance** adjusted *P* < 0.05.

Every other rule is preserved from the frozen E1 specification
(`step1_enrichment_config.json`, `run_module_enrichment_validation.py`): **no minGSSize/maxGSSize
filter** was in the frozen spec and none is introduced here; a term enters the testing family only
if it overlaps the module by at least one gene, which is the set Enrichr returned and therefore the
same BH family definition; `ADJ_P_CUTOFF = 0.05` is unchanged.

## Derived backgrounds

| Database | GMT | Terms | Background (gene union) |
|---|---|---|---|
| GO Biological Process | `GO_Biological_Process_2023.gmt` | 5,406 | **14,697** |
| KEGG | `KEGG_2021_Human.gmt` | 320 | **8,078** |
| MSigDB Hallmark | `MSigDB_Hallmark_2020.gmt` | 50 | **4,383** |

All three reproduce the expected sizes exactly; the script aborts if they do not. SHA-256 hashes of
each GMT are recorded in `corrected_background_manifest.tsv`.

## Validation

**1. Second implementation — R `phyper`.** 400 terms sampled (seed 42) across all modules and
databases and recomputed as `phyper(k−1, K, N−K, n, lower.tail=FALSE)`:

| Metric | Value |
|---|---|
| Terms validated | 400 |
| Max absolute difference | 1.43 × 10⁻¹¹ |
| Max relative difference | **7.10 × 10⁻¹¹** |
| All within 1 × 10⁻¹⁰ relative | TRUE |

Per-term record: `corrected_ORA_R_phyper_validation.tsv`.

**2. Third-party cross-check — independent E-Agent implementation.** `results/e_agent/` contains a
separate implementation of the same corrected design, written independently of this pass.
Comparing all 36 module × database families:

| Check | Result |
|---|---|
| Background size matches | **36 / 36** |
| Terms-tested count matches | **36 / 36** |
| Significant-term count matches | **36 / 36** |
| Max relative difference in minimum BH-adjusted *P* | 4.27 × 10⁻⁶ (rounding in the stored file) |

Record: `corrected_ORA_vs_independent_eagent_crosscheck.tsv`. Two independently written
implementations agreeing on every family is strong evidence the corrected numbers are right.

## Corrected versus legacy

`corrected_vs_legacy_ORA_comparison.tsv`. Totals across all 12 modules and three databases:
**1,914 significant terms under the legacy background → 1,309 under the corrected backgrounds
(−31.6%)**.

The corrected significant set is a **strict subset** of the legacy set in all 36 families
(`corrected_only_significant_terms = 0` everywhere). This is the expected direction: shrinking the
background raises each term's expected overlap and therefore its *P* value, so the corrected
analysis is uniformly more conservative. The effect is largest for Hallmark, whose real universe
(4,383) is furthest from 20,000 — five modules lose every significant Hallmark term.

The strongest term per family is unchanged in **35 of 36** families; the single change is module 08
Hallmark, which drops from one significant term to none.

## Scope

This corrects the **ordinary internal ORA only**. The E2 size-matched specificity and semantic
coherence analyses use a different background (605 DE candidate genes) and size-matched random
sets, answer a different question, and were **not** recomputed. Their adjusted *P* values and
significant-term counts must never be pooled or compared with the ones here.

No historical file was modified.
