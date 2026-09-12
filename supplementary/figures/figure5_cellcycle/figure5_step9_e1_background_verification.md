# Step 9 — Verification of the E1 ORA background behind Figure 5b

## Answer

**No. The E1 background is not a database-specific genome-scale background.**

The Figure 5b bars were computed against a **single hard-coded constant of exactly 20,000 genes**,
applied identically to GO Biological Process, KEGG, MSigDB Hallmark and Reactome. It is neither
database-specific nor equal to any of those libraries' actual gene universes.

If the revised Methods state, or imply, a *database-specific genome-scale* background, that
statement is **wrong and must be corrected before submission**.

---

## How this was established

Reverse-solved the background numerically from the frozen raw *P* values. For each term, the stored
`Overlap` gives k (module genes in the term) and K (term size), the module size gives n, and
`P_value` gives the one-sided Fisher/hypergeometric tail. Solving

`hypergeom.sf(k − 1, B, K, n) = P_value`

for B leaves the background as the only unknown.

| Module | Library | Terms solved | Recovered B (min / median / max) | Spread |
|---|---|---|---|---|
| module_03 (n=28) | GO BP | 93 | 20000 / 20000 / 20001 | 0.00% |
| module_03 (n=28) | KEGG | 15 | 20000 / 20000 / 20001 | 0.00% |
| module_03 (n=28) | Hallmark | 10 | 20000 / 20000 / 20002 | 0.01% |
| module_03 (n=28) | Reactome | 105 | 20000 / 20000 / 20002 | 0.01% |
| module_11 (n=6) | GO BP | 29 | 20000 / 20000 / 20001 | 0.01% |
| module_11 (n=6) | KEGG | 25 | 20000 / 20001 / 20001 | 0.01% |
| module_11 (n=6) | Hallmark | 6 | 20000 / 20000 / 20000 | 0.00% |
| module_11 (n=6) | Reactome | 12 | 20000 / 20000 / 20001 | 0.00% |

**Confirmation.** Recomputing every term with B = 20,000 fixed reproduces the stored raw *P*
values across **688 terms** (both modules × four libraries) with a worst-case relative deviation of
**1.6 × 10⁻³**, i.e. the rounding of the stored CSV. The recovered value is a clean constant, not
a fitted artefact.

Note also that the recovered B is identical for n = 28 and n = 6, and the solution holds with n
equal to the *full* module size — so Enrichr recognised every submitted gene and no gene-mapping
loss is hidden in these numbers.

## What a database-specific genome-scale background would have been

Union of genes in each frozen local GMT:

| Library | Actual library gene universe | E1 used | Ratio |
|---|---|---|---|
| GO_Biological_Process_2023 | 14,697 | 20,000 | 1.36× |
| KEGG_2021_Human | 8,078 | 20,000 | 2.48× |
| MSigDB_Hallmark_2020 | 4,383 | 20,000 | 4.56× |
| Reactome_2022 | 10,488 | 20,000 | 1.91× |

These differ from each other and from 20,000, so the choice is consequential and library-dependent:

| Library | Term | *P* at B = 20,000 | *P* at library universe | Ratio |
|---|---|---|---|---|
| GO BP | Mitotic Cell Cycle Phase Transition | 1.975 × 10⁻¹² | 2.247 × 10⁻¹¹ | 11× |
| Hallmark | G2-M Checkpoint | 1.489 × 10⁻²⁵ | 3.670 × 10⁻¹⁵ | 2.5 × 10¹⁰ |
| KEGG | Cell cycle (module 03) | 3.154 × 10⁻¹⁰ | 1.535 × 10⁻⁷ | 487× |
| KEGG | Cell cycle (module 11) | 5.043 × 10⁻¹¹ | 4.661 × 10⁻⁹ | 92× |
| Hallmark | Apoptosis (module 11) | 9.457 × 10⁻⁴ | 1.825 × 10⁻² | 19× |

The Hallmark shift is the largest because Hallmark's universe (4,383) is furthest from 20,000. The
single most significant bar in Figure 5b — **Hallmark G2-M Checkpoint** — would move from
≈10⁻²⁵ to ≈10⁻¹⁵ under a database-specific background. Apoptosis in module 11 would fall to
1.8 × 10⁻² and, after BH, would likely drop out of the displayed set entirely.

## Code and declared-vs-actual provenance

Frozen generating code
`runs/GSE63898/DEWR_result_main/leiden/run_module_enrichment_validation.py`:

```python
enr = gp.enrichr(gene_list=genes, gene_sets=lib_name,
                 organism="Human", outdir=None, cutoff=1.0)
```

No `background=` argument is passed, so gseapy queries the Enrichr web API and Enrichr applies its
own fixed background server-side. Libraries are requested **by name**, so the local GMT files were
not used to produce these results — they were used here only to measure what the alternative
universes would have been.

**Declared background does not match actual background.**
`KMAP/resources/enrichment_db/enrichment_manifest.json` declares
`"default_background": "human_gene_universe.txt"`. That file **does not exist anywhere in the
workspace**, and it was never passed to the API in any case. The manifest declaration is
inoperative and must not be quoted in Methods.

This is consistent with, and now quantifies, the earlier finding in
`benchmark/revision_minor03_06/enrichment_resource_audit.md` §2.3, which recorded the background as
"Enrichr's own internal background — no `background=` argument is passed". That audit did not state
the numeric value; it is **20,000 exactly**.

## Consequence for the three enrichment engines

| Engine | Use | Background | Verified |
|---|---|---|---|
| **E1** | Figure 5b bars, module functional labels | **20,000 fixed constant**, same for every library | this document, 688 terms |
| **E2** | size-matched specificity statistics (Section 3.4) | 605 DE candidate genes | `enrichment_resource_audit.md` §2.4 |
| **E3** | external Reactome benchmark | 10,488 Reactome-annotated genes | `enrichment_resource_audit.md` §2.5 |

Three different backgrounds spanning 605 → 20,000. E1 and E2 numbers for the same term differ by up
to ~10¹¹ and are not interchangeable — Figure 5b already keeps them apart, and the caption already
states that the bar *P* values are the E1 characterization values.

## Required Methods wording

The wording already recommended in `benchmark/revision_minor03_06/minor03_06_summary.md` is
directionally correct but insufficiently specific. Replace any "genome-scale" or
"database-specific" phrasing with:

> Functional characterization used over-representation analysis against the Enrichr gene-set
> libraries `GO_Biological_Process_2023`, `KEGG_2021_Human` and `MSigDB_Hallmark_2020`, queried
> through gseapy's Enrichr interface (Fisher exact test, Benjamini–Hochberg correction applied
> separately within each module × library; no gene-set size limits; modules with fewer than three
> genes were not tested). **These queries used Enrichr's internal background of 20,000 genes, which
> is applied uniformly to every library rather than being library-specific; a custom gene universe
> was not supplied.** Significance is reported as BH-adjusted *P*; overlaps are reported as k/K.
> The size-matched specificity analysis reported in Section 3.4 is a separate procedure using the
> 605-gene differential-expression candidate universe, and its *P* values are not comparable with
> the characterization *P* values shown in Figure 5b.

**Must not be written:** "genome-scale background", "database-specific background",
"background = all human genes", "background = the human genome", or any single background statement
that does not distinguish E1 from E2 from E3.

## Effect on the frozen Figure 5

**None.** Figure 5b plots the frozen E1 values unchanged, and the caption already attributes them to
the module-level characterization tables rather than to the size-matched analysis. This is a
**Methods-wording defect, not a figure defect** — no bar changes. The correction is required only so
that the Methods description matches what was computed.

Reproduce with: `python3 verify_e1_background.py`
