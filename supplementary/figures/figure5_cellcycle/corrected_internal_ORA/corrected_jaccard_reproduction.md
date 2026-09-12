# Corrected redundancy statistics — recomputation record

Both statistics were correctly computed in the earlier pass, but from the **legacy E1
significant-term sets**, which were produced under the wrong background. The definitions are
unchanged; only the input term sets change.

## Definitions (unchanged)

**Statistic 1 — Term-set Jaccard.**
`|T_execution ∩ T_checkpoint| / |T_execution ∪ T_checkpoint|`, where each T is the complete
significant-term set (adjusted *P* < 0.05) pooled over GO BP + KEGG + Hallmark. Term identity is
the (database, term) pair. Reactome excluded.

**Statistic 2 — Mean cross-term underlying gene-set Jaccard.**
For every cross-module term pair (i, j),
`J(i,j) = |(G_i ∩ U₆₀₅) ∩ (G_j ∩ U₆₀₅)| / |(G_i ∩ U₆₀₅) ∪ (G_j ∩ U₆₀₅)|`,
where G is the term's frozen GMT annotation gene set and U₆₀₅ is the frozen 605-gene DE candidate
universe. The statistic is the arithmetic mean over all cross-module pairs.

The 605-gene universe restriction in Statistic 2 is **deliberate and unchanged**: it is the
candidate space from which modules were drawn, and it is what makes the pairwise overlaps
comparable. It is *not* the ORA background, and the two must not be confused.

## Inputs

| | Legacy | Corrected |
|---|---|---|
| ORA background | Enrichr fixed 20,000, all libraries | GO BP 14,697 / KEGG 8,078 / Hallmark 4,383 |
| Significant terms, cell-cycle execution | 143 | **113** |
| Significant terms, checkpoint regulation | 126 | **95** |
| Shared terms | 23 | **14** |
| Union of terms | 246 | **194** |
| Cross-module term pairs | 18,018 | **10,735** |

## Results

| Statistic | Legacy | Corrected | Absolute difference | Relative difference |
|---|---|---|---|---|
| Term-set Jaccard | 0.0934959349593 | **0.0721649484536** | −0.0213309865057 | **−22.8%** |
| Mean cross-term underlying gene-set Jaccard | 0.0275401792126 | **0.0294278601894** | +0.0018876809768 | **+6.9%** |

Both values changed, so **neither legacy value may be retained**. In particular the historical
0.0275 must not appear in any manuscript-facing output; the corrected value is **0.0294**.

The two statistics move in opposite directions, which is coherent rather than contradictory. The
corrected background removes the weakest terms from both modules. Those weak terms were
disproportionately *shared* broad annotations, so the term-set overlap falls (0.0935 → 0.0722).
What survives are each module's stronger, more specific terms, which are larger and slightly more
gene-overlapping within the 605-gene universe, so the mean pairwise gene-set Jaccard rises
marginally (0.0275 → 0.0294). Both remain far below any threshold that would suggest the two
modules share a functional profile.

## Manuscript label

**"Mean cross-term underlying gene-set Jaccard"**, with the 605-gene universe defined in the
caption or Supplementary Methods.

The historical label **"mean cross-module enriched-gene Jaccard" must not be used** — that names a
different frozen column (`mean_cross_enriched_overlap_gene_jaccard`), whose value for this
comparison is 0.

## Not recomputed

`benchmark/revision_c5/functional_sublayer_term_redundancy.tsv` also contains three secondary
metabolic comparisons (CYP vs bile acid, CYP vs lipoprotein, bile acid vs lipoprotein). Those were
computed on legacy term sets and are **equally stale**, but they lie outside this pass's scope.
They are flagged in `corrected_ORA_manuscript_impact_audit.tsv`: recompute them with the same
script if they are cited, or drop them from the text.

Output: `corrected_functional_sublayer_term_redundancy.tsv`.
Reproduce: `python3 build_panel_b_and_redundancy.py`.
