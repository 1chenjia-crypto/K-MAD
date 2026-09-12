# Corrected Figure 5 caption and replacement Methods paragraph

Supersedes the panel b portion of `figure5_step8_caption_final.md`. Panels a, c and d are
unchanged; their caption text is reproduced here so the caption stays self-contained.

---

## Figure 5 caption

**Figure 5. Cross-method comparison and functional characterization of the cell-cycle axis.**
**(a)** Overlap of the corresponding cell-cycle modules recovered by three methods from the same
GSE63898 differential-expression input: K-MAD (frozen partition `A6_full_kmad`,
`seed42_r1_5_module_03`, n = 28), PPI-Leiden (frozen baseline partition `A0_original_ppi_leiden`,
`seed42_r1_5_module_03`, n = 39), and MCODE (`Cluster_1`, n = 20). Corresponding modules were
matched across methods by their discovery-set functional annotation (Methods); post hoc, the three
modules are each other's reciprocal maximum-Jaccard partners. CoreMitosis denotes the 19-gene
intersection of all three modules, as defined earlier in the text. Venn regions give the number of
genes recovered by exactly that combination of methods: nine genes are present in the K-MAD module
but not the MCODE module (eight of them also in the PPI-Leiden module) and one gene (TK1) is
present in the MCODE module but not the K-MAD module. All six genes that K-MAD assigns to the
separate checkpoint-regulation module lie within the single 39-gene PPI-Leiden cell-cycle module.
**(b)** Reactome-free functional profiles of the two K-MAD cell-cycle subdivisions: the complete
cell-cycle execution module (n = 28) and the checkpoint-regulation module (n = 6). Only GO
Biological Process (green), KEGG (blue) and MSigDB Hallmark (pink) were used; Reactome is excluded
from internal characterization and is reserved for the standardized external benchmark.
Over-representation was tested by one-sided hypergeometric test against **database-specific
backgrounds defined as the complete gene union of each frozen gene-set collection** (GO BP 14,697,
KEGG 8,078, Hallmark 4,383 genes), with Benjamini–Hochberg correction applied separately within
each module × database family. Bar length is −log10(BH-adjusted *P*) and the italic annotation
gives the same value. Displayed terms are a deterministic representative subset of the complete
significant-term sets, selected by a fixed rule rather than by hand (Supplementary Methods); the
checkpoint-regulation module has no significant Hallmark term, so none is shown. The redundancy
statistics annotated above the panel were calculated from the **complete corrected significant-term
sets** (113 and 95 terms), not from the displayed representative terms; the mean cross-term
underlying gene-set Jaccard averages the Jaccard index of the frozen GMT annotation gene sets,
restricted to the 605-gene candidate universe, over all cross-module term pairs. The x-axis ranges
differ between the two enrichment subpanels for readability.
**(c)** Module-expression scores in the GSE63898 discovery cohort (cirrhosis n = 168, HCC n = 228)
for the same two complete modules. The module-expression score is the mean of the per-gene z-scores
of a module's genes across samples (Methods). Boxes show the median and interquartile range with
whiskers at 1.5× IQR; every sample is overlaid as a jittered point. *P* values are two-sided
Wilcoxon rank-sum (Mann–Whitney U) tests, Benjamini–Hochberg-adjusted across the family of all 12
frozen K-MAD modules. Because both modules were derived from this same GSE63898 contrast, this
panel is discovery-set characterization and not independent validation.
**(d)** Pearson correlation between the cell-cycle execution and checkpoint-regulation
module-expression scores, shown pooled across all samples, separately within cirrhosis and within
HCC, and after adjustment for disease status. Points are the point estimates and horizontal lines
the Fisher-z 95% confidence intervals; the dashed vertical line marks r = 0. *P* values are
Benjamini–Hochberg-adjusted across the 66 pairwise module correlations of the corresponding
analysis family. Spearman estimates are retained as a sensitivity analysis
(Supplementary Table [Sx]) and are not plotted.

### Moved to Supplementary Methods / provenance notes

The following were in the previous caption and are now out of it: the exact representative-term
selection algorithm (rank by adjusted *P* then term name; skip a term whose enriched-gene set is
identical to an already displayed term or whose term-token Jaccard to one is ≥ 0.60; take the first
two), and the explanation of why two Hallmark terms shared an identical adjusted *P*. The latter is
moot — neither term is significant under the corrected background.

---

## Replacement Methods paragraph

> Functional characterization of the K-MAD modules used over-representation analysis against three
> frozen local gene-set collections: `GO_Biological_Process_2023`, `KEGG_2021_Human` and
> `MSigDB_Hallmark_2020`. For each collection the background was defined as **the complete gene
> union of that frozen collection** (14,697, 8,078 and 4,383 genes respectively), so the background
> is database-specific rather than a single fixed gene count. For each module and collection, the
> module genes present in that background were tested against every term with at least one
> overlapping gene by a one-sided hypergeometric test,
> *P* = P(X ≥ k) with X ~ Hypergeometric(N, K, n), where N is the background size, K the number of
> term genes present in the background, n the number of module genes present in the background and
> k their overlap. No gene-set size limits were applied. *P* values were corrected by the
> Benjamini–Hochberg procedure separately within each module × collection family, and terms with
> adjusted *P* < 0.05 were considered significant. All enrichment was computed offline from the
> frozen local GMT files; no remote enrichment service was queried. Reactome was excluded from this
> internal characterization and is used only for the standardized external pathway benchmark, which
> applies its own separate procedure and background. The size-matched specificity and semantic
> coherence analyses reported in Section 3.4 are a separate procedure that compares each module
> against size-matched random gene sets drawn from the 605-gene differential-expression candidate
> universe; their *P* values are not comparable with the characterization *P* values in Figure 5b.

**Do not write:** a single background statement covering all three engines; "genome-scale
background" without saying which universe; "background = all human genes"; or any wording implying
the Enrichr fixed 20,000-gene background, which the revised design replaces.

---

## Response-to-Reviewers text requiring numerical synchronization

The revised design claim itself is unchanged and is now actually implemented — the Response should
**not** be weakened back to the Enrichr implementation. What needs updating are numbers and one
disclosure:

| Item | Old | New |
|---|---|---|
| Significant-term counts for the two Figure 5 modules | 143 and 126 | **113 and 95** |
| Term-set Jaccard | 0.0935 | **0.0722** |
| Mean cross-term underlying gene-set Jaccard | 0.0275 | **0.0294** |
| Per-module significant-term counts, all 12 modules | legacy E1 counts | see `corrected_vs_legacy_ORA_comparison.tsv` |
| Module 08 label | Oncofetal/progenitor-MET/Wnt | **Epithelial/ductular marker module** |
| Module 11 label | Checkpoint-brake | **Checkpoint regulation** |

**Disclosure to add.** If any earlier Response text asserted that the internal characterization
already used database-specific gene-union backgrounds, that claim described the intended design but
not the implementation that generated the frozen tables: those were produced against Enrichr's
implicit fixed background. A short, factual statement is appropriate — for example, that the
internal characterization has been recomputed offline against the database-specific backgrounds
specified in the Methods, that this is more conservative (1,914 → 1,309 significant terms across
the 12 modules), that the corrected significant terms are a strict subset of the previous ones, and
that the strongest term per module × database is unchanged in 35 of 36 families. None of the
manuscript's conclusions depends on the difference.
