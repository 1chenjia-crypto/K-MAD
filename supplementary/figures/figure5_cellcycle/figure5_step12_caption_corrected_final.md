# Figure 5 caption — corrected final composite

For `Figure5_corrected_final_composite.{png,pdf,svg}`. Panels a, c and d are scientifically
unchanged; only panel b is rewritten, plus the module 11 terminology already carried through the
whole figure.

---

**Figure 5. Cross-method comparison and functional characterization of the cell-cycle axis.**
**(a)** Overlap of the corresponding cell-cycle modules recovered by three methods from the same
GSE63898 differential-expression input: K-MAD (frozen partition `A7_full_kmad`,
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
Over-representation was tested by one-sided hypergeometric test against a database-specific
background defined as the complete gene union of each frozen gene-set collection (GO Biological
Process 14,697, KEGG 8,078 and MSigDB Hallmark 4,383 genes), with Benjamini–Hochberg correction
applied separately within each module × database family. Bar length is −log10(BH-adjusted *P*),
bar colour identifies the database, and the italic annotation gives the same adjusted *P*.
Displayed terms are a deterministic representative subset of the complete significant-term sets,
selected by a fixed rule rather than by hand (Supplementary Methods); the checkpoint-regulation
module has no significant MSigDB Hallmark term, so none is shown. The redundancy statistics
annotated above the panel were calculated from the complete corrected significant-term sets
(113 terms for cell-cycle execution and 95 for checkpoint regulation), not from the representative
terms displayed; the mean cross-term underlying gene-set Jaccard averages the Jaccard index of the
frozen GMT annotation gene sets, restricted to the 605-gene candidate universe, over all
cross-module term pairs. **x-axis ranges differ between enrichment subpanels for readability.**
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

---

## Changes from the previous caption

| Item | Previous | Now |
|---|---|---|
| Panel b background | not stated | database-specific gene union, sizes given |
| Panel b term counts | 143 and 126 | **113 and 95** |
| Panel b redundancy values | (annotated in figure) | corrected values annotated in figure |
| Checkpoint Hallmark | two bars shown | **stated that no significant Hallmark term exists** |
| Tied adjusted *P* explanation | present | **removed** — no longer applicable, and an implementation detail |
| Representative-term algorithm | spelled out in caption | pointer to Supplementary Methods |
| Panels a, c, d | — | scientifically unchanged |

Redundancy values are rendered in the figure to four decimals (term-set Jaccard 0.0722; mean
cross-term underlying gene-set Jaccard 0.0294) from the exact stored values
0.0721649484536 and 0.0294278601894.
