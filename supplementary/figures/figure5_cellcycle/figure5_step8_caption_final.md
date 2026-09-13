# Final Figure 5 caption and alt text

## Figure 5 caption

**Figure 5. Cross-method comparison and functional characterization of the cell-cycle axis.**
**(a)** Overlap of the corresponding cell-cycle modules recovered by three methods from the same
GSE63898 differential-expression input: K-MAD (frozen partition `A7_full_kmad`,
`seed42_r1_5_module_03`, n = 28), PPI-Leiden (frozen baseline partition
`A0_original_ppi_leiden`, `seed42_r1_5_module_03`, n = 39), and MCODE (`Cluster_1`, n = 20).
Corresponding modules were matched across methods by their discovery-set functional annotation:
for each method, the module whose automatic functional label and top GO Biological Process term
identified the mitotic cell-cycle program was taken as the corresponding module (Methods; post
hoc, the three modules are each other's reciprocal maximum-Jaccard partners, K-MAD/PPI-Leiden
J = 0.675, K-MAD/MCODE J = 0.655, PPI-Leiden/MCODE J = 0.513, with the next-best partner in every
direction sharing no genes). CoreMitosis denotes the 19-gene intersection of all three modules,
as defined earlier in the text. Venn regions give the number of genes recovered by exactly that
combination of methods: nine genes are K-MAD-specific relative to MCODE (eight of them also in
the PPI-Leiden module) and one gene (TK1) is MCODE-specific relative to K-MAD. All six genes that
K-MAD assigns to the separate checkpoint-regulation module lie inside the single 39-gene
PPI-Leiden cell-cycle module.
**(b)** Reactome-free functional profiles of the two K-MAD cell-cycle subdivisions: the complete
cell-cycle execution module (n = 28) and the checkpoint-regulation module (n = 6). Only GO
Biological Process (green), KEGG (blue), and MSigDB Hallmark (pink) were used; Reactome is
excluded from internal characterization and is reserved for the standardized pathway benchmark.
Bar length is -log10(Benjamini-Hochberg-adjusted P) from the frozen module-level enrichment
tables, and the italic annotation gives the same adjusted P. Displayed terms are a deterministic
representative subset: within each module and database, significant terms (adjusted P < 0.05) are
ordered by adjusted P and then term name, a term is skipped if its enriched-gene set is identical
to an already displayed term or its term-token Jaccard to one is >= 0.60, and the first two
surviving terms are shown. Apoptosis and E2F Targets share an adjusted P of 4.12e-03 in the
checkpoint-regulation module because Benjamini-Hochberg step-up assigns a common adjusted value
to the leading tied block, although their raw P values differ (9.46e-04 and 1.45e-03). The
redundancy statistics annotated above the panel were calculated from the complete significant
term sets (143 and 126 terms), not from the displayed representative terms; the mean cross-term
underlying gene-set Jaccard averages the Jaccard index of the annotation gene sets, restricted to
the 605-gene candidate universe, over all 18,018 cross-module term pairs. **The x-axis ranges
differ between the two enrichment subpanels for readability.**
**(c)** Module-expression scores in the GSE63898 discovery cohort (cirrhosis n = 168, HCC n = 228)
for the same two complete modules. The module-expression score is the mean of the per-gene
z-scores of a module's genes across samples (Methods). Boxes show the median and interquartile
range with whiskers at 1.5x IQR; every sample is overlaid as a jittered point. P values are
two-sided Wilcoxon rank-sum (Mann-Whitney U) tests, Benjamini-Hochberg-adjusted across the family
of all 12 frozen K-MAD modules. Because both modules were derived from this same GSE63898
contrast, this panel is discovery-set characterization and not independent validation.
**(d)** Pearson correlation between the cell-cycle execution and checkpoint-regulation
module-expression scores, shown pooled across all samples, separately within cirrhosis and within
HCC, and after adjustment for disease status. Points are the point estimates and horizontal lines
the Fisher-z 95% confidence intervals; the dashed vertical line marks r = 0. P values are
Benjamini-Hochberg-adjusted across the 66 pairwise module correlations of the corresponding
analysis family. Spearman estimates are retained as a sensitivity analysis
(Supplementary Table [Sx]) and are not plotted.

## Alt text

Four-panel figure. Panel a: a three-circle Venn diagram of the corresponding cell-cycle modules
from K-MAD (28 genes), PPI-Leiden (39 genes), and MCODE (20 genes), with 19 genes shared by all
three, 8 shared by K-MAD and PPI-Leiden only, 11 unique to PPI-Leiden, 1 unique to K-MAD, 1
shared by PPI-Leiden and MCODE only, and none unique to MCODE. Panel b: two side-by-side
horizontal bar charts of enrichment significance for the 28-gene cell-cycle execution module and
the 6-gene checkpoint-regulation module, coloured by database (Hallmark pink, GO Biological
Process green, KEGG blue); the execution module is dominated by mitotic and G2-M terms reaching
adjusted P near 1e-24, the checkpoint module by negative-regulation and cell-cycle-arrest terms
reaching adjusted P near 1e-9. Panel c: grouped box plots with jittered points showing that the
cell-cycle execution score is higher in HCC while the checkpoint-regulation score is higher in
cirrhosis, both differences highly significant. Panel d: a forest plot of four Pearson
correlations between the two module scores; the pooled estimate is about -0.58, the
cirrhosis-only estimate is near zero, the HCC-only estimate is about -0.24, and the
disease-status-adjusted estimate is about -0.21.
