# Final Results Section 3.4 (synchronized with the frozen Figure 5)

Every quantitative value below is traceable to a frozen output; the mapping is given in
`figure5_final_consistency_audit.tsv` and `figure5_number_traceability_final.tsv`.

---

## 3.4 Selected biological axes show functionally distinct K-MAD subdivisions

We used the cell-cycle axis as the primary quantitative example because it combined a clearly
matched cross-method consensus core with an adjacent K-MAD subdivision that could be evaluated
directly. Using the previously defined 19-gene CoreMitosis consensus core as a cross-method
reference, the complete K-MAD cell-cycle execution module contained 28 genes, the corresponding
PPI-Leiden module 39 genes, and the corresponding MCODE module 20 genes (Figure 5a). Relative to
MCODE, nine genes were specific to the K-MAD module (ATAD2, CDC6, DTL, GMNN, NME1, PHLDA1,
PPP2R2A, UBE2S, UBE2T) and eight of these nine were also recovered by the corresponding
PPI-Leiden module, so the difference reflects a shared network signal that MCODE's denser-core
criterion excluded rather than an idiosyncratic K-MAD artefact; conversely, one gene (TK1) was
retained by MCODE outside the K-MAD module. The clearest boundary difference concerned
checkpoint genes: the corresponding 39-gene PPI-Leiden module contained all six genes that K-MAD
assigned to a separate checkpoint-regulation module (CDKN1A, CDKN1C, CDKN2C, CSRNP1, GADD45B,
GADD45G), whereas K-MAD resolved cell-cycle execution and checkpoint regulation as two adjacent
modules. This is a direct example of how one biological axis was partitioned differently by the
two approaches, and we do not extend it to a claim of systematically finer resolution.

Three distinct evidence streams support the functional separation of the two K-MAD subdivisions,
and they should not be conflated. First, ordinary Reactome-free characterization: GO Biological
Process, KEGG, and MSigDB Hallmark enrichment showed partially shared broad cell-cycle
annotations but largely distinct complete enrichment profiles for the two modules (Figure 5b).
Second, size-matched specificity: against 10,000 size-matched random gene sets drawn from the
605-gene candidate background (seed 42), the cell-cycle execution module reached
-log10(minimum adjusted P) = 18.28 versus a null mean of 0.24 (SD 0.38; empirical P = 9.9990e-05,
BH-adjusted P = 1.4999e-04) and 31 significant terms versus a null mean of 0.04 (SD 0.38;
empirical P = 9.9990e-05, BH-adjusted P = 2.9997e-04), and the checkpoint-regulation module
reached -log10(minimum adjusted P) = 5.50 versus a null mean of 0.20 (SD 0.37;
empirical P = 9.9990e-05, BH-adjusted P = 1.4999e-04) and 27 significant terms versus a null mean
of 0.06 (SD 0.86; empirical P = 4.9995e-04, BH-adjusted P = 8.5706e-04). Disease-context semantic
coherence was likewise above size-matched random expectation for both modules
(execution: observed mean pairwise similarity 0.985 versus null mean 0.362, SD 0.045, 2.72-fold,
empirical P = 9.9990e-05, BH-adjusted P = 1.9998e-04; checkpoint regulation: observed 1.000 versus
null mean 0.361, SD 0.144, 2.77-fold, empirical P = 3.9996e-04, BH-adjusted P = 5.3328e-04).
Third, redundancy of the complete significant term sets: across all 143 and 126 significant terms
respectively, the term-set Jaccard index was 0.0935 and the mean cross-term underlying gene-set
Jaccard, computed over all 18,018 cross-module term pairs restricted to the 605-gene candidate
universe, was 0.0275. The bars in Figure 5b are a deterministic representative subset shown for
readability and were not themselves the input to the size-matched or redundancy statistics.

The two modules also showed opposing expression patterns in GSE63898 (168 cirrhosis, 228 HCC):
the cell-cycle execution module was higher in HCC and the checkpoint-regulation module higher in
cirrhosis (Wilcoxon rank-sum, BH-adjusted across all 12 frozen K-MAD modules;
execution BH-adjusted P = 7.65e-54, checkpoint regulation BH-adjusted P = 9.19e-45; Figure 5c).
Because these modules were derived from the same GSE63898 contrast, these expression differences
are treated as discovery-set characterization rather than independent replication. The
corresponding module-score correlation behaved consistently with that reading (Figure 5d). The
pooled inverse association was strong (Pearson r = -0.583, 95% CI [-0.644, -0.514],
BH-adjusted P = 3.75e-37), but it was essentially absent within cirrhosis (r = -0.026,
95% CI [-0.177, +0.126], BH-adjusted P = 0.773) and only modest within HCC (r = -0.242,
95% CI [-0.361, -0.116], BH-adjusted P = 3.22e-04). After adjustment for disease status, a modest
inverse association remained (r = -0.210, 95% CI [-0.302, -0.114], BH-adjusted P = 4.07e-05). We
therefore interpret the strong pooled correlation primarily as reflecting opposing
disease-associated expression shifts rather than a uniformly strong within-state relationship.

Additional metabolic, stromal, and immune modules are reported as supplementary characterization
(Supplementary Figure [Sx], Supplementary Table [Sx]), and that evidence is heterogeneous rather
than uniform. Not every module behaved like the cell-cycle axis: the lipoprotein/cholesterol
remodeling module, for instance, yielded no significant Reactome-free enrichment terms and did
not exceed its size-matched null (empirical P = 0.184, BH-adjusted P = 0.201), so its
interpretation rests on co-expression evidence rather than enrichment specificity. We therefore
present the cell-cycle axis as an illustrative quantitative example of a resolvable functional
boundary, not as evidence that K-MAD resolves every module more finely than existing methods.

---

## Terminology and framing checks applied

- "Checkpoint regulation" throughout; no "checkpoint-brake".
- "Module-expression score"; no "module activity" or bare "module score".
- CoreMitosis is referenced as the previously defined cross-method reference and is never
  substituted for the complete 28-gene K-MAD module in panels b-d.
- Non-independence caveat appears in the same sentence group as the Panel c result, not at the
  end of the section.
- No claim of universal or superior finer resolution.
- "Selected" is used only in the section title and once to mark the cell-cycle axis as an
  illustrative example.

## Supplementary identifiers to assign

Numbering is not yet frozen in this workspace, so explicit placeholders are used:

| Placeholder | Intended content | Backing file |
|---|---|---|
| Supplementary Table [Sx] | Cross-method corresponding-module reconciliation and full Venn decomposition | `figure5_step1_definitive_reconciliation.tsv`, `figure5_step1_final_venn_decomposition.tsv`, `panel_a_final_overlap_regions.tsv` |
| Supplementary Table [Sx] | Complete Reactome-free significant enrichment terms for modules 03 and 11 | `panel_b_final_complete_source_inventory.tsv` + frozen E1 tables |
| Supplementary Table [Sx] | Size-matched semantic-coherence and enrichment-specificity statistics, all 12 modules | `figure5_step5_size_matched_statistics.tsv`, `benchmark/revision_c5/*_size_matched.tsv` |
| Supplementary Table [Sx] | Cirrhosis vs HCC module-expression comparison, all 12 frozen modules | `figure5_step4_all12_module_expression_wilcoxon.tsv` |
| Supplementary Figure [Sx] | Metabolic/stromal/immune module characterization | existing supplementary characterization outputs |
