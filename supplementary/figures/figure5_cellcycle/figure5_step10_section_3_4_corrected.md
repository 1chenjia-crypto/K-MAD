# Final Results Section 3.4 — synchronized with the corrected internal ORA

Supersedes `figure5_step7_section_3_4_final.md`. Deliberately more concise: the detailed
observed / null-mean / SD / *z* statistics are moved to a Supplementary Table.

---

## 3.4 Selected biological axes show functionally distinct K-MAD subdivisions

We used the cell-cycle axis as the primary quantitative example because it combined a clearly
matched cross-method consensus core with an adjacent K-MAD subdivision that could be evaluated
directly. Using the previously defined 19-gene CoreMitosis consensus core as a cross-method
reference, the complete K-MAD cell-cycle execution module contained 28 genes, the corresponding
PPI-Leiden module 39 genes, and the corresponding MCODE module 20 genes (Figure 5a). Nine genes
were present in the K-MAD module but not in the MCODE module (ATAD2, CDC6, DTL, GMNN, NME1,
PHLDA1, PPP2R2A, UBE2S, UBE2T), and eight of these nine were also present in the corresponding
PPI-Leiden module; one gene (TK1) was present in the MCODE module but not the K-MAD module.
Notably, all six genes assigned by K-MAD to the separate checkpoint-regulation module (CDKN1A,
CDKN1C, CDKN2C, CSRNP1, GADD45B, GADD45G) were contained within the single 39-gene PPI-Leiden
cell-cycle module. This provides a direct example of a different module boundary within the same
broad cell-cycle axis, and we do not extend it to a claim of universally finer or superior
resolution.

Reactome-free over-representation analysis against GO Biological Process, KEGG and MSigDB Hallmark,
each tested against its own database-specific background, showed partially shared broad cell-cycle
annotations but largely distinct complete enrichment profiles for the two modules (Figure 5b). The
cell-cycle execution module returned 113 significant terms and the checkpoint-regulation module 95,
of which only 14 were shared: the term-set Jaccard index was 0.0722, and the mean cross-term
underlying gene-set Jaccard, computed over all 10,735 cross-module term pairs with annotation gene
sets restricted to the 605-gene candidate universe, was 0.0294. Separately, and using a different
procedure, both modules exceeded their size-matched null expectations for enrichment specificity
and for disease-context semantic coherence (all BH-adjusted *P* < 0.001; Supplementary Table [Sx]).
These are two distinct evidence streams: the profiles in Figure 5b are ordinary
over-representation results, whereas the size-matched statistics compare each module against random
gene sets of the same size drawn from the 605-gene candidate background, and their *P* values are
not comparable.

The two modules also showed opposing expression patterns in GSE63898 (168 cirrhosis, 228 HCC): the
cell-cycle execution module was higher in HCC and the checkpoint-regulation module higher in
cirrhosis (Wilcoxon rank-sum, BH-adjusted across all 12 frozen K-MAD modules; execution
BH-adjusted *P* = 7.65 × 10⁻⁵⁴, checkpoint regulation BH-adjusted *P* = 9.19 × 10⁻⁴⁵; Figure 5c).
Because these modules were derived from the same GSE63898 contrast, these expression differences
are treated as discovery-set characterization rather than independent replication. The
module-score correlation behaved consistently with that reading (Figure 5d): the pooled inverse
association was strong (Pearson r = −0.583, 95% CI [−0.644, −0.514],
BH-adjusted *P* = 3.75 × 10⁻³⁷), but it was essentially absent within cirrhosis (r = −0.026,
95% CI [−0.177, +0.126], BH-adjusted *P* = 0.773) and only modest within HCC (r = −0.242,
95% CI [−0.361, −0.116], BH-adjusted *P* = 3.22 × 10⁻⁴). After adjustment for disease status a
modest inverse association remained (r = −0.210, 95% CI [−0.302, −0.114],
BH-adjusted *P* = 4.07 × 10⁻⁵). We therefore interpret the strong pooled correlation primarily as
reflecting opposing disease-associated expression shifts rather than a uniformly strong
within-state relationship.

The remaining metabolic, stromal and immune modules are reported as supplementary characterization
(Supplementary Figure [Sx], Supplementary Table [Sx]), and that evidence is heterogeneous. Not
every module behaved like the cell-cycle axis: the lipoprotein/cholesterol remodeling module did
not exceed its size-matched null for enrichment specificity (empirical *P* = 0.184, BH-adjusted
*P* = 0.201), and the epithelial/ductular marker module likewise did not (empirical *P* = 0.290),
returning no significant KEGG or Hallmark terms at all. We therefore
present the cell-cycle axis as an illustrative quantitative example of a resolvable functional
boundary, not as evidence that K-MAD resolves every module more finely than existing methods.

---

## Changes from the previous version

| Item | Previous | Now |
|---|---|---|
| Significant-term counts | 143 and 126 | **113 and 95** |
| Shared terms | 23 | **14** |
| Term-set Jaccard | 0.0935 | **0.0722** |
| Mean cross-term underlying gene-set Jaccard | 0.0275 | **0.0294** |
| Cross-term pairs | 18,018 | **10,735** |
| Size-matched statistics | every observed/null/SD/*z* listed in main text | one summary clause; detail moved to Supplementary Table |
| ORA background | not stated | database-specific, stated |
| "MCODE's denser-core criterion excluded…" | present | **removed** — mechanistic claim not directly demonstrated |
| Module 08 | "oncofetal/progenitor" implied | **epithelial/ductular marker module** |
| Lipoprotein caveat | "rests on co-expression evidence" | **removed** — no formal co-expression analysis supports it |

Paragraph 4 now also states that the epithelial/ductular marker module fails the size-matched null,
which the previous version omitted.
