# Functional Sublayer Quantitative Evaluation Summary

Scope: fixed K-MAD A6 full partition at Leiden resolution 1.5. No module discovery, module membership changes, or representative-module reselection were performed.

## Semantic coherence

Semantic coherence used the frozen propagated disease-context semantic matrix `${KMAD_PROJECT_ROOT}/runs/GSE63898_HCC_vs_Cirrhosis/20260413_144755/DEWR_output/S_semantic_propagated.npy` with gene index `${KMAD_PROJECT_ROOT}/runs/GSE63898_HCC_vs_Cirrhosis/20260413_144755/DEWR_output/genes_index.csv`. Size-matched null sets were sampled from the 605-gene candidate universe intersected with the semantic matrix (eligible genes=368), 10,000 permutations, seed=42.

- Cell-cycle execution: observed mean pairwise semantic similarity=0.9854, null mean=0.3619, z=13.34, fold=2.723, empirical P=9.999e-05, BH-FDR=0.0002, matrix coverage=28/28.
- Checkpoint-brake: observed mean pairwise semantic similarity=1, null mean=0.361, z=4.445, fold=2.77, empirical P=0.0004, BH-FDR=0.0005333, matrix coverage=6/6.

## Enrichment specificity

Reactome was excluded from internal functional-specificity evaluation. GO Biological Process, KEGG, and MSigDB Hallmark were used.

- Cell-cycle execution: 31 significant GO BP/KEGG/Hallmark terms; strongest=Hallmark:G2-M Checkpoint (FDR=5.3e-19); size-adjusted empirical P for strongest enrichment=0.0001, BH-FDR=0.00015.
- Checkpoint-brake: 27 significant GO BP/KEGG/Hallmark terms; strongest=KEGG:Cell cycle (FDR=3.2e-06); size-adjusted empirical P for strongest enrichment=0.0001, BH-FDR=0.00015.
- Secondary metabolic check: CYP detoxification and bile acid/sterol metabolism show size-adjusted significant enrichment; lipoprotein/cholesterol remodeling has no significant GO/KEGG/Hallmark term under this internal specificity analysis and should not be used as strong evidence for sublayer specificity.

## Enrichment-profile redundancy

For the primary cell-cycle pair, significant-term Jaccard=0.0935 with 23 shared terms across 143 execution and 126 checkpoint significant terms. Mean cross-term underlying gene-set Jaccard=0.02754. The max value is 1, reflecting redundant/duplicated ontology terms rather than broad profile identity.

Execution-specific terms include spindle, kinetochore, chromosome segregation, mitotic nuclear division, G2/M, and E2F/cell-cycle execution themes. Checkpoint-specific terms include DNA-damage checkpoint, negative regulation of cyclin-dependent kinase activity, cell-cycle arrest/restraint, and stress/checkpoint-related regulation.

## C4 preservation reuse

GSE25097 preservation statistics were reused from `benchmark/revision_c4/gse25097_module_preservation.tsv`. They provide supplementary co-expression/expression-pattern support only; they do not prove preservation of PPI boundaries or network topology.

## Interpretation

The cell-cycle execution and checkpoint-brake modules both show semantic coherence above size-matched null and strong size-adjusted GO/KEGG/Hallmark enrichment. Their enrichment profiles overlap on broad cell-cycle terms but have low overall term-set redundancy and distinct execution-versus-checkpoint/restraint annotations. This supports the limited claim that K-MAD resolved functionally distinct submodules within a broader cell-cycle axis. It does not by itself support the stronger claim that K-MAD systematically provides finer functional resolution across all modules.
