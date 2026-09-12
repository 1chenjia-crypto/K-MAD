# GSE25097 Reviewer 2 Concern 4 Audit

Generated: 2026-09-02 13:12:51 CST

## Source Audit
- Figure 9 / GSE25097 source script: `${KMAD_PROJECT_ROOT}/runs/GSE25097/code/module_score_validation.R`.
- Current Figure 9 output folder: `${KMAD_PROJECT_ROOT}/runs/GSE25097/result/module_score_validation_final`.
- Expression input: `${KMAD_PROJECT_ROOT}/runs/GSE25097/GSE25097_gene_expression_with_symbols.csv`.
- Sample metadata: `${KMAD_PROJECT_ROOT}/runs/GSE25097/GSE25097_sample_info.csv`.
- Figure 9 module text files: `${KMAD_PROJECT_ROOT}/runs/GSE25097/module`.
- Frozen full K-MAD module definitions used here: `${KMAD_PROJECT_ROOT}/runs/GSE63898/DEWR_result_main/leiden/resolution_1_5/leiden_resolution_1_5_summary.csv` (Leiden resolution 1.5; 12 modules).
- Source line evidence: `module_score_validation.R:43` sets `module_score_validation_final`; lines 185-190 load the five `.txt` module files used for the figure; lines 255-268 define gene-wise z-score and module-score averaging; lines 531-538 define PCA input and `prcomp`; lines 610-619 define tumor-vs-non-tumor ROC labels and single-module ROC; lines 775-784 and 780-781 define the five-module logistic model fitted in GSE25097.
- Note on figure numbering: the source output filenames use `Fig10A-F`, whereas the current manuscript text describes this GSE25097 panel as Figure 9. This audit treats those files as the current GSE25097/Figure 9 evidence source.

## Sample Groups
- Exact GSE25097 group counts after matching expression columns: cirrhosis=40, healthy=6, non_tumor=243, tumor=268.
- Primary replication contrast for effect sizes and direction concordance: HCC/tumor vs cirrhosis.
- ROC contrast in current Figure 9 script: tumor positive vs all non-tumor states negative (healthy + cirrhosis + adjacent non-tumor).

## Current Figure 9 Computation
- Module score: mean of detected module genes after gene-wise z-score across all samples in GSE25097.
- Z-score dimension: per gene across all GSE25097 samples; missing z-scores from zero-variance genes are set to 0 in the source script.
- Missing genes: excluded from score calculation; coverage is reported per module.
- Sign alignment: no sign alignment by discovery logFC; module genes are averaged in their observed z-score direction.
- PCA: `prcomp` on the five Figure 9 module scores, centered and scaled; exploratory only.
- Single-module ROC: predictor is one prespecified module-expression score; no fitted model is used for individual module ROC.
- Five-module combined ROC: fitted `glm(..., family=binomial)` inside GSE25097 using the five module scores, so an added stratified 5-fold out-of-fold AUC is reported in `gse25097_five_module_logistic_cv.tsv`.

## Pairing Audit
- Pairing columns in processed sample_info: none detected.
- Pairing columns in raw pdata headers: none detected.
- Available metadata uses generic titles such as healthy sample/cirrhotic sample/tumor sample and source names. I cannot reconstruct patient-level pairing from available metadata.
- The primary HCC/tumor vs cirrhosis replication contrast does not constitute a natural paired comparison from these metadata.

## Interpretation Boundary
- GSE25097 supports external expression-pattern replication of frozen K-MAD modules.
- It should not be described as preservation of module boundaries or PPI/network topology.
- Co-expression summaries in `gse25097_module_preservation.tsv` are supplementary because K-MAD modules are PPI-defined, not co-expression modules.
