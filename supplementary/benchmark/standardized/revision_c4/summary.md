# GSE25097 C4 Summary

- Figure 9 source script: `${KMAD_PROJECT_ROOT}/runs/GSE25097/code/module_score_validation.R`.
- Figure 9 source output: `${KMAD_PROJECT_ROOT}/runs/GSE25097/result/module_score_validation_final`.
- GSE25097 sample n: cirrhosis=40, healthy=6, non_tumor=243, tumor=268.
- Primary replication contrast: HCC/tumor vs cirrhosis.
- Module scores: mean gene-wise z-scored expression of detected frozen module genes; no sign alignment.
- ROC: positive=tumor; negative=healthy+cirrhosis+adjacent non-tumor. Single-module ROC uses prespecified module score and no fitted model.
- Five-module combined ROC: fitted logistic model in GSE25097; apparent AUC=0.994, stratified 5-fold out-of-fold AUC=0.991.
- PCA: exploratory five-module score PCA only; PC variance is reported in `gse25097_pca_summary.tsv`.
- Pairing: unable to reconstruct patient-level pairing from available metadata; HCC/tumor vs cirrhosis is treated as unpaired.
- Reviewer requirements now covered by output tables: direction concordance, effect sizes with bootstrap 95% CI, gene coverage, Wilcoxon/BH-FDR, ROC AUC bootstrap CI, fitted-model CV, PCA variance, and supplementary co-expression preservation summaries.
- Remaining limitation: no claim of network-topology or module-boundary preservation can be made from GSE25097 alone.

## Source Line Evidence
- `module_score_validation.R:43`: final output directory.
- `module_score_validation.R:255-268`: gene-wise z-score and module-score averaging.
- `module_score_validation.R:531-538`: five-module PCA input and `prcomp`.
- `module_score_validation.R:610-619`: tumor vs all non-tumor ROC labels and single-module ROC.
- `module_score_validation.R:775-784`: five-module logistic regression fitted in GSE25097.
