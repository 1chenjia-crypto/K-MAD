# TCGA-LIHC Survival Audit for Reviewer 2 Major Concern 4

Generated: 2026-09-02 13:29:35 CST

## Source Audit
- Final-label source script: `${KMAD_PROJECT_ROOT}/runs/TCGA_LIHC_verify/code/TCGA_LIHC_OS_validation_1.R`.
- Current source output folder: `${KMAD_PROJECT_ROOT}/runs/TCGA_LIHC_verify/result_1/OS_validation_final_labels`.
- Expression RDS: `${KMAD_PROJECT_ROOT}/LIHC/data/TCGA-LIHC/TCGA_LIHC_expression_final.rds`.
- Group RDS: `${KMAD_PROJECT_ROOT}/LIHC/data/TCGA-LIHC/TCGA_LIHC_group.rds`.
- Clinical matrix: `${KMAD_PROJECT_ROOT}/LIHC/data/TCGA-LIHC/LIHC_clinicalMatrix`.
- Frozen module txt directory used by the source script: `${KMAD_PROJECT_ROOT}/runs/TCGA_LIHC_verify/module` (12 modules; no module discovery rerun).
- Source line evidence from `TCGA_LIHC_OS_validation_1.R`: line 42 sets `result_1/OS_validation_final_labels`; lines 414-417 define OS_time/OS_status; lines 450-452 define the primary tumor OS cohort; lines 512-540 define gene-wise z-scoring and module-score averaging; lines 590-621 run univariate module Cox; line 266 fixes KM cutoff as median; lines 654-673 define selected module/gene KM features.

## Cohort
- Final primary tumor OS cohort: n=365, events=130, unique patients=365.
- OS_time definition: days_to_death if available, otherwise days_to_last_followup.
- OS_status definition: DECEASED=1, otherwise 0.
- Missing-data handling: primary tumor samples require non-missing OS_time/status and OS_time > 0; multivariable Cox uses complete cases for the prespecified covariates without imputation.

## Clinical Covariates
- Main model covariates: age + sex + pathologic stage + histologic grade.
- Stage is simplified to Stage I/II/III/IV; [Discrepancy]/unknown/blank values are treated as missing.
- Grade is simplified to G1/G2/G3/G4; unknown/blank values are treated as missing.
- Tumor purity: no reliable frozen tumor-purity source was found in available files.

## Module Score Audit
- Score algorithm matches the source script: gene-wise z-score across all matched TCGA samples, followed by mean over detected module genes.
- Missing module genes are excluded; no sign alignment is applied.
- All 12 frozen modules are analyzed as one prespecified testing family.

## Interpretation Boundary
- These analyses support association with overall survival, not independent prognostic/predictive validation unless the adjusted model and PH diagnostics support that wording.
