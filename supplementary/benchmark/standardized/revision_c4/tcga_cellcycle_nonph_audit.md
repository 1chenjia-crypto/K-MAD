# TCGA-LIHC Cell-cycle Non-PH Audit

Generated: 2026-09-02 13:43:55 CST

## Purpose
- Minimal sensitivity analysis for the Cell-cycle execution module after the main multivariable Cox model showed a statistically detectable Schoenfeld residual PH violation.
- No module redefinition, no covariate reselection, no cohort change, and no outcome-optimized cutoff selection were performed.

## Inputs and Cohort
- Module-score/clinical table: `${KMAD_PROJECT_ROOT}/bib-kmad/benchmark/revision_c4/tcga_module_scores_with_clinical_enhanced.tsv`.
- Source script: `${KMAD_PROJECT_ROOT}/runs/TCGA_LIHC_verify/code/TCGA_LIHC_OS_validation_1.R`.
- Clinical matrix: `${KMAD_PROJECT_ROOT}/LIHC/data/TCGA-LIHC/LIHC_clinicalMatrix`.
- Same complete-case cohort as the main model: n=339, events=114, unique patients=339.
- OS definition is inherited from the TCGA survival audit: OS_time=days_to_death if available, otherwise days_to_last_followup; OS_status=DECEASED.
- Covariates are fixed as age + sex + stage + grade.
- Cell-cycle score is standardized per 1 SD before modeling.

## Main Model Reproduction
- Adjusted HR=1.4699 (95% CI 1.1816-1.8285), raw P=0.0005437.
- Schoenfeld PH P for cell-cycle score=0.001136; global PH P=0.05153.

## Time-varying Coefficient Sensitivity
- Model formula: `Surv(OS_time, OS_status) ~ cell_cycle_score_z + age + sex + stage + grade + tt(cell_cycle_score_z)`, with `tt=function(x,t,...) x*log(t)` and time measured in days.
- The time interaction coefficient is -0.1187 with P=0.1287, indicating the estimated cell-cycle association attenuates over time.
- Time-specific HRs were evaluated only at prespecified 1-, 3-, and 5-year time points.

## Piecewise Sensitivity
- A secondary piecewise Cox model used a prespecified 3-year cutoff (1095 days), not an optimized cutoff.
- This is sensitivity only and is not used to replace the primary multivariable Cox result.
