# TCGA-LIHC Survival C4 Summary

- Reproduced cohort: n=365, events=130, unique patients=365.
- Main multivariable model: `Surv(OS_time, OS_status) ~ module_score + age + sex + stage + grade`.
- Main model complete-case n/events: 339/114.
- Secondary age+sex+stage model complete-case n/events: 341/116.
- Modules significant after main adjustment (BH-FDR < 0.05): Cell-cycle execution module (HR=1.47, FDR=6.52e-03).
- Univariate significant modules losing main adjusted FDR < 0.05: Lipoprotein/cholesterol remodeling module; Bile acid/sterol transport module; CYP/xenobiotic detoxification module; Amino acid/one-carbon/tryptophan metabolism module; Chemokine recruitment module.
- PH assumption flags in main model: Cell-cycle execution module; Lipoprotein/cholesterol remodeling module.
- KM cutoff: source script uses prespecified median split; no `surv_cutpoint`/maximally selected statistic was found in the TCGA source script.
- Tumor purity: unavailable as a reliable frozen covariate; not included.
- Survival reviewer requests covered: cohort audit, covariate audit, all-module univariate Cox with BH-FDR, all-module multivariable Cox with BH-FDR, Schoenfeld/cox.zph diagnostics, KM median-cutoff audit, and separate gene-level exploratory family.
- Recommended wording: use `associated with overall survival` rather than `prognostic validation` or `predicting survival`.
