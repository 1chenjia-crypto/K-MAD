# Old Figure 10 panels — reuse classification

Audited, not recreated. Sources are the frozen outputs under
`runs/TCGA_LIHC_verify/result_1/OS_validation_final_labels/` and the frozen tables
`revision_c4/tcga_gene_level_survival_if_used.tsv`, `revision_c4/tcga_km_audit.tsv`.
Nothing historical was modified.

| Old panel | Source | Cohort used | Adjustment | Multiplicity | Classification |
|---|---|---|---|---|---|
| Univariable module Cox forest | `TCGA_LIHC_module_score_OS_Cox_summary.csv`; frozen `tcga_univariate_cox_all_modules.tsv` | 365 / 130 (no complete-case filter) | **none** | BH over 12 modules | **Remove from the main figure.** Superseded numerically by the adjusted analysis in Figure 8a. May be kept as a supplementary sensitivity table only, explicitly labelled unadjusted. |
| GH-IGF module KM | `TCGA_LIHC_selected_module_OS_KM_summary.csv`; `tcga_km_audit.tsv` | 365 / 130 | none | none | **Retain in supplement**, with two caveats: it uses the 365-patient cohort, not the 339 complete-case cohort of Figure 8a, and it is unadjusted. Cutoff is a prespecified median split (`outcome_optimized_cutoff = FALSE`), so the cutoff rule is acceptable. |
| GHR / IGF1 / IGFALS KM | `TCGA_LIHC_selected_gene_OS_KM_summary.csv` | 365 / 130 | none | none | **Retain in supplement** under the same two caveats. Gene-level, exploratory. |
| GHR / IGF1 / IGFALS expression Normal vs Tumor | `TCGA_LIHC_selected_gene_tumor_vs_normal_summary.csv` | tumour + normal samples | n/a | not stated | **Needs reanalysis before reuse**: the multiplicity rule for the gene set is not documented in the frozen output, and the comparison is descriptive. Acceptable as an exploratory supplement only if a correction family is stated. |
| Gene-level Cox (GHR, IGF1, IGFALS, …) | `tcga_gene_level_survival_if_used.tsv` | 365 / 130 | **none** | BH over the gene family | **Needs reanalysis before reuse** if presented alongside the adjusted module analysis: it is univariable and on a different cohort. |

## Blocking issue for any reuse

The frozen gene-level table carries a `direction` column with the values
`protective` / `risk`. **That wording must not be carried into the revision.** These are
unadjusted associations with overall survival, not demonstrated causal effects. Any reused
panel must be relabelled to neutral association language.

## Recommendation

Do not place any of these panels in the main Figure 8. The GH-IGF and gene-level KM panels are
the cheapest to export as a supplementary exploratory figure because their frozen summaries
already exist, but each must state: 365-patient cohort, unadjusted, prespecified median split,
exploratory. If that labelling is not acceptable to the reviewer, drop them rather than
re-analysing, because they add no evidence that Figure 8a does not already provide in adjusted
form.
