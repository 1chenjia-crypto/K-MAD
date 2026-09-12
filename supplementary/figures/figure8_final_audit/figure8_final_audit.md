# Figure 8 — final focused audit

Read-only audit of the revised TCGA-LIHC survival analysis. No frozen table was overwritten,
no figure was changed, and the manuscript was not modified. Reproduction script:
`run_final_audit.R` (R 3.6.2, survival 3.1.8, seed-free deterministic models).

---

## 1. 3-year cutoff provenance

**Classification: C — POST-HOC / DATA-INFORMED.**

### Documentary timeline

| Time (2026-09-02) | File | Content |
|---|---|---|
| 13:29:35.172 | `revision_c4/tcga_ph_diagnostics_all_modules.tsv` | Schoenfeld PH test; Cell-cycle P = 0.001136 first becomes known |
| 13:43:55.42 | `revision_c4/tcga_cellcycle_timevarying_cox.tsv` | log-time model |
| 13:43:55.48 | `revision_c4/tcga_cellcycle_piecewise_cox.tsv` | **first appearance of the 3-year split** |
| 13:43:55.53 | `revision_c4/tcga_cellcycle_nonph_audit.md` | first use of the phrase "prespecified 3-year cutoff" |

The piecewise analysis was created **14 minutes after** the PH violation was computed, in the
same batch as the audit that describes it.

### Evidence against "prespecified"

1. A project-wide search for `1095`, `3*365`, `3-year`, `three-year`, `piecewise` across all
   `.R`, `.py`, `.md`, `.json`, `.tsv` files (excluding vendored `pydeps`) returns **no file
   predating 13:43:55 on 2026-09-02** that mentions a 3-year cutoff. The four
   `tcga_cellcycle_nonph_*` files are the only sources, and all share that timestamp.
2. The frozen audit states its own trigger explicitly:
   *"Minimal sensitivity analysis for the Cell-cycle execution module **after** the main
   multivariable Cox model showed a statistically detectable Schoenfeld residual PH violation."*
   (`tcga_cellcycle_nonph_audit.md`, Purpose). The analysis — and therefore the cutoff — is
   downstream of the result it characterises.
3. No biological, clinical, literature or protocol justification for 3 years appears anywhere
   in the repository.
4. The only assertion of prespecification is self-referential: the word appears **inside** the
   post-hoc file itself, and in the manifest field `piecewise_cutoff = "predefined 3 years /
   1095 days"`.

### Mitigating facts (real, and worth stating)

- `no_cutoff_optimization = True` in the manifest, and the audit states "not an optimized
  cutoff". This audit found **no evidence of a cutpoint search**: only one cutoff exists in the
  repository, and no scan over candidate cutpoints is present in any script or output.
- So the cutoff was fixed *within* the sensitivity analysis rather than tuned for significance —
  but it was still chosen after the time-dependence signal was known.

**Consequence: the manuscript and figure must NOT say "prespecified 3-year split."**
Required wording: **"a piecewise Cox sensitivity analysis using a 3-year split"**, optionally
adding "chosen without a cutpoint search".

---

## 2. Piecewise Cox implementation

### What the model actually is

```r
sp <- survSplit(Surv(OS_time, OS_status) ~ ., data = cc, cut = 1095, episode = "period")
sp$period_label <- factor(ifelse(sp$period == 1, "0-3y", ">3y"), levels = c("0-3y", ">3y"))
coxph(Surv(tstart, OS_time, OS_status) ~ cc_z * period_label + age + sex + stage + grade, data = sp)
```

A **counting-process (start–stop) split with `survSplit()`**, then a single Cox model with a
score × period interaction. Not separate early/late models, not stratification.

### Verification

| Item | Required | Verified |
|---|---|---|
| Cohort | n = 339, 114 events | **339 patients, 114 events, 339 unique IDs** |
| Covariates | age + sex + stage + grade | identical to Figure 8a |
| Score scaling | per 1 SD | `scale()` within the same complete-case cohort |
| Event coding | death = 1, censored = 0 | values {0,1}; 114 rows with `vital_status = DECEASED` |
| Time unit | days | OS_time 1–3675 days |
| Cutoff | 1095 vs 1095.75 days | **both give bit-identical results** — no event or censoring time falls in that interval, so the ambiguity is immaterial |
| Risk-time handling | subjects crossing 3 y contribute to both intervals | 339 subjects → **424 rows**; 85 subjects contribute a late row; **114 events preserved** (93 early, 21 late) — no event duplicated or lost |
| Interaction source | single model, not a ratio of two HRs | interaction term taken from one `cc_z * period_label` model |

### Reproduction (question 9)

| Quantity | Frozen | Reproduced |
|---|---|---|
| 0–3 y HR (95% CI), P | 1.796691 (1.392025–2.318994), 6.78 × 10⁻⁶ | **identical** |
| > 3 y HR (95% CI), P | 0.796829 (0.534058–1.188891), 0.266 | **identical** |
| Late-vs-early HR (95% CI), P | 0.443498 (0.278369–0.706582), 6.23 × 10⁻⁴ | **identical** |

### One point that looks alarming but is not

The naive ratio 0.796829 / 1.796691 = **0.443498**, exactly the model's interaction HR. This is
algebraic, not a sign of an incorrect calculation: when the two period-specific slopes are
estimated as `cc_z:period_label`, the interaction coefficient in the equivalent
`cc_z * period_label` parameterisation *is* the difference of the two log-HRs, so the point
estimates must coincide. The **confidence interval and P value come from the single model's
covariance matrix**, not from dividing two independent estimates — which is what matters and
which is done correctly here.

### Robust / clustered standard errors (question 10)

Clustering is **not required**. `survSplit()` produces non-overlapping `(tstart, tstop]`
intervals for the same subject; the Cox partial likelihood treats these as one individual's
risk history, and each event is counted once. This is the standard counting-process formulation,
not repeated independent observations.

Checked anyway with `cluster = patient_id`:

| | Interaction HR | 95% CI | P |
|---|---|---|---|
| Model-based SE | 0.443498 | 0.278369–0.706582 | 6.23 × 10⁻⁴ |
| Robust (clustered) SE | 0.443498 | 0.282157–0.697097 | 4.25 × 10⁻⁴ |

The robust interval is marginally **narrower** and the P value marginally smaller. Inference is
unchanged, and the model-based result is the more conservative of the two.

**Verdict: the implementation is statistically valid as it stands.**

---

## 3. Same-339 univariate results

`figure8_samecohort_univariate.tsv` — `Surv(OS_time, OS_status) ~ z(module)`, same 339-patient
complete-case cohort, same 1-SD scaling, BH across the 12 module tests.

**Seven of 12 modules are BH-significant in the same-cohort univariate analysis:** Cell-cycle
execution (HR 1.53), Lipoprotein/cholesterol remodeling (0.72), CYP/xenobiotic detoxification
(0.78), Amino acid/one-carbon (0.75), Bile acid/sterol transport (0.77), Chemokine recruitment
(0.79), GH-IGF/JAK-STAT signaling (0.81).

Note this is **seven**, not the six that were BH-significant in the historical 365-patient
univariate analysis: **GH-IGF/JAK-STAT signaling becomes significant when the cohort is
restricted to the 339 complete cases.** The cohort restriction therefore does not simply remove
signal.

---

## 4. Same-339 univariate versus adjusted

`figure8_samecohort_univariate_vs_adjusted.tsv`.

| Module | Univariate HR (BH) | Adjusted HR (BH) | Interpretation |
|---|---|---|---|
| Cell-cycle execution | 1.531 (3.7 × 10⁻⁴) | 1.470 (6.5 × 10⁻³) | little change after adjustment |
| Lipoprotein/cholesterol remodeling | 0.719 (1.2 × 10⁻³) | 0.790 (0.124) | attenuated after adjustment |
| CYP/xenobiotic detoxification | 0.778 (7.2 × 10⁻³) | 0.847 (0.231) | attenuated after adjustment |
| Amino acid/one-carbon | 0.755 (7.2 × 10⁻³) | 0.873 (0.300) | attenuated after adjustment |
| Bile acid/sterol transport | 0.765 (6.7 × 10⁻³) | 0.840 (0.220) | attenuated after adjustment |
| Chemokine recruitment | 0.794 (0.036) | 0.863 (0.292) | attenuated after adjustment |
| GH-IGF/JAK-STAT signaling | 0.807 (0.036) | 0.854 (0.285) | attenuated after adjustment |
| Epithelial/ductular marker | 0.938 (0.584) | 0.967 (0.882) | attenuated after adjustment |
| Checkpoint regulation | 0.896 (0.358) | 0.920 (0.515) | attenuated after adjustment |
| Stress-responsive transcription | 0.909 (0.405) | 1.005 (0.982) | little change (both near null; sign flip not meaningful) |
| ECM/fibrosis/invasion | 0.951 (0.596) | 1.002 (0.982) | little change (both near null; sign flip not meaningful) |
| Glycerolipid/monoacylglycerol | 1.058 (0.596) | 1.125 (0.374) | strengthened after adjustment |

Descriptive rule, stated: |change in log HR| < 10 % of the univariate log HR = "little change";
otherwise attenuated/strengthened by |log HR|. A sign flip is called a direction change only if
at least one estimate is not near-null (|log HR| ≥ 0.1 or a CI excluding 1).

### Answers

1. **BH-significant in the same-339 univariate analysis:** 7 modules (listed above).
2. **Remaining BH-significant after adjustment:** 1 — **Cell-cycle execution only**.
3. **Attribution for the hepatic-function-associated modules: (b) covariate adjustment.**
   This is now cleanly separable. On the *identical* 339-patient cohort, Lipoprotein/cholesterol,
   CYP, Amino acid/one-carbon and Bile acid/sterol transport are all BH-significant univariately
   and all lose significance once age, sex, stage and grade enter the model. Cohort restriction
   cannot be the explanation, because these modules remain significant in the restricted cohort
   before adjustment — and GH-IGF/JAK-STAT actually *gains* significance under restriction.
4. **The weaker sentence is justified**, with one correction: it should say the univariate
   analyses were performed in the same cohort, and "several" understates it — seven modules,
   including all five hepatic-function-associated ones, are univariately significant.
5. **The stronger sentence is justified** and is now supported by direct evidence rather than a
   confounded comparison. Every one of those modules moves toward the null after adjustment
   (log-HR attenuation 29–52 %) while none changes direction.

---

## 5. PH diagnostics

Exact values, from `cox.zph()` on the adjusted models:

| Module | Module Schoenfeld P | Global model P |
|---|---|---|
| Cell-cycle execution | **0.00113572** | **0.0515307** |
| Lipoprotein/cholesterol remodeling | **0.0392208** | (see frozen table) |

Both match the values quoted in the review request.

1. **Time transform: `transform = "km"`** — the `survival` 3.1.8 default for `cox.zph()`, i.e.
   Schoenfeld residuals are correlated with the Kaplan-Meier transform of time. Confirmed by
   reading `attr(cox.zph(fit), "transform")`.
2. **These are nominal, unadjusted diagnostic P values.** The frozen
   `tcga_ph_diagnostics_all_modules.tsv` contains **no BH/FDR column**, and no correction was
   applied across the 12 diagnostic tests. Two of 12 modules fall below 0.05; at a nominal 5 %
   level roughly 0.6 would be expected by chance, so the Cell-cycle result (P = 0.0011) is the
   substantive one and the Lipoprotein result (P = 0.039) is weak and uncorrected.
3. **Wording:** use *"evidence of non-proportional hazards"*, not *"the PH assumption was
   definitively violated"*. The test is a diagnostic against a specific alternative, the P values
   are uncorrected, and the global model P for Cell-cycle (0.0515) does not itself cross 0.05.

### Why the three P values are not contradictory

| Test | P |
|---|---|
| Schoenfeld / `cox.zph`, default `transform = "km"` | 0.00114 |
| Piecewise 3-year interaction | 6.23 × 10⁻⁴ |
| log(time) interaction (`tt = x*log(t)`) | 0.129 |

These test **different alternative hypotheses about the shape of β(t)**, so they need not agree.
The decisive demonstration: re-running `cox.zph()` on the same model under different transforms
gives

| transform | module P |
|---|---|
| `km` (default) | 0.00114 |
| `rank` | 0.000693 |
| `identity` | 0.000268 |
| `log` | **0.128** |

`cox.zph(transform = "log")` gives P = 0.128, essentially identical to the log(time) interaction
test's 0.129 — because they are testing the same log-linear alternative. The disagreement is
therefore entirely explained by the choice of time scale, not by an inconsistency in the data:
the departure from proportionality is strong on the untransformed/KM time scale (an early effect
that fades) and weak when forced into a log-linear trend.

`cox.zph` tests for a **linear association between the scaled Schoenfeld residuals and the chosen
function of time**. It does not detect "any possible form" of time dependence, and this case is a
concrete illustration of that limitation.

---

## 6. Final wording recommendations

- Replace **"prespecified 3-year split"** with **"a piecewise Cox sensitivity analysis using a
  3-year split"**. May add: "the cutoff was fixed without a cutpoint search, but was selected
  after the proportional-hazards diagnostic and is therefore not prespecified."
- Replace **"the PH assumption was violated"** with **"there was evidence of non-proportional
  hazards for the Cell-cycle execution module (Schoenfeld P = 1.1 × 10⁻³, nominal, uncorrected)"**.
- Do not describe HR = 1.47 as an "average HR". Use **"standard Cox estimate"** or **"summary
  estimate over the whole follow-up"**.
- Do not describe the > 3-year HR of 0.80 as protective or reversed. Use **"not statistically
  supported in the later period"**.
- If the Lipoprotein/cholesterol PH result is mentioned, state that it is nominal and uncorrected.

## 7. Final Figure 8 recommendation

Keep panels a and b as they are. The numbers behind them are all reproduced. The only required
changes are textual: the "prespecified" claim on the time-varying figure and in any legend, and
the PH wording. The same-339 univariate analysis should be added as a supplementary table — it
is what licenses the attenuation claim.

## 8. PASS / NEEDS REVISION checklist

| Item | Status |
|---|---|
| Piecewise cohort, covariates, scaling identical to Figure 8a | PASS |
| Event coding and time units correct | PASS |
| Risk time after 3 years handled correctly | PASS |
| Interaction from a single model, not a ratio | PASS |
| Frozen piecewise values reproduce | PASS |
| Clustered SE not required; checked, inference unchanged | PASS |
| Cutoff 1095 vs 1095.75 immaterial | PASS |
| PH diagnostic values reproduce | PASS |
| PH P values uncorrected — must be stated | NEEDS REVISION (wording) |
| "prespecified 3-year split" claim | **NEEDS REVISION (must be removed)** |
| Attenuation claim now supported by same-cohort evidence | PASS |
| "Several hepatic modules ... none met BH in adjusted" | NEEDS REVISION (undercounts; 7 modules, same cohort) |
