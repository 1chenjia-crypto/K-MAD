# BIB-26-1116 — Reviewer 2, Minor Comment 9
## Correlation audit: cell-cycle execution vs checkpoint-brake module-expression scores

**Status: fixed analysis. The manuscript was not modified. Modules were not redefined, module
membership was not changed, and no module pair was selected or re-selected after seeing results.**

Output directory: `agent_protein/bib-kmad/benchmark/revision_minor09/`

---

## A. Fixed analysis objects

### Primary cohort

| Item | Value |
|---|---|
| Dataset | GSE63898 |
| Cirrhosis | n = 168 |
| HCC | n = 228 |
| Total | n = 396 |
| Expression matrix | `LIHC/data/geo/process/GSE63898_processed/GSE63898_gene_expression_with_symbols.csv` |
| Sample annotation | `LIHC/data/geo/process/GSE63898_processed/GSE63898_sample_info.csv` |

Sample counts were verified programmatically (assertion in the script), not assumed.

### Frozen primary K-MAD partition

- File: `bib-kmad/revision_frozen_benchmark_r1_5_20260901/03_ablation_A0_A6/source_partitions/A6_full_kmad/all_modules.csv`
- Method `A6_full_kmad`, Leiden resolution **1.5**, seed 42, **12 frozen modules**.
- Focus pair, taken from the frozen mapping in `benchmark/revision_c5/representative_module_selection_audit.md`
  and `benchmark/revision_c5/cellcycle_sublayer_annotation.md`:
  - **Cell-cycle execution** = `seed42_r1_5_module_03` (28 genes)
  - **Checkpoint-brake** = `seed42_r1_5_module_11` (6 genes)
- Independent confirmation: the manuscript figure gene lists in `runs/GSE25097/module/*.txt`
  match the frozen modules **exactly** (`Cell-cycle execution.txt` 28/28 = module_03;
  `checkpoint-brake.txt` 6/6 = module_11; the other three representative modules also match 100%).

### Module-expression score definition (reproduced, not redefined)

Recovered from the two frozen manuscript-side scripts
(`runs/GSE63898_verify/cell_cycle/enrich_express/enrich_express.py` and
`runs/GSE25097/code/module_score_validation.R`), which implement the identical definition:

| Aspect | Frozen definition (reproduced here verbatim) |
|---|---|
| Gene symbol handling | upper-cased and stripped; duplicate symbols collapsed by **mean** |
| Gene-level normalization | **gene-wise (row) z-score across all samples of the dataset**; zero-variance genes assigned sd = 1 |
| Module score formula | **unweighted mean of gene-wise z-scores over the detected module genes** |
| Missing genes | dropped by intersection with the expression matrix; **no imputation** |
| Sign alignment | **none** — no module is sign-flipped, neither in the manuscript definition nor here |

One inconsequential implementation detail is recorded for completeness: the frozen Python uses
`np.nanstd` (ddof = 0) while the frozen R uses `scale()` (ddof = 1). Because every gene is scored
over the same 396 samples, this is a single global constant factor `sqrt(n/(n-1))` applied
identically to every gene, so **all correlations reported here are exactly unchanged** by it.

**Reproduction check (`module_score_reproduction_check.tsv`):** the checkpoint-brake score computed
here reproduces the frozen manuscript-side score (`KG_Module11` column of
`runs/GSE63898_verify/cell_cycle/enrich_express/module_scores_GSE63898.csv`) with
**Pearson r = 1.000000000000 and max absolute difference 9.99e-16** (floating point noise).
The score pipeline is therefore an exact reproduction, not a re-implementation.

**Gene coverage in GSE63898 is 100% for all 12 frozen modules** (`module_score_gene_coverage.tsv`),
so no missing-gene handling was actually triggered in the primary cohort.

---

## B. Correlation method

- **Primary method: Pearson product-moment correlation.** This was fixed in advance and was
  **not** changed after seeing the results.
- **Spearman rank correlation is reported as a sensitivity analysis only**
  (`correlation_spearman_sensitivity.tsv`), for all four families. It does not replace Pearson
  anywhere in this audit.

---

## C. Multiple-testing family

Because the reviewer asks for correction over the number of module pairs tested, **all pairwise
combinations of the 12 frozen modules were computed**, not only the focus pair:

**C(12, 2) = 66 module pairs**, computed identically in each of the four analysis families.
BH-FDR was applied **independently within each family of 66**:

| Family | Pairs | n |
|---|---:|---:|
| Overall | 66 | 396 |
| Cirrhosis only | 66 | 168 |
| HCC only | 66 | 228 |
| Disease-status adjusted | 66 | 396 |

## D. Statistical definitions

- **95% CI:** Fisher *z* transformation (`r → atanh(r)`, SE = `1/sqrt(n_eff − 3)`, back-transformed
  by `tanh`). No boundary problem was encountered, so **no bootstrap CI was needed**.
- **Disease-status-adjusted analysis:** `module_A ~ disease_status` and `module_B ~ disease_status`
  were fitted separately by OLS, and the Pearson correlation of the two residual vectors was taken.
  This is algebraically the partial correlation of the two module scores given disease status.
  Inference uses the correct reduced degrees of freedom: `df = n − 2 − 1 = 393`, and the Fisher SE
  uses `n_eff = n − 1 = 395`.
  **This is an association after adjustment for disease status; it is not a causal effect and must
  not be worded as one.**
- **Group difference (supplementary):** Fisher *r*-to-*z* two-sample test of r_HCC vs r_cirrhosis,
  `z = (z1 − z2)/sqrt(1/(n1−3) + 1/(n2−3))`. Supplied as sensitivity only; it does **not** replace
  the within-group correlations.

---

## E. Focus pair result — Cell-cycle execution vs Checkpoint-brake

Primary method Pearson; family size 66 for every FDR column.
(`cellcycle_checkpoint_correlation_summary.tsv`)

| Analysis | n | Pearson r | 95% CI (Fisher z) | df | raw P | BH-FDR (66) | Spearman ρ (sens.) |
|---|---:|---:|---|---:|---:|---:|---:|
| **Overall** | 396 | **−0.5829** | [−0.6444, −0.5138] | 394 | 2.10e−37 | **3.75e−37** | −0.6387 |
| **Cirrhosis only** | 168 | **−0.0261** | [−0.1768, +0.1259] | 166 | 0.7375 | **0.7726** | −0.0208 |
| **HCC only** | 228 | **−0.2424** | [−0.3610, −0.1161] | 226 | 2.20e−04 | **3.22e−04** | −0.2752 |
| **Disease-status adjusted** | 396 | **−0.2100** | [−0.3024, −0.1137] | 393 | 2.59e−05 | **4.07e−05** | −0.2161 |

Spearman agrees with Pearson in sign, significance and ordering in all four families, so the
conclusion is not method-dependent.

### Supplementary group-difference test (`correlation_group_difference.tsv`)

| r_HCC | r_cirrhosis | Δr | z | raw P | BH-FDR (66) |
|---:|---:|---:|---:|---:|---:|
| −0.2424 | −0.0261 | −0.2163 | −2.159 | 0.0309 | 0.0509 |

Nominally significant, **not significant after BH correction across the 66 pairs**.

### Family-level context

| Family | Pairs with BH-FDR < 0.05 | Median \|r\| |
|---|---:|---:|
| Overall | 66 / 66 | 0.605 |
| Cirrhosis only | 44 / 66 | 0.243 |
| HCC only | 54 / 66 | 0.334 |
| Disease-status adjusted | 56 / 66 | 0.283 |

The pattern is systemic, not specific to the focus pair: in the pooled cohort every one of the 66
pairs is "significant", and the median |r| collapses from 0.605 to 0.283 once disease status is
removed.

---

## F. External sensitivity — GSE25097 (exploratory only)

Frozen GSE25097 module scores were reused **as they already exist**
(`runs/GSE25097/result/module_score_validation_final/GSE25097_module_scores.csv`); no data were
reprocessed and no module score was redefined. Results in
`external_sensitivity_gse25097_exploratory.tsv`.

| Analysis (GSE25097) | n | Pearson r | 95% CI | raw P |
|---|---:|---:|---|---:|
| tumor + cirrhosis pooled | 308 | +0.0448 | [−0.0673, +0.1558] | 0.433 |
| cirrhosis only | 40 | −0.2554 | [−0.5251, +0.0610] | 0.112 |
| tumor only | 268 | +0.1715 | [+0.0528, +0.2855] | 0.0049 |
| disease-status adjusted | 308 | +0.1541 | [+0.0429, +0.2616] | 0.0068 |

**This is labelled exploratory / external sensitivity only. It is not a network-preservation
analysis and no FDR family is defined for it (single prespecified pair).** It is reported here
because it is not concordant: in GSE25097 the within-tumor and adjusted correlations are **positive**,
whereas in GSE63898 they are negative. GSE25097 also differs in platform, in cirrhosis sample size
(n = 40) and in cell-cycle module gene coverage (26/28 vs 28/28). The formal Reviewer 9 answer
rests on GSE63898.

---

## G. Files produced

| File | Content |
|---|---|
| `correlation_all_pairs_overall.tsv` | 66 pairs, n = 396, r / 95% CI / raw P / BH-FDR |
| `correlation_all_pairs_cirrhosis.tsv` | 66 pairs, n = 168 |
| `correlation_all_pairs_hcc.tsv` | 66 pairs, n = 228 |
| `correlation_all_pairs_disease_adjusted.tsv` | 66 pairs, residual/partial, n = 396, df = 393 |
| `cellcycle_checkpoint_correlation_summary.tsv` | focus pair, all four analyses |
| `correlation_spearman_sensitivity.tsv` | Spearman, all four families × 66 pairs |
| `correlation_group_difference.tsv` | Fisher r-to-z, HCC vs cirrhosis, 66 pairs |
| `external_sensitivity_gse25097_exploratory.tsv` | GSE25097 exploratory sensitivity |
| `module_scores_gse63898.tsv` | reproduced 12 module scores × 396 samples |
| `module_score_gene_coverage.tsv` | per-module detected/missing gene counts |
| `module_score_reproduction_check.tsv` | exactness check vs frozen manuscript score |
| `simpson_diagnostics.tsv` | group means, η², covariance decomposition |
| `correlation_manifest.json` | full provenance, file SHA-256, method declarations |
| `_run_minor09_correlation_audit.py` | the single script that produced everything above |

---

# 中文结论（Reviewer 2 Minor Comment 9 正式回答）

## 1. Cell-cycle execution 与 Checkpoint-brake 的 overall 相关

GSE63898 全部 396 例（cirrhosis 168 + HCC 228）：

**Pearson r = −0.583，95% CI [−0.644, −0.514]，raw P = 2.10 × 10⁻³⁷，BH-FDR = 3.75 × 10⁻³⁷（family = 66 个 module pair）。**

即在合并队列中两个模块呈强负相关，且在 66 对校正后仍极显著。

## 2. Cirrhosis 组内相关

n = 168：**r = −0.026，95% CI [−0.177, +0.126]，raw P = 0.737，BH-FDR = 0.773。**

**在 cirrhosis 组内两者基本不相关，且不显著。** 置信区间覆盖 0，并且覆盖了相当大的正值区间，属于"无证据支持存在相关"，不能说成"弱负相关"。

## 3. HCC 组内相关

n = 228：**r = −0.242，95% CI [−0.361, −0.116]，raw P = 2.20 × 10⁻⁴，BH-FDR = 3.22 × 10⁻⁴。**

HCC 组内确实存在负相关，方向与 overall 一致，但**强度只有 overall 的约 40%**（−0.24 vs −0.58）。

## 4. Disease-status adjusted 相关

对 disease status 各自回归后取残差做 Pearson（等价于以 disease status 为协变量的 partial correlation），n = 396，df = 393：

**r = −0.210，95% CI [−0.302, −0.114]，raw P = 2.59 × 10⁻⁵，BH-FDR = 4.07 × 10⁻⁵。**

**这只是"校正疾病状态后的关联"，不是因果效应，措辞上必须避免任何 causal 表述。**

## 5. HCC 与 cirrhosis 的相关是否明显不同

Fisher r-to-z 检验：**z = −2.159，raw P = 0.0309，BH-FDR = 0.0509（66 对校正）。**

结论：**名义上（nominally）HCC 组的负相关强于 cirrhosis 组，但在 66 对 module pair 的 BH 校正后不再显著（FDR = 0.051，位于临界线上）。**

因此正确的表述是：两组的相关强度**存在方向一致的差异趋势**（HCC 更负，cirrhosis 接近 0），**但这一组间差异本身没有通过多重检验校正，不应被宣称为"显著的疾病特异性差异"**。同时必须注意：cirrhosis 组内的 CI 与 HCC 组内的 CI 有重叠区间（cirrhosis 下界 −0.177 vs HCC 上界 −0.116 并不重叠，但 Fisher 检验才是正式判据，以 FDR = 0.051 为准）。这个检验是 supplementary sensitivity，**不能用它替代第 2、3 条的组内相关本身**。

## 6. Correction family 是否确实为 66 个 module pair

**是。** 12 个 frozen module 的全部两两组合 C(12,2) = 66，四个 analysis family（overall / cirrhosis / HCC / disease-adjusted）**各自独立**做 BH 校正，每个 family 的 `n_pairs_in_family` 列均为 66，可在四个 `correlation_all_pairs_*.tsv` 中直接核对。**没有只算重点 pair 再假装做过校正**，也没有把四个 family 混在一起校正。

## 7. 原 manuscript 关于这两个 module 关系的表述是否仍然成立

**必须先说明一个限制：本工作区内没有找到 manuscript 正文源文件（无 .docx/.tex/.md 正文），因此无法逐句核对原文用词。** 以下按"表述类型"给出判定，不虚构原句：

- **"两个模块呈负相关 / 反向变化"** —— **成立**。overall、HCC 组内、disease-adjusted 三个分析方向一致为负，且校正后均显著。
- **"两个模块在 cirrhosis→HCC 转变中呈现相反的方向性变化"（组间均值层面）** —— **成立**。Cell-cycle execution 在 cirrhosis 均值 −0.625、HCC 均值 +0.460；Checkpoint-brake 在 cirrhosis 均值 +0.443、HCC 均值 −0.326。这是两个模块的**组间均值反向**，证据很强。
- **"两者在样本层面存在强的、普遍的负耦合"（把 r ≈ −0.58 当作模块之间的内在关系）** —— **不成立，必须弱化**。r = −0.58 中约 **81% 的协方差来自组间均值差异**（见第 9 条），组内只剩 −0.24（HCC）与 −0.03（cirrhosis，不显著）。
- **"这种负相关在 cirrhosis 与 HCC 中都成立 / 是疾病无关的稳定关系"** —— **不成立**。cirrhosis 组内 P = 0.737，没有证据。
- **任何因果或机制性表述**（"checkpoint 模块抑制 cell-cycle 执行"）—— **本分析不支持**，adjusted 分析只是关联。

## 8. 最安全的 manuscript wording

建议直接采用下面这段（已经把所有本次实测数字写死，并且不越界）：

> Across the full GSE63898 cohort, the cell-cycle execution and checkpoint-brake module scores were
> inversely correlated (Pearson r = −0.58, 95% CI −0.64 to −0.51, P = 2.1 × 10⁻³⁷,
> BH-FDR = 3.8 × 10⁻³⁷ across all 66 module pairs). This pooled correlation was largely driven by
> the opposite direction of the two modules between disease groups: within cirrhosis the two scores
> were essentially uncorrelated (r = −0.03, 95% CI −0.18 to 0.13, P = 0.74, FDR = 0.77, n = 168),
> whereas within HCC they showed a moderate inverse correlation (r = −0.24, 95% CI −0.36 to −0.12,
> P = 2.2 × 10⁻⁴, FDR = 3.2 × 10⁻⁴, n = 228). After adjustment for disease status (Pearson
> correlation of the residuals of each module score regressed on disease status), the association
> was attenuated but remained (r = −0.21, 95% CI −0.30 to −0.11, P = 2.6 × 10⁻⁵, FDR = 4.1 × 10⁻⁵).
> A Fisher r-to-z comparison of the two within-group correlations was nominally different but did not
> survive correction across the 66 pairs (z = −2.16, P = 0.031, FDR = 0.051). Correlations were
> computed as Pearson product-moment correlations with Fisher z 95% confidence intervals, and
> Benjamini–Hochberg FDR was applied independently within each analysis family over all
> C(12,2) = 66 pairs of the 12 frozen K-MAD modules; Spearman correlations gave concordant results.
> We therefore describe the two modules as showing opposite directional changes between cirrhosis
> and HCC, with only a moderate residual inverse association within HCC and no detectable
> association within cirrhosis. These are associations and are not interpreted causally.

**必须避免的措辞：** "strongly anti-correlated modules"（脱离疾病分组会误导）、"consistently inverse
across disease stages"（cirrhosis 内不成立）、"the checkpoint module suppresses/restrains cell-cycle
execution"（因果）、"significantly stronger coupling in HCC"（校正后不显著）。

## 9. 是否存在 Simpson's paradox / disease-group mixing 的迹象

**存在明确的 disease-group mixing 迹象；对本重点 pair 是"强度型"（attenuation）而非"符号反转型"的 Simpson 现象，但同一队列中确实存在 7 对发生符号反转的 module pair。**

对 Cell-cycle execution × Checkpoint-brake（`simpson_diagnostics.tsv`）：

- disease status 对两个模块分数的解释力极高：η² = 0.466（cell-cycle）、η² = 0.478（checkpoint）。
- 两者的总协方差 −0.2524 中，**组间成分 −0.2044（81.0%）**，组内成分仅 −0.0480（19.0%）。
- 因此 overall r = −0.58 **主要是"两个模块在 cirrhosis 与 HCC 之间朝相反方向移动"这一组间效应的产物**，而不是样本内部的耦合。
- 符号未反转（overall、HCC 内、adjusted 均为负），所以这是 **attenuation / mixing，而不是经典的符号反转型 Simpson's paradox**。

全局层面的证据更强，必须一并如实报告：

- 合并队列中 **66/66** 个 pair 的 BH-FDR < 0.05；去掉疾病状态后降为 **56/66**，组内更低（cirrhosis 44/66，HCC 54/66）。
- 平均 |r| 从 overall 的 **0.581** 收缩到 adjusted 的 **0.307**。
- **66 对中有 7 对在 overall 与 disease-adjusted 之间发生了符号反转**，即真正的 Simpson 式反转（例如 module_01 × module_02：+0.459 → −0.039；module_01 × module_08：+0.134 → −0.399）。

**结论：GSE63898 中任何"合并 cirrhosis 与 HCC 后计算的模块间相关"都被疾病状态严重混杂，overall correlation 不应被单独报告或解释。manuscript 中涉及模块间相关的表述都应同时给出组内与 disease-adjusted 结果。** 本次审计不隐藏 overall 与组内不一致这一事实。

---

*Fixed analysis; manuscript unmodified; modules and module scores unchanged; primary method fixed to
Pearson before results were examined; module pairs defined exhaustively (all 66) rather than selected.*
