# BIB-26-1116 — Reviewer 2, Minor Comment 10
## Degree- and strength-matched null models for K-MAD module topology enrichment

> **This is a topology-matched network-characterization analysis on the reconstructed DEWR graph,
> not an independent external validation.**

**Fixed analysis: no module rediscovery, no module reselection, no module redefinition, no
benchmark-driven parameter tuning, seed 42 throughout, manuscript and response letter untouched.**

---

## 1. Design

| Item | Value |
|---|---|
| Network | frozen K-MAD reconstructed DEWR graph, 195 nodes / 752 edges, weight `W_final` |
| Modules | **all 12** frozen modules (resolution 1.5, seed 42, 191 assigned genes, 0 genes missing from the network) |
| Observed statistic | `WeightedDensity` = 2·Σw_internal / (\|M\|·(\|M\|−1)) — the manuscript's primary metric, reproduced exactly (see `original_density_metric_audit.md`) |
| Supplementary statistic | `PairDensity` = 2·E/(\|M\|·(\|M\|−1)) |
| Degree | `degree_i` = number of distinct undirected neighbours (self-loops excluded) |
| Strength | `strength_i` = Σ_j w_ij |
| **Primary null** | size-preserving **+ degree-matched** |
| **Complementary sensitivity** | size-preserving **+ strength-matched** |
| Reference null | original size-matched-only rule, reproduced at B = 10,000 |
| Permutations | **B = 10,000** per module per null |
| Random seed | **42** (`numpy.random.RandomState(42)`; the pinned numpy 1.16.6 predates `default_rng`) |
| Empirical P | `P = (1 + #(null ≥ observed)) / (B + 1)`, one-sided; **floor = 1/10001 = 9.999 × 10⁻⁵** |
| Correction | Benjamini–Hochberg over the **12 modules**; degree-matched and strength-matched are **independent 12-test families** |

Primary/sensitivity roles were fixed in advance and were **not** assigned according to which null
produced the more favourable result.

### Matching algorithm

Eligible universe = the same 195 DEWR nodes the original null sampled from. The matching statistic
(degree, or strength) is cut into **10 quantile strata** over that universe; tied quantile edges are
collapsed, which on the heavily tied degree distribution leaves **8 effective strata** (strength is
continuous → 10 strata). For each module the number of member nodes falling in each stratum is
recorded, and every permutation draws exactly that many nodes from each stratum, **without
replacement**. The union therefore reproduces both the module size and its degree/strength
composition by construction.

**Fallback rule** (declared, and logged in the manifest if used): a stratum unable to supply its
required count is merged with the nearest adjacent stratum by bin index. **This never triggered —
0 fallback merges for degree, 0 for strength.** The stratum count of 10 was fixed a priori and its
feasibility checked only against the degree/strength distributions, never against density or P.

---

## 2. Primary result — degree-matched null (all 12 modules, B = 10,000, seed 42)

`degree_matched_density_null_all_modules.tsv`

| Module | Size | Observed D_w | Null mean | Null SD | Null median | Null 2.5% | Null 97.5% | Fold | Empirical P | BH-FDR |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| CYP detoxification | 30 | 0.15324 | 0.04001 | 0.00703 | 0.03950 | 0.02795 | 0.05504 | **3.83** | 9.999e−5 | 1.09e−4 |
| Chemokine recruitment | 28 | 0.14046 | 0.02224 | 0.00517 | 0.02171 | 0.01353 | 0.03352 | **6.32** | 9.999e−5 | 1.09e−4 |
| Cell-cycle execution | 28 | 0.39569 | 0.15032 | 0.02477 | 0.14894 | 0.10517 | 0.20223 | **2.63** | 9.999e−5 | 1.09e−4 |
| Stress-responsive transcription | 24 | 0.12211 | 0.01427 | 0.00466 | 0.01374 | 0.00654 | 0.02452 | **8.56** | 9.999e−5 | 1.09e−4 |
| ECM/fibrosis/invasion | 21 | 0.04447 | 0.00430 | 0.00298 | 0.00385 | 0.00000 | 0.01115 | **10.35** | 9.999e−5 | 1.09e−4 |
| GH-IGF/JAK-STAT signaling | 16 | 0.10894 | 0.00896 | 0.00654 | 0.00792 | 0.00000 | 0.02407 | **12.16** | 9.999e−5 | 1.09e−4 |
| Amino-acid/one-carbon/tryptophan | 12 | 0.05325 | 0.00399 | 0.00484 | 0.00281 | 0.00000 | 0.01642 | **13.33** | 9.999e−5 | 1.09e−4 |
| Oncofetal/progenitor | 8 | 0.20588 | 0.00647 | 0.01075 | 0.00000 | 0.00000 | 0.03408 | **31.81** | 9.999e−5 | 1.09e−4 |
| Lipoprotein/cholesterol remodeling | 8 | 0.23299 | 0.00667 | 0.01069 | 0.00000 | 0.00000 | 0.03434 | **34.94** | 9.999e−5 | 1.09e−4 |
| Bile-acid/sterol transport | 7 | 0.17762 | 0.00505 | 0.01005 | 0.00000 | 0.00000 | 0.03203 | **35.16** | 9.999e−5 | 1.09e−4 |
| Checkpoint-brake | 6 | 0.24090 | 0.01174 | 0.02000 | 0.00000 | 0.00000 | 0.06364 | **20.52** | 9.999e−5 | 1.09e−4 |
| Glycerolipid/AKR1B10-GK-MGLL | 3 | 0.61735 | 0.00499 | 0.03056 | 0.00000 | 0.00000 | 0.00000 | **123.81** | 2.000e−4 | 2.00e−4 |

**All 12 modules remain significant after degree matching and BH correction (FDR ≤ 2.0 × 10⁻⁴).**
Eleven of the twelve sit at the permutation floor, so their P values are censored at 9.999 × 10⁻⁵
and cannot be resolved further at B = 10,000.

## 3. Complementary sensitivity — strength-matched null

`strength_matched_density_null_all_modules.tsv`

| Module | Size | Observed D_w | Null mean | Null SD | Null median | Null 2.5% | Null 97.5% | Fold | Empirical P | BH-FDR |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| CYP detoxification | 30 | 0.15324 | 0.03782 | 0.00632 | 0.03744 | 0.02662 | 0.05125 | **4.05** | 9.999e−5 | 1.09e−4 |
| Chemokine recruitment | 28 | 0.14046 | 0.03229 | 0.00677 | 0.03174 | 0.02036 | 0.04693 | **4.35** | 9.999e−5 | 1.09e−4 |
| Cell-cycle execution | 28 | 0.39569 | 0.29821 | 0.01070 | 0.29799 | 0.27757 | 0.31948 | **1.33** | 9.999e−5 | 1.09e−4 |
| Stress-responsive transcription | 24 | 0.12211 | 0.01697 | 0.00533 | 0.01642 | 0.00815 | 0.02888 | **7.20** | 9.999e−5 | 1.09e−4 |
| ECM/fibrosis/invasion | 21 | 0.04447 | 0.00460 | 0.00304 | 0.00415 | 0.00000 | 0.01166 | **9.66** | 9.999e−5 | 1.09e−4 |
| GH-IGF/JAK-STAT signaling | 16 | 0.10894 | 0.00710 | 0.00510 | 0.00624 | 0.00000 | 0.01905 | **15.35** | 9.999e−5 | 1.09e−4 |
| Amino-acid/one-carbon/tryptophan | 12 | 0.05325 | 0.00280 | 0.00396 | 0.00151 | 0.00000 | 0.01300 | **19.05** | 9.999e−5 | 1.09e−4 |
| Oncofetal/progenitor | 8 | 0.20588 | 0.01214 | 0.01469 | 0.00789 | 0.00000 | 0.04747 | **16.96** | 9.999e−5 | 1.09e−4 |
| Lipoprotein/cholesterol remodeling | 8 | 0.23299 | 0.00681 | 0.01061 | 0.00000 | 0.00000 | 0.03398 | **34.23** | 9.999e−5 | 1.09e−4 |
| Bile-acid/sterol transport ⚠ | 7 | 0.17762 | 0.00746 | 0.01298 | 0.00000 | 0.00000 | 0.04191 | **23.81** | 9.999e−5 | 1.09e−4 |
| Checkpoint-brake | 6 | 0.24090 | 0.01174 | 0.01890 | 0.00000 | 0.00000 | 0.06168 | **20.52** | 9.999e−5 | 1.09e−4 |
| Glycerolipid/AKR1B10-GK-MGLL | 3 | 0.61735 | 0.02618 | 0.06821 | 0.00000 | 0.00000 | 0.20117 | **23.58** | 5.999e−4 | 6.00e−4 |

⚠ = strength matching failed the pre-set quality criterion for this module; see §5.

**All 12 modules remain significant under strength matching as well (FDR ≤ 6.0 × 10⁻⁴).**

## 4. Head-to-head: what the null change does to the fold

`null_model_comparison_all_modules.tsv`

| Module | Size-matched fold | Degree-matched fold | Strength-matched fold |
|---|---:|---:|---:|
| CYP detoxification | 7.72 | 3.83 | 4.05 |
| Chemokine recruitment | 7.11 | 6.32 | 4.35 |
| **Cell-cycle execution** | **20.00** | **2.63** | **1.33** |
| Stress-responsive transcription | 6.14 | 8.56 | 7.20 |
| ECM/fibrosis/invasion | 2.21 | 10.35 | 9.66 |
| GH-IGF/JAK-STAT signaling | 5.50 | 12.16 | 15.35 |
| Amino-acid/one-carbon/tryptophan | 2.69 | 13.33 | 19.05 |
| Oncofetal/progenitor | 10.67 | 31.81 | 16.96 |
| Lipoprotein/cholesterol remodeling | 11.48 | 34.94 | 34.23 |
| Bile-acid/sterol transport | 8.77 | 35.16 | 23.81 |
| Checkpoint-brake | 12.14 | 20.52 | 20.52 |
| Glycerolipid/AKR1B10-GK-MGLL | 31.32 | 123.81 | 23.58 |

The significance verdict is unchanged everywhere, but **the fold enrichments are reordered, in some
cases drastically**, and the direction of change differs by module. This is the substantive result
of the audit and is discussed in §7 and in the Chinese summary.

## 5. Matching quality

Criterion fixed in advance: matching is treated as reliable when
`|observed module mean − mean of random-set means| / observed module mean ≤ 0.10`.

**Degree-matched null** (`degree_matching_diagnostics.tsv`): **all 12 modules pass**; the largest
relative deviation is 6.81 % (Glycerolipid, n = 3 — small-sample noise). Typical deviation < 4 %.
Examples: cell-cycle execution observed mean degree 16.64 vs null 16.19 (+2.7 %); CYP 10.87 vs 10.97
(−0.9 %); checkpoint-brake 6.67 vs 6.96 (−4.4 %).

**Strength-matched null** (`strength_matching_diagnostics.tsv`): **11 of 12 pass**. The exception is
**Bile-acid/sterol transport (`seed42_r1_5_module_10`), −12.79 %** (observed mean strength 1.459 vs
null 1.645). Its strength-matched density result is therefore **flagged as matching-unreliable and
should not be interpreted**; its degree-matched result (which passes at +5.3 %) stands.

**A limitation that must be stated rather than glossed over:** matching on one statistic does not
control the other. In the degree-matched null the random sets' mean *strength* deviates by up to
−50.5 % (amino-acid module) and −41.3 % (ECM), and the cell-cycle module's degree-matched random
sets carry 14.8 % *less* strength than the module itself. Symmetrically, in the strength-matched
null the random sets' mean *degree* deviates by up to +23.3 %. The two nulls are genuinely
complementary; neither alone controls both.

## 6. Supplementary unweighted (pair) density

Both nulls were also evaluated on the unweighted internal edge density. Under the degree-matched
null the folds run 2.47× (cell-cycle) to 97.4× (Glycerolipid) with every module at FDR ≤ 2.0 × 10⁻⁴;
under the strength-matched null 1.36× to 23.7× with every module at FDR ≤ 1.7 × 10⁻³. The
supplementary metric agrees with the primary one on every significance call and does not replace it.

## 7. Files

| File | Content |
|---|---|
| `original_density_metric_audit.md` | Part A: metric definition audit + exact reproduction |
| `original_density_reproduction_check.tsv` | historical vs reproduced observed densities |
| `degree_matched_density_null_all_modules.tsv` | primary result, 12 modules |
| `strength_matched_density_null_all_modules.tsv` | sensitivity, 12 modules |
| `size_matched_null_reproduction_all_modules.tsv` | original rule reproduced at B = 10,000, 12 modules |
| `null_model_comparison_all_modules.tsv` | three nulls side by side |
| `degree_matching_diagnostics.tsv` / `strength_matching_diagnostics.tsv` | matching quality |
| `null_distributions/*.npz` | the 10,000-value null distributions (float32, weighted + pair density) |
| `density_null_manifest.json` | full provenance and method declarations |
| `_run_minor10_matched_null.py` | the single script producing everything above |

---

# 中文 summary（Reviewer 2 Minor Comment 10 正式回答）

## 1. 原 manuscript density metric 是否成功复现

**成功，且是精确复现。**

原实现确定为：网络 = `runs/PPI_verify/module/dewr_main_reconstructed_edges.csv`（195 节点 / 752 边），
权重列 = `W_final`，**加权** density，**排除 self-loop**，重复无向边去重保留最大权重，分母 = `|M|(|M|-1)/2`
（可能的无向点对数），原 null = **仅 size-matched**（`random.sample(全部195节点, |M|)`，无放回），
B = 1000，seed = 42，P = (1+#(null≥obs))/(1+B)，且**原分析只跑了 5 个 representative module**。

重算结果：内部边数 5/5 完全一致（219 / 7 / 152 / 66 / 25），weighted density 最大绝对偏差
**5.55 × 10⁻¹⁷**（双精度噪声）。冻结分区文件 `all_modules.csv` 的 `Weighted_Density` 列提供了第二个独立佐证。

**需要如实说明的一处不一致：** 可从冻结文件恢复的历史 fold 区间是 **2.2648–19.4842×**（B=1000, seed=42），
与任务中引用的 **"2.25–19.29×"** 不完全一致；本工作区内没有产生后者的文件。原因是机械性的：
**fold = 固定的 observed density ÷ 蒙特卡洛估计的 null 均值**，分母本身是随机量，会随 B 和 seed 变化。
用同样的 size-matched 规则在 B=10,000、seed=42 下重跑，同样 5 个 module 的区间变成 **2.2146–20.0011×**
（排序不变，端点微移）。**结论：1000 次置换得到的 fold 精确到小数点后两位并不是一个稳定数字，不应被当作稳定量引用。**

## 2. 12 个 module 的 degree-matched 结果

见上文 §2 完整表格（module ID / size / observed / null mean / SD / median / 2.5% / 97.5% / fold /
empirical P / BH-FDR 全部齐备）。摘要：

**12/12 全部显著，BH-FDR ≤ 2.0 × 10⁻⁴。** 其中 11 个落在置换下限
（P = 1/10001 = 9.999 × 10⁻⁵，已被 censored，B=10,000 下无法再分辨），Glycerolipid 为 P = 2.0 × 10⁻⁴。
fold 区间 **2.63×（Cell-cycle execution）到 123.81×（Glycerolipid，n=3）**。

## 3. 哪些 module 在 degree matching 后仍显著

**全部 12 个。** 没有任何一个 module 在 degree matching 后失去显著性。

## 4. 12 个 module 的 strength-matched 结果

见 §3 完整表格。**同样 12/12 全部显著，BH-FDR ≤ 6.0 × 10⁻⁴**，fold 区间
**1.33×（Cell-cycle execution）到 34.23×（Lipoprotein/cholesterol remodeling）**。
其中 **Bile-acid/sterol transport 的 strength matching 未通过质量标准（偏差 −12.79%），其 strength-matched
结果标记为不可解释**（该 module 的 degree-matched 结果通过标准，可用）。

## 5. 历史 "2.25–19.29× random" 结论在更严格 null 下是否仍成立

**"模块内部连接显著高于随机" 这一定性结论完全成立；但 "19× 富集" 这个具体数字不成立，必须撤回或重写。**

对原来的 5 个 representative module：

| Module | size-matched (原) | degree-matched | strength-matched |
|---|---:|---:|---:|
| Cell-cycle execution | 19.48 (原) / 20.00 (B=1e4) | **2.63** | **1.33** |
| Checkpoint-brake | 11.70 / 12.14 | 20.52 | 20.52 |
| CYP detoxification | 7.95 / 7.72 | 3.83 | 4.05 |
| Stress-responsive transcription | 5.97 / 6.14 | 8.56 | 7.20 |
| ECM/fibrosis/invasion | 2.26 / 2.21 | 10.35 | 9.66 |

**最关键的一点：排序整个翻转。** 在 size-matched null 下 Cell-cycle execution 是 fold 最高的 module
（≈19–20×）、ECM 最低（≈2.2×）；在 degree-matched 与 strength-matched null 下
**Cell-cycle execution 变成 fold 最低的 module（2.63× / 1.33×），而 ECM 升到 10.35× / 9.66×**。

原因很直接：cell-cycle module 由网络中 degree 最高的一批 hub 组成（观测平均 degree 16.64，网络中位数仅
5）。size-matched null 从全网随机抽点，抽到的几乎都是低度节点，null density 被压得极低，于是分母虚小、
fold 虚高。一旦要求随机集合具有相同的 degree（或 strength）构成，**该模块的高密度中绝大部分被证明是 hub
组成本身就能解释的**，只剩 2.63×（degree）/ 1.33×（strength）的额外结构。**因此 "19.29×/19.48× 富集"
主要是 degree 混杂的产物，不能保留。**

反方向也有：ECM/fibrosis/invasion 与 Amino-acid 模块由低度节点组成，size-matched null 反而**高估**了它们的
期望密度，匹配后 fold 显著上升。

## 6. 是否有 module 在 size-matched 下显著、但 matching 后不显著

**没有。方向恰恰相反。**

在 size-matched 规则（重跑至 B=10,000）下有两个 module 只是**勉强显著**：
ECM/fibrosis/invasion（P = 0.0344，FDR = 0.0375）与 Amino-acid/one-carbon/tryptophan
（P = 0.0479，FDR = 0.0479，刚好压线）。在 degree-matched 与 strength-matched null 下这两个 module
**都变成了最强的一档（P = 9.999 × 10⁻⁵，fold 10.35× / 13.33×）**。

即：**更严格的 null 并没有削弱任何 module 的显著性，它削弱的是 fold 的大小与模块之间的排序**——
尤其是 cell-cycle module 的领先地位。这一负面/反向结果在此如实报告，未做任何隐藏。

## 7. matching quality 是否可靠

**degree matching：可靠。** 12/12 通过预设标准（相对偏差 ≤ 10%），最大偏差 6.81%（Glycerolipid，n=3，
属小样本噪声），典型偏差 < 4%。0 次 fallback 合并。

**strength matching：11/12 可靠。** 唯一不通过的是
**Bile-acid/sterol transport（`seed42_r1_5_module_10`），偏差 −12.79%**，已标记为 matching unreliable，
其 strength-matched density 结果不解释。0 次 fallback 合并。

**必须一并声明的局限：匹配一个统计量并不控制另一个。** degree-matched null 中随机集合的平均 strength
最多偏离 −50.5%（Amino-acid）、−41.3%（ECM）；cell-cycle module 的 degree-matched 随机集合 strength 比
模块本身低 14.8%（这正是它在 strength matching 下 fold 进一步跌到 1.33× 的原因）。反之 strength-matched
null 中随机集合的平均 degree 最多偏离 +23.3%。两个 null 是互补的，任何一个都不能单独宣称"已控制拓扑"。

另外两点保守性提示：（a）B = 10,000 时 P 的下限是 9.999 × 10⁻⁵，12 个 module 中有 11 个（degree null）
触底，P 值被 censored，不应把它们互相比较；（b）**Glycerolipid module 只有 3 个节点**，observed density
= 1.0（完全三角形），fold 123.81× 极不稳定（该 null 的 97.5 百分位仍为 0），不应写进正文作为定量结论。

## 8. 最安全的 manuscript wording

建议直接采用：

> Module topology was evaluated against size-preserving null models that additionally matched the
> degree composition (primary) or the node-strength composition (complementary sensitivity) of each
> module, sampling without replacement from the same 195-node reconstructed DEWR graph
> (10,000 permutations, seed 42; one-sided empirical P = (1 + #{null ≥ observed})/(B + 1);
> Benjamini–Hochberg correction across the 12 modules within each null model). All 12 K-MAD modules
> showed internal weighted density above the matched null (degree-matched FDR ≤ 2.0 × 10⁻⁴;
> strength-matched FDR ≤ 6.0 × 10⁻⁴). Fold enrichments over the degree-matched null ranged from
> 2.6× to 35× across modules of size 6–30. We note that fold enrichments computed against a
> size-matched-only null are strongly inflated for hub-rich modules: the cell-cycle execution module
> falls from ~20× under size matching alone to 2.6× (degree-matched) and 1.3× (strength-matched),
> indicating that most of its apparent density excess is attributable to the high degree of its
> member genes rather than to module-specific cohesion. Conversely, low-degree modules such as
> ECM/fibrosis/invasion become more strongly enriched under matched nulls (2.2× → 10.4×). Matching
> quality was verified per module; strength matching was not achieved within tolerance for the
> bile-acid/sterol transport module, whose strength-matched result is therefore not interpreted.
> **This is a topology-matched characterization of the reconstructed DEWR graph and is not an
> independent external validation.**

**必须删除或改写的旧表述：** 任何 "2.25–19.29× / up to ~19× enrichment over random" 的说法
（degree 混杂产物）；任何暗示 cell-cycle module 是拓扑上最富集模块的排序性表述；任何只给 fold 而不给
null mean/SD/percentile 的写法。

**必须避免的新表述：** "significant under a degree-matched null, therefore biologically validated"
（见第 9 条）；用 Glycerolipid 的 123.81× 作为卖点。

## 9. 这个结果应被称为 network characterization 还是 independent validation

**必须称为 network characterization，不能称为 independent validation。**

理由：置换检验的 observed 统计量与 null 都来自**同一张 K-MAD 重构的 DEWR 图**，而模块本身正是在这张图上
用 Leiden 聚类得到的。聚类的目标函数就是最大化模块内部连接密度，因此"模块内部密度高于随机"在相当程度上
是**聚类算法的必然结果**，而不是独立证据。degree/strength matching 只是移除了 hub 组成这一个混杂来源，
并没有把分析变成外部验证。

manifest 与本文件均已按 Concern 2 的口径写死：

> "This is a topology-matched network-characterization analysis on the reconstructed DEWR graph,
> not an independent external validation."

## 10. Reviewer Minor Comment 10 是否已完整回应

**是，逐项对齐：**

| Reviewer 要求 | 本次交付 |
|---|---|
| degree- 或 strength-matched null 替代 size matching | degree-matched 为 primary，strength-matched 为 complementary sensitivity，两者均实现并输出匹配诊断 |
| number of permutations | 10,000（每 module、每 null） |
| random seed | 42（`numpy.random.RandomState(42)`，模块按 ID 升序消费同一流，完全确定性） |
| observed density | 每个 module 均报告，且与原稿定义精确一致（已证明可复现） |
| null distribution | 报告 mean / SD / median / 2.5% / 97.5%；完整 10,000 值分布存于 `null_distributions/*.npz` |
| fold enrichment | observed / null mean，每 module、每 null 均报告 |
| exact empirical P value | (1 + #(null ≥ obs))/(B + 1)，并明确标注下限 9.999 × 10⁻⁵ 及 11 个 module 触底 |
| adjusted P value | BH-FDR，family = 12 个 module，degree 与 strength 各自独立成家 |
| **for each module** | **全部 12 个 frozen module，而非只有 5 个 representative module** |

超出要求但为审慎起见一并提供的内容：原 metric 的完整审计与精确复现、原 size-matched null 在 B=10,000 下的
重跑（用于同口径对比）、unweighted pair density 作为补充指标、每 module 的匹配质量诊断与一个明确的
不可靠标记、以及 fold 稳定性问题的说明。

---

*Fixed analysis; seed 42; manuscript and response letter unmodified; modules neither rediscovered,
reselected nor redefined; no parameter tuned on the basis of results; negative and reversed results
reported in full.*
