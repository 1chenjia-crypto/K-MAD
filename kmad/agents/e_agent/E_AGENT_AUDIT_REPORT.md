# K-MAD E-Agent 审计与重建报告 v2（genome-scale background 修正版）

日期：2026-09-05
代码：`agent_protein/e_agent_characterization/`
主结果：`agent_protein/results/e_agent/`
敏感性：`agent_protein/results/e_agent/sensitivity_universe_605/`

> 本文件放在 `results/e_agent/` 之外，重跑流水线不会删除它。

主分析运行命令：

```bash
cd ${KMAD_PROJECT_ROOT}
PYTHONHASHSEED=0 TRANSFORMERS_OFFLINE=1 \
PYTHONPATH=KMAP_multiagent:e_agent_characterization \
<python-env> \
    e_agent_characterization/run_characterization.py
```

605 敏感性臂：追加 `--universe-mode frozen_605 --output-root <dir>`
对比表：`e_agent_characterization/compare_universes.py`

---

## 本轮修正摘要

上一轮把 manuscript-facing 的 ORA background 错设为 frozen 605-gene candidate set。
本轮改为 **per-database genome-scale background**：每个数据库的 background =
该 GMT collection 覆盖基因的 union。三个库的 background **不相同**：

| database | background genes |
| --- | --- |
| GO_BP | 14 697 |
| KEGG | 8 078 |
| Hallmark | 4 383 |

其余实现（Reactome 排除、frozen partition、theme 算法与权重、R1–R6 定义与阈值、
report schema、随机种子）全部未变。

---

## 1. 改了哪些文件（本轮）

`e_agent_characterization/` 内：

- `config.py` — 新增 `ENRICHMENT_UNIVERSE_MODE`（`per_database_gmt` 主 / `frozen_605` 敏感性）；
  `FROZEN_UNIVERSE_FILE` 更名并重新定位为 `FROZEN_CANDIDATE_SET_FILE`（上游候选集，非 ORA background）。
- `enrichment.py` — 新增 `gmt_gene_universe()` / `build_universes()`；
  `run_enrichment()` 改为逐库 background，并逐库重算模块有效 size；
  行新增 `background_size` 与 `significant` 字段；新增 `flatten_all_tests()`。
- `frozen_guard.py` — 删除 `universe == 605` 的 enrichment 断言；
  新增 `assert_enrichment_universes()`（4 条不变量）；`load_frozen_universe` → `load_frozen_candidate_set`。
- `manifest.py` — 新增 `GMT_PROVENANCE` 资源审计块、每库 background size、
  `background_equivalence_statement`、以及本次 background 修正的 change_log 条目。
- `run_characterization.py` — 新增 `--universe-mode`；输出 `enrichment_all_tests.tsv`
  与 `enrichment_significant.tsv`；打印各库 background。
- `tests/test_characterization.py` — 测试 03 改写；测试 02 增加 all-tests 一致性校验；
  测试 10 排除敏感性子目录与对比文件。
- **新增** `compare_universes.py` — 生成两臂对比。

上一轮的两处最小侵入修改（`KMAP_multiagent/agents/e_agent.py` 排除 Reactome、
旧脚本加 SUPERSEDED 头注释）保持不变。

---

## 6'. 本地 GMT 资源审计

四份副本（`KMAP/`、`KMAP_0/`、`KMAP_multiagent/`、`kmad_github/KMAD/`）
**逐字节相同**（md5 一致），故不存在"选哪个版本"的问题。
选用 `KMAP_multiagent/resources/enrichment_db/`，依据是
`FULL_KMAD_REFERENCE_FREEZE.md` 明确写「Code base for revision/re-analysis:
agent_protein/KMAP_multiagent」。

| database | gmt_file | source / version | n gene sets | background genes | identifier |
| --- | --- | --- | --- | --- | --- |
| GO_BP | `GO_Biological_Process_2023.gmt` | Enrichr library，经 `download_enrichment_db.py` → `gseapy.get_library()` 落地 | 5 406 | 14 697 | HGNC symbol，大写 |
| KEGG | `KEGG_2021_Human.gmt` | 同上 | 320 | 8 078 | HGNC symbol，大写 |
| Hallmark | `MSigDB_Hallmark_2020.gmt` | `download_hallmarker.py` 直接抓 `maayanlab.cloud/Enrichr/geneSetLibrary?mode=text` | 50 | 4 383 | HGNC symbol，大写 |

版本标签只能取到 Enrichr library 名（`*_2023` / `*_2021_Human` / `*_2020`），
无更细的 release 号可恢复。文件 mtime（GO/KEGG/Reactome 2026-04-12、
Hallmark 2026-04-24）已作为 `file_mtime_utc` 如实记入 manifest，**未伪造下载日期**。

关键发现：这些本地 GMT **就是历史分析在线查询的同名 Enrichr libraries**，
只是被物化到本地。

---

## 15. 三库 background gene count

GO_BP **14 697** / KEGG **8 078** / Hallmark **4 383**。
两两交集：GO∩KEGG 6 778，GO∩Hallmark 3 987，KEGG∩Hallmark 2 891。
三者差异很大，代码中逐库独立处理，未做任何"统一 background"的假设。

副作用：模块基因不在某库 background 中的会被剔出该库的 N。
191 个模块基因中，GO_BP 缺 14 个、KEGG 缺 38 个、Hallmark 缺 53 个
（如 AFP 不在 GO_BP background）。

---

## 16. 与历史 Enrichr background 是否等价

**不能证明数值完全等价。** manifest 中的措辞为：

> design-equivalent genome-scale background, not numerically identical.

理由：本地 GMT 确实是同名 Enrichr libraries 的离线物化，因此
**设计层面等价**；但 Enrichr 服务端 Fisher 检验的 background 处理方式无法从
GMT 文件本身验证，且本实现的 tested-term eligibility（universe 内 ≥2 基因、
与模块 ≥1 重叠）与 BH family 定义是本项目自己的规则。

实测吻合度（历史 Enrichr vs 本地 GMT genome-scale，12 模块显著数）：

| database | Pearson r | 历史总数 | 本地总数 | 比值 |
| --- | --- | --- | --- | --- |
| GO_BP | 0.948 | 1 625 | 1 154 | 0.71 |
| KEGG | 0.866 | 226 | 133 | 0.59 |
| Hallmark | 0.748 | 63 | 22 | 0.35 |

三处精确复现历史值：Module 12 GO_BP = 20、Module 8 KEGG = 0、Module 9 Hallmark = 0。
本地实现系统性偏保守（尤以 Hallmark 为甚），秩序高度一致。

---

## 17. 每模块 × 数据库显著数：605 → genome-scale

| module | GO_BP | KEGG | Hallmark |
| --- | --- | --- | --- |
| 1 | 28 → 57 (+29) | 21 → 21 (0) | 2 → 3 (+1) |
| 2 | 162 → 258 (+96) | 26 → 16 (−10) | 4 → 4 (0) |
| 3 | 81 → 102 (+21) | 8 → 7 (−1) | 7 → 4 (−3) |
| 4 | 53 → 118 (+65) | 36 → 21 (−15) | 7 → 5 (−2) |
| 5 | 31 → 153 (+122) | 6 → 5 (−1) | 5 → 5 (0) |
| 6 | 47 → 155 (+108) | 15 → 15 (0) | 0 → 0 (0) |
| 7 | 7 → 58 (+51) | 6 → 11 (+5) | 0 → 0 (0) |
| 8 | 4 → 42 (+38) | 0 → 0 (0) | 0 → 0 (0) |
| 9 | 2 → 69 (+67) | 1 → 1 (0) | 0 → 0 (0) |
| 10 | 11 → 53 (+42) | 2 → 3 (+1) | 1 → 1 (0) |
| 11 | 24 → 69 (+45) | 28 → 26 (−2) | 0 → 0 (0) |
| 12 | 9 → 20 (+11) | 8 → 7 (−1) | 0 → 0 (0) |

方向一致的规律：**GO_BP 全部大幅增加**（背景 605 → 14 697，稀释效应消失）；
**KEGG 多数略降**（605 中 KEGG 可注释基因占比本就高，缩小背景反而更易显著）；
**Hallmark 基本不变**（50 个大集合，本就难显著）。

模块级：GO_BP 12/12、KEGG 11/12、Hallmark 6/12 模块有显著项——两臂完全相同。

---

## 18. primary theme 改变的模块数

**7/12 改变，5/12 稳定。**

| module | 605 | genome-scale |
| --- | --- | --- |
| 1 | Metabolism of xenobiotics by cytochrome P450 | Epoxygenase P450 Pathway |
| 2 | Chemokine signaling pathway | Cellular Response To Chemokine |
| 3 | G2-M Checkpoint | Mitotic Cell Cycle Phase Transition |
| 6 | Ras signaling pathway | **JAK-STAT signaling pathway** |
| 8 | Intermediate Filament Organization | Negative Regulation Of Cell-Cell Adhesion |
| 9 | Glycerophospholipid Metabolic Process | **Cholesterol metabolism** |
| 10 | Bile secretion | Sterol Metabolic Process |

未变：Module 4 (TNF-alpha Signaling via NF-kB)、5 (TGF-beta signaling pathway)、
7 (Glutamate Metabolic Process)、11 (Pancreatic cancer)、12 (Glycerolipid metabolism)。

注意 1/2/3/10 属**同生物学主题内的措辞变化**，非解释变化；
只有 6 和 9 是**实质改善**（更贴近人工标签）。

---

## 19. manual vs auto concordance（新结果）

**genome-scale：full 8 / partial 2 / divergent 2**
（605：full 7 / partial 4 / divergent 1）

| module | manual | auto (genome) | 判定 |
| --- | --- | --- | --- |
| 1 | CYP/xenobiotic detoxification | Epoxygenase P450 Pathway | full |
| 2 | Chemokine recruitment | Cellular Response To Chemokine | full |
| 3 | Cell-cycle execution | Mitotic Cell Cycle Phase Transition | full |
| 4 | Stress-responsive transcription | TNF-alpha Signaling via NF-kB | partial |
| 5 | ECM/fibrosis/invasion | TGF-beta signaling pathway | **divergent** |
| 6 | GH-IGF/JAK-STAT | JAK-STAT signaling pathway | full |
| 7 | Amino acid/one-carbon/Trp | Glutamate Metabolic Process | full |
| 8 | Oncofetal/progenitor-MET/Wnt | Negative Regulation Of Cell-Cell Adhesion | partial |
| 9 | Lipoprotein/cholesterol remodeling | Cholesterol metabolism | full |
| 10 | Bile acid/sterol transport | Sterol Metabolic Process | full |
| 11 | Checkpoint-brake | Pancreatic cancer | **divergent** |
| 12 | Glycerolipid/MAG metabolism | Glycerolipid metabolism | full |

净变化：Module 6、9 由 partial/full 升为 full（+1 full）；
Module 5 由 partial 降为 divergent（primary 从 Coagulation/EMT 系变为 TGF-beta，
"fibrosis/invasion" 词族不再命中，secondary 中也没有）；判定规则未动。

**Module 8 的 MET 差异在 genome-scale 下依然存在**：GO_BP 显著数从 4 涨到 42，
但 MET 相关条目仍为 **0**（grep 计数 0）。MET Receptor Activation
(adjP 8.0e-5) 只存在于 Reactome。`unsupported_manual_label_tokens` 仍标出
`oncofetal, progenitor`。这与 background 无关，是数据库选择的结果。

---

## 20. diagnostic flags 变化

| | 605 | genome-scale |
| --- | --- | --- |
| R4 | 1（Module 5） | 1（Module 5） |
| R6 | 3（Module 1, 8, 11） | **1（Module 8）** |
| R1/R2/R3/R5 | 0 | 0 |

- **消失**：Module 1 的 R6、Module 11 的 R6 —— genome-scale 下两者的 primary theme
  获得了跨库支持（不再是单库），故不再触发。
- **新增**：无。
- **保留**：Module 5 的 R4（functional_index 由 0.613 升到 0.769，方向不变）；
  Module 8 的 R6（其 primary theme 仍只有 GO_BP 支持，因 KEGG/Hallmark 均为 0）。

R5 在两臂均不触发：12/12 模块在两种 background 下都有显著 GO_BP 条目。

---

## 21. 对 background 选择稳健的生物学结论

**稳健（两臂一致）：**

1. 12/12 模块均有显著 GO BP 富集；R5 从不触发；无 partition 级 flag。
2. 模块级数据库覆盖模式完全一致：GO_BP 12/12、KEGG 11/12、Hallmark 6/12；
   Module 8 KEGG = 0、Module 9 Hallmark = 0 在两臂中都成立。
3. 五个模块的 primary theme 逐字未变（4/5/7/11/12）。
4. 四个模块虽措辞变化但生物学主题不变：
   M1 CYP/P450 代谢、M2 趋化因子、M3 有丝分裂细胞周期、M10 胆汁酸/固醇。
5. Module 5 的 R4（拓扑稀疏但功能信号强）在两臂中都触发。
6. Module 8 缺 MET、Module 11 落到 "Pancreatic cancer" 这个疾病名通路，
   两臂皆然——都是数据库内容问题，不是 background 问题。

**不稳健（依赖 background）：**

- 显著 term 的绝对数量（GO_BP 尤甚，最多涨 122 条），故**不能跨 background 比较计数**。
- Module 6 与 Module 9 的 primary theme 质量：genome-scale 明显更好。
- Module 1、11 的 R6 flag。

---

## 22. 完整的 corrected genome-scale module report（示例：Module 9）

见 `results/e_agent/reports/KMAD_r1_5_Module_9.md`（正文见汇报）。
该模块最能体现修正效果：GO_BP 显著数 2 → 69，primary theme 从
"Glycerophospholipid Metabolic Process"（theme_score 0.344）变为
"Cholesterol metabolism"（0.845，GO_BP + KEGG 双库支持，annotation_confidence = high），
与人工标签 "Lipoprotein/cholesterol remodeling module" 一致。

---

## 2–5, 7–14（沿用上一轮结论，此处只列变化）

- **2. E-Agent 原本做什么**：结论不变（详见 v1）。三套并存实现；
  附表 Top10 回退 bug 根因在 `get_top_terms_and_pvals()` 第 159 行。
  本轮新增确认：历史 Enrichr 用的正是本地 GMT 的同名 libraries。
- **3. 新增了什么**：A–G 全部，另加 `--universe-mode` 双臂与 `compare_universes.py`。
- **4. BH 核实**：方法不变（hypergeom.sf + BH，family = module × database 内实际 tested terms）。
  eligibility 规则一字未改，只是 universe 变了导致交集大小自然变化。
  测试 02 增加了 all-tests 与 significant 的一致性校验（3 428 tested / 1 309 significant）。
- **5. Reactome**：仍完全排除，三重保证不变，输出中无任何 R-HSA。
- **7–8. 12 模块主题与一致性**：见第 18、19 条。
- **9. 各模块 flags**：见第 20 条（现仅 2 条：M5 R4、M8 R6）。
- **10. partition 级建议**：无 partition flag；唯一参数复查方向仍是
  `review lambda_topo / DEWR topk / threshold`（来源 Module 5）。
- **11–12. 删模块 / 调参**：均无。审计断言全 True，进出模块集合完全一致。
- **13. 示例报告**：Module 9（见第 22 条）。
- **14. 未解决问题**：与 v1 相同（venv_organoid 依赖、`semantic_metrics.py` 的
  `gene_raw` 列 bug 未修、旧 E-Agent 优化回路仍在、Module 11 疾病名通路、
  `MIN_TERM_SIZE_IN_UNIVERSE` 未做敏感性）。
  新增一条：`frozen_605` 模式现将候选集与 GMT 求交（472/322/274），
  而保留的上一轮结果用的是平坦 605；差异已写入
  `sensitivity_universe_605/README_SENSITIVITY.md`。

---

## 测试结果（clean rebuild）

```
[PASS] 01 enrichment database list excludes Reactome
[PASS] 02 Benjamini-Hochberg correction is correct (3428 tested, 1309 significant)
[PASS] 03 each universe equals its GMT collection gene union
       sizes={'GO_BP': 14697, 'Hallmark': 4383, 'KEGG': 8078}
[PASS] 04 all 12 modules produce JSON + Markdown + TSV row
[PASS] 05 no module removed and membership unchanged
[PASS] 06 theme generation is deterministic for fixed input
[PASS] 07 diagnostics modify no parameter and no module
[PASS] 08 every recommendation has trigger/reason/direction and is advisory
[PASS] 09 module JSON is schema-complete and serialisable
[PASS] 10 re-run reproduces identical outputs -- 36 files compared, 0 differing
All tests passed.
```
