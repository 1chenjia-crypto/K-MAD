# BIB-26-1116 — Reviewer 2, Minor Comments 3 & 6
## Combined read-only reproducibility / documentation audit — summary

**Read-only. No analysis rerun. No manuscript or response-letter change. No database version changed,
re-downloaded, or substituted with a current release.**

Output directory: `agent_protein/bib-kmad/benchmark/revision_minor03_06/`

| File | Content |
|---|---|
| `string_resource_audit.md` | Minor 3: STRING release, access date, species, interaction type, score, channels, ID mapping, stage counts |
| `string_network_stage_counts.tsv` | Every network stage S0→S6 with nodes/rows/undirected edges/self-loops/filter/evidence grade |
| `string_resource_manifest.json` | Machine-readable Minor 3 provenance incl. md5 + mtime of every frozen file |
| `enrichment_resource_audit.md` | Minor 6: the three enrichment engines, all 16 requested items per resource, redundancy handling, frozen-convention confirmation |
| `enrichment_resource_manifest.json` | Machine-readable Minor 6 provenance |
| `_file_metadata.json` | Raw size / mtime / ctime / md5 for all 22 audited frozen files |

Evidence grades used throughout: **A** frozen file/code/manifest · **B** recomputed read-only here ·
**C** filesystem metadata only (not a formal access date) · **NR** not recoverable from frozen records.

---

# 中文回答

## 1. Minor 3 是否已经拥有 reviewer 要求的全部信息

**8 项中 7 项完整可答（Grade A/B），只有 1 项不可恢复。**

| Reviewer 要求 | 状态 | 内容 |
|---|---|---|
| STRING release | ✅ A | **v12.0**（由实际文件名 `9606.protein.links.detailed.v12.0.txt` / `9606.protein.info.v12.0.txt` 及冻结脚本内的绝对路径确认，非假设） |
| access/download date | ❌ **NR** | 见第 2 条 |
| species | ✅ A | **Homo sapiens, taxonomy ID 9606** |
| interaction type | ✅ A | **完整 functional association network**（`links.detailed`），**非 physical-only subset**——工作区内根本不存在 `protein.physical.links*` 文件，也没有任何脚本引用 |
| combined_score | ✅ A | scale **0–1000**（实际范围 150–999），阈值 **≥ 700（含等于）**，两处实现（`SCORE_THRESHOLD=700` 与 `weight=score/1000; >=0.70`）等价 |
| retained evidence channels | ✅ A | **七条全保留，无任何 channel 级过滤**；只按 combined_score 筛。**textmining 被包含**（752 条冻结边中 99.9% 含 textmining） |
| identifier mapping | ✅ A/B | 输入 = gene symbol；STRING ID = `9606.ENSP*`；映射文件 = `9606.protein.info.v12.0.txt` 的 `preferred_name`；**未使用 alias 文件**；19,699→19,699 严格 1:1；精确大小写敏感匹配；**605 → 543 mapped / 62 unmapped** |
| network counts | ✅ A/B | 全链路见下 |

**完整网络链路（全部 read-only 复算确认）：**

605 候选基因 → 543 映射入 STRING symbol 空间 → **19,557 条无向边 / 543 节点**（无阈值，存储 39,114 行）
→ **1,070 条无向边 / 352 节点**（combined_score ≥ 700，存储 2,140 行）→ **864 条 / 213 节点**（node-priority core，88 个 seed）
→ **752 条 / 195 节点**（DEWR 最终，TOPK=15、W_final≥0.6）。

directed→undirected 转换已核实：STRING 每条互作存两行，S3/S4 的存储行数恰为无向边数的两倍
（39,114 = 2×19,557；2,140 = 2×1,070）；S5/S6 已是无向；**所有阶段均无 self-loop**。

⚠️ 一个必须避免的混淆：另有一次**独立的** full-agent 运行
（`runs/GSE63898_HCC_vs_Cirrhosis/20260413_144755/`，DEWR 368 基因 / 12,382 边，M-Agent 367 节点 / 24 模块），
**它不是 195/752 的正文网络**。可复现性声明必须点名 `runs/GSE63898/DEWR_result_main/`。

## 2. STRING exact access date 是否可恢复

**不可恢复（NR）。** 工作区内没有任何 STRING 下载脚本、wget/curl 调用、下载日志或带日期的 provenance 记录。

只能给出文件系统元数据，且必须标注等级、**不得冒充 access date**：
- `9606.protein.info.v12.0.txt` mtime = **2023-05-31 19:47:48**
- `9606.protein.links.detailed.v12.0.txt` mtime = **2023-08-28 21:39:23**

这两个 2023 时间戳**几乎可以肯定是 STRING 服务器端文件生成日期经 gzip/gunzip 保留下来的**
（冻结脚本读取的是 `.txt.gz`，而现存只有解压后的 `.txt`，`gunzip` 会还原原始 mtime）。
它们是关于 **STRING v12.0 文件生成时间**的证据，**不是关于本实验室何时下载**的证据。

**唯一站得住脚的日期陈述是本地构建日：基因符号级 STRING 派生文件构建于 2026-03-03**
（`human_string_high_confidence.tsv` 14:59:58 / `human_string_all.tsv` 15:06:14 / 构建脚本 14:59:15）。下载本身早于该日，且无法从冻结记录中确定。

## 3–6. 四个 enrichment 资源的 exact version / access date

**关键 provenance 事实（必须写进 Response）：四个库全部是 Enrichr gene-set library，不是从 GO / KEGG / Reactome / MSigDB 官方直接下载的。**
证据 = `download_enrichment_db.py` 调用 `gseapy.get_library(name=..., organism="Human")`；Hallmark 由独立脚本
`download_hallmarker.py` 从 `https://maayanlab.cloud/Enrichr/geneSetLibrary?...libraryName=MSigDB_Hallmark_2020` 取得。

| # | 资源 | 可确认的版本串（Grade A） | terms | 下载日期（Grade C，= 最早副本 mtime） | 底层原始库 release |
|---|---|---|---:|---|---|
| 3 | **GO BP** | Enrichr `GO_Biological_Process_2023` | 5,406 | **2026-04-12 17:02:42** | **NR**（GMT 无版本头，未记录 go-basic.obo 日期） |
| 4 | **KEGG** | Enrichr `KEGG_2021_Human` | 320 | **2026-04-12 17:02:48** | **NR**（未记录 KEGG release 号） |
| 5 | **Hallmark** | Enrichr `MSigDB_Hallmark_2020` | 49 | **2026-04-24 15:28:18** | **NR**（未记录 MSigDB v7.x 之类版本） |
| 6 | **Reactome** | Enrichr `Reactome_2022` | 1,816 | **2026-04-12 17:02:53** | **NR**（未记录 Reactome V-号） |

三套 resource 树（`KMAP/`、`KMAP_multiagent/`、`kmad_github/KMAD/`）内的 GMT **md5 完全一致**，同一来源；
上表取最早副本，其 mtime 即脚本写盘时刻。**Enrichr snapshot 日期本身（区别于本地文件 mtime）不可恢复。**
库名中的年份（2023/2021/2022/2020）是 **Enrichr 的库标签，不是原始数据库的 release**——不得把两者等同。

## 7. 每类 enrichment 的 background 是什么

**这是本次审计最重要的结构性发现：冻结记录中存在三套互不相同的 enrichment 引擎与三种 background，绝不能当成一套流程来写。**

| 引擎 | 用途 | **Background** |
|---|---|---|
| **E1** `gseapy.enrichr()` **Enrichr 网页 API** | 正文内部表征：module functional label、GO/KEGG/Hallmark 柱状图与气泡图 | **Enrichr 自带内部背景（约 2 万基因）**；代码未传 `background=` 参数 |
| **E2** 本地 GMT + `scipy hypergeom` | revision_c5 定量内部分析（enrichment specificity） | **605 个 DE candidate 基因** |
| **E3** 本地 GMT + `scipy hypergeom` | **外部标准化 Reactome benchmark**（`final_adapted_corepeel`） | **全 Reactome 注释人类基因组，\|U\| = 10,488** |

其它必须一并交代的点：
- E1 按**库名**向 Enrichr 请求，因此**本地 GMT 文件并未被正文内部表征使用**——版本只由库名锁定。
- E1 无 minGSSize/maxGSSize、无显式最小 overlap（Enrichr 只返回 overlap ≥ 1）、模块 < 3 基因跳过、
  `cutoff=1.0` 保留全表、下游按 `adj P < 0.05` 判显著。
- **E1 的 correction scope = 每个 module × 每个库各自 BH**；不是跨 module，不是跨库合并，不是 global。
- E3 的 correction scope = **per module BH**；E3 minGSSize=10 / maxGSSize=500 / 最小 overlap ≥ 1。
- `enrichment_manifest.json` 里声明的 `default_background = human_gene_universe.txt`
  **该文件在整个工作区不存在**，任何引擎都没有真正用过它。

**E1 与 E2 的分歧已实测确认（Grade B）**：同一 module_01、同一 KEGG term
"Metabolism of xenobiotics by cytochrome P450"、同样 overlap 15 ——
E1 adjusted P = **6.76 × 10⁻²⁸**（Enrichr 背景），E2 adjusted P = **9.57 × 10⁻¹⁷**（605 背景）。
本次以 M=605, K=18, N=30, x=15 复算 raw P = 3.443699 × 10⁻¹⁹，与文件报告值之比恰为 278.000000000024，
**精确验证了 E2 的 background 就是 605**。两个数字相差约 10¹¹，**不可互换引用**。

## 8. enrichment ratio 是如何定义的

**正文内部表征的图里其实没有画 enrichment ratio。**

- 冻结结果表中保留了 Enrichr 的 **`Odds Ratio`** 与 **`Combined Score`** 两列，以及 **`Overlap`**（`k/K` 格式，
  如 `13/92` 表示 13 个模块基因落在一个 92 基因的 term 内）。
- 但绘图脚本（`barplot.py`、`kmad_sublayers_bubble.py` 等）实际映射到长度/颜色的是
  **`neglog10_adjP = -log10(Adjusted_P_value)`**，`Overlap` 只作为文字标签。
- E2/E3 引擎输出 `Overlap`、`Term_Size`、`Module_Size`、`Background_Size`，**没有定义任何 fold-enrichment 比值**。

**因此 Response 应写：显著性以 BH 校正后 P 值报告；overlap 以 k/K 报告；Enrichr odds ratio 保留在补充表中；
图中未使用 fold-enrichment 统计量。** 不要事后编造一个 enrichment ratio 定义。

## 9. 是否真的实施了 formal redundancy reduction

**没有。经穷尽检索确认，冻结代码中不存在任何 formal redundancy reduction。**

- 未发现：`clusterProfiler::simplify`、`GOSemSim`、`rrvgo`、REVIGO、语义相似度 term 聚类、GO 父子项剪枝、
  `gofilter`、term 级 greedy set cover。
- 检索到的 `simplify()` 全部是 `igraph.Graph.simplify(combine_edges=max)`（网络多重边合并）与
  `stringr::str_split(..., simplify=TRUE)`，与富集无关。

**实际存在的是两类完全不同的东西，必须与 formal filtering 区分开：**
1. **视觉/代表性 term 汇总**：每 module 每库保留 `TOP_N_TERMS_TO_KEEP = 10`；绘图脚本用手写主题分组
   （`THEME_ORDER = ["Xenobiotic metabolism", "Drug metabolism", …]`）。**发生在富集之后，不改变任何 P 值。**
2. **事后冗余"测量"而非"过滤"**：`revision_c5/functional_sublayer_term_redundancy.tsv`（模块间 Jaccard）与
   `run_functional_resolution_evaluator.py`（模块间 `Unique_Term_Ratio`、token Jaccard）**只量化冗余，不删除任何 term**。
3. Reactome benchmark 的 `unique`/dedup 是**方法级显著通路取并集去重**（同一通路每方法只计一次），
   **不是**不同相关通路之间的语义冗余削减。

## 10. 哪些信息仍无法恢复，Response 应如何诚实措辞

**不可恢复清单（9 项，全部按规则 D 标注 "not recoverable from frozen records"，不猜测、不用当前版本替代）：**

1. STRING 下载/access date
2. `GO_Biological_Process_2023` 底层 GO release
3. `KEGG_2021_Human` 底层 KEGG release
4. `MSigDB_Hallmark_2020` 底层 MSigDB 版本
5. `Reactome_2022` 底层 Reactome release
6. Enrichr snapshot 日期（区别于本地文件 mtime）
7. 执行 Enrichr 查询的 gseapy 版本（`requirements.txt` 仅记录 `gseapy>=1.1`）
8. revision_c5 内部 specificity 分析的 BH family 定义（实测 BH 因子 278，与任何可从冻结 GMT 重建的
   term 资格规则都对不上：overlap≥1 合并三库 = 141；\|term∩bg\|≥1 = 3,068、≥3 = 1,143、≥5 = 596、≥10 = 183）
9. `revision_c4/`、`revision_c5/` 的生成脚本（只留下 manifest 与输出）

**建议的 Response 措辞（可直接使用）：**

> Protein–protein interactions were taken from STRING v12.0 (Homo sapiens, NCBI taxonomy 9606), using
> the full functional association file `9606.protein.links.detailed.v12.0.txt`; the physical-only
> subnetwork was not used, and no evidence channel was excluded, so text-mining evidence is included.
> Edges were retained at combined_score ≥ 700 on STRING's native 0–1000 scale. STRING protein
> identifiers were mapped to gene symbols using `9606.protein.info.v12.0.txt` (`preferred_name`,
> a 1:1 mapping over 19,699 proteins); no alias file was used, and 62 of the 605 candidate genes
> (legacy symbols such as IGJ, SPG20, BRP44L) could not be matched and were dropped. Network sizes
> were 543 genes / 19,557 undirected edges before confidence filtering, 352 / 1,070 after
> combined_score ≥ 700, 213 / 864 after node-priority core extraction, and 195 nodes / 752 edges in
> the final DEWR-reconstructed network. **The exact date on which the STRING files were downloaded
> was not recorded and is not recoverable from our archived records; the gene-symbol-level STRING
> derivative files used by the pipeline were built on 2026-03-03.**
>
> Functional characterization used over-representation analysis against the Enrichr gene-set
> libraries `GO_Biological_Process_2023`, `KEGG_2021_Human` and `MSigDB_Hallmark_2020`, queried
> through gseapy's Enrichr interface (Fisher exact test, Benjamini–Hochberg correction applied
> separately within each module × library; no gene-set size limits; modules with fewer than three
> genes were not tested). **These queries used Enrichr's internal background; a custom gene universe
> was not supplied.** Significance is reported as BH-adjusted P; overlaps are reported as k/K. The
> standardized external benchmark used the Enrichr `Reactome_2022` library with module-wise
> hypergeometric ORA against the full Reactome-annotated human universe (10,488 genes),
> minGSSize = 10, maxGSSize = 500, Benjamini–Hochberg correction within each module, and method-level
> deduplication of significant pathways to a unique-pathway metric. **Library files were downloaded
> from Enrichr on 2026-04-12 (Hallmark 2026-04-24); the underlying GO, KEGG, Reactome and MSigDB
> release identifiers are not recorded in the Enrichr GMT files and are not recoverable from our
> archived records, so we report the Enrichr library names, which fully specify the gene sets used.**
> **No formal redundancy-reduction algorithm (e.g. GO semantic-similarity simplification) was
> applied; term lists were truncated to the top 10 terms per module per library and grouped into
> descriptive themes for display only.**

**必须避免的措辞：** 把 2023-05-31 / 2023-08-28 写成 "downloaded on"；把 Enrichr 库标签年份写成
"GO release 2023 / KEGG release 2021 / Reactome release 2022"；写 "background = all human genes" 或
"background = DE candidate genes" 而不区分 E1/E2/E3；写 "redundant terms were removed"；
引用已作废的 **HCC 113/151、Cirrhosis 69/151**（该口径为 DE 背景 + full-grid BH，已被
`final_adapted_corepeel` 明文取代）。

---

## 附：Section C 冻结口径确认

| 要求 | 确认 | 证据 |
|---|---|---|
| full Reactome-annotated human universe | ✅ \|U\| = 10,488 | `reactome_full_universe/manifest.json`；`_run_final_benchmark.py` L11 |
| minGSSize = 10 | ✅ | `_run_final_benchmark.py` L12；`final_adapted_corepeel/manifest.json` |
| maxGSSize = 500 | ✅ | 同上 |
| module-wise ORA | ✅ | `_run_final_benchmark.py` L13–14, L52 |
| BH separately per module | ✅ | L69 `padj = bh([p for _, p in tested])` 位于 per-module 循环内 |
| method-level union / deduplication | ✅ | L75 `unique_sig = set(sig_terms)` |
| unique pathway-level formal metric | ✅ | `unique_supported_pathways`（primary，绝对数）+ `supported_fraction`（supplementary） |

**已标记并排除的历史 pair-level v2 口径：** `_pathway_level_evaluator.py`
（背景 = DE candidate universe；**BH scope = 方法内全部 module × pathway 网格**；`min_size=3`、`max_size=100`），
即产出 **HCC 113/151、Cirrhosis 69/151** 的口径。`final_adapted_corepeel/manifest.json` 明文写有
"supersedes earlier DE-background/full-grid-BH numbers (e.g. HCC 113/151), which were intermediate"。
另排除 `reactome_full_universe/`（受控中间实验，刻意保留 full-grid BH 以隔离单一变量）与
`module_validation_step1/` 内的 E1-Reactome 结果（属内部表征，不得与 E3 benchmark 数字混用）。

---

*Read-only audit; no analysis rerun; no manuscript or response-letter modification; no database
version changed or substituted; every unrecoverable item explicitly marked rather than guessed.*
