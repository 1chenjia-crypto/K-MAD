# BIB-26-1116 — Reviewer 2, Minor Comment 3
## STRING resource audit (read-only reproducibility recovery)

**Read-only audit. No analysis was rerun. Manuscript and response letter unmodified.
No database version was changed, re-downloaded or substituted.**

### Evidence grading used throughout

| Grade | Meaning |
|---|---|
| **A** | Recovered directly from a frozen file, frozen code constant, or frozen manifest — authoritative |
| **B** | Recomputed read-only from frozen files during this audit (no state changed) |
| **C** | Inferred from filesystem metadata (mtime/ctime) — indicative, **not** a formal access date |
| **NR** | **Not recoverable from frozen records** |

---

## 1. STRING release

**v12.0 — Grade A.**

Confirmed from the actual local filenames and their content, not from an assumption:

- `STRING_local/9606.protein.links.detailed.v12.0.txt` (868,510,907 bytes, md5 `f88de149fc6d…`)
- `STRING_local/9606.protein.info.v12.0.txt` (6,257,901 bytes, md5 `8be60606c43c…`)

Both are referenced by absolute path inside the frozen builder scripts
`STRING_local/build_local_string.py` and `STRING_local/string_all.py`, and independently corroborated
by the earlier frozen audit `bib-kmad/benchmark-dataset/string_channel_audit/string_local_file_audit.tsv`.

## 2. Access / download date

**The exact access (download) date is NOT RECOVERABLE from frozen records — Grade NR.**

No download script, no wget/curl invocation, no download log and no dated provenance record for the
STRING files exists anywhere in the workspace. What *can* be stated, with its evidence grade
attached and **without** being presented as an access date:

| Fact | Value | Grade |
|---|---|---|
| mtime of `9606.protein.info.v12.0.txt` | **2023-05-31 19:47:48 +0800** | C |
| mtime of `9606.protein.links.detailed.v12.0.txt` | **2023-08-28 21:39:23 +0800** | C |
| inode-change time of both files | 2026-08-20 21:04 (a later move/copy on this filesystem) | C |
| mtime of the local derivative `human_string_high_confidence.tsv` | **2026-03-03 14:59:58 +0800** | C |
| mtime of the local derivative `human_string_all.tsv` | **2026-03-03 15:06:14 +0800** | C |
| mtime of the builder scripts `build_local_string.py` / `string_all.py` | 2026-03-03 14:59:15 / 15:05:11 | C |

Interpretation, stated as interpretation: the two 2023 timestamps are **almost certainly upstream
STRING server file dates preserved through gzip/`gunzip`** (the frozen builder scripts read
`.txt.gz`, while only the decompressed `.txt` remain, and `gunzip` restores the compressed file's
original mtime). They are therefore evidence about the **STRING v12.0 file generation date, not
about when the laboratory downloaded them.**

**The only defensible dated statement is the local build date: the gene-symbol-level STRING
derivative files consumed by the pipeline were built on 2026-03-03.** The download itself predates
that and cannot be dated from frozen records.

## 3. Species

**Homo sapiens, NCBI taxonomy ID 9606 — Grade A.** Encoded in the filenames (`9606.*`); only human
STRING files exist in `STRING_local/`, and no other species file is referenced by any script.

## 4. Interaction type

**Full STRING functional association network (all evidence channels), NOT the physical-only
subset — Grade A.**

The file used is `9606.protein.links.detailed.v12.0.txt`. STRING's physical subnetwork is distributed
as `9606.protein.physical.links[.detailed].v12.0.txt`; **no `physical` file exists anywhere in the
workspace**, and no code references one. The manuscript network is therefore a functional-association
network and must be described as such — edges are not evidence of physical binding.

A related limitation already recorded in the frozen channel audit and repeated here: the
`links.full` variant (which separates direct from transferred/interolog evidence) was **never
downloaded**, so this analysis **cannot** distinguish direct from transferred evidence. The
`experimental` channel must be described as "STRING detailed experimental evidence", not as
"direct experimental evidence".

## 5. combined_score — scale, threshold, exact filter

| Item | Value | Grade |
|---|---|---|
| Scale | integer **0–1000** (STRING native); observed range in the candidate subnetwork 150–999 | A |
| Threshold | **combined_score ≥ 700** ("high confidence") | A |
| Filter, form 1 | `PPI/extract_ppi_threshold.py`: `SCORE_THRESHOLD = 700`; keep row iff `g1 in genes and g2 in genes and float(score) >= 700` | A |
| Filter, form 2 | `KMAP_multiagent/agents/node_priority_agent.py`: `weight = combined_score / 1000.0`; `score_threshold = float(inputs.get("score_threshold", 0.70))`; `ppi_df = ppi_df[ppi_df["weight"] >= score_threshold]` | A |
| Equivalence | 0.70 on the /1000 scale ≡ 700 on the native scale; both implementations agree | B |
| Inclusive? | **`>=`, inclusive** — a score of exactly 700 is retained | A |
| Separate high-confidence dump | `STRING_local/build_local_string.py` applies `combined_score >= 700` when writing `human_string_high_confidence.tsv` (473,860 rows) | A |

**Note on where the threshold is applied.** The frozen pipeline consumed the *unfiltered*
`human_string_all.tsv`, and the ≥700 filter was applied **downstream**, inside the node-priority
stage (`score_threshold = 0.70`), not at extraction time. The pre-filtered file
`GSE63898_PPI_700.tsv` reproduces exactly the same 1,070 undirected edges / 352 nodes that the
node-priority summary records as its primary input, so the two routes are consistent.

## 6. Retained evidence channels

**All seven STRING channels were retained; none was excluded — Grade A.**

Header of `9606.protein.links.detailed.v12.0.txt`:

```
protein1 protein2 neighborhood fusion cooccurence coexpression experimental database textmining combined_score
```

The pipeline filters on **`combined_score` only**; no channel-level filter appears in any frozen
script. **Text-mining is therefore included** in the manuscript network — this must be stated, since
it bears on literature circularity.

Channel composition of the final 752 frozen edges (from the frozen audit
`bib-kmad/benchmark-dataset/string_channel_audit/core752_channel_composition.tsv`, Grade A):

| Channel | Edges with channel > 0 | % of 752 |
|---|---:|---:|
| textmining | 751 | 99.9 |
| coexpression | 706 | 93.9 |
| database | 363 | 48.3 |
| experimental | 345 | 45.9 |
| cooccurence | 72 | 9.6 |
| neighborhood | 29 | 3.9 |
| fusion | 6 | 0.8 |
| experimental **or** database > 0 | 528 | 70.2 |
| text-mining **only** (other six all zero) | 9 | 1.2 |

## 7. Identifier mapping

| Item | Value | Grade |
|---|---|---|
| Input identifier type | HGNC-style **gene symbols** (the DE table's `gene_symbol` column) | A |
| STRING identifier type | STRING protein IDs `9606.ENSPxxxxxxxxxxx` | A |
| Mapping file | `STRING_local/9606.protein.info.v12.0.txt`, columns `#string_protein_id` → `preferred_name` | A |
| Mapping direction | STRING ID → preferred_name applied to **the whole human interaction file**, converting the network to symbol space before any gene-list intersection | A |
| Alias file used? | **No.** `9606.protein.aliases.v12.0.txt` was never downloaded and is not referenced by any script. Mapping is `preferred_name` only — no alias/synonym resolution, no manual curation | A |
| Unmapped STRING IDs | dropped silently (`chunk.dropna(subset=['gene1','gene2'])`) | A |
| Mapping cardinality | 19,699 STRING proteins → 19,699 unique preferred_names, i.e. **strictly 1:1**; no many-to-one symbol collision is possible | B |
| Duplicate handling in the derivative | `human_string_all.tsv` retains **both orientations** of every pair, exactly as STRING distributes them; no deduplication at build time | B |
| Duplicate handling downstream | undirected canonicalisation (`u=min`, `v=max`) with `drop_duplicates(keep="first")` after sorting by descending weight, i.e. **the maximum weight is kept**; self-loops (`gene1 == gene2`) are dropped first | A |
| Matching mode | **exact, case-sensitive** string match of the gene list against `preferred_name` | A |
| Candidate genes mapped | **543 / 605** | B |
| Candidate genes unmapped | **62** — all legacy/withdrawn symbols (GPR128, FAM150B, MT1JP, TMEM27, C8orf4, C14orf68, IGJ, SPG20, RDBP, BRP44L, …); **0** additional would be recovered by case-insensitive matching | B |

**Honest limitation to disclose:** because no alias file was used, these 62 genes were lost purely to
symbol nomenclature drift, not to biology. Several have current STRING entries under modern symbols
(e.g. IGJ → JCHAIN, SPG20 → SPART, BRP44L → MPC1). This is a recoverable-in-principle loss of ~10 %
of the candidate universe and should be acknowledged as a limitation rather than left unstated.

## 8. Network counts at every stage

Full detail in `string_network_stage_counts.tsv`. Summary:

| Stage | Nodes | Undirected edges | Filter applied |
|---|---:|---:|---|
| S0 DE candidate genes | 605 | — | limma p < 0.01, \|logFC\| ≥ 1.0 |
| S2 mapped to STRING v12.0 symbol space | 543 | — | exact `preferred_name` match |
| S3 within-candidate STRING subnetwork | 543 | **19,557** (39,114 stored rows) | none |
| S4 confidence-filtered | 352 | **1,070** (2,140 stored rows) | combined_score ≥ 700 |
| S5 node-priority core | 213 | **864** | seeds + neighbour expansion |
| **S6 DEWR final (manuscript network)** | **195** | **752** | TOPK = 15, W_final ≥ 0.6 |

Directed/undirected conversion: STRING distributes each interaction twice (A→B and B→A). Stages S3
and S4 store both rows; the undirected counts above are exactly half the stored rows
(39,114 / 2 = 19,557 and 2,140 / 2 = 1,070), verified read-only. From S5 onward the files are already
undirected (one row per pair). **No self-loops exist at any stage.**

Node-priority intermediate parameters (Grade A, from
`runs/GSE63898/node_subnetwork_from_score700_result_main/core_subnetwork_summary.json`):
43 high-confidence seeds (top 12 %) + 45 secondary seed pool (top 25 %) = 88 final seed nodes;
`min_neighbor_support = 2`, `min_edge_weight = 0.7`, `min_neighbor_priority = 0.4`,
`min_neighbor_topology = 0.3`; knowledge/topology weighting 0.6 / 0.4 → 213 core nodes, 864 core edges.

DEWR final parameters (Grade A, `runs/GSE63898/DEWR_result_main/dewr_main_config.json`):
`TOPK = 15`, `THRESHOLD = 0.6`, `TOM_WEIGHT = 0.35`, `EDGE_BETWEENNESS_WEIGHT = 0.4`,
`ETA_PRIOR_SEMANTIC = 0.6`, `ETA_GAT_SEMANTIC = 0.4`, `LOW_EVIDENCE_PENALTY = 0.05` →
**195 nodes / 752 edges**, md5 `ae113f4e6cc1570154de09ad1af0799e`, byte-identical to the copy used
for the module topology permutation analysis (`runs/PPI_verify/module/`).

### One point that must not be conflated

A **separate** full-agent pipeline run exists at
`runs/GSE63898_HCC_vs_Cirrhosis/20260413_144755/` whose DEWR stage reports **368 genes / 12,382
edges** and whose M-Agent reports 367 nodes / 24 modules across 5 resolutions. That run supplies the
K-Agent semantic matrices reused elsewhere, but **it is not the 195/752 manuscript module network**.
Any reproducibility statement must name `runs/GSE63898/DEWR_result_main/` as the frozen network.
