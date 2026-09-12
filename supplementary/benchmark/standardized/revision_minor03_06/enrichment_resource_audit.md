# BIB-26-1116 — Reviewer 2, Minor Comment 6
## Enrichment resource and procedure audit (read-only reproducibility recovery)

**Read-only audit. No enrichment was rerun. No GMT was re-downloaded or replaced with a current
release. Manuscript and response letter unmodified.**

Evidence grades as in `string_resource_audit.md` (A = frozen file/code/manifest, B = recomputed
read-only here, C = filesystem metadata only, NR = not recoverable).

---

## 0. The single most important structural finding

**Three different enrichment engines exist in the frozen records, with three different backgrounds.**
They must not be described as one procedure:

| # | Engine | Where it is used | Background |
|---|---|---|---|
| **E1** | `gseapy.enrichr()` — **Enrichr web API** | Internal characterization: module functional labels, the GO/KEGG/Hallmark bar and bubble figures | **Enrichr's own internal background** (~20 k genes); user background not supplied |
| **E2** | local GMT + `scipy.stats.hypergeom` | Revision-time quantitative internal analyses (revision_c5 enrichment specificity) | **the 605-gene DE candidate universe** |
| **E3** | local GMT + `scipy.stats.hypergeom` | External standardized Reactome benchmark (`final_adapted_corepeel`) | **full Reactome-annotated human universe, 10,488 genes** |

E1 and E2 answer the same biological question with backgrounds differing by ~33×, and therefore give
different P values for the same module and the same term. This is verified, not conjectured — see §2.4.

---

## 1. Resource files

All four GMT files are byte-identical across the three resource trees
(`KMAP/`, `KMAP_multiagent/`, `kmad_github/KMAD/`) — single provenance, verified by md5 (Grade B).
The **earliest** copies are in `KMAP/resources/enrichment_db/`; those mtimes are the download times.

| Library | File | Terms | md5 (prefix) | Earliest mtime (= download, Grade C) |
|---|---|---:|---|---|
| GO Biological Process | `GO_Biological_Process_2023.gmt` | 5,406 | `03828ee68227…` | **2026-04-12 17:02:42** |
| KEGG | `KEGG_2021_Human.gmt` | 320 | `c087e66a8a7d…` | **2026-04-12 17:02:48** |
| Reactome | `Reactome_2022.gmt` | 1,816 | `02eb0484364b…` | **2026-04-12 17:02:53** |
| MSigDB Hallmark | `MSigDB_Hallmark_2020.gmt` | 49 | `a07e95068073…` | **2026-04-24 15:28:18** |

### Where they came from — Grade A

**All four are Enrichr gene-set libraries, not primary-source downloads from GO / KEGG / Reactome /
MSigDB.** This is the decisive provenance fact and must be stated plainly in the response.

- GO BP, KEGG, Reactome: `KMAP/resources/enrichment_db/download_enrichment_db.py`, which calls
  `gseapy.get_library(name=lib, organism="Human")` for the three library names above and writes GMT
  with a placeholder `"NA"` description column.
- Hallmark: a **separate** script `download_hallmarker.py` (mtime 2026-04-24 15:28:14), which fetches
  `https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=MSigDB_Hallmark_2020`
  directly by URL. Hallmark is **not** in the other script's library list, and its GMT has an empty
  (not `"NA"`) description field — an independent corroboration that it came by a different route.

## 2. Per-resource audit

### 2.1 Common to all four

| Item | Value | Grade |
|---|---|---|
| Organism | Human (`organism="Human"`; `KEGG_2021_Human`; STRING/expression space is human throughout) | A |
| Gene identifier type | **gene symbols**, upper-cased and de-duplicated at GMT write time (`str(g).strip().upper()`, `sorted(set(genes))`) | A |
| Enrichment method | **over-representation analysis (ORA)** in every engine; no GSEA, no ranked/permutation method anywhere | A |
| Statistical test | **Fisher exact / hypergeometric** (Enrichr uses Fisher exact; E2/E3 use `hypergeom.sf(x-1, M, K, N)`, the one-sided upper-tail hypergeometric — algebraically the one-sided Fisher exact test) | A |
| Multiple-testing correction | **Benjamini–Hochberg** in all engines | A |

### 2.2 Exact release / version, and access date

| Resource | Version string recovered | Grade | Underlying primary-source release | Access date |
|---|---|---|---|---|
| GO BP | Enrichr library **`GO_Biological_Process_2023`** | A | **NR** — the Enrichr library name pins the year label only; the underlying GO release (e.g. a specific `go-basic.obo` date) is not recorded in the GMT, which carries no version header | **2026-04-12** (file mtime, Grade C) |
| KEGG | Enrichr library **`KEGG_2021_Human`** | A | **NR** — same reasoning; no KEGG release number recorded | **2026-04-12** (Grade C) |
| Hallmark | Enrichr library **`MSigDB_Hallmark_2020`** | A | **NR** — MSigDB major.minor version (e.g. v7.x) not recorded | **2026-04-24** (Grade C) |
| Reactome | Enrichr library **`Reactome_2022`** | A | **NR** — Reactome release number (e.g. V80) not recorded | **2026-04-12** (Grade C) |

**No GMT file contains a version header, and no download log records an Enrichr snapshot date.** The
mtimes above are the strongest available evidence and are Grade C: they date the *local file
creation*, which for a script-written download equals the download instant, but this is inference
from filesystem metadata, not a recorded access date. They must be reported as
"downloaded on or before <date>", never as a curated database release.

### 2.3 INTERNAL CHARACTERIZATION — GO BP, KEGG, MSigDB Hallmark (engine E1)

Frozen code: `runs/GSE63898/DEWR_result_main/leiden/run_module_enrichment_validation.py`
(md5 `cf6adf2d9e66…`), config `.../resolution_1_5/module_validation_step1/step1_enrichment_config.json`.

```python
enr = gp.enrichr(gene_list=genes, gene_sets=lib_name,
                 organism="Human", outdir=None, cutoff=1.0)
```

| Item | Value | Grade |
|---|---|---|
| Engine | Enrichr web API via gseapy; libraries requested **by name**, so the **local GMT files were not used for these results** | A |
| **Background / universe** | **Enrichr's own internal background** — no `background=` argument is passed. Not the 605 DE candidates, not the 195 network nodes, not a user-defined universe | A |
| minGSSize / maxGSSize | **none** — no gene-set size limit is set anywhere | A |
| Minimum overlap | **none explicitly**; Enrichr returns only terms with ≥ 1 overlapping gene | A |
| Module inclusion rule | modules with < 3 genes are skipped (`if len(genes) < 3: return {}`) | A |
| Raw P procedure | Fisher exact test computed server-side by Enrichr | A |
| Multiple-testing correction | BH, computed server-side by Enrichr | A |
| **Correction scope** | **per module × per library** — one Enrichr query = one module against one library; BH runs across the terms of that one library only. **Not across modules, not pooled across libraries, not global** | A |
| Significance cutoff | `ADJ_P_CUTOFF = 0.05` applied *downstream* when summarising; `cutoff=1.0` at query time, so full result tables were retained | A |
| Reported gene counts | Enrichr `Overlap` column, formatted `k/K` (e.g. `13/92` = 13 module genes overlapping a 92-gene term); module size recorded separately as `Num_Genes` | A |
| **Enrichment ratio** | **Enrichr's `Odds Ratio`** (and `Combined Score`) are carried through into the frozen result tables. **However, the figures do not plot an enrichment ratio at all** — the bar/bubble scripts plot `neglog10_adjP = -log10(Adjusted_P_value)` for colour/length and use `Overlap` only as a label. So no fold-enrichment or gene-ratio statistic underlies the published internal-characterization figures | A |
| gseapy version | **NR** — gseapy is not installed in any accessible environment; `kmad_github/requirements.txt` records only `gseapy>=1.1` | A/NR |

Outputs: `.../module_validation_step1/enrichment_results/<module>/<module>_{GO_BP,KEGG,Reactome,Hallmark}.csv`,
summarised in `module_enrichment_summary.csv` and `module_functional_labels.csv` (top 10 terms per
library per module, `TOP_N_TERMS_TO_KEEP = 10`).

Note: **Reactome was also queried through E1**, but those E1-Reactome results are internal
characterization only. The formal external Reactome benchmark is E3 (§2.5) and is a different
procedure with a different background. The revision-time convention explicitly excludes Reactome
from internal specificity evaluation to avoid circularity
(`revision_c5/functional_sublayer_manifest.json`: `"reactome_excluded_from_internal_specificity": true`).

### 2.4 Revision-time internal quantitative analysis (engine E2)

Source: `bib-kmad/benchmark/revision_c5/enrichment_specificity_size_matched.tsv`, declared column
`background_gene_count = 605`, `databases = GO_BP;KEGG;Hallmark`.

**Verified read-only during this audit (Grade B).** For `seed42_r1_5_module_01` and KEGG
"Metabolism of xenobiotics by cytochrome P450", recomputing
`hypergeom.sf(x-1, M, K, N)` with **M = 605** (DE candidate universe), K = 18, N = 30, x = 15 gives
raw P = 3.443699 × 10⁻¹⁹; the file's reported `observed_min_adjusted_p` = 9.57348316772 × 10⁻¹⁷ is
exactly 278.000000000024 × that value. The background is therefore confirmed to be the
**605-gene DE candidate universe**, and BH was applied.

The same term under E1 (Enrichr background) has `Adjusted_P_value = 6.76 × 10⁻²⁸` with the same
overlap 15 — a ~10¹¹ difference driven entirely by the background choice. **This divergence must be
disclosed; the two numbers are not interchangeable.**

| Item | Value | Grade |
|---|---|---|
| Background | 605 DE candidate genes | B (exactly verified) |
| Test | one-sided hypergeometric | B |
| Correction | BH | B |
| **Correction scope** | **NR.** The observed BH factor of 278 does not match any term-eligibility rule reconstructible from the frozen GMT files (overlap ≥ 1 pooled over the three libraries gives 141; |term ∩ background| ≥ 1 gives 3,068; ≥ 3 gives 1,143; ≥ 5 gives 596; ≥ 10 gives 183). The generating script was **not persisted** | NR |
| Generating script | **NR** — `revision_c4/` and `revision_c5/` have manifests and outputs but no `_run_*.py` | A (absence verified) |

### 2.5 EXTERNAL STANDARDIZED BENCHMARK — Reactome (engine E3)

Frozen code: `bib-kmad/benchmark/_run_final_benchmark.py` (+ `_run_reactome_full_universe.py`,
`_pathway_level_evaluator.py`), frozen outputs `bib-kmad/benchmark/final_adapted_corepeel/`.

| Item | Value | Grade |
|---|---|---|
| Resource | Enrichr library `Reactome_2022`, local GMT `KMAP/resources/enrichment_db/Reactome_2022.gmt`, 1,816 terms | A |
| Access date | 2026-04-12 (Grade C); Reactome release number **NR** | A/NR |
| Organism | Human | A |
| Identifier type | gene symbols, upper-cased | A |
| Method | module-wise ORA | A |
| Test | `hypergeom.sf(ov - 1, NU, len(pwU), len(M))` — one-sided hypergeometric | A |
| **Background / universe** | **full Reactome-annotated human universe, |U| = 10,488 genes** (ReactomePA/DOSE default) | A |
| minGSSize | **10** (on \|P ∩ U\|) | A |
| maxGSSize | **500** (on \|P ∩ U\|) | A |
| Eligible pathways | terms passing the size filter, evaluated per module | A |
| Minimum overlap | **≥ 1** gene from (M ∩ U) — pathways with zero overlap are not tested | A |
| Correction | BH | A |
| **Correction scope** | **per module** — BH within that module's tested pathways; `padj < 0.05` → significant | A |
| Aggregation | **method-level union / deduplication** of significant pathways across the method's modules | A |
| Formal metric | **unique pathway-level**: `unique_supported_pathways` (Core&Peel-style absolute count), with `supported_fraction = supported / significant` as an added scale-normalising supplementary metric | A |
| Support rule | a unique significant pathway is disease-supported if the **full pathway gene set** contains ≥ 2 Open Targets high-confidence reference genes | A |
| Sensitivity backgrounds | DE candidate and PPI-eligible universes — **sensitivity only, not primary** | A |
| Software | python 3.6.8, numpy 1.16.6, pandas 0.24.1 | A |

## 3. Redundant-term handling

**No formal redundancy reduction was implemented anywhere in the frozen code — Grade A (verified by
exhaustive search).**

- No `clusterProfiler::simplify`, no `GOSemSim`, no `rrvgo`, no REVIGO, no semantic-similarity term
  clustering, no parent/child GO pruning, no `gofilter`, no term-level greedy set cover.
  (The only `simplify()` calls in the workspace are `igraph.Graph.simplify(combine_edges=max)` for
  multi-edge collapse in the network layer, and `stringr::str_split(..., simplify=TRUE)` — both
  unrelated to enrichment terms.)
- What **does** exist, and must be described as what it is:
  - **Visual/representative-term summarization.** `TOP_N_TERMS_TO_KEEP = 10` per library per module,
    and the figure scripts assign terms to hand-written display themes (e.g. `THEME_ORDER =
    ["Xenobiotic metabolism", "Drug metabolism", "Biological oxidations", …]`). This is a manual
    presentation grouping for plotting, applied **after** enrichment, and it changes no P value.
  - **Post-hoc redundancy *measurement*, not filtering.**
    `revision_c5/functional_sublayer_term_redundancy.tsv` reports significant-term Jaccard,
    underlying gene-set Jaccard and enriched-overlap-gene Jaccard **between two modules**;
    `bib-kmad/new_baseline/scripts/run_functional_resolution_evaluator.py` computes a between-module
    `Unique_Term_Ratio` and a token-Jaccard redundancy rate. Both quantify redundancy; neither
    removes any term from any result.
- The external Reactome benchmark's `unique`/dedup step is a **method-level union of significant
  pathways across modules** (so the same pathway is counted once per method). It is deduplication of
  repeated hits, **not** semantic redundancy reduction between distinct related pathways.

**Response wording must therefore say: no formal redundancy-reduction algorithm was applied; term
lists were summarised for display only.**

## 4. Frozen convention confirmation (task section C)

| Required convention | Confirmed? | Evidence |
|---|---|---|
| Full Reactome-annotated human universe | **Yes**, \|U\| = 10,488 | `reactome_full_universe/manifest.json`, `_run_final_benchmark.py` docstring line 11 |
| minGSSize = 10 | **Yes** | `_run_final_benchmark.py` line 12; `final_adapted_corepeel/manifest.json` |
| maxGSSize = 500 | **Yes** | same |
| module-wise ORA | **Yes** | `_run_final_benchmark.py` lines 13–14, 52 |
| BH separately per module | **Yes** | line 69, `padj = bh([p for _, p in tested])` inside the per-module loop |
| method-level union / deduplication | **Yes** | line 75, `unique_sig = set(sig_terms)` |
| unique pathway-level formal metric | **Yes** | `unique_supported_pathways` (primary, absolute count); `supported_fraction` supplementary |

### Historical conventions flagged and EXCLUDED

1. **DE-candidate-background, full-grid-BH evaluator** — `bib-kmad/benchmark/_pathway_level_evaluator.py`.
   Background = scenario DE candidate universe; **BH scope = every (module × eligible pathway) pair
   within a method** (not per module); `min_size=3`, `max_size=100`. This produced the figures
   **HCC 113/151 and Cirrhosis 69/151**. `final_adapted_corepeel/manifest.json` states verbatim that
   it *"supersedes earlier DE-background/full-grid-BH numbers (e.g. HCC 113/151), which were
   intermediate"*. **Excluded — do not cite 113/151 or 69/151.**
2. **`reactome_full_universe/` intermediate** — swapped only the universe to 10,488 while
   deliberately keeping full-grid BH, to isolate one variable. Its own manifest records the caveat.
   **Excluded as a formal result; it is a controlled intermediate.**
3. **E1 Enrichr-Reactome results** inside `module_validation_step1/` — internal characterization
   only, Enrichr background, per-module-per-library BH. **Not the benchmark; must not be mixed with
   E3 numbers.**

## 5. Summary of what is NOT recoverable

| Item | Status |
|---|---|
| STRING download/access date | **not recoverable from frozen records** |
| GO release underlying `GO_Biological_Process_2023` | **not recoverable from frozen records** |
| KEGG release underlying `KEGG_2021_Human` | **not recoverable from frozen records** |
| MSigDB version underlying `MSigDB_Hallmark_2020` | **not recoverable from frozen records** |
| Reactome release underlying `Reactome_2022` | **not recoverable from frozen records** |
| Enrichr snapshot date (as opposed to local file mtime) | **not recoverable from frozen records** |
| gseapy version used for the Enrichr queries | **not recoverable from frozen records** (`>=1.1` only) |
| BH family definition for the revision_c5 internal specificity analysis | **not recoverable from frozen records** (script not persisted) |
| Generating scripts for `revision_c4/` and `revision_c5/` | **not recoverable** (manifests and outputs only) |
