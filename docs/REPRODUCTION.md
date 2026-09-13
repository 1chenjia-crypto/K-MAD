# Reproduction status

Reviewers asked for a mapping from every figure and table to the script and
source statistics that produce it. This page is that mapping, and it states
plainly which rows are covered by this repository today and which are not. It is
not a claim that the whole revision reproduces from a clean clone.

## Covered here

| output | script | inputs | notes |
|---|---|---|---|
| E-Agent module definitions, names, evaluation, advice, report | `python -m kmad.e_agent.run` | partition CSV + DEWR edge CSV + three GMTs | the four files in `docs/OUTPUT_SCHEMA.md` |
| Smoke fixture, accept path | `tests/test_e_agent.py`, `examples/smoke/modules.csv` | bundled | no download, no torch |
| Smoke fixture, reject path with parameter advice | `examples/smoke/modules_oversplit.csv` | bundled | R1 → lower the resolution |
| Per-database ORA backgrounds (14,697 / 8,078 / 4,383) | `kmad/e_agent/enrichment.py` | GMTs | asserted in the tests |
| Resource provenance, licence status, checksums | `resources/resource_manifest.tsv`, `scripts/download_resources.py --verify-only` | — | verifies, does not redistribute |

### Verified against the manuscript

Running E-Agent in default (`manuscript`) mode on the frozen HCC partition
reproduces the significant-term counts reported in Results 3.4 exactly:
**113** terms for the cell-cycle execution module (28 genes) and **95** for the
checkpoint-regulation module (6 genes).

That match depends on applying **no gene-set size bound**, which is the default
here because Methods 2.6 states none. If you set `KMAD_MIN_GENE_SET=5` and
`KMAD_MAX_GENE_SET=500` the counts become 111 and 94. Methods 2.6 should state
the bound explicitly one way or the other.

## Reproduction code for the figures and tables

`supplementary/` holds the analysis and figure code for this paper, kept separate
from `kmad/` so the root stays a usable tool. `supplementary/FIGURE_TABLE_MAP.tsv`
maps every figure and table to its script and its source statistics, with a
status column; `supplementary/README.md` explains the layout.

| output | script | status |
|---|---|---|
| Figures 2a, 2b, 3a-c | `supplementary/main_analysis/figures/make_figures.py` | reproduce from a clean clone; no licence-bound input |
| Figure 1 schematic | `supplementary/main_analysis/figures/make_figures.py` | draws a plain-flowchart rendering of the workflow; the submitted Figure 1 is a separately designed schematic and is not regenerated here |
| Supplementary Tables S1-S5 | `supplementary/main_analysis/supplementary_tables/` | the tables themselves are committed |
| Benchmark behind Figure 2 | `supplementary/benchmark/run_frozen_evaluation.py` | needs Reactome + Open Targets 26.06 |
| Ablation behind Figure 3 | `supplementary/ablation_sensitivity/`, `main_analysis/code/arms_config.py` | needs the frozen scenario bundles |
| Figure 5 | `supplementary/figures/figure5_cellcycle/build_final_figure5.py` | frozen GAT partition; module membership verified identical |
| Figures 4, 6, 7, 8 | `supplementary/figures/` | frozen GAT partition; need the GEO / TCGA matrices |
| Text-mining sensitivity | `supplementary/textmining_sensitivity/` | needs the STRING detailed file |
| K-Agent stage | `kmad/agents/k_agent/` | needs the literature corpus, alias map and BioBERT |

`main_analysis/figures/make_figures.py` reads only
`main_analysis/supplementary_tables/S3_*.tsv` and `S4_*.tsv`, both committed, and
writes Figures 2-3 as PDF, SVG and 300 dpi PNG, matching the submitted layout. It
also emits a plain schematic for Figure 1, which is not the submitted artwork. It
is the figure path used for
the manuscript; `main_analysis/code/` holds the upstream analysis that produces
those tables and needs the licence-bound inputs.

Every Python file under `supplementary/` parses and none contains a
machine-specific path: paths come from `KMAD_PROJECT_ROOT`. That is not the same
as an end-to-end reproduction test on a clean machine, which is still
outstanding.

Data is not committed. It is roughly 1.1 GB and much of it is licence-bound;
`supplementary/README.md` lists what each analysis needs and where to obtain it.

## Known inconsistencies in the current draft

Recorded here so that a reader comparing repository output against the
manuscript is not misled. These are manuscript-side items, not code defects.

Resolved in the current draft, kept here as a record:

- ~~Methods denied that the primary workflow used trained graph-attention
  propagation.~~ The Methods no longer contain that statement.
- ~~Results 3.2 described seven arms A0–A6.~~ Results 3.2 now describes the same
  eight arms A0–A7 as `S4_arm_definitions.tsv`.
- ~~Results 3.1 carried pre-revision benchmark values.~~ Results 3.1 now reports
  109/258, 56/154 and 103/428, matching `S3_benchmark_counts.tsv`.

## Component-arm convention

`A6` is the no-GAT variant, which substitutes raw K-Agent embeddings for the
GAT-refined ones. `A7` is the complete framework, Full K-MAD. The two comparison
families are:

| family | comparison | count per disease |
|---|---|---|
| A (`qA`) | A1–A7 versus A0 | 7 |
| B (`qB`) | A7 Full K-MAD versus A1–A6 | 6 |

The identifiers were swapped once during revision. The rename was made at the
arm-id level throughout the current analysis; `supplementary/check_arms.py`
asserts the ids, both family reference arms and the frozen counts, and CI runs
it. Renaming only the display labels would have left every positional
label-to-row mapping pointing at the wrong arm without failing.


## Release checklist

- [x] pinned environment (`requirements.txt`)
- [x] annotated input and output schemas (`docs/OUTPUT_SCHEMA.md`)
- [x] resource provenance, licence status and checksums, with a verify mode
- [x] lightweight smoke example, accept and reject paths
- [x] expected outputs and a step-by-step tutorial
- [x] troubleshooting
- [x] self-contained test suite
- [x] scripts that reproduce the tables and figures (`supplementary/`, with a figure/table → script map)
- [x] Figures 2–3 regenerate from committed data on a clean clone and match the submitted layout
- [x] continuous integration runs the test suite and both smoke paths
- [ ] clean-environment end-to-end reproduction test for the licence-bound stages
- [ ] tagged release and archival DOI
