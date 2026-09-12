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
| Figures 1, 2a, 2b, 3a-c | `supplementary/main_analysis/figures/make_figures.py` | reproduce from a clean clone; no licence-bound input |
| Supplementary Tables S1-S5 | `supplementary/main_analysis/supplementary_tables/` | the tables themselves are committed |
| Benchmark behind Figure 2 | `supplementary/benchmark/run_frozen_evaluation.py` | needs Reactome + Open Targets 26.06 |
| Ablation behind Figure 3 | `supplementary/ablation_sensitivity/`, `main_analysis/code/arms_config.py` | needs the frozen scenario bundles |
| Figure 5 | `supplementary/figures/figure5_cellcycle/build_final_figure5.py` | frozen GAT partition; module membership verified identical |
| Figures 4, 6, 7, 8 | `supplementary/figures/` | frozen GAT partition; need the GEO / TCGA matrices |
| Text-mining sensitivity | `supplementary/textmining_sensitivity/` | needs the STRING detailed file |
| K-Agent stage | `kmad/agents/k_agent/` | needs the literature corpus, alias map and BioBERT |

`main_analysis/figures/make_figures.py` reads only
`main_analysis/supplementary_tables/S3_*.tsv` and `S4_*.tsv`, both committed, and
writes Figures 1-3 as PDF, SVG and 300 dpi PNG. It is the figure path used for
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
  eight arms A0–A7 as `S4_arm_definitions.tsv`, with family B covering A6 versus
  A1–A5 and A7.
- ~~Results 3.1 carried pre-revision benchmark values.~~ Results 3.1 now reports
  109/258, 56/154 and 103/428, matching `S3_benchmark_counts.tsv`.

Still outstanding:

- **Partition totals.** `S3_benchmark_counts.tsv` records `genes_assigned = 193`
  for the HCC K-MAD partition. Three places in the draft still carry the
  superseded pre-GAT total of 191:
  - the Abstract — "191 genes formed 12 modules";
  - Results 3.3 — "Twelve retained modules assigned 191 genes, representing 97.9%
    of the final network and 31.6% of candidate…";
  - the Figure 4 caption — "(c) Twelve module sizes, totaling 191 assigned genes".

  Under the frozen partition these are 193 genes, 98.97% of the 195-node network
  and 31.9% of the 605 candidates. Results 3.5's within-module weight share is
  93.7%, not 93.2%.
- **Module identity.** Six of the twelve HCC modules change under the GAT
  partition. Results 3.3 still lists "ECM/fibrosis/invasion (21)" and
  "GH–IGF/JAK–STAT signaling (16)" as two modules, and still labels a 7-gene
  module "bile-acid/sterol transport". Confirm each label and size against the
  frozen membership before submission. The cell-cycle execution (28) and
  checkpoint regulation (6) modules are unchanged, so Results 3.4 and the
  survival result hold.

## Release checklist

- [x] pinned environment (`requirements.txt`)
- [x] annotated input and output schemas (`docs/OUTPUT_SCHEMA.md`)
- [x] resource provenance, licence status and checksums, with a verify mode
- [x] lightweight smoke example, accept and reject paths
- [x] expected outputs and a step-by-step tutorial
- [x] troubleshooting
- [x] self-contained test suite
- [x] scripts that reproduce the tables and figures (`supplementary/`, with a figure/table → script map)
- [x] Figures 1–3 regenerate from committed data on a clean clone
- [x] continuous integration runs the test suite and both smoke paths
- [ ] Abstract, Results 3.3 and the Figure 4 caption updated to 193 genes / 98.97%
- [ ] module labels in Results 3.3 confirmed against the frozen membership
- [ ] clean-environment end-to-end reproduction test for the licence-bound stages
- [ ] tagged release and archival DOI
