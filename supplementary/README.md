# Supplementary — manuscript reproduction code

**This directory is not part of the K-MAD framework.** It holds the analysis and
figure code that accompanies the manuscript, kept separate so the repository root
stays a usable tool.

- the tool → `kmad/`, documented in the root `README.md` and `docs/`
- this paper's analyses → here

Nothing in `kmad/` imports anything from this directory, and the root test suite
does not touch it.

## What is here

| directory | produces | files |
|---|---|---|
| `benchmark/` | standardized cross-disease pathway-recovery benchmark (Figure 2) | evaluator, baselines, Open Targets reference construction |
| `ablation_sensitivity/` | component arms and sensitivity analyses (Figure 3) | arm runners, matched-node-set check |
| `downstream/` | expression, network, external replication, survival (Figures 4–8) | GSE63898, GSE25097, TCGA-LIHC analyses |
| `main_analysis/supplementary_tables/` | Supplementary Tables S1–S5 as published | the statistics the manuscript cites |
| `main_analysis/figures/` | **Figures 1–3, from committed data** | `make_figures.py` + `source_data/` |
| `main_analysis/code/` | the upstream analysis that produces those tables | `run_main_analysis.py`, `stats_main.py`, `arms_config.py` |
| `textmining_sensitivity/` | STRING text-mining channel sensitivity | channel recombination + branch runner |
| `figures/` | Figure 4–8 generation | per-figure directories |

`FIGURE_TABLE_MAP.tsv` maps **every figure and table to its script and its source
statistics**, with a status column. Read it before running anything: several rows
are marked `needs licence-bound data`, and the map says which.
`check_map.py` verifies that every path the map cites exists; CI runs it.

Figures 1–3 need no downloads at all:

```bash
cd supplementary/main_analysis/figures && python make_figures.py
```

Two naming schemes coexist and are easy to confuse.
`main_analysis/supplementary_tables/` holds **S1–S5 as numbered in the
manuscript**. `main_analysis/code/` writes its own intermediate `T*`/`S*`/`E*`
tables into `main_analysis/tables/` when it is run with the licence-bound inputs;
that directory is a run output and is not committed.

## Data is not included

Only code, documentation and the small statistical tables are committed here.
The underlying data is roughly 1.1 GB and much of it is licence-bound:

| needed for | resource | where to get it |
|---|---|---|
| benchmark | Reactome gene sets; Open Targets release 26.06 | Reactome; Open Targets Platform |
| network construction | STRING v12.0 detailed, Homo sapiens | STRING (CC BY 4.0) |
| discovery and replication | GSE63898, GSE25097, GSE20916, GSE3189 | NCBI GEO |
| survival | TCGA-LIHC clinical and expression | GDC |
| theme generation | BioBERT checkpoint | the model publisher |

See the root `docs/RESOURCES.md` and `resources/resource_manifest.tsv`, which
carry provenance, licence status and SHA-256 for each.

## Running it

Scripts take their root from an environment variable rather than a hard-coded
path:

```bash
export KMAD_PROJECT_ROOT=/path/to/your/data/root
python supplementary/main_analysis/code/run_main_analysis.py
```

Absolute paths were rewritten during packaging; every Python file here parses,
and no file contains a machine-specific path. That is not the same as an
end-to-end reproduction test, which is still outstanding — see
`docs/REPRODUCTION.md`.

## Status of the figure set

The frozen primary pipeline is the GAT build. Figures 2 and 3 correspond to it.
Figures 4c–4e, 6, 7 and 8a were generated from the earlier pre-GAT partition and
are marked `REGENERATE` in `FIGURE_TABLE_MAP.tsv`. Concretely, the GAT partition
assigns **193 of 195** genes to 12 modules where the earlier one assigned 191,
the ECM/fibrosis and GH–IGF/JAK–STAT modules merge into one 32-gene module, the
7-gene bile-acid module retains its size but loses all four bile-acid genes, and
a new 4-gene module appears. The cell-cycle execution (28) and checkpoint
regulation (6) modules are unchanged, so Figure 5 and the unadjusted survival
statistics are unaffected.

This is recorded here rather than left implicit, so that anyone comparing the
committed figure scripts against the manuscript can see which rows are pending.
