# E-Agent functional characterization

A reproducible, **descriptive** component that characterizes the frozen K-MAD
primary partition (12 modules / 191 genes, Leiden resolution 1.5).

## What it does

| Stage | Output |
| --- | --- |
| A. Functional enrichment | GO BP / KEGG / Hallmark, hypergeometric + Benjamini-Hochberg, over the frozen 605-gene HCC candidate universe. Only FDR < 0.05 terms are emitted; an empty result is written as `none (FDR<0.05)`. |
| B. Theme generation | Significant terms are pooled across the three databases, embedded with the local BioBERT checkpoint, clustered, and scored into `primary_theme` / `secondary_themes` / `theme_score` / `annotation_confidence`. |
| C. Diagnostics | Rules R1-R6, all `recommendation_only`. |
| D. Reports | Per-module JSON + Markdown, a module summary TSV, a manual-vs-auto concordance table and a partition-level summary. |
| E. Frozen guard | Assertions plus an audit record proving the partition was untouched. |
| F. Manifest | Inputs, hashes, database versions, method, correction, thresholds, weights, embedding model, seeds, environment. |

## What it never does

Re-run M-Agent, select or score a "better" partition, drop / filter / reorder a
module, use Reactome, adjust a parameter, or contact an external service.
`theme_score` ranks annotation themes *inside* a module; it is not a module
validity or confidence measure.

## Running it

```bash
cd ${KMAD_PROJECT_ROOT}
PYTHONHASHSEED=0 TRANSFORMERS_OFFLINE=1 \
PYTHONPATH=KMAP_multiagent:e_agent_characterization \
<python-env> \
    e_agent_characterization/run_characterization.py
```

`venv_organoid` is the only local interpreter carrying torch + transformers +
scipy together, which the BioBERT encoder needs.

Tests (add `--fast` to skip the bit-identical re-run check):

```bash
PYTHONHASHSEED=0 TRANSFORMERS_OFFLINE=1 \
PYTHONPATH=KMAP_multiagent:e_agent_characterization \
<python-env> \
    e_agent_characterization/tests/test_characterization.py
```

## Layout

```
config.py            every threshold, weight, path and seed
frozen_guard.py      frozen-partition assertions, id crosswalk, audit record
enrichment.py        hypergeometric + BH over the frozen universe
themes.py            embedding, clustering, scoring, labelling
diagnostics.py       R1-R6, descriptive only
reports.py           JSON / TSV / Markdown writers, concordance
manifest.py          run manifest
run_characterization.py
tests/test_characterization.py
```

Outputs land under `agent_protein/results/e_agent/{enrichment,themes,diagnostics,reports,manifest}/`.
