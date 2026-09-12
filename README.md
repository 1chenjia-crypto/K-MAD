# K-MAD

A knowledge-guided multi-agent framework for functional module discovery in
cancer protein–protein interaction networks.

K-MAD couples disease-context literature evidence with a high-confidence PPI
network: **K-Agent** derives semantic evidence, **node-priority selection**
extracts a topology-supported core subnetwork, **DEWR-Agent** reweights the
existing edges, **M-Agent** performs weighted Leiden community detection, and
**E-Agent** characterizes, names and evaluates the resulting modules. **MACP** is
an optional parameter-review interface and is not part of the chain.

The pipeline is a single forward pass. Nothing re-clusters on its own output.

## Quick start

No downloads needed for this — the smoke example ships its own toy gene-set
libraries.

```bash
pip install -r requirements.txt
python tests/test_e_agent.py                    # 30 checks

python -m kmad.e_agent.run \
    --modules examples/smoke/modules.csv \
    --edges   examples/smoke/edges.csv \
    --resource-dir examples/smoke/resources \
    --no-themes --out out/smoke
```

```
  modules   : 4, genes 27, graph 27 nodes
  qualifies : True  (4/4 modules, 5/5 criteria)
  action    : ACCEPT
  rules     : R6
```

Then try `examples/smoke/modules_oversplit.csv`, a deliberately shattered version
of the same network: it is rejected with `ADJUST_RESOLUTION_DOWN` and an advice
table naming the parameter and the direction. Those two runs are the contract.

`docs/TUTORIAL.md` walks from here to your own data.

## What E-Agent gives you

Four outputs, per run:

1. **Module definitions and names** — membership, size, internal edges, weighted
   density, conductance, plus an automatic name derived from the significant
   terms (BioBERT-embedded, clustered, mean-centred cosine) with secondary
   themes and an annotation-confidence label.
2. **Module evaluation** — significant terms, best adjusted p, database breadth,
   whether each module qualifies, and which of rules R1–R6 fired. The partition
   verdict uses five *absolute* criteria, so it does not move when the partition
   is rescaled.
3. **Parameter advice** — for every triggered rule: the affected modules, what it
   means, which parameter to inspect, and in which direction. Advisory only.
4. **A report** — `E_AGENT_REPORT.md`, plus `partition_verdict.json` and a
   `run_manifest.json` recording input checksums, backgrounds, every threshold
   and the environment.

Enrichment uses three databases — GO Biological Process, KEGG and MSigDB
Hallmark — with the complete gene union of each collection as that database's
background, hypergeometric testing, and Benjamini–Hochberg correction within each
module × database at FDR < 0.05. **Reactome is deliberately excluded** and
reserved for the standardized pathway-recovery benchmark, so that internal
characterization and external evaluation do not share an annotation source.

`docs/E_AGENT.md` is the full reference, including why there is no score-based
acceptance test.

## Repository layout

```
kmad/              THE FRAMEWORK
  agents/          K-Agent, node-priority, DEWR-Agent, M-Agent, E-Agent, MACP
                   as run for the manuscript
  e_agent/         the packaged E-Agent: config, enrichment, themes, topology,
                   evaluate, report, run
pipeline/          run_kmad.sh - the five-stage chain
examples/smoke/    synthetic fixture (accept + reject) with toy libraries
resources/         resource_manifest.tsv only - no third-party payloads
scripts/           download_resources.py (fetch and verify)
tests/             self-contained test suite
docs/              INSTALL, RESOURCES, TUTORIAL, OUTPUT_SCHEMA, E_AGENT,
                   TROUBLESHOOTING, REPRODUCTION

supplementary/     MANUSCRIPT REPRODUCTION CODE - not part of the framework
  main_analysis/   supplementary_tables/ (S1-S5) and figures/make_figures.py,
                   which regenerates Figures 1-3 from committed data
  benchmark/ ablation_sensitivity/ downstream/ textmining_sensitivity/ figures/
  FIGURE_TABLE_MAP.tsv   every figure and table -> script -> source statistics
  check_map.py     verifies every path in that map exists (run in CI)
```

`kmad/` is the tool. `supplementary/` is the code behind this paper's figures and
tables, kept separate; nothing in `kmad/` imports from it. See
`supplementary/README.md`.

### Which E-Agent is which

There are two, and they are not interchangeable:

- **`kmad/agents/e_agent/e_agent_characterization/`** is the **canonical**
  E-Agent — the code that produced the module characterization reported in the
  manuscript. It asserts the frozen partition (`frozen_guard.py`) and reads the
  original working-tree layout through `KMAD_PROJECT_ROOT`, so it needs the
  frozen run directories and the BioBERT checkpoint and will not run from a clean
  clone. This is the one to cite.
- **`kmad/e_agent/`** is the **packaged** E-Agent used by the quick start, the
  tutorial and the test suite. Same enrichment rules and the same three
  databases, but it takes any partition plus an edge list and runs offline, which
  is what makes the smoke example and CI possible.

Both are committed. `kmad/agents/` keeps its historical `from tools.…` imports so
the audited sources stay byte-identical to what produced the results; importing
`kmad.agents` installs a finder that maps those names onto their current
locations.

## Third-party resources

None are redistributed here; each carries its own terms.
`resources/resource_manifest.tsv` records provenance, version, licence status and
SHA-256 for every file, and

```bash
python scripts/download_resources.py --verify-only --dest resources
```

reports any mismatch rather than using the file silently. See
`docs/RESOURCES.md`.

## Reproduction

`docs/REPRODUCTION.md` maps outputs to scripts and states plainly what this
repository reproduces today and what remains a release task. In short: E-Agent
reproduces from a clean clone, including the significant-term counts reported for
the cell-cycle and checkpoint modules; the full figure and benchmark pipeline
does not yet, because its data dependencies are large and licence-bound.

## Requirements

Python ≥ 3.9 (tested on 3.11.5). `numpy`, `scipy`, `pandas` for the core;
`python-igraph` 0.11.6 and `leidenalg` 0.10.2 for module detection — those exact
versions produced the frozen partitions; `torch` and `transformers` only for
automatic naming, which `--no-themes` skips. No GPU is required anywhere.

## Citation

See `CITATION.cff`.

## Licence

MIT, see `LICENSE`. The licence covers this source code, not the third-party
resources it consumes.
