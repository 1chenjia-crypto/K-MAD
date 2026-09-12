# Tutorial

Four steps, from a clean clone to interpreting a report. Steps 1–2 need no
downloads at all.

## Step 1 — install and verify

```bash
pip install -r requirements.txt
python tests/test_e_agent.py
```

Expect `all 30 checks passed`.

## Step 2 — run the smoke example

A synthetic four-module network with toy gene-set libraries.

```bash
python -m kmad.e_agent.run \
    --modules examples/smoke/modules.csv \
    --edges examples/smoke/edges.csv \
    --resource-dir examples/smoke/resources \
    --no-themes --label smoke --out out/smoke
```

```
  modules   : 4, genes 27, graph 27 nodes
  qualifies : True  (4/4 modules, 5/5 criteria)
  action    : ACCEPT
  rules     : R6
```

R6 fires because module `S04` only has GO_BP support. It is an annotation-breadth
note, not a parameter problem — which is exactly what the advice table says.

Now run the deliberately over-split variant, where the same 27 genes are cut into
nine three-gene modules:

```bash
python -m kmad.e_agent.run \
    --modules examples/smoke/modules_oversplit.csv \
    --edges examples/smoke/edges.csv \
    --resource-dir examples/smoke/resources \
    --no-themes --label "smoke over-split" --out out/smoke_bad
```

```
  qualifies : False  (7/9 modules, 3/5 criteria)
  action    : ADJUST_RESOLUTION_DOWN
  rules     : R1, R5, R6
```

`out/smoke_bad/parameter_advice.tsv` now names R1 at partition scope with
`M-Agent Leiden resolution` → `decrease resolution (e.g. 1.5 -> 1.2 or 1.0)`,
and R5 against the two specific modules that carry no significant term.

That pair of runs is the whole contract: a sound partition is accepted, a broken
one is rejected with a named parameter and a direction.

## Step 3 — real gene-set libraries

```bash
python scripts/download_resources.py --enrichment --dest resources
python scripts/download_resources.py --verify-only --dest resources
```

For automatic naming, also place a BioBERT checkpoint in `resources/biobert/`
(see `docs/RESOURCES.md`), then drop `--no-themes`.

## Step 4 — your own partition

You need two CSVs.

`modules.csv` — columns `module_id`, `gene_symbol` (one row per gene;
`module_size` optional and ignored):

```
module_id,module_size,gene_symbol
M01,34,ADH1B
M01,34,ADH1C
```

`edges.csv` — columns `gene1`, `gene2`, `W_final`:

```
gene1,gene2,W_final
ADH1B,ADH1C,0.825500
```

`W_final` is the DEWR-reweighted edge weight. Any non-negative weight works; the
topology metrics are weighted, so an unweighted graph should use 1.0 throughout.

```bash
python -m kmad.e_agent.run \
    --modules modules.csv --edges edges.csv \
    --resource-dir resources --out out/mine --label "my run"
```

Gene symbols are upper-cased on read, so casing does not matter. Genes in the
partition but absent from the edge file are still counted in `n_genes` and
reported separately as `n_genes_in_graph`; nothing is silently dropped.

## Reading the report

`out/mine/E_AGENT_REPORT.md` has four sections matching the four deliverables:
definitions and names, evaluation with the criteria table, parameter advice, and
per-module detail.

Two habits worth keeping:

- **Names are literal ontology terms.** `auto_name_primary_theme` will say
  "Steroid Metabolic Process (GO:0008202)" where you would write
  "CYP/xenobiotic detoxification". Curate the short label yourself and put it in
  `curated_label`, or pass `--curated-labels`.
- **Do not act on the advice mechanically.** It is advisory by design. If you
  re-cluster on the strength of an ADJUST recommendation, you have tuned the
  resolution against a downstream readout and should say so.

## Optional: the advisory score

```bash
python -m kmad.e_agent.run ... --mode extended
```

This adds four columns to `module_evaluation.tsv`. They are min-max normalised
within the partition, so they rank modules but cannot be compared across runs or
thresholded. The verdict is unchanged by design, and the test suite asserts it.
`docs/E_AGENT.md` explains why.
