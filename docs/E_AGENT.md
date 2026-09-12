# E-Agent reference

E-Agent produces four things, in this order.

## 1. Module definitions and names

`module_definitions.tsv` — one row per module: members, size, genes present in
the graph, internal edges, weighted density, conductance, and the automatically
generated name.

Naming works from the significant terms. They are embedded with BioBERT (CLS),
clustered, and the best-adjusted-p term in the largest cluster becomes
`auto_name_primary_theme`; up to two non-redundant `secondary_themes` are also
reported, with `theme_score`, `coherence_margin` and `annotation_confidence`.

Three implementation points that matter, all established by audit:

- BioBERT CLS cosines sit in a narrow 0.88–0.93 band, so similarity is computed
  on **mean-centred** embeddings. Raw cosine separates nothing.
- The redundancy test between primary and secondary themes runs in the **same
  centred space**. On raw cosine every secondary theme looks redundant and the
  list comes back empty.
- Internal coherence is a **margin** (in-cluster mean minus out-of-cluster mean),
  not an absolute similarity, because a large theme necessarily has a lower
  absolute mean than a tight four-term cluster.

Automatic names are literal ontology terms. Concise manuscript labels are curated
by hand; put them in the `curated_label` column, or pass a
`module_id<TAB>label` file with `--curated-labels`.

## 2. Module evaluation

`module_evaluation.tsv` — per module: number of significant terms, best adjusted
p, how many of the three databases contributed, whether the module **qualifies**,
and which flags and rules fired.

A module qualifies on an absolute basis: it carries at least one term at
FDR < 0.05. A module below testable size that carries none is reported as
expected rather than as a defect.

The partition verdict uses five absolute criteria:

| criterion | why absolute |
|---|---|
| every module carries ≥1 term at FDR < 0.05 | evidence is present or it is not |
| ≥50% of modules annotated by ≥2 of the 3 databases | breadth, independent of scale |
| no over-split signature (R1) | partition shape |
| no under-split signature (R2) | partition shape |
| modules below testable size | reported, never disqualifying |

Breadth counts **databases contributing a significant term to the module**, not
databases inside the top theme cluster. GO_BP ships ~5,400 gene sets against
KEGG's 320 and Hallmark's 50, so the largest theme cluster is nearly always
GO_BP-only; requiring two databases inside it scored 0/12 on a partition where
11/12 modules genuinely had multi-database support.

### Why there is no score-based acceptance test

`--mode extended` adds `EnrichmentScore`, `TopologyScore`, `SemanticScore` and a
weighted `CompositeScore`. These are **min-max normalised within the partition**,
so they span 0…1 by construction — one module is always 0.0 and one is always
1.0, however good the partition is. An absolute threshold on such a quantity is
not meaningful. An early version used `composite >= 0.45` and declared a sound
12-module partition "2/12 high-confidence, adjust the resolution", which was an
artefact of the threshold and not a finding.

So the composite is a **ranking aid**, the verdict rests on the absolute criteria
above, and the test suite asserts that switching mode never changes the verdict.
`manuscript` mode omits the score entirely, because Methods 2.6 does not define
one.

## 3. Parameter advice

`parameter_advice.tsv` — one row per triggered rule, naming the affected modules,
what the rule means, which parameter to look at, and in which direction.

| rule | meaning | parameter | direction |
|---|---|---|---|
| R1 | many small modules, mostly unenriched — over-split | M-Agent Leiden resolution | decrease (1.5 → 1.2 / 1.0) |
| R2 | one module holds a large share and its theme is heterogeneous — under-split | M-Agent Leiden resolution | increase (1.5 → 1.8 / 2.0) |
| R3 | strong topology, weak disease-context annotation | K-Agent semantic weight / DEWR `eta_prior_semantic` | raise the semantic contribution |
| R4 | strong annotation, weak topology | DEWR `lambda_topo` / `topk` / `threshold` | raise the topological contribution |
| R5 | no term at FDR < 0.05 in any database | M-Agent min module size | check testable size first |
| R6 | primary theme rests on a single database | none — breadth, not a parameter | report lower confidence |

R1 and R2 are partition-level; R3–R6 are per module.

**Every row is advisory.** `binding` is hard-coded to `advisory_only`, nothing in
this package consumes the advice, and no stage is re-run. That is deliberate: the
primary analysis is a single forward pass, and an automatic feedback loop would
invite the question of whether the resolution was tuned to the result.

## 4. The report

`E_AGENT_REPORT.md` — the four sections above in readable form, plus per-module
detail with top terms and full membership. `partition_verdict.json` and
`run_manifest.json` carry the same content machine-readably; the manifest records
input checksums, GMT checksums, background sizes, every threshold and the
environment.

## Usage

```bash
python -m kmad.e_agent.run \
    --modules   run/modules.csv \
    --edges     run/dewr_edges.csv \
    --resource-dir resources \
    --out       run/e_agent \
    --label     "HCC r1.5 seed42"
```

| flag | effect |
|---|---|
| `--mode manuscript` | default; Methods 2.6 behaviour, no composite score |
| `--mode extended` | adds the advisory composite score |
| `--no-themes` | skip BioBERT; no torch needed |
| `--universe-mode candidate_set` | sensitivity background; needs `--candidate-set` |
| `--curated-labels FILE` | fill `curated_label` from `module_id<TAB>label` |

`--modules` needs columns `module_id` and `gene_symbol`; `--edges` needs
`gene1`, `gene2`, `W_final`. Anything else is rejected with a message naming the
missing columns.
