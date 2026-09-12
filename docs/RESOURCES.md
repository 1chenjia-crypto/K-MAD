# Resources

`resources/resource_manifest.tsv` is the authority: 15 rows, each with provenance,
licence status, size, SHA-256 and how to obtain it. Verify at any time:

```bash
python scripts/download_resources.py --verify-only --dest resources
```

A mismatch is reported rather than silently accepted, because an upstream update
changes results.

## Committed with this repository (8 files, 2.4 MB)

These are the project's own resources and are present after cloning.

| resource | what it is |
|---|---|
| `concept_db/pathway_terms.txt` | canonical pathway-name dictionary, 3,218 terms, used by K-Agent concept matching |
| `concept_db/process_terms.txt` | canonical biological-process names, 24,546 terms |
| `concept_db/concept_synonym_map.json` | hand-curated synonym map |
| `mygene_local/gene_alias_map.json.gz` | alias → standard symbol, 261,761 entries |
| `metadata/resource_version.json` | resource-pack version and file registry |
| `enrichment_db/enrichment_manifest.json` | gene-set library manifest |
| `enrichment_db/download_*.py` | the two library fetchers |

The alias map ships as **gzipped JSON, not a pickle**. Unpickling executes
arbitrary code, which is not an acceptable property for a file a public
repository asks users to load. The loader still accepts a `.pkl` so existing
local resource packs keep working.

The process-name dictionary derives from Gene Ontology term names (GO is
CC BY 4.0) and the alias map from MyGene.info; attribute both when reusing them.

## Not committed — obtain separately (7 items)

Three of these exceed GitHub's 100 MB per-file limit and could not be committed
even if their licences allowed it.

| resource | size | why not committed |
|---|---|---|
| `literature_db/Tumor.pubmed.abstract.txt` | 5.8 GB | over the file limit; it is a PubMed dump containing author names and contact details, so it is not ours to redistribute |
| `models/biobert-model/` | 416 MB | over the file limit; obtain from the model publisher |
| `string_db/human_string_all.tsv` | 216 MB | over the file limit; download from STRING (CC BY 4.0) |
| `enrichment_db/*.gmt` (4 files) | 2.3 MB | Enrichr / MSigDB / KEGG / Reactome terms apply |

### Gene-set libraries — needed by E-Agent

| database | sets | background genes |
|---|---:|---:|
| GO Biological Process | 5,406 | 14,697 |
| KEGG | 320 | 8,078 |
| MSigDB Hallmark | 50 | 4,383 |

```bash
python scripts/download_resources.py --enrichment --dest resources
python scripts/download_resources.py --verify-only --dest resources
```

Enrichr serves the current build of each library, so a future download may not
match the recorded checksums; if so, record the new checksums with the date
rather than assuming the files are interchangeable. The three backgrounds differ
by design — each database's background is the complete gene union of that
collection.

**Reactome is fetched but never used by E-Agent.** It is reserved for the
standardized pathway-recovery benchmark. Sharing an annotation source between
internal characterization and external evaluation would make the two circular.

### BioBERT — only for automatic naming

Place `config.json`, `vocab.txt` and `pytorch_model.bin` under
`resources/models/biobert-model/`. A different checkpoint changes the generated
theme labels, so record which one you used. Skip entirely with `--no-themes`.

### STRING v12.0 — only to build a candidate network from scratch

Homo sapiens (9606). Not needed to run E-Agent on an existing partition.

`protein.links.full` is **not** part of this workflow. Only the detailed file is
used, in which each evidence channel already merges direct and
homology-transferred evidence; separating those two is therefore not possible
here, and the text-mining sensitivity analysis is documented with that limit
stated.

### Literature corpus — only for K-Agent stage 1

Rebuild it from PubMed for your own disease context; the format is one record per
line with `PMID:`, `TITLE:` and `ABSTRACT:` fields. Skip stage 1 and start from a
candidate gene list if you do not need literature retrieval.

### Open Targets — benchmark only

Release 26.06, direct associations. Not needed for E-Agent.

## Expression data

GEO: GSE63898, GSE25097, GSE20916, GSE3189. TCGA-LIHC for survival. Obtained from
the respective archives under their own terms.
