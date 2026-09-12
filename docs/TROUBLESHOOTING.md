# Troubleshooting

**`missing GMT for GO_BP: resources/enrichment_db/...`**
The gene-set libraries are not installed. Run
`python scripts/download_resources.py --enrichment --dest resources`, or point
`--resource-dir` at wherever they live. The smoke example ships its own toy
libraries under `examples/smoke/resources`.

**`partition CSV is missing column(s): gene_symbol, module_id`**
`--modules` needs exactly those two column names (plus anything else you like).
One row per gene, not one row per module with a joined gene list.

**`ValueError: Couldn't instantiate the backend tokenizer ... You need to have
sentencepiece or tiktoken installed`**
Something asked for a fast tokenizer. A checkpoint with only `vocab.txt` cannot
produce one; the code requests the slow `BertTokenizer` explicitly. Check you are
on the packaged `kmad/e_agent/themes.py` and not a local edit, or run
`--no-themes`.

**Theme names look nothing like my module labels**
Expected. Names are the best-adjusted-p ontology term, not a curated label. Use
`--curated-labels` or fill `curated_label`.

**All `secondary_themes` are empty**
On raw (uncentred) BioBERT cosine every theme looks redundant and the list
empties. `CENTRE_EMBEDDINGS` must stay `True`.

**Every module scores near 0.5 in extended mode**
A sub-score whose inputs are constant across modules carries no ranking
information, and the code returns 0.5 rather than manufacturing a spread. With
`--no-themes` the semantic sub-score is constant by construction, so use
extended mode together with themes.

**Checksum mismatch from `--verify-only`**
Enrichr serves the current build of each library, so an upstream update changes
the file. Results shift with it. Record the new checksum in the manifest with the
date; do not assume the versions are interchangeable.

**`qualifies : False` but the partition looks fine**
Read the criteria table in the report rather than the verdict word. The common
cause is the multi-database criterion when only one library is installed. Note
that breadth counts databases contributing a significant term to the module, not
databases inside the top theme cluster.

**Results differ from the published partition**
Module detection pins `python-igraph` 0.11.6 and `leidenalg` 0.10.2. Other
versions can cluster differently at the same resolution and seed.

**No GPU / CUDA errors**
None of this needs a GPU. Theme generation runs on CPU in seconds for partitions
of this size.
