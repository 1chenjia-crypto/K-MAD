# Resource Setup

This repository intentionally excludes several large local resources that were present in the development workspace.

## Required Local Resources

Place the following files under the paths below before running the full pipeline:

1. `resources/literature_db/Tumor.pubmed.abstract.txt`
Source: local curated disease-focused or PubMed-derived abstract corpus.

2. `resources/string_db/human_string_all.tsv`
Source: STRING human PPI background table.

3. `resources/models/biobert-model/`
Expected contents include a Hugging Face-compatible BioBERT checkpoint such as:
- `config.json`
- `pytorch_model.bin`
- `vocab.txt`

4. `resources/mygene_local/gene_alias_map.pkl`
Source: local gene alias mapping prepared for the project.

## Included Resources

This public repository already keeps:

- `resources/concept_db/`
- `resources/enrichment_db/`
- `resources/metadata/`

## Notes

- Do not commit local corpora, full model weights, or private preprocessing outputs unless you have clear redistribution rights.
- If you later want a fully reproducible public release, replace the local-only files with scripts that regenerate or download the resources automatically.
