# BIB code release notes for K-MAD

This repository is intended to support submission to *Briefings in Bioinformatics* as the public code companion for the K-MAD manuscript.

## What should go to GitHub

- Source code required to reproduce the workflow logic.
- Publicly shareable bundled resources required by the current release.
- Small example inputs that demonstrate the expected command-line usage.
- Documentation describing repository contents and any remaining setup expectations.
- Citation, license, and a short reproducibility note.

## What should not be pushed directly from the current local workspace

- Large run directories produced during manuscript experiments.
- Temporary caches such as `__pycache__`, `.pyc`, `.pkl` checkpoints, or private intermediate outputs unless they are intentionally released as a curated supplement.

## GitHub large-file note

Some bundled resource files in this repository exceed GitHub's regular 100 MiB single-file limit. If you want to keep them in the public repository, they should be tracked with Git LFS. In this workspace, the expected LFS-tracked files are:

- `KMAD/resources/literature_db/Tumor.pubmed.abstract.txt`
- `KMAD/resources/string_db/human_string_all.tsv`
- `KMAD/resources/models/biobert-model/pytorch_model.bin`

## Recommended release workflow

1. Keep the current local workspace as the working environment.
2. Remove fresh `runs/` outputs and cache files before the final push.
3. Confirm Git LFS is active for the oversized bundled resources.
4. Review the repository and confirm that no unintended private data remain.
5. Push the cleaned repository to GitHub.

## Suggested manuscript Data Availability / Code Availability wording

Example draft:

> The K-MAD source code and lightweight example files are available in a public GitHub repository at: [insert final repository URL]. Large local resources required for full-scale execution, including the local literature corpus, STRING background network, BioBERT weights, and local identifier mapping files, are not redistributed in the repository because of size and deployment constraints. The repository provides setup instructions and scripts for preparing these resources.

Adapt the URL and resource wording before submission.
