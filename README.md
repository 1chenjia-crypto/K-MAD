# K-MAD

Knowledge-guided multi-agent framework for disease-context functional module discovery in PPI networks.

This repository is intended to serve as the public code companion for the K-MAD manuscript. It includes the multi-agent source code, bundled resources used by the current implementation, lightweight example inputs, and publication-oriented documentation.

## Framework Overview

K-MAD is organized as a protocol-driven multi-agent workflow:

1. `TaskResolver` prepares the run directory, input metadata, and local resource bindings.
2. `K-Agent` extracts disease-context semantic knowledge from literature and produces `W_semantic`, `intent_vec`, and `S_semantic_init`.
3. `NodePriority-Agent` computes manuscript-style node-priority scores and selects a core topology-supported PPI subnetwork.
4. `DEWR-Agent` reconstructs topology-semantic edge weights on the retained core PPI edges.
5. `M-Agent` performs weighted Leiden module discovery.
6. `E-Agent` evaluates modules by topology, enrichment, semantic alignment, and evidence support.
7. `MACP-Agent` converts diagnostics into accept-or-adjust feedback decisions.

The default code path follows the conservative main-analysis setting described in the manuscript:

- DEWR does not add semantic-only edges.
- M-Agent starts from Leiden resolution `1.5`.
- MACP only escalates upstream adjustment when E-Agent criteria are not satisfied.

## Repository Layout

```text
repository-root/
  KMAD/
    agents/
    config/
    protocol/
    resources/
    rules/
    schemas/
    state/
    tools/
    workflows/
    run_kmad_multiagent.py
  examples/
  scripts/
  requirements.txt
  CITATION.cff
  LICENSE
  .gitignore
  README.md
```

## Included vs Excluded

Included in this public version:

- multi-agent source code
- protocol and message definitions
- bundled concept dictionaries
- bundled enrichment gene sets and manifests
- bundled literature, STRING, BioBERT, and gene-alias resources used by the current release
- GitHub-facing documentation
- small example inputs
- citation and license metadata
- resource-setup scripts

Excluded from this public version:

- private run outputs under `runs/`
- transient caches such as `__pycache__`, `.pyc`, and temporary logs

Important GitHub upload note:

- Three bundled resource files are larger than GitHub's regular 100 MiB per-file limit, so they are configured for Git LFS in `.gitattributes`:
  - `KMAD/resources/literature_db/Tumor.pubmed.abstract.txt`
  - `KMAD/resources/string_db/human_string_all.tsv`
  - `KMAD/resources/models/biobert-model/pytorch_model.bin`
- Before pushing, run `git lfs install` and make sure Git LFS is available in your environment.

## Environment

Recommended:

- Python `3.9` to `3.11`
- Windows, Linux, or WSL
- CUDA is optional

Install dependencies:

```bash
pip install -r requirements.txt
```

Some environments may require separate installation for PyTorch and PyTorch Geometric. If `torch-geometric` installation is platform-specific on your machine, install `torch` first and then follow the official PyG wheel instructions.

## Resource Setup

The current repository already includes the resource files used by the present release.

See:

- `KMAD/resources/README.md`
- `scripts/prepare_resources.py`
- `scripts/download_public_resources.py`
- `docs/BIB_code_release_notes.md`

Included resource paths:

- `KMAD/resources/literature_db/Tumor.pubmed.abstract.txt`
- `KMAD/resources/string_db/human_string_all.tsv`
- `KMAD/resources/models/biobert-model/`
- `KMAD/resources/mygene_local/gene_alias_map.pkl`

## Run

Example:

```bash
python KMAD/run_kmad_multiagent.py \
  --keywords HCC hepatocellular_carcinoma liver_cancer cirrhosis \
  --gene-list examples/demo_candidate_genes.txt \
  --mode run
```

Validation-only mode:

```bash
python KMAD/run_kmad_multiagent.py \
  --keywords HCC hepatocellular_carcinoma liver_cancer cirrhosis \
  --gene-list examples/demo_candidate_genes.txt \
  --mode dry-run
```

Typical outputs:

- per-agent output folders
- inter-agent JSON message logs
- `kmad_framework_manifest.json`
- `run_summary.json`

## Manuscript Mapping

- Overview: `KMAD/workflows/kmad_orchestrator.py`
- K-Agent: `KMAD/workflows/kagent_workflow.py`, `KMAD/agents/k_agent.py`
- Node-priority: `KMAD/agents/node_priority_agent.py`
- DEWR-Agent: `KMAD/agents/dewr_agent.py`
- M-Agent: `KMAD/agents/m_agent.py`
- E-Agent: `KMAD/agents/e_agent.py`
- MACP: `KMAD/agents/macp_agent.py`

## Citation

This repository now includes:

- `CITATION.cff`
- `LICENSE`

The manuscript metadata currently follows the draft title and author list from the local manuscript file:

- Title: `K-MAD: A knowledge-guided multi-agent framework for functional module discovery in cancer protein-protein interaction networks`

Update the placeholder GitHub URL and the final journal or preprint citation once the manuscript is publicly available.

## Release Notes

This folder is intended as a public-release workspace. Before pushing publicly, you may still want to:

- confirm Git LFS is enabled for the large bundled resource files
- remove any fresh `runs/` outputs produced after your final check
- pin exact package versions after one clean environment test
- replace the placeholder GitHub URL in `CITATION.cff`
- replace the draft manuscript citation with the final journal or preprint citation
- replace local absolute assumptions with fully portable path handling where needed
