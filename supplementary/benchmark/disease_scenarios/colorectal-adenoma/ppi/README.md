# GSE20916 Candidate PPI Network

This directory contains the initial high-confidence candidate PPI network for
GSE20916 adenocarcinoma vs adenoma DEGs.

## Inputs

- DEG file: `${KMAD_PROJECT_ROOT}/multi-disease/colorectal-adenoma/result/GSE20916_adenocarcinoma_vs_adenoma_gene_level_sig.csv`
- STRING background: `${KMAD_PROJECT_ROOT}/KMAP_multiagent/resources/string_db/human_string_all.tsv`
- HCC reference candidate PPI: `${KMAD_PROJECT_ROOT}/GSE63898_cirrhosis_hcc/GSE63898_PPI_700.tsv`

## Rules

- STRING v12.0 human gene-symbol background.
- DEG symbol standardization follows the HCC DEA convention: keep the first symbol before `///`; STRING edge genes then follow HCC DEWR normalization: `str(x).strip().upper()`.
- Keep only DEG-DEG STRING edges with `combined_score >= 700`.
- Remove self-loops.
- Collapse duplicate undirected edges by sorted gene pair.
- Preserve `combined_score`; add `weight = combined_score / 1000.0`.
- Do not run K-MAD, DEWR, Leiden, MCODE, or benchmarks.

## Key Statistics

- DEG rows: 897
- Unique non-empty DEG symbols: 894
- STRING-mapped DEG genes: 821
- PPI-covered DEG genes: 457
- Isolated/unconnected DEG genes: 437
- Retained score700 undirected edges: 1532
- Connected components among PPI-covered genes: 33
- Largest connected component: 375 nodes / 1467 edges
- Density among PPI-covered genes: 0.014703

See `network_summary.tsv` and `GSE20916_vs_GSE63898_ppi_rule_consistency.tsv`
for full audit details.
