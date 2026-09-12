# GSE26886 Candidate PPI Network

This directory contains the initial high-confidence candidate PPI network for
GSE26886 adenocarcinoma vs adenoma DEGs.

## Inputs

- DEG file: `${KMAD_PROJECT_ROOT}/multi-disease/barrett-esophagus/result/GSE26886_eac_vs_barrett_gene_level_sig.csv`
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

- DEG rows: 1266
- Unique non-empty DEG symbols: 1260
- STRING-mapped DEG genes: 1105
- PPI-covered DEG genes: 688
- Isolated/unconnected DEG genes: 572
- Retained score700 undirected edges: 1675
- Connected components among PPI-covered genes: 39
- Largest connected component: 597 nodes / 1619 edges
- Density among PPI-covered genes: 0.007088

See `network_summary.tsv` and `GSE26886_vs_GSE63898_ppi_rule_consistency.tsv`
for full audit details.
