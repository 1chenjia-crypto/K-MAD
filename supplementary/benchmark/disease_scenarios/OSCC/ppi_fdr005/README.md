# GSE30784 Candidate PPI Network

This directory contains the initial high-confidence candidate PPI network for
GSE30784 OSCC vs oral epithelial dysplasia DEGs.

## Inputs

- DEG file: `${KMAD_PROJECT_ROOT}/multi-disease/OSCC/GSE30784_OSCC_vs_Dysplasia_DEA/GSE30784_OSCC_vs_Dysplasia_DEG_FDR0.05_logFC1.csv`
- STRING background: `${KMAD_PROJECT_ROOT}/KMAP_multiagent/resources/string_db/human_string_all.tsv`
- HCC reference candidate PPI: `${KMAD_PROJECT_ROOT}/GSE63898_cirrhosis_hcc/GSE63898_PPI_700.tsv`

## Rules

- STRING v12.0 human gene-symbol background.
- DEG symbol standardization follows the HCC DEA convention: keep the first symbol before `///`; STRING edge genes then follow HCC DEWR normalization: `str(x).strip().upper()`.
- Keep only DEG-DEG STRING edges with `combined_score >= 700`.
- Remove self-loops.
- Collapse duplicate undirected edges by sorted gene pair.
- Preserve `combined_score`; add `weight = combined_score / 1000.0`.
- This directory records only the candidate PPI construction audit; downstream
  K-MAD/DEWR/Leiden/E-Agent/MACP outputs are written under the run directory.

## Key Statistics

- DEG rows: 595
- Unique non-empty DEG symbols: 595
- STRING-mapped DEG genes: 551
- PPI-covered DEG genes: 311
- Isolated/unconnected DEG genes: 284
- Retained score700 undirected edges: 1009
- Connected components among PPI-covered genes: 17
- Largest connected component: 264 nodes / 959 edges
- Density among PPI-covered genes: 0.020931

See `network_summary.tsv` and `GSE30784_vs_GSE63898_ppi_rule_consistency.tsv`
for full audit details.
