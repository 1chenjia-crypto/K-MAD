# Colorectal adenoma→adenocarcinoma — pathway-level Core&Peel benchmark (HCC-unified口径)

Re-evaluation of the **frozen** GSE20916 CRC module partitions with the exact
evaluator that reproduces the corrected HCC benchmark (K-MAD HCC 113/151,
K-MAD Cirrhosis 69/151). No module discovery rerun, no baseline re-tuning, no
membership edits.

- Primary enrichment background: full CRC DE candidate universe = 897 genes
  (`GSE20916_adenocarcinoma_vs_adenoma_gene_level_sig.csv`).
- Eligible Reactome pathways (>=3 genes in U): 387.
- OT ge1 references: colorectal_adenoma = 506 genes, colorectal_adenocarcinoma = 800 genes.
- Metric: unique OT-supported significant Reactome pathways / unique significant Reactome pathways.

## Result (rank by supported_fraction, 1 = best)

adenocarcinoma reference: MCODE(1) > K-MAD(2) > MCL(3) > ClusterONE(4) > Louvain(5) > PPI-Leiden(6)
adenoma reference:        MCODE(1) > K-MAD(2) > Louvain(3) > MCL(4) > PPI-Leiden(5) > ClusterONE(6)

**K-MAD is rank #2 on BOTH references — MCODE is #1.** This is robust to the
background choice (MCODE also #1 under the PPI-eligible background; see
`../background_sensitivity_de_vs_ppi.tsv`). Under this saturated,
large-OT-reference regime (fractions ~0.80–0.93) MCODE's small, dense modules
yield the fewest but most disease-concentrated significant pathways.

Files:
- `benchmark_primary_summary.tsv` — per reference × method table with Wilson + bootstrap CIs and rank.
- `significant_pathway_detail.tsv` — per unique significant pathway, OT support, disease_supported flag.
- `benchmark_manifest.json` — full evaluator provenance.
