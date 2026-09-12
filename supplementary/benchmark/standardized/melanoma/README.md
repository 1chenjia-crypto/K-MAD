# Melanocytic nevus→melanoma — pathway-level Core&Peel benchmark (HCC-unified口径)

Re-evaluation of the **frozen** GSE3189 melanoma module partitions with the exact
evaluator that reproduces the corrected HCC benchmark (K-MAD HCC 113/151,
K-MAD Cirrhosis 69/151). No module discovery rerun, no baseline re-tuning, no
membership edits.

- Primary enrichment background: full melanoma DE candidate universe = 1706 genes
  (`GSE3189_melanoma_vs_nevus_gene_level_sig.csv`).
- Eligible Reactome pathways (>=3 genes in U): 901.
- OT ge1 references: melanocytic_nevus = 292 genes, melanoma = 1124 genes.
- Metric: unique OT-supported significant Reactome pathways / unique significant Reactome pathways.

## Result (rank by supported_fraction, 1 = best)

nevus reference:    K-MAD(1) > PPI-Leiden(2) > MCL(3) > ClusterONE(4) > Louvain(5) > MCODE(6)
melanoma reference: K-MAD(1) > MCODE(2) > PPI-Leiden(3) > MCL(4) > ClusterONE(5) > Louvain(6)

**K-MAD is rank #1 on BOTH references.** On the nevus reference the lead is clear
(0.700 vs 0.607 second-best); on the melanoma reference it is narrow (0.916 vs
0.900 MCODE). Rank #1 is robust to the background choice (K-MAD also #1 under the
PPI-eligible background; see `../background_sensitivity_de_vs_ppi.tsv`).

Files:
- `benchmark_primary_summary.tsv` — per reference × method table with Wilson + bootstrap CIs and rank.
- `significant_pathway_detail.tsv` — per unique significant pathway, OT support, disease_supported flag.
- `benchmark_manifest.json` — full evaluator provenance.
