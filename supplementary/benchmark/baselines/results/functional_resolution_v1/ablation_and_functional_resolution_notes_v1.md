# A0-A6 Ablation and Functional-Resolution Notes v1

Date: 2026-08-21

This note summarizes completed outputs only. It does not change or rerun the frozen A0-A6 ablation results.

## A0-A6 Main Resolution Summary

Primary resolution: 1.5.

| Variant | Graph | Isolated component | Valid modules | Modularity | Median weighted density | Median conductance |
|---|---:|---|---:|---:|---:|---:|
| A0 original PPI Leiden | 352 nodes / 1070 edges | original PPI Leiden baseline | 18 | 0.750 | 0.226 | 0.124 |
| A1 node-priority only | 213 nodes / 864 edges | node-priority filtering | 10 | 0.698 | 0.253 | 0.167 |
| A2 topology-only DEWR | 195 nodes / 752 edges | topology-only matched DEWR graph | 14 | 0.713 | 0.239 | 0.079 |
| A3 semantic-prior only | 195 nodes / 752 edges | semantic prior only | 10 | 0.681 | 0.091 | 0.116 |
| A4 topology + semantic, no propagation | 195 nodes / 752 edges | topology-semantic fusion without propagation | 12 | 0.698 | 0.216 | 0.087 |
| A5 semantic propagation only | 195 nodes / 752 edges | embedding-derived propagation only | 9 | 0.676 | 0.032 | 0.104 |
| A6 full K-MAD | 195 nodes / 752 edges | full DEWR weighting | 12 | 0.695 | 0.165 | 0.086 |

Interpretation:

- A0 has the highest modularity in the original 352/1070 PPI, which is expected for a direct topology-driven Leiden baseline.
- A1 reduces the graph to the node-priority core and changes module granularity, but by itself does not improve median conductance.
- On the matched 195/752 graph, A2 topology-only DEWR gives the lowest median conductance, indicating that topological reconstruction is the main source of compact matched-graph organization.
- A3 and A5 show that semantic-prior-only and propagation-only weighting should not be treated as standalone clustering improvements.
- A4 and A6 preserve the 12-module granularity while maintaining conductance close to A2. This supports a cautious statement that full K-MAD combines topology-supported compactness with disease-semantic module organization, rather than maximizing topology metrics alone.

## Functional-Resolution Summary

Source: `functional_resolution_method_summary.csv`.

Metric definition: FDR <= 0.05 enriched terms; top 10 significant terms per module retained.

| Method | Modules | Functional module rate | Unique top-term ratio | Median functional specificity | Median token Jaccard |
|---|---:|---:|---:|---:|---:|
| Leiden | 18 | 1.000 | 0.962 | 5.480 | 0.023 |
| K-MAD | 12 | 0.917 | 1.000 | 5.787 | 0.024 |
| Louvain | 16 | 1.000 | 0.956 | 5.375 | 0.022 |
| MCL | 45 | 0.889 | 0.892 | 6.170 | 0.024 |
| ClusterONE | 60 | 0.917 | 0.800 | 4.847 | 0.023 |
| MCODE | 7 | 1.000 | 1.000 | 12.099 | 0.022 |

Interpretation:

- K-MAD retains a high functional module rate (11/12), but not the maximum rate.
- K-MAD has no repeated top significant database-term keys among the retained top terms in this run (`Unique_Term_Ratio = 1.0`), consistent with low top-term redundancy across its 12 modules.
- MCODE also has `Unique_Term_Ratio = 1.0`, but this should be interpreted with its much smaller module collection and low gene coverage in the benchmark.
- ClusterONE and MCL generate many more modules and lower unique top-term ratios, suggesting more repeated enriched labels across larger/finer module collections.
- Pairwise token Jaccard is low for all methods, so it has limited discriminatory value in this HCC benchmark and should be reported as a secondary metric only.

## Recommended Manuscript Use

Use the A0-A6 results to answer Reviewer 2 Major Concern 3:

> We separated node-priority filtering, topology-only reconstruction, semantic-prior weighting, embedding-derived propagation, and the full K-MAD model under matched graph conditions. The ablation shows that topological reconstruction mainly drives compactness, while the complete K-MAD model preserves a disease-context module granularity without sacrificing matched-graph conductance relative to topology-semantic alternatives.

Use the functional-resolution results cautiously:

> K-MAD did not dominate every structural or external-expression metric. Instead, it produced a compact set of functionally supported modules with low repeated top-term redundancy, while maintaining strong GSE25097 expression-pattern replication.

Do not claim:

- K-MAD is globally superior on every benchmark metric.
- GSE25097 alone proves methodological superiority.
- Token-based redundancy is equivalent to ontology semantic similarity.

## Next Recommended Step

Freeze a held-out disease-relevance protocol before using any independent disease resource. Candidate resources should be audited first to avoid overlap with K-Agent, E-Agent, or parameter-selection resources.
