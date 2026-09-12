# GAT ON/OFF — re-evaluated under the FINAL benchmark

RE-EVALUATION ONLY (discovery NOT re-run). Frozen GAT ON/OFF module memberships scored with
the final frozen evaluator (`final_adapted_corepeel`) + C direct disease-specific reference.

- Evaluator: full Reactome universe; module-wise ReactomePA ORA; per-module BH FDR<0.05;
  minGSSize=10, maxGSSize=500; method-level unique pathway aggregation; support = full
  pathway ∩ reference ≥ 2.
- Reference: C direct disease-specific, HCC (MONDO_0007256), Open Targets 26.06, 120 genes.
- Endpoint: HCC only (GAT ON/OFF was run on the HCC network).

## Result
| variant | modules | sig | supported | fraction (95% Wilson CI) | Δ vs GAT_OFF |
|---|--:|--:|--:|--|--|
| GAT_OFF | 12 | 237 | 102 | 0.430 (0.369–0.494) | — |
| GAT_ON  | 12 | 252 | 108 | 0.429 (0.369–0.490) | fraction −0.002; absolute +6 |

## Conclusion
GAT ON and OFF are statistically indistinguishable on the HCC endpoint under the final
benchmark. GAT ON marginally broadens pathway recovery (237→252 significant, 102→108 supported,
+6 supported pathways) with essentially unchanged precision (fraction 0.430→0.429; Wilson CIs
almost fully overlapping). GAT_OFF reproduces the K-MAD / A6_full_kmad row of the main
benchmark exactly, i.e. the default K-MAD reported in the main table is the GAT-OFF
configuration.

Historical HCC-only GAT ON/OFF (old benchmark) retained as sensitivity in
`revision_frozen_benchmark_r1_5_20260901/` and `../gat_on_off_resolution_1_5/`.
