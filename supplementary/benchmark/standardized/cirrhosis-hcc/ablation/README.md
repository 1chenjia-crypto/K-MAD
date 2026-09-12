# A0–A6 component ablation — re-evaluated under the FINAL benchmark

RE-EVALUATION ONLY (discovery NOT re-run). Frozen A0–A6 module memberships and parameters
are unchanged; they are scored with the final frozen evaluator (`final_adapted_corepeel`) and
the C direct disease-specific reference.

- Evaluator: full Reactome-annotated universe; module-wise ReactomePA-style ORA; per-module
  BH FDR<0.05; minGSSize=10, maxGSSize=500; method-level unique pathway aggregation;
  support = full pathway ∩ reference ≥ 2.
- Reference: C direct disease-specific, HCC (MONDO_0007256), Open Targets 26.06, 120 genes.
- Endpoint: HCC only. The ablation was performed on the HCC network; CRC and melanoma have no
  A0–A6 variants, so the ablation cannot be extended to those endpoints.
- Consistency check: A6_full_kmad (12 modules, 237 significant, 102 supported, fraction 0.430)
  reproduces the K-MAD row of the main benchmark Table 1 exactly.

## Result (variant order A0 → A6)

| variant | modules | sig | supported | fraction | Δ vs A0 | Δ vs prev |
|---|--:|--:|--:|--:|--:|--:|
| A0 original PPI-Leiden | 15 | 300 | 108 | 0.360 | — | — |
| A1 node-priority only | 10 | 248 | 98 | 0.395 | +0.035 | +0.035 |
| A2 topology-only DEWR | 13 | 260 | 110 | 0.423 | +0.063 | +0.028 |
| A3 semantic-prior only | 10 | 237 | 98 | 0.414 | +0.054 | −0.010 |
| A4 topology+semantic, no propagation | 12 | 241 | 105 | 0.436 | +0.076 | +0.022 |
| A5 semantic propagation | 9 | 252 | 108 | 0.429 | +0.069 | −0.007 |
| A6 full K-MAD | 12 | 237 | 102 | 0.430 | +0.070 | +0.002 |

## Conclusions (do the morning findings survive the final benchmark?)
- **Node-priority is the largest single-step gain** (A0→A1 = +0.035): CONFIRMED.
- **Semantic components add further gains** (A2–A4): CONFIRMED.
- **Full K-MAD (A6) clearly exceeds the PPI-Leiden baseline (A0)** by +0.070: CONFIRMED.
- Nuance (also seen in the morning HCC-only analysis): A4 (topology+semantic, no propagation)
  is nominally highest (0.436), marginally above A6 (0.430); propagation does not add on the
  HCC endpoint. Wilson CIs of A2–A6 overlap heavily (~0.30–0.49), so the top variants
  (A4/A5/A6) are statistically indistinguishable; the robust claims are the node-priority gain
  and the ~+0.07 cumulative lift over PPI-Leiden.

Historical HCC-only ablation (old benchmark) retained as sensitivity in
`revision_frozen_benchmark_r1_5_20260901/`.
