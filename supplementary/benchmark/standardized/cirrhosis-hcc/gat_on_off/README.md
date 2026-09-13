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

## Results

The finalized numbers for this analysis are reported in the manuscript and its
Supplementary Tables (component analysis: Table S4; sensitivity analyses: Table S5).
They are deliberately not duplicated here, so that this directory documents the
procedure only and cannot drift out of step with the submitted results.
