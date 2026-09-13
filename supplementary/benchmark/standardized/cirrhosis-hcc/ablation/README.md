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

## Results

The finalized numbers for this analysis are reported in the manuscript and its
Supplementary Tables (component analysis: Table S4; sensitivity analyses: Table S5).
They are deliberately not duplicated here, so that this directory documents the
procedure only and cannot drift out of step with the submitted results.
