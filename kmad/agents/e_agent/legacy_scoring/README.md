# Superseded E-Agent (kept for provenance, not for use)

`e_agent_multiagent.py` is the earlier scoring E-Agent. It computes
`EnrichmentScore`, `SemanticScore`, `TopologyScore` and `EvidenceScore`, combines
them into a `ConfidenceScore`, labels each module HIGH/LOW_CONFIDENCE, and
returns `ACCEPT` or one of `ADJUST_RESOLUTION`,
`ADJUST_DEWR_OR_MODULE_RESOLUTION`, `ADJUST_KAGENT_OR_DEWR_SEMANTIC_WEIGHTS`,
`EXPAND_KAGENT_CONTEXT`, together with a `best_resolution` and a feedback target.

**It is not the E-Agent used for the reported analysis, and it should not be
wired back into the chain.** Two concrete reasons:

1. **Its enrichment background is wrong for this study.** It uses the nodes of
   the reconstructed DEWR network as the background (195 genes for HCC). Methods
   2.6 specifies "the complete gene union of each frozen GMT collection as
   database-specific background" — 14,697 / 8,078 / 4,383 genes. That is a
   factual mismatch, not a wording difference.
2. **It closes a feedback loop that the study does not have.** `best_resolution`
   and the ADJUST_* actions, consumed by MACP, would make the resolution a
   function of a downstream readout. Methods 2.5 states that resolution 1.5 was
   fixed before benchmark evaluation and was not selected by maximizing
   performance, and Methods 2.7 and Results 3.2 state that no iterative MACP
   adjustment was triggered.

The current E-Agent is `kmad/e_agent/`. It keeps the useful half of this file —
per-module evaluation and parameter advice — as the R1–R6 rules, and offers the
composite score only under `--mode extended`, where it is documented as a
within-partition ranking aid that cannot carry an acceptance threshold and is
asserted never to change the verdict.

See `docs/E_AGENT.md`.
