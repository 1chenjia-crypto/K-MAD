# Standardized Benchmark Protocol v2

Status: BLOCKED_IMPLEMENTATION_AUDIT

Primary benchmark uses Open Targets high-confidence disease references and Reactome 2022. Each scenario uses its own shared high-confidence candidate-PPI node universe as the enrichment background. A significant module-Reactome association is disease-supported when the module/pathway/reference intersection contains at least two disease genes.

Primary unit: significant module-Reactome pathway association. Primary metric: supported fraction. Secondary metrics include unique pathway support, module support rate, recovered disease genes and disease-gene coverage. Enrichment uses hypergeometric testing with BH-FDR < 0.05. Minimum module size is 3 and maximum is 100. Wilson 95% CI and module-level bootstrap percentile 95% CI use B=2000 and seed=42.

The protocol is frozen in benchmark_protocol_v2_manifest.json, but execution is paused because MCODE is not reproducible in the current environment and the current Louvain runner does not expose an explicit seed. No six-method benchmark has been run.
