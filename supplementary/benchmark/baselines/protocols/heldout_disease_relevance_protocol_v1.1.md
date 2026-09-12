# Held-Out Disease-Relevance Protocol v1.1

Freeze date: 2026-08-21

Status: frozen pre-execution amendment after resource-access audit and before any held-out module scoring.

Relationship to v1.0:

- v1.0 was frozen before resource download/execution and identified DisGeNET as the primary candidate with Open Targets as fallback.
- v1.1 is a pre-execution amendment made after resource-access inspection, before any held-out HCC gene table was scored against modules.
- v1.1 does not overwrite v1.0.

No held-out module-level or method-level results have been observed under this protocol.

## Reason for Amendment

DisGeNET is scientifically appropriate but access-limited: full database download is not available to academic users, and HCC query results require logged-in web/API export. Therefore, v1.1 uses the protocol-defined public fallback, **Open Targets Platform release 26.06**, as the primary executable held-out resource unless a frozen DisGeNET HCC GDA export is provided later.

Open Targets overall target-disease association scores will **not** be used as the primary held-out evidence. Open Targets integrates heterogeneous evidence, including literature-derived and expression-derived evidence. These evidence types would compromise independence because K-MAD construction used PubMed-derived semantic information and GSE63898 expression-based discovery. Therefore, the primary held-out gene set is restricted a priori to direct, non-literature, non-expression evidence.

## Primary Held-Out Resource

Resource: Open Targets Platform

Release: 26.06

Release date: 2026-06-24

Use mode: public data download or reproducible static export.

Required frozen files before scoring:

- disease dataset or disease entity export,
- target dataset or target entity export,
- evidence/association dataset containing evidence-source/type information,
- final derived HCC evidence table.

Each file must be recorded with:

- source URL,
- access date,
- Open Targets release,
- SHA256 checksum,
- file format,
- extraction command or query.

## HCC Disease Entity Resolution

Resolve the exact hepatocellular carcinoma entity from the Open Targets disease dataset before scoring.

Candidate identifiers/cross-references to verify:

- hepatocellular carcinoma
- EFO:0000182
- DOID:684
- UMLS_CUI:C2239176
- MESH:D006528
- NCI:C3099

Because Open Targets 26.06 aligns to EFO 3.88 and may replace disease IDs with Mondo identifiers, the actual Open Targets disease ID must be resolved from the 26.06 disease dataset, not guessed from external ontology pages.

Primary disease rule:

- Use only the Open Targets entity that directly corresponds to hepatocellular carcinoma.
- Do not use generic liver cancer, liver neoplasm, carcinoma, or broad liver carcinoma entities in the primary analysis.
- Do not include child/parent ontology propagation in the primary analysis.

Sensitivity analysis, if needed and prespecified before scoring:

- a narrower adult hepatocellular carcinoma entity if separately represented,
- or a broader liver cancer entity, clearly labeled as sensitivity only.

## Primary Evidence Inclusion Rule

Use **direct target-disease evidence only** for the resolved hepatocellular carcinoma disease entity.

Primary included evidence categories:

- genetic association,
- somatic mutation.

Primary excluded evidence categories:

- Europe PMC / literature evidence,
- text-mining / literature co-occurrence evidence,
- Expression Atlas / RNA expression / differential expression evidence,
- known-drug / clinical precedence evidence,
- pathway/enrichment-derived evidence,
- animal model evidence unless it is inseparable from a prespecified genetic association category,
- any evidence category not explicitly mapped to genetic association or somatic mutation before scoring.

Primary supported-gene definition:

> A gene is a held-out HCC-supported gene if it has at least one qualifying direct Open Targets 26.06 evidence record for the resolved hepatocellular carcinoma entity from the included evidence categories.

No overall association score threshold is used in the primary analysis.

Reason:

- Open Targets scores are evidence aggregation/ranking heuristics across heterogeneous data sources.
- The primary objective is independence from K-MAD literature/expression inputs, not score-based target prioritization.

## Evidence Source Mapping

Before module scoring, create and freeze an evidence-source mapping table:

`heldout_opentargets_evidence_source_mapping_v1.1.csv`

Required columns:

- `raw_datasource_id`
- `raw_datatype_id`
- `raw_evidence_fields`
- `include_primary`
- `primary_category`
- `exclusion_reason`

The included primary categories must be limited to:

- `genetic_association`
- `somatic_mutation`

If an Open Targets datasource is ambiguous, it must be excluded from the primary benchmark and optionally recorded for sensitivity analysis.

## Gene Mapping

Open Targets target IDs must be mapped to official gene symbols using the frozen Open Targets 26.06 target dataset.

Required fields if available:

- Open Targets target ID / Ensembl ID,
- approved symbol,
- approved name,
- biotype,
- source evidence categories.

Primary gene universe remains unchanged:

- 352 genes in the GSE63898 candidate PPI network.

The held-out HCC-supported gene set is intersected with this 352-gene universe before Fisher enrichment.

## Fixed Module Collections

The module collections remain fixed from v1.0:

- Leiden
- Louvain
- MCODE
- MCL
- ClusterONE
- K-MAD

Module file:

`${KMAD_PROJECT_ROOT}/bib-kmad/new_baseline/results/hcc_benchmark_v1/benchmark_all_modules.csv`

Forbidden:

- module rediscovery,
- resolution tuning,
- changing module filters after held-out evidence is inspected,
- relabeling modules based on held-out results.

## Module-Level Test

Primary background:

- 352 GSE63898 candidate PPI genes.

For each module:

- module size in background,
- overlap with Open Targets held-out HCC-supported genes,
- overlap fraction,
- odds ratio,
- one-sided Fisher exact P value,
- BH-FDR across all modules from all methods,
- overlap gene list.

Primary positive module rule:

- BH-FDR < 0.05
- overlap >= 2

The overlap >= 2 rule is retained to reduce false positives from very small modules with only one disease-supported gene.

## Method-Level Metrics

Report:

- number of modules,
- number of evaluable modules,
- disease-relevant module count,
- disease-relevant module rate,
- median odds ratio,
- median overlap fraction,
- median `-log10(FDR)`,
- unique held-out HCC genes captured,
- fraction of held-out HCC genes in the 352-gene universe captured by at least one module,
- module-level odds-ratio distribution.

For ClusterONE:

- preserve overlapping module membership,
- compute module-level statistics per module,
- compute unique gene coverage using unique genes across modules.

## Pairwise Method Comparison

Primary comparisons:

- K-MAD vs Leiden
- K-MAD vs Louvain
- K-MAD vs MCODE
- K-MAD vs MCL
- K-MAD vs ClusterONE

Continuous module-level metrics:

- Mann-Whitney U test, two-sided.

Disease-relevant module rates:

- Fisher exact test or bootstrap proportion confidence intervals.

Multiple testing:

- BH-FDR within the held-out disease-relevance benchmark.

No composite score will be computed.

## Forbidden Post-Result Changes

After any module-level scoring is run, do not change:

- Open Targets release,
- HCC disease entity,
- direct-only rule,
- included/excluded evidence categories,
- no-overall-score rule,
- 352-gene background,
- overlap >= 2 rule,
- FDR threshold,
- module collections,
- method-level metric definitions.

## Planned Outputs

Output directory:

`${KMAD_PROJECT_ROOT}/bib-kmad/new_baseline/results/heldout_disease_relevance_v1_1`

Files:

- `opentargets_26_06_resource_manifest.json`
- `opentargets_hcc_disease_entity_v1_1.csv`
- `heldout_opentargets_evidence_source_mapping_v1_1.csv`
- `opentargets_hcc_qualifying_evidence_v1_1.csv`
- `opentargets_hcc_supported_genes_v1_1.csv`
- `heldout_module_relevance_metrics_v1_1.csv`
- `heldout_method_summary_v1_1.csv`
- `heldout_pairwise_statistics_v1_1.csv`
- `heldout_disease_relevance_notes_v1_1.md`

## Manual Checkpoint Before Scoring

Before scoring modules, verify:

- Open Targets 26.06 files are frozen with SHA256 checksums.
- The disease entity is specifically hepatocellular carcinoma.
- Evidence source/type mapping excludes Europe PMC/literature and Expression Atlas/RNA expression.
- Qualifying evidence categories are only genetic association and somatic mutation.
- The final held-out HCC-supported gene set has been generated and reviewed for size within the 352-gene background.

