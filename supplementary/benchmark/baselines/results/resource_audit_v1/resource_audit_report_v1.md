# Resource Audit v1

Date: 2026-08-21

Scope: audit biological resources used by K-MAD/K-MAP code, frozen GSE63898 runs, ablation protocol, HCC benchmark protocol, and new benchmark manifests before selecting a held-out HCC disease-relevance resource.

No disease-relevance benchmark was run in this step.

## Audited Locations

- `${KMAD_PROJECT_ROOT}/KMAP`
- `${KMAD_PROJECT_ROOT}/KMAP_multiagent`
- `${KMAD_PROJECT_ROOT}/runs/GSE63898`
- `${KMAD_PROJECT_ROOT}/bib-kmad`

The audit focused on source code, configuration, manifest, protocol, and resource-index files. Historical enrichment-result CSV files and installed Python dependency folders were excluded from final interpretation because they create large noisy matches.

## Confirmed Resources Used by K-MAD / Benchmark

The confirmed used resources are:

- Disease-keyword-filtered literature corpus: `Tumor.pubmed.abstract.txt`
- STRING-derived PPI background: `human_string_all.tsv` and candidate GSE63898 PPI
- Concept dictionary: `pathway_terms.txt`, `process_terms.txt`, `concept_synonym_map.json`
- Gene alias map: `gene_alias_map.pkl`
- BioBERT local model
- GO Biological Process 2023
- KEGG 2021 Human
- Reactome 2022
- MSigDB Hallmark 2020
- GSE63898 discovery expression/DEGs
- GSE25097 external expression validation
- TCGA-LIHC clinical association validation

GO/KEGG/Reactome/Hallmark should therefore remain functional characterization resources, not independent held-out disease evidence.

## Candidate Held-Out Disease Resources

Search terms for DisGeNET, COSMIC, Cancer Gene Census, CGC, Open Targets, ClinVar, OMIM, CTD, Disease Ontology, and DOID were not detected in audited code/config/protocol/manifest files, except for their mention in the new functional-resolution protocol as future candidate resources.

Current recommendation:

1. **DisGeNET**: strongest primary candidate if a versioned/static HCC disease-gene export can be obtained and frozen.
2. **Open Targets**: strong candidate if a static export with clear version/date can be obtained.
3. **COSMIC Cancer Gene Census**: useful secondary cancer-driver evidence; less HCC-specific unless filtered carefully.
4. **CTD**: possible secondary disease-gene evidence.
5. **Manual HCC marker set**: avoid as primary because of cherry-picking risk.

## Caveats

- This is a local-resource audit, not a guarantee about all biological knowledge implicitly present in broad literature, STRING, or BioBERT pretraining.
- STRING may include text-mining evidence depending on the source file construction; this remains relevant to reviewer concerns about literature leakage.
- Candidate held-out resources must be downloaded/exported only after freezing a disease-relevance protocol with version, access date, disease identifiers, gene identifier mapping, and scoring rules.

## Next Step

Freeze `heldout_disease_relevance_protocol_v1.0` before downloading or using any candidate disease resource. The protocol should define:

- primary resource,
- exact HCC disease identifiers,
- gene evidence score threshold,
- background gene universe,
- module-level enrichment/statistical test,
- multiple-testing correction,
- reporting metrics,
- and no parameter tuning based on the held-out results.
