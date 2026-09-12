# Held-Out Resource Acquisition Findings v1

Date: 2026-08-21

This note records web/resource findings after freezing `heldout_disease_relevance_protocol_v1.0`. No disease benchmark was run.

## DisGeNET

Status: scientifically appropriate but access-limited.

Findings:

- DISGENET documentation/search pages show current releases and API/web access, but the interactive console requires JavaScript and login.
- DISGENET support states that academic users cannot download the full DISGENET database. Search results can be downloaded through the web interface or API.
- Free Academic access provides curated data only; Standard/Advanced plans provide broader/full access.
- REST API use requires authentication/API key. Third-party wrapper documentation also describes the DisGeNET API as requiring an API key and using GDA summary endpoints.

Implication for this project:

- DisGeNET can be used as the primary held-out disease resource only if a versioned HCC search/export is obtained from a logged-in academic account or API key.
- The exported file must be archived locally before scoring, with access date, release/version, query filters, disease identifiers, and SHA256 checksum.
- If no account/API key is available, DisGeNET should not block the revision; use the prespecified Open Targets fallback.

Likely HCC identifier:

- Disease Ontology lists hepatocellular carcinoma as `DOID:684`, with cross-references including `EFO:0000182`, `MESH:D006528`, `NCI:C3099`, `OMIM:114550`, and `UMLS_CUI:C2239176`.
- Adult hepatocellular carcinoma is a narrower concept with `UMLS_CUI:C0279607`.
- For DisGeNET, the primary CUI to verify is `C2239176` for hepatocellular carcinoma. `C0279607` should be considered only as a prespecified sensitivity/narrow adult-HCC term if present.

Recommended DisGeNET query if credentials are available:

- disease concept: hepatocellular carcinoma
- disease identifier to verify/use: `UMLS_CUI:C2239176`
- association type: gene-disease associations
- evidence scope: curated if using Free Academic plan; otherwise record plan/source scope exactly
- export fields required: disease ID/name, gene symbol, NCBI gene ID if available, score/evidence score, source, PMID/evidence count if available

## Open Targets

Status: preferred fallback for fully public/reproducible execution.

Findings:

- Open Targets provides public data access through web/API, FTP/GCP/AWS/BigQuery downloads.
- Dataset downloads are provided as partitioned Parquet datasets.
- Current public release information shows Open Targets Platform `26.06`, released 2026-06-24.
- The 26.06 release notes report EFO 3.88 alignment and disease-ID replacement with Mondo identifiers in this release.
- The Platform GraphQL API supports disease/phenotype and target-disease association queries, while systematic analyses should use downloads or BigQuery.

Implication for this project:

- Open Targets is better than DisGeNET for a fully reproducible held-out benchmark if DisGeNET credentials/export are not immediately available.
- Because 26.06 may use Mondo identifiers after the EFO replacement, the HCC identifier must be verified from the Open Targets disease dataset before scoring.
- Candidate external ontology IDs for HCC include `EFO:0000182`, `DOID:684`, `UMLS_CUI:C2239176`, and possibly a Mondo ID resolved through the Open Targets disease dataset.

Recommended Open Targets approach:

1. Freeze release `26.06`.
2. Download only the necessary disease, target, and association dataset partitions or use a static exported query.
3. Resolve HCC disease entity from the disease dataset using exact/synonym matching to hepatocellular carcinoma and cross-references.
4. Extract direct target-disease associations for that disease.
5. Map Ensembl target IDs to approved symbols using the target dataset.
6. Freeze the resulting HCC target-gene table with SHA256 before module scoring.

## Current Decision

Use DisGeNET only if the user can provide one of:

- API key,
- logged-in exported HCC GDA TSV/CSV,
- or access to a frozen academic curated export.

Otherwise, proceed with Open Targets as the protocol-defined fallback, because it is public, versioned, and easier to make reproducible in supplementary materials.

## Sources Checked

- DISGENET support page: `https://support.disgenet.com/support/solutions/articles/202000089413-can-i-download-the-disgenet-database-`
- DISGENET plans page: `https://disgenet.com/plans`
- DISGENET interactive console: `https://www.disgenet.com/interactive-console`
- Disease Ontology/MGI HCC page: `https://www.informatics.jax.org/disease/114550`
- Open Targets data downloads documentation: `https://platform-docs.opentargets.org/data-access/datasets`
- Open Targets release notes: `https://github.com/opentargets/platform-docs/blob/main/release-notes.md`
- Open Targets GraphQL API documentation: `https://platform-docs.opentargets.org/data-access/graphql-api`
