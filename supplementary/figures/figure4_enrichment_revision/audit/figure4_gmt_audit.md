# Figure 4 — local GMT resource audit

Frozen local GMT files used for the corrected biological-characterization enrichment. **Reactome is deliberately excluded** and remains reserved for the standardized pathway benchmark; `Reactome_2022.gmt` exists in the same directory but is never read here.

## GO Biological Process

- File: `${KMAD_PROJECT_ROOT}/KMAP/resources/enrichment_db/GO_Biological_Process_2023.gmt`
- Version/date: encoded only in the Enrichr library name (`GO_Biological_Process_2023`); the GMT carries no internal release field. Frozen manifest records download 2026-04-12 (Hallmark 2026-04-24).
- Gene sets: **5406**
- Raw gene entries (with repetition across sets): **174856**
- Unique genes across all sets (**the universe**): **14697**
- Gene identifier type: HGNC gene symbols (uppercase alphanumeric, e.g. A4GNT, AAK1, AARS1, AARS2)
- Sets containing an internally duplicated gene: **0**
- Empty or malformed lines: **0**
- Set size: min 5, 25th 8, median 15, 75th 32, max 1922

## KEGG

- File: `${KMAD_PROJECT_ROOT}/KMAP/resources/enrichment_db/KEGG_2021_Human.gmt`
- Version/date: encoded only in the Enrichr library name (`KEGG_2021_Human`); the GMT carries no internal release field. Frozen manifest records download 2026-04-12 (Hallmark 2026-04-24).
- Gene sets: **320**
- Raw gene entries (with repetition across sets): **32489**
- Unique genes across all sets (**the universe**): **8078**
- Gene identifier type: HGNC gene symbols (uppercase alphanumeric, e.g. A2M, A3GALT2, A4GALT, AAAS)
- Sets containing an internally duplicated gene: **0**
- Empty or malformed lines: **0**
- Set size: min 5, 25th 44, median 78, 75th 137, max 531

## MSigDB Hallmark

- File: `${KMAD_PROJECT_ROOT}/KMAP/resources/enrichment_db/MSigDB_Hallmark_2020.gmt`
- Version/date: encoded only in the Enrichr library name (`MSigDB_Hallmark_2020`); the GMT carries no internal release field. Frozen manifest records download 2026-04-12 (Hallmark 2026-04-24).
- Gene sets: **50**
- Raw gene entries (with repetition across sets): **7321**
- Unique genes across all sets (**the universe**): **4383**
- Gene identifier type: HGNC gene symbols (uppercase alphanumeric, e.g. A2M, AAAS, AADAT, AARS1)
- Sets containing an internally duplicated gene: **0**
- Empty or malformed lines: **0**
- Set size: min 32, 25th 98, median 180, 75th 200, max 200

## Universe sizes used for every hypergeometric test

| Database | N (unique genes in the local GMT) |
|---|---|
| GO Biological Process | **14697** |
| KEGG | **8078** |
| MSigDB Hallmark | **4383** |

These replace the historical fixed background of ~20,000 genes. All four hypergeometric quantities are defined inside the same universe: N = |universe_DB|; K = pathway genes present in universe_DB; n = module genes present in universe_DB; k = their overlap.
