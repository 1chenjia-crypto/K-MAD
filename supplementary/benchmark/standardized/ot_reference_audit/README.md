# Open Targets ge1 disease-reference audit

## What ge1 does (confirmed correct)
- Rule: a gene is included iff it has >=1 **qualifying non-literature** high-confidence
  source (12-source whitelist: gwasCredibleSets, geneBurden, eva, genomicsEngland,
  gene2Phenotype, uniprotVariants, orphanet, clingen, cancerGeneCensus, intogen,
  evaSomatic, cancerBiomarkers).
- Invariant `included_ge1 == (n_qualifying_nonliterature >= 1)` holds with **0 violations**
  for all four disease references.
- Literature genes are **not deleted**: genes with literature evidence are kept if they
  also have a qualifying source; genes supported ONLY by literature were never included
  (CRC-adeno: 5501 such genes excluded — never qualified, not "deleted").
- Whitelist correctly **excludes** uniprotLiterature, europepmc (literature), reactome
  (pathway), expressionAtlas (expression), impc (animal model), crispr/crisprScreen.

## The real problem: references are PAN-CANCER, not disease-specific
Driven overwhelmingly by cancerGeneCensus (a pan-cancer somatic driver catalog) plus
Open Targets **indirect** (ontology-propagated) associations.

| reference | ge1 | dominant source | only-somatic-pancancer | disease-specific? |
|---|---|---|---|---|
| HCC | 842 | cancerGeneCensus 88% | — | NO (pan-cancer) |
| Cirrhosis | 240 | gwasCredibleSets 97% | — | YES (germline GWAS) |
| colorectal_adenoma | 519 | cancerGeneCensus 79% | 79.6% | NO |
| colorectal_adenocarcinoma | 800 | cancerGeneCensus 93% | 93.5% | NO |
| melanocytic_nevus | 292 | cancerGeneCensus 83% | 83.2% | NO |
| melanoma | 1129 | cancerGeneCensus 63% | 62.9% | partly |

**Smoking gun:** colorectal_adenocarcinoma reference ∩ melanoma reference = **738 genes
= 92% of the CRC reference** — two different-organ cancers share almost the same
"disease" gene set. Restricting to germline/clinical-specific sources collapses that
overlap to a single gene (TERT).

## Consequence for the benchmark
With a pan-cancer reference, "disease-supported pathway" ≈ "any cancer pathway", so
supported_fraction saturates and canonical-pathway methods (MCODE) are favored. The
benchmark measures generic cancer-pathway recovery, not disease-context specificity.

## Provenance
The `<disease>.tsv` files are Open Targets Platform disease-page "Associated targets"
web exports (downloaded 2026-08-28; no local generation script). OT Platform disease
pages default to **indirect** associations (ontology descendants included), consistent
with the CGC pan-cancer propagation observed here.

## Disease-specific alternative (germline/clinical sources only), sizes
colorectal_adenoma 519->106 · colorectal_adenocarcinoma 800->52 ·
melanocytic_nevus 292->49 · melanoma 1129->419 · Cirrhosis ~unchanged (already GWAS).

## Files
- `<disease>_gene_level_audit.tsv` — per-gene: included_ge1, qualifying/literature/other
  sources, somatic-pancancer vs germline/clinical counts.
- `qualifying_source_composition.tsv` — per disease per source: genes_with / uniquely_from.
