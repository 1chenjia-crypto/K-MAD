# Reference set C — DIRECT disease-specific + somatic-driver-retained OT reference

Final reference-audit round. Benchmark evaluator (`final_adapted_corepeel`) is UNCHANGED;
the only variable changed here is Open Targets disease-reference construction.

## Construction rule (frozen before viewing benchmark rankings)
- Query `associatedTargets(enableIndirect: false)` → DIRECT associations only (no ontology
  propagation). OT release 26.06 (GraphQL API 26.6.3).
- Qualifying whitelist (non-literature/pathway/expression/animal-model high-confidence):
  - germline/clinical: gwasCredibleSets, geneBurden, eva, genomicsEngland, gene2Phenotype,
    uniprotVariants, orphanet, clingen
  - somatic driver:    cancerGeneCensus, intogen, evaSomatic, cancerBiomarkers
- Include gene iff ≥1 qualifying datasource score>0 in the DIRECT data.
- Direct evidence makes somatic-driver support disease-attributable (no pan-cancer bleed).
- Genes with literature evidence are kept if they also have a qualifying source; literature-only
  / pathway-only / expression-only / animal-only genes are excluded.

## Disease IDs and sizes
| reference | disease id | direct targets | ref size (C) | somatic | germline/clinical |
|---|---|---|---|---|---|
| HCC (hepatocellular carcinoma) | MONDO_0007256 | ~ | 120 | 111 | 16 |
| Cirrhosis (cirrhosis of liver) | MONDO_0005155 | ~ | **1** | 0 | 1 |
| colorectal_adenoma | MONDO_0005484 | ~ | **1** | 0 | 1 |
| colorectal_adenocarcinoma | MONDO_0005008 | ~ | 82 | 82 | 0 |
| melanocytic_nevus | MONDO_0005073 | 232 | **0** | 0 | 0 |
| melanoma (cutaneous melanoma) | MONDO_0005012 | 3506 | 30 | 30 | 0 |

**Data-availability limitation:** the precursor/benign terms (cirrhosis, colorectal adenoma,
melanocytic nevus) have ≤1 direct high-confidence association in OT — too sparse to serve as a
benchmark reference. This is a property of Open Targets, not a modeling choice. Only the three
cancer references (HCC, colorectal adenocarcinoma, cutaneous melanoma) are evaluable under C.

## Specificity audit (the whole point)
CRC-adenocarcinoma ∩ melanoma: pan-cancer indirect (A) = **92% (738 genes)** →
direct (C) = **Jaccard 0.10, 10 genes** (BRAF, CDKN2A, NBEA, NF1, NRAS, PBRM1, PIK3CA, PTEN,
TP53, TSC1 — genuine shared cancer drivers, not wholesale ontology duplication). Direct
associations remove the pan-cancer contamination while retaining real, disease-attributable
somatic drivers.

## Benchmark result under C (frozen evaluator), by supported_fraction
- Final per-disease benchmark results are reported in Supplementary Table S3.
- colorectal_adenocarcinoma: **K-MAD #1** (55/158 = 0.348)
- melanoma: **K-MAD #1** (94/440 = 0.214)

Fractions are well-separated (not saturated). MCODE's earlier "win" under the pan-cancer
reference is revealed as a saturation artifact — under the clean direct reference MCODE drops
to #4–6. By absolute supported-pathway count K-MAD is #4–6 (ClusterONE #1); this is the
module-count confound present under every reference.

## A/B/C comparison
See `../reference_ABC_kmad_comparison.tsv`. K-MAD supported_fraction rank:
A (pan-cancer, contaminated): 5/6 #1 · B (germline/clinical, somatic-stripped): 3/6 #1 ·
C (direct, most defensible): 3/3 evaluable cancers #1.

## Files
- `ref_C_<disease>.json` — per-gene qualifying/somatic/germline/literature source record.
- `ref_C_build_audit.tsv` — per-reference composition audit.
- `benchmark_C_direct.tsv` — frozen-evaluator results on the three evaluable references.
