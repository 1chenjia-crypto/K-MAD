# K-MAD pathway-recovery benchmark — main table, sensitivity, ablation, and methods

Adapted Core&Peel benchmark. Evaluator frozen in `final_adapted_corepeel/`; disease reference
in `direct_reference/` (Open Targets 26.06, **direct** associations). No module-discovery rerun,
no baseline re-tuning, no membership edits, no threshold tuned for any method's rank.

**Two disclosures kept explicit throughout (see also the Reference-construction note and
Limitations):** (i) pairwise significance (Fisher's exact + BH-FDR) is reported alongside the
ranks, and the ranks are NOT uniformly significant; (ii) the direct reference (C) was adopted
**after** the pan-cancer (A) and germline/clinical (B) references had been computed — its
justification rests on an independent, result-blind property of Open Targets (direct vs
ontology-propagated associations), not on a pre-registered blind selection.

Reference sizes used throughout: **C (direct, primary): HCC 120 / colorectal adenocarcinoma 82
/ cutaneous melanoma 30 genes.** The older "842 / 240" figures belong to reference A
(pan-cancer, indirect) and appear only in the sensitivity analysis; B (germline/clinical) sizes
are HCC 142 / CRC-adeno 52 / melanoma 419. Do not mix these across tables.

---

## Table 1 (MAIN) — adapted Core&Peel pathway-recovery benchmark, direct disease-specific OT reference

Six module-discovery methods on a shared per-scenario PPI network. Metric: unique
disease-supported Reactome pathways / unique significant Reactome pathways. `p (FDR)` = Fisher's
exact test of each baseline's supported fraction vs K-MAD, Benjamini–Hochberg-corrected across
the five within-disease comparisons; `*` = FDR < 0.05. Methods ordered by supported fraction.

### Hepatocellular carcinoma (reference C: 120 genes)

| Method | Modules | Sig. pathways | Supported | Supported fraction (95% Wilson CI) | vs K-MAD: p (FDR) | Frac. rank | Abs. rank |
|---|--:|--:|--:|--|--|--:|--:|
| **K-MAD** | 12 | 237 | 102 | **0.430 (0.369–0.494)** | — | **1** | 4 |
| Louvain | 13 | 259 | 95 | 0.367 (0.310–0.427) | 0.168 (0.168) | 2 | 5 |
| PPI-Leiden | 15 | 300 | 108 | 0.360 (0.308–0.416) | 0.109 (0.168) | 3 | 3 |
| MCODE | 6 | 112 | 39 | 0.348 (0.266–0.440) | 0.162 (0.168) | 4 | 6 |
| MCL | 38 | 405 | 135 | 0.333 (0.289–0.381) | 0.018 (0.044)\* | 5 | 2 |
| ClusterONE | 50 | 483 | 159 | 0.329 (0.289–0.372) | 0.008 (0.042)\* | 6 | 1 |

K-MAD significantly exceeds the two high-fragmentation methods (MCL, ClusterONE) but is
statistically **tied** with PPI-Leiden, Louvain and MCODE.

### Colorectal adenocarcinoma (reference C: 82 genes)

| Method | Modules | Sig. pathways | Supported | Supported fraction (95% Wilson CI) | vs K-MAD: p (FDR) | Frac. rank | Abs. rank |
|---|--:|--:|--:|--|--|--:|--:|
| **K-MAD** | 11 | 158 | 55 | **0.348 (0.278–0.425)** | — | **1** | 6 |
| ClusterONE | 59 | 501 | 161 | 0.321 (0.282–0.363) | 0.560 (0.560) | 2 | 1 |
| PPI-Leiden | 21 | 345 | 110 | 0.319 (0.272–0.370) | 0.540 (0.560) | 3 | 3 |
| MCL | 37 | 398 | 121 | 0.304 (0.261–0.351) | 0.314 (0.524) | 4 | 2 |
| Louvain | 19 | 334 | 100 | 0.299 (0.253–0.351) | 0.299 (0.524) | 5 | 4 |
| MCODE | 18 | 263 | 72 | 0.274 (0.223–0.331) | 0.125 (0.524) | 6 | 5 |

K-MAD ranks first **nominally only**: it is not statistically distinguishable from any baseline
(all FDR ≥ 0.52). This scenario should be described as "competitive", not "significantly best".

### Cutaneous melanoma (reference C: 30 genes)

| Method | Modules | Sig. pathways | Supported | Supported fraction (95% Wilson CI) | vs K-MAD: p (FDR) | Frac. rank | Abs. rank |
|---|--:|--:|--:|--|--|--:|--:|
| **K-MAD** | 18 | 440 | 94 | **0.214 (0.178–0.254)** | — | **1** | 5 |
| PPI-Leiden | 30 | 821 | 134 | 0.163 (0.140–0.190) | 0.031 (0.031)\* | 2 | 3 |
| Louvain | 24 | 686 | 109 | 0.159 (0.133–0.188) | 0.021 (0.027)\* | 3 | 4 |
| MCODE | 19 | 367 | 54 | 0.147 (0.115–0.187) | 0.017 (0.027)\* | 4 | 6 |
| MCL | 112 | 1037 | 152 | 0.147 (0.126–0.169) | 0.002 (0.005)\* | 5 | 2 |
| ClusterONE | 166 | 1114 | 157 | 0.141 (0.122–0.163) | 0.001 (0.004)\* | 6 | 1 |

K-MAD significantly exceeds **all five** baselines (FDR ≤ 0.031).

**Summary (significance-aware).** K-MAD attains the highest disease-supported functional-pathway
fraction in all three cancer contexts, but the strength of that lead differs and is reported
honestly: **melanoma** — significantly best over all baselines (FDR ≤ 0.031); **HCC** —
significantly best over the high-fragmentation methods (MCL, ClusterONE) and tied with the
Leiden-family methods and MCODE; **colorectal adenocarcinoma** — nominally first but not
statistically separable from any baseline. Under global BH correction across all 15 comparisons,
3 remain significant (HCC vs ClusterONE; melanoma vs MCL and ClusterONE), with several melanoma
comparisons marginal (FDR 0.05–0.07). K-MAD reaches these fractions with far fewer significant
pathways than the highest-yield methods (e.g. HCC 237 vs ClusterONE 483), i.e. its pathways are
more concentrated on disease-relevant biology; on the raw count of supported pathways
(Core&Peel's original metric) the high-fragmentation methods lead, because absolute yield scales
with module count — hence we report the size-normalized fraction alongside the absolute count.
Source: `direct_reference/benchmark_C_direct.tsv`, `direct_reference/significance_fisher_C.tsv`.

---

## Table 2 (SENSITIVITY) — rank robustness to disease-reference construction, and why C was used

Same frozen evaluator; only the Open Targets reference changes.
- **A — pan-cancer high-confidence (ge1, indirect / ontology-propagated).** This was the
  reference the benchmark was *first* run with.
- **B — disease-specific germline/clinical (indirect, somatic drivers removed).**
- **C — disease-specific direct (somatic drivers retained); used as primary.**

| Reference | HCC: K-MAD frac (rank; #1) | CRC-adeno: K-MAD frac (rank; #1) | Melanoma: K-MAD frac (rank; #1) |
|---|---|---|---|
| A pan-cancer | 0.726 (#1; K-MAD) | 0.861 (#1; K-MAD) | 0.875 (#1; K-MAD) |
| B germline/clinical | 0.295 (#1; K-MAD) | 0.076 (#2; Louvain) | 0.436 (#3; MCODE) |
| **C direct (primary)** | **0.430 (#1; K-MAD)** | **0.348 (#1; K-MAD)** | **0.214 (#1; K-MAD)** |
| CRC-adeno ∩ melanoma reference overlap | A: Jaccard 0.62 (92% overlap coef) | | C: Jaccard 0.10 |

**How to read this table, stated plainly.** The rank is sensitive to reference construction, and
C is the one of the three under which K-MAD ranks first in every scenario. We therefore do not
argue for C on the basis of that outcome. C is used because of two properties that are
independent of any method's rank:
1. **A has a disqualifying, result-blind defect for a disease-specific benchmark:** ~90% of its
   genes are shared pan-cancer drivers, so the colorectal-adenocarcinoma and melanoma references
   overlap by 92% (Jaccard 0.62). This is evident from cross-disease overlap alone, without
   looking at any method's score.
2. **"Direct" is the Open Targets–defined disease-specific view:** direct associations exclude
   evidence propagated from ancestor disease terms, which is exactly the pan-cancer
   contamination in (1); under C the CRC-adeno ∩ melanoma overlap collapses to Jaccard 0.10 (ten
   genuine shared cancer drivers: BRAF, CDKN2A, NF1, NRAS, PIK3CA, PTEN, TP53, TSC1, PBRM1, NBEA),
   while disease-attributable somatic drivers are retained.

B is not used as primary because it strips the somatic drivers that ARE the disease-relevant
genes for cancer, biologically impoverishing the reference (which is why K-MAD's rank drops under
B). Because C was selected after A and B were computed rather than pre-registered, we (i) present
all three references here with equal visibility, and (ii) rely on the significance tests in
Table 1 rather than on ranks alone.

Additional sensitivity (not shown): the enrichment background (full Reactome universe [primary]
vs DE-candidate vs PPI-eligible) does not change K-MAD's front-of-pack fraction ranking.

---

## Table 3 — component ablation (A0→A6), same evaluator + C reference, HCC endpoint

Frozen A0–A6 K-MAD component partitions re-scored with the final evaluator and the C direct HCC
reference (120 genes); discovery NOT re-run. Ablation was performed on the HCC network only
(CRC/melanoma have no ablation variants). A0 = original PPI-Leiden, A6 = full K-MAD. Consistency
anchor: A6 reproduces the K-MAD row of Table 1 (HCC) exactly (237/102/0.430).

| Variant | Modules | Sig. | Supported | Supported fraction | Δ vs A0 | Δ vs prev |
|---|--:|--:|--:|--:|--:|--:|
| A0 original PPI-Leiden | 15 | 300 | 108 | 0.360 | — | — |
| A1 node-priority only | 10 | 248 | 98 | 0.395 | +0.035 | **+0.035** |
| A2 topology-only DEWR | 13 | 260 | 110 | 0.423 | +0.063 | +0.028 |
| A3 semantic-prior only | 10 | 237 | 98 | 0.414 | +0.054 | −0.010 |
| A4 topology+semantic, no propagation | 12 | 241 | 105 | **0.436** | +0.076 | +0.022 |
| A5 semantic propagation | 9 | 252 | 108 | 0.429 | +0.069 | −0.007 |
| A6 full K-MAD | 12 | 237 | 102 | 0.430 | **+0.070** | +0.002 |

**Findings.** Node-priority is the largest single-step gain (A0→A1, +0.035); semantic components
add further gains (A2–A4); full K-MAD (A6) exceeds the PPI-Leiden baseline (A0) by +0.070
supported fraction. Caveat, stated as in the main table: the top variants (A4/A5/A6) have heavily
overlapping Wilson CIs (~0.30–0.49) and are not statistically separable — propagation does not
add on the HCC endpoint (A4 nominally highest). The defensible claims are the node-priority gain
and the cumulative +0.07 over PPI-Leiden. Source: `cirrhosis-hcc/ablation/`.

---

## Table 4 — GAT ON/OFF, same evaluator + C reference, HCC endpoint

Frozen GAT ON/OFF partitions re-scored with the final evaluator and C direct HCC reference;
discovery NOT re-run. GAT_OFF reproduces the K-MAD row of Table 1 (HCC) exactly — the default
K-MAD in the main table is the GAT-OFF configuration.

| Variant | Modules | Sig. | Supported | Supported fraction (95% Wilson CI) | Δ vs GAT_OFF |
|---|--:|--:|--:|--|--|
| GAT_OFF | 12 | 237 | 102 | 0.430 (0.369–0.494) | — |
| GAT_ON | 12 | 252 | 108 | 0.429 (0.369–0.490) | fraction −0.002; absolute +6 |

**Finding.** GAT ON and OFF are statistically indistinguishable on the HCC endpoint; GAT ON
marginally broadens recovery (+6 supported pathways) at unchanged precision.
Source: `cirrhosis-hcc/gat_on_off/`.

---

## Methods paragraph (drop-in)

**Pathway-recovery benchmark.** We adapted the pathway-based benchmarking strategy of Core&Peel
(Pellegrini et al., Sci Rep 2020) to partition-based PPI module discovery. For each disease
scenario, all methods (K-MAD, PPI-Leiden, Louvain, MCL, ClusterONE, MCODE) were applied to the
same frozen candidate-gene PPI network using each method's default/recommended parameters with a
common prespecified resolution where applicable; no method was tuned for the benchmark. The
methods therefore return partitions with very different module counts (e.g. HCC: K-MAD 12 vs
ClusterONE 50; melanoma: K-MAD 18 vs ClusterONE 166), which is a property of the algorithms, not
of the evaluation. Because the compared methods produce alternative partitions of largely the
same network, merging all detected modules before enrichment would erase method-specific
community structure; we therefore performed Reactome over-representation analysis
(ReactomePA/DOSE-compatible; full Reactome-annotated human gene universe; minGSSize = 10,
maxGSSize = 500; Benjamini–Hochberg FDR < 0.05 within each module) separately for each module,
and aggregated significant pathways at the method level after deduplication, so that a pathway
recovered by multiple modules of a method is counted once. A significant Reactome pathway was
considered disease-supported when its full gene set contained at least two disease-reference
genes, following Core&Peel. We report both the absolute number of disease-supported pathways (as
in Core&Peel) and a size-normalized supported fraction (disease-supported / total significant
pathways), the latter added to account for the large differences in pathway yield across
methods. Differences in supported fraction between K-MAD and each baseline were tested with
Fisher's exact test and Benjamini–Hochberg correction (five comparisons per disease).

**Disease reference.** As the disease reference we used high-confidence, **direct** Open Targets
associations (release 26.06; `enableIndirect = false`) rather than DisGeNET, to provide a
reproducible, structured disease-gene set that reduces dependence on literature-derived
associations (and thereby circularity with the literature signal used by K-MAD). Genes supported
only by literature, pathway, expression, or animal-model evidence were excluded; genes were
retained if they carried at least one qualifying non-literature high-confidence source
(germline/clinical: GWAS credible sets, gene burden, ClinVar/EVA, Genomics England,
Gene2Phenotype, UniProt variants, Orphanet, ClinGen; somatic: Cancer Gene Census, IntOGen, EVA
somatic, Cancer Biomarkers). We initially computed the benchmark with the standard pan-cancer
high-confidence reference; an audit showed that this indirect reference is dominated by
ontology-propagated pan-cancer driver evidence (the colorectal-adenocarcinoma and melanoma
references overlapped by 92%), making it unsuitable for disease-specific evaluation. We therefore
adopted Open Targets direct associations, which by definition exclude evidence propagated from
ancestor disease terms; under this reference the same cross-disease overlap falls to Jaccard 0.10
while disease-attributable somatic drivers are retained. The gene-membership rule of the direct
reference was fixed before its benchmark was computed. Because the choice between the
pan-cancer, germline/clinical and direct references was made after all three had been evaluated,
we report all three as sensitivity analyses (Table 2) and base our conclusions on the
significance tests rather than on ranks alone. The component ablation (A0–A6) and the GAT ON/OFF
comparison were evaluated with the identical evaluator and the same direct reference (HCC
endpoint; both were run on the HCC network), so that all benchmarking, ablation, and component
analyses use a single disease-reference definition and scoring pipeline.

**Network construction and text-mining sensitivity (drop-in for Methods).** The candidate PPI
networks were built from STRING v12.0 high-confidence interactions (combined score ≥ 700), whose
combined score integrates seven evidence channels (neighborhood, fusion, co-occurrence,
co-expression, experimental, database, text-mining). Because K-MAD also uses disease literature,
the text-mining channel is a potential second layer of literature evidence. We audited its
contribution to the frozen HCC network (752 edges): text-mining contributes to the combined
score of 99.9% of edges, but only 1.2% (9 edges) rely on text-mining alone, whereas 70.2% are
supported by the experimental or database channels. As a sensitivity analysis we recomputed the
network with the text-mining channel removed (no-text combined score ≥ 700; 418/752 edges
retained) and re-derived modules: the major disease-associated modules were preserved
(adjusted Rand index 0.64 and NMI 0.78 on commonly assigned genes; e.g. CYP-detoxification
Jaccard 0.71, cell-cycle 0.64), and the disease-support fraction was essentially unchanged (HCC
0.748→0.752, Δ +0.004; cirrhosis 0.457→0.450, Δ −0.007). We therefore describe the result as
robustness to exclusion of text-mining evidence / reduced dependence on literature-derived
interaction evidence, not as elimination of circularity. Source:
`benchmark-dataset/string_channel_audit/`, `benchmark-dataset/string_notext_sensitivity/`.

---

## Limitations (drop-in for Discussion)

**Benchmark coverage of the cirrhosis→HCC axis.** The cross-method benchmark could be applied
only to the three malignant endpoints (hepatocellular carcinoma, colorectal adenocarcinoma,
cutaneous melanoma). The corresponding precursor/benign terms that anchor our case-study
narrative — most importantly **liver cirrhosis**, and also colorectal adenoma and melanocytic
nevus — have ≤ 1 direct high-confidence Open Targets association each and cannot provide a
benchmark-grade disease reference. Consequently, the cirrhosis end of the cirrhosis→HCC
transition, although central to the biological case study, was **not** subjected to the same
cross-method external validation as the HCC end; its module assignments should be read as
descriptive rather than benchmarked. Using an indirect reference restores enough genes to
evaluate these precursor terms, but at the cost of pan-cancer / cross-tissue contamination
(Table 2, reference A); we report those results as sensitivity analyses only and do not treat
them as disease-specific validation.

**Residual circularity / information sharing.** Some information used to build the model reappears
in its evaluation, and we state where. (i) The STRING text-mining channel is a second layer of
literature evidence; we quantify and bound its effect above (text-mining exclusion changes the
disease-support fraction by ≤ 0.007), but do not claim full independence. (ii) Module internal
density is measured on the same DEWR-weighted graph used for clustering, so density statistics
characterize the partition rather than validate it against an independent network. (iii) Several
discovery-cohort expression findings involve genes that were themselves selected as HCC/cirrhosis
differentially expressed genes. Where independence cannot be guaranteed, the corresponding
results are presented as characterization of the framework's output rather than as independent
confirmation; the disease-support benchmark against Open Targets (a resource not used in network
construction or module discovery) and the text-mining-exclusion analysis are the components with
the least such dependence.

**Rank sensitivity and significance.** K-MAD's first-place ranking is not uniformly significant:
it is significantly best in melanoma, significantly best only over the high-fragmentation
methods in HCC, and a nominal (non-significant) first in colorectal adenocarcinoma. We therefore
describe K-MAD as consistently competitive and, in specific contexts, significantly superior,
rather than as uniformly best. As in the reference Core&Peel study, no single method dominates
every setting.
