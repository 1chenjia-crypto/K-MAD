# Q2 — module-level disease-gene concentration

Direct test (no pathways): does each method concentrate Open Targets disease-reference
genes INTO its modules? All six methods cluster the SAME scenario PPI network, so the
node background is identical across methods within a scenario → fair comparison.

Per module: hypergeometric enrichment of reference genes (population = network nodes),
BH FDR<0.05 within method. Metrics: n_enriched_modules, recovery_in_enriched (=disease
genes in enriched modules / capturable disease genes), concentration (=disease genes in
enriched modules / disease genes in any module), mean_purity_enriched, best-module stats.

Two reference sets are reported (`reference_set` column):
- `disease_specific` — germline/clinical ge1 (option B).
- `pan_cancer_ge1` — full ge1 (more genes, more power).

## Key limitation: POWER
These module networks are built from differentially-expressed genes; OT disease-reference
genes that are also DE (hence in-network) are FEW. Capturable disease genes per scenario:

| reference | disease_specific ∩ net | pan_cancer_ge1 ∩ net |
|---|---|---|
| HCC | 3 | 23 |
| Cirrhosis | 10 | 10 |
| colorectal_adenoma | 7 | 25 |
| colorectal_adenocarcinoma | 2 | 39 |
| melanocytic_nevus | 7 | 31 |
| melanoma | 37 | 103 |

With so few in-network reference genes, **HCC and Cirrhosis yield 0 significantly-enriched
modules for every method** — the flagship scenario cannot be resolved at the module level.
Only CRC and melanoma (pan_cancer_ge1) have any power.

## Honest result (pan_cancer_ge1, where powered)
- Recovery (recall) is led by large-community methods (Louvain, PPI-Leiden): a big
  community absorbs many disease genes into one enriched module.
- K-MAD leads on **concentration** and often **purity** (disease genes packed into few,
  cleaner modules) on CRC references, but is mid-pack on recovery.
- No method — including K-MAD — is a uniform #1 across references and metrics.

Conclusion: module-level concentration does NOT establish uniform K-MAD dominance either.
K-MAD's signature is balance (competitive recovery with higher concentration/purity),
not a single-metric sweep.
