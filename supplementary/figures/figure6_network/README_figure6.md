# Figure 6 — network characterization of the frozen 12-module K-MAD partition

Replaces the old five-module size-matched permutation figure. **Plotting and table assembly
only.** The frozen analysis definition, module membership, DEWR network, matching algorithm,
random seed and statistical procedure are untouched; every number is read from
`bib-kmad/benchmark/revision_minor10/`, which was frozen on 2026-09-03.

## Frozen inputs (not recomputed)

| Item | Value | Source |
|---|---|---|
| Network | 195 nodes / 752 edges, weight `W_final` | `runs/PPI_verify/module/dewr_main_reconstructed_edges.csv` (sha256 in the manifest) |
| Partition | 12 retained K-MAD modules, 191 assigned genes | `revision_frozen_benchmark_r1_5_20260901/.../A7_full_kmad/all_modules.csv` |
| Statistic | weighted module density = Σ internal `W_final` / number of possible undirected within-module pairs | frozen |
| Primary null | 10,000 degree-matched permutations | `degree_matched_density_null_all_modules.tsv` |
| Sensitivity null | 10,000 strength-matched permutations | `strength_matched_density_null_all_modules.tsv` |
| Seed | 42 | frozen |
| Empirical P | (b + 1)/(B + 1), B = 10,000, one-sided; floor 1/10001 = 9.999 × 10⁻⁵ | frozen |
| BH | across the 12 modules, degree and strength as two independent families | frozen |
| Module labels | joined by `module_id` | `revision_figures/figure5_cellcycle/module_id_to_final_label.tsv` |

**The only derived quantities** are the 25th/75th percentiles of the frozen 10,000 stored
draws, which the frozen summary table does not carry (it stores 2.5/97.5 only). They are
percentiles of the frozen sample, not a new analysis.

## Statistical checks (all pass)

- 12 frozen modules.
- **12/12 BH-significant under the degree-matched null** (FDR ≤ 2.0 × 10⁻⁴) — matches the frozen response.
- **11/11 BH-significant under the strength-matched null among modules with satisfactory matching.**
- Degree-matched fold enrichment: **2.63** (cell-cycle execution) to **123.81** (glycerolipid/monoacylglycerol metabolism).
- Strength-matched fold enrichment: **1.33** (cell-cycle execution) to **34.23** (lipoprotein/cholesterol remodeling).
- Bile acid/sterol transport (`seed42_r1_5_module_10`, n = 7): strength matching **−12.79 %**,
  outside the pre-set ±10 % criterion → *less satisfactory*; its degree matching is **+5.33 %** → satisfactory.
- Minimum attainable empirical P = 1/10001 = 9.999 × 10⁻⁵; 11/12 modules are censored at that
  floor under each null.

The old size-matched fold values (2.25–19.29 range) are **not** used anywhere.

## Design decisions

**Panel a row order: descending observed weighted density.** The x axis *is* weighted density,
so this puts the observed points on a monotone diagonal and makes each observed-vs-null gap
readable at a glance; ordering by fold enrichment scatters the points across the axis. Fold
enrichment is carried in the right-hand annotation column instead.

**Panel a encoding.** One accent colour (`#B22222`, the manuscript's statistical accent) for the
observed value only; the matched null is grey throughout (line = 2.5–97.5 %, bar = 25–75 %,
tick = median). No per-module colours. The key is drawn from the real marks in a reserved header
band rather than as leader-line labels, because the observed points span the full axis and any
anchored label would land on another module's mark.

**Panel b scale.** Fold enrichment spans 1.33–123.81, strongly skewed, so both axes are log₂
with tick labels shown as fold values. Labels are placed by a deterministic routine: fixed
candidate-offset order, first position whose rendered box clears every placed label, every data
point and the axes edge. Labelled modules are chosen by a fixed rule — the three largest
|log₂ degree fold − log₂ strength fold| deviations, plus the smallest degree fold, plus the
matching-flagged module — which returns 4 of 12.

**Supplementary figure layout.** Module centroids on a circle with nodes spring-laid within each
module (seed 42). A plain global spring layout collapses this graph into an unreadable blob
because module densities differ enormously. Position carries no quantitative meaning; this is
stated in the figure footnote. Descriptive only, not independent validation.

## Outputs

```
figure6a_degree_matched_density.pdf / .png          (600 dpi)
figure6b_strength_sensitivity.pdf / .png            (600 dpi)
figureS_network_overview.pdf / .png                 (600 dpi)
figure6_network_characterization_stats.tsv          12 rows, all requested columns
figure6_degree_null_long.tsv                        120,000 rows (12 x 10,000)
figure6_strength_null_long.tsv                      120,000 rows (12 x 10,000)
figureS_module_connectivity_matrix.tsv              12 x 12 summed W_final
build_figure6_tables.py / build_figure6_panels.py / build_figureS_network.py
audit_figure6_render.py
```

## Caption

**Figure 6. Topology-matched network characterization of the frozen K-MAD partition.**
**(a)** Weighted module density of each of the 12 frozen K-MAD modules in the frozen DEWR network
(195 nodes, 752 topology-supported edges, weight W_final), against a size-preserving,
degree-matched null of 10,000 permutations (seed 42). Grey line, null 2.5–97.5 %; grey bar,
25–75 %; grey tick, null median; red diamond, observed weighted density. Modules are ordered by
descending observed density. Right-hand columns give the fold enrichment over the null mean and
the Benjamini–Hochberg-adjusted empirical P across the 12 modules. One-sided empirical
P = (b + 1)/(B + 1) with B = 10,000, so the attainable minimum is 9.999 × 10⁻⁵; 11 of 12 modules
sit at that floor. All 12 modules remain significant after degree matching and BH correction.
**(b)** Sensitivity of the fold enrichment to the matching statistic: degree-matched versus
strength-matched fold enrichment, one point per module, both axes log₂ with fold-value tick
labels. Dashed line, equal fold enrichment; grey lines mark fold = 1. Only modules meeting a
fixed outlier rule are labelled. †Bile acid/sterol transport is drawn as an open point because
its strength matching deviates by −12.8 %, outside the pre-set ±10 % criterion; its
strength-matched result should not be interpreted, while its degree-matched result (+5.3 %
matching) stands. This is a topology-matched characterization of the reconstructed DEWR network,
not an independent external validation.
