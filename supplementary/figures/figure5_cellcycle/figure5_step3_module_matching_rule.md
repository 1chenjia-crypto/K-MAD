# Figure 5 Step 3 — Cross-method "corresponding module" matching rule

## What the rule actually was

**Manual biological matching, anchored on discovery-set automatic functional annotation.
It was not an algorithmic maximum-overlap or maximum-Jaccard matching procedure.**

The three cell-cycle sets compared in the original Figure 4 / revised Figure 5a were hard-coded,
one file per method, in the historical comparison script
`${KMAD_PROJECT_ROOT}/runs/GSE63898/comparsion/cross.py` (dict `MODULE_FILES`,
docstring: "比较 MCODE, pure Leiden, KG-Leiden 中核心细胞周期模块的基因交并关系"):

| Method | Hard-coded module | Provenance |
|---|---|---|
| MCODE | `mcode/mcode_modules/Cluster_1.txt` | MCODE cluster ranked 1 |
| PPI-Leiden (pure Leiden) | `leiden/pure_leiden/modules/Leiden_r1_5_Module_3.txt` | Leiden r=1.5, seed 42 |
| K-MAD (KG-Leiden) | `DEWR_result_main/leiden/resolution_1_5/Leiden_r1_5_Module_3.txt` | Leiden r=1.5, seed 42 |

The later Venn/UpSet scripts (`cell_cycle/plot/veen_plot.py`, `cell_cycle/plot/upset.R`) read
hand-curated `module/*.txt` copies of those same three sets. No matching code exists in any of them.

## The annotation evidence the manual choice rested on

Each method's own discovery-set `module_functional_labels.csv` assigns an automatic functional label
per module. The selected module carries the cell-cycle label in every method:

| Method | Labels file | Selected module label | GO BP top term |
|---|---|---|---|
| MCODE | `GSE63898_HCC_vs_Cirrhosis/mcode/module_validation_step1/module_functional_labels.csv` | Cluster_1 = "cell cycle / mitosis module" | Mitotic Cell Cycle Phase Transition (GO:0044772) |
| PPI-Leiden | `GSE63898/leiden/pure_leiden/module_validation_step1/module_functional_labels.csv` | Module_3 = "cell cycle / mitosis module" | Mitotic Cell Cycle Phase Transition (GO:0044772) |
| K-MAD | `GSE63898/DEWR_result_main/leiden/resolution_1_5/module_validation_step1/module_functional_labels.csv` | Module_3 = "cell cycle / mitosis module" | Mitotic Cell Cycle Phase Transition (GO:0044772) |

Deterministic in MCODE and PPI-Leiden (the label is unique to one module in each), but **not**
deterministic in the K-MAD partition: the automatic labeller also assigns "cell cycle / mitosis module"
to `Leiden_r1_5_Module_9` (lipoprotein/cholesterol) and to `Leiden_r1_5_Module_11` (checkpoint
regulation). The final choice of module 03 as the *execution* module therefore required expert
interpretation and must be reported as manual biological matching, not as an automatic rule.

## Post-hoc verification (a check, not the rule)

Computed here for confirmation only; it did not generate the historical selection.
Jaccard is over gene sets of the frozen A6 (K-MAD), frozen A0 (PPI-Leiden) and MCODE partitions.

| Query | Best match in K-MAD | Best match in PPI-Leiden | Best match in MCODE |
|---|---|---|---|
| K-MAD module_03 (n=28) | — | module_03, J = 0.6750 (27 shared) | Cluster_1, J = 0.6552 (19 shared) |
| PPI-Leiden module_03 (n=39) | module_03, J = 0.6750 | — | Cluster_1, J = 0.5128 (20 shared) |
| MCODE Cluster_1 (n=20) | module_03, J = 0.6552 | module_03, J = 0.5128 | — |

The selected triple is the **unique reciprocal best match in all six directions**, and the margin is
absolute: the second-best partner in every direction has J = 0.0000 (no shared genes at all).
The manual selection therefore coincides exactly with what a reciprocal-maximum-Jaccard rule
would have returned.

For reference, the K-MAD checkpoint-regulation module (module_11, n=6) has no MCODE counterpart
(J = 0 against every MCODE cluster) and its best PPI-Leiden match is the same cell-cycle
module_03 (J = 0.1538) — all six of its genes fall inside that single 39-gene PPI-Leiden module.

## Wording for Methods / Results

> Corresponding cell-cycle modules were matched across methods by their discovery-set functional
> annotation: for each method the module whose automatic functional label and top GO Biological
> Process term identified the mitotic cell-cycle program was taken as the corresponding module.
> The assignment was made by biological interpretation rather than by an automated matching
> algorithm; post hoc, the three selected modules are each other's reciprocal maximum-Jaccard
> partners (K-MAD/PPI-Leiden J = 0.675, K-MAD/MCODE J = 0.655, PPI-Leiden/MCODE J = 0.513,
> with the next-best partner sharing no genes in every direction).

Suggested pointer: Methods, cross-method module comparison; Supplementary Table [Sx]
(`figure5_step1_definitive_reconciliation.tsv`, `figure5_step1_final_venn_decomposition.tsv`).
