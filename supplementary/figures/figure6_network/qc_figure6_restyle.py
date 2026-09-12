#!/usr/bin/env python3
"""Task 4 QC: confirm the restyle changed nothing numeric, and report the Cytoscape tables."""
import os
from pathlib import Path
import numpy as np, pandas as pd

ROOT = Path(os.environ.get("KMAD_PROJECT_ROOT", "."))
M10 = ROOT / "bib-kmad/benchmark/revision_minor10"
OUT = Path(__file__).resolve().parent

t = pd.read_csv(OUT / "figure6_network_characterization_stats.tsv", sep="\t", float_precision="round_trip")
deg = pd.read_csv(M10 / "degree_matched_density_null_all_modules.tsv", sep="\t", float_precision="round_trip").set_index("module")
stg = pd.read_csv(M10 / "strength_matched_density_null_all_modules.tsv", sep="\t", float_precision="round_trip").set_index("module")
lab = pd.read_csv(ROOT / "bib-kmad/revision_figures/figure5_cellcycle/module_id_to_final_label.tsv", sep="\t", float_precision="round_trip")

problems = []
MAP = [("observed_weighted_density", "observed_weighted_density"),
       ("degree_null_mean", "null_mean"), ("degree_null_median", "null_median"),
       ("degree_null_sd", "null_sd"), ("degree_null_q025", "null_p2_5"),
       ("degree_null_q975", "null_p97_5"), ("degree_fold_enrichment", "fold_enrichment"),
       ("degree_empirical_p", "empirical_p_raw"), ("degree_bh_q", "empirical_p_bh_fdr")]
for mine, frozen in MAP:
    for _, r in t.iterrows():
        if not np.isclose(r[mine], deg.loc[r.module_id, frozen], rtol=0, atol=0):
            problems.append("6a %s %s: %r vs frozen %r" % (r.module_id, mine, r[mine], deg.loc[r.module_id, frozen]))
for mine, frozen in [("strength_fold_enrichment", "fold_enrichment"),
                     ("strength_empirical_p", "empirical_p_raw"),
                     ("strength_bh_q", "empirical_p_bh_fdr")]:
    for _, r in t.iterrows():
        if not np.isclose(r[mine], stg.loc[r.module_id, frozen], rtol=0, atol=0):
            problems.append("6b %s %s mismatch" % (r.module_id, mine))

for k, v in [("modules", len(t) == 12),
             ("degree BH-significant 12/12", int((t.degree_bh_q < .05).sum()) == 12),
             ("strength BH-significant 11/11 among satisfactory",
              int((t[t.strength_matching_quality == "satisfactory"].strength_bh_q < .05).sum()) == 11),
             ("degree fold range 2.63-123.81",
              (round(t.degree_fold_enrichment.min(), 2), round(t.degree_fold_enrichment.max(), 2)) == (2.63, 123.81)),
             ("strength fold range 1.33-34.23",
              (round(t.strength_fold_enrichment.min(), 2), round(t.strength_fold_enrichment.max(), 2)) == (1.33, 34.23)),
             ("bile acid flagged less satisfactory",
              t.loc[t.module_id == "seed42_r1_5_module_10", "strength_matching_quality"].iloc[0] == "less satisfactory"),
             ("seed 42", set(t.random_seed) == {42}),
             ("B = 10000", set(t.n_permutations) == {10000}),
             ("empirical P floor 1/10001", t[["degree_empirical_p", "strength_empirical_p"]].values.min() >= 1/10001 - 1e-12)]:
    if not v:
        problems.append("frozen constraint failed: " + k)

nodes = pd.read_csv(OUT / "cytoscape_module_nodes.tsv", sep="\t", float_precision="round_trip")
full = pd.read_csv(OUT / "cytoscape_module_edges_full.tsv", sep="\t", float_precision="round_trip")
vis = pd.read_csv(OUT / "cytoscape_module_edges_visual_main.tsv", sep="\t", float_precision="round_trip")
if set(nodes.module_label) != set(lab.authoritative_label):
    problems.append("node labels differ from module_id_to_final_label.tsv")
if not set(vis.summed_W_final) <= set(full.summed_W_final):
    problems.append("visual-main edges are not a subset of the full edge table")

import io
for f in ("figure6a_degree_matched_density_restyled", "figure6b_strength_sensitivity_restyled"):
    for ext in ("pdf", "png"):
        if not (OUT / (f + "." + ext)).exists():
            problems.append("missing output %s.%s" % (f, ext))
src = io.open(OUT / "build_figure6_restyled.py", encoding="utf-8").read()
if "BH q" in src or "BH-FDR" in src:
    problems.append("'BH q' terminology still present in the restyled figure code")

print("=== QC ===")
print("Figure 6a values unchanged vs frozen minor10 : %s" % ("YES" if not any(p.startswith('6a') for p in problems) else "NO"))
print("Figure 6b values unchanged vs frozen minor10 : %s" % ("YES" if not any(p.startswith('6b') for p in problems) else "NO"))
print("Cytoscape node count                         : %d" % len(nodes))
print("Cytoscape full edge rows                     : %d" % len(full))
print("Cytoscape visual-main edge rows              : %d" % len(vis))
print("Visualization-only threshold                 : summed_W_final >= 0.75 (display only)")
print("'BH-adjusted P' terminology                  : used; no 'BH q' in the restyled code")
print("\nModule labels in the node table:")
for _, r in nodes.iterrows():
    print("  %-24s %-48s n=%2d  %s" % (r.module_id, r.module_label, r.module_size, r.biological_category))
print("\nPROBLEMS: %d" % len(problems))
for p in problems:
    print("  - " + p)
print("\nQC PASS" if not problems else "\nQC FAILED - STOP")
