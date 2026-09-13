#!/usr/bin/env python3
"""STEP 1 — resolution sensitivity for Reviewer 2 Major Concern 3.

Re-runs ONLY the Leiden step of the frozen HCC main pipeline (K-Agent semantic prior ->
DEWR reconstruction -> Leiden) at resolution 1.0 / 1.5 / 2.0, seed 42.

Nothing else changes: DEWR coefficients, K-Agent parameters, candidate gene universe and
disease reference are read from the same frozen files the main analysis used. Only
`resolution_parameter` varies. Output goes to a NEW directory; results/ablation is not touched.
"""
# --- K-MAD release: project-root resolution (added during packaging) -----------
import os as _os
PROJECT_ROOT = _os.environ.get(
    'KMAD_PROJECT_ROOT',
    _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')))
# -------------------------------------------------------------------------------
import json, os, sys

sys.path.insert(0, PROJECT_ROOT + "/bib-kmad/scripts")
import run_ablation_leiden as A

OUT = PROJECT_ROOT + "/bib-kmad/benchmark/cirrhosis-hcc/resolution_sensitivity/leiden"
RESOLUTIONS = [1.0, 1.5, 2.0]
SEED = 42

os.makedirs(OUT, exist_ok=True)
cfg = json.load(open(A.DEWR_CONFIG, encoding="utf-8"))
ablations = A.build_ablation_edges(cfg)
name, desc, edges = [a for a in ablations if a[0] == "A7_full_kmad"][0]
print("A6 edge set: %d edges, %d nodes"
      % (len(edges), len(set(edges.gene1) | set(edges.gene2))))
print("min_module_size = %d (frozen default)" % A.MIN_MODULE_SIZE)

mods, agg = A.run_leiden_for_ablation(
    name=name, desc=desc, edges=edges, output_dir=OUT,
    resolutions=RESOLUTIONS, seeds=[SEED], min_module_size=A.MIN_MODULE_SIZE)

for a in agg:
    print("  r=%.1f  raw_clusters=%d  valid_modules=%d  modularity=%.6f  nodes=%d edges=%d"
          % (a["Resolution"], a["Raw_Clusters"], a["Valid_Modules"], a["Modularity"],
             a["Graph_Nodes"], a["Graph_Edges"]))
print("wrote", OUT)
