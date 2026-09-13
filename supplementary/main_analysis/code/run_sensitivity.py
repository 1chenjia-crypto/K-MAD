#!/usr/bin/env python3
"""Sensitivity analyses.  These do NOT feed the main tables.

Three separate sources of variation, never pooled and never averaged into a main-analysis
count:

  S1  GAT seed      A6 and A5 over GAT seeds 42-51, Leiden seed 42.
                    A4 and A7 have no GAT seed -- A7 (no GAT) is deterministic
                    given its inputs -- so a ten-run A6 against a one-run A7 is not a
                    symmetric repeated experiment and is not presented as one.
  S2  Leiden seed   A6, A4 and A7 over Leiden seeds 42-46 on their
                    own primary graph.
  S3  resolution    A6 and A2 over resolutions 0.6-2.5.

Every row is a single run with integer counts.  Summary rows are labelled explicitly as
median / min / max and never mixed with the per-run integers.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "tables"
PKG = HERE.parents[1] / "final-kmad-gat" / "K-MAD_GAT"
sys.path.insert(0, str(PKG))
sys.path.insert(0, str(HERE))

from agents.dewr_agent import dewr_gat_core as core                    # noqa: E402
from benchmark.kmad_gat_eval import arms as pkg_arms, evaluate         # noqa: E402
import arms_config as AC                                              # noqa: E402

SCEN = ["HCC", "CRC", "MEL"]
LABEL = {"HCC": "HCC", "CRC": "colorectal adenocarcinoma", "MEL": "melanoma"}
GRID = [0.6, 0.8, 1.0, 1.2, 1.5, 1.8, 2.0, 2.5]


class _PairView:
    def __init__(self, sc, pairs):
        self.pairs, self._sc = pairs, sc

    def __getattr__(self, k):
        return getattr(self._sc, k)


def score(sc, pairs, w, scen, pathways, universe, seed=42, res=1.5):
    mods, _, _ = core.leiden_partition(_PairView(sc, pairs), w, seed=seed, resolution=res)
    mm = [("M%02d" % (i + 1), set(m)) for i, m in enumerate(mods)]
    s, _ = evaluate.evaluate(mm, scen, pathways, universe)
    return dict(modules=len(mm), genes_in_raw_communities=sum(len(g) for _, g in mm),
                significant_pathways=s["unique_significant_pathways"],
                supported_pathways=s["unique_supported_pathways"],
                supported_fraction=round(s["supported_fraction"], 4))


def summarise(df, keys, label):
    rows = []
    for vals, g in df.groupby(keys):
        vals = vals if isinstance(vals, tuple) else (vals,)
        r = dict(zip(keys, vals))
        r.update(row_type="SUMMARY (median; min-max)", n_runs=len(g))
        for c in ["modules", "genes_in_raw_communities", "significant_pathways",
                  "supported_pathways", "supported_fraction"]:
            r[c] = "%.4g (%.4g-%.4g)" % (np.median(g[c]), g[c].min(), g[c].max())
        r["summary_of"] = label
        rows.append(r)
    return rows


def main():
    pathways, universe = evaluate.load_pathways()
    s1, s2, s3 = [], [], []

    for scen in SCEN:
        z42 = np.load(PKG / "frozen_outputs" / scen / "gat_embeddings.npy")
        sc, w42 = pkg_arms.build(scen, z42)

        # ---- S1: GAT seed, for the two GAT-dependent arms only -------------------
        for seed in core.GAT_SEEDS:
            z = z42 if seed == 42 else core.refine_embeddings(sc, seed=seed)[0]
            _, w = pkg_arms.build(scen, z)
            for arm, key in ((AC.FULL, "C5_gat"), ("A5_semantic_final", "C6_semantic_only_gat")):
                r = score(sc, w[key][0], w[key][1], scen, pathways, universe)
                r.update(scenario=LABEL[scen], arm=arm, gat_seed=seed, leiden_seed=42,
                         resolution=1.5, row_type="single run (integer counts)")
                s1.append(r)

        # ---- S2: Leiden seed, on each arm's own primary graph ---------------------
        for arm, key, note in ((AC.FULL, "C5_gat", "GAT seed 42 graph"),
                               ("A4_topology_semantic", "C4_no_sparse", "deterministic graph"),
                               ("A6_full_no_gat", "C5_raw", "deterministic graph")):
            for ls in core.LEIDEN_SEEDS:
                r = score(sc, w42[key][0], w42[key][1], scen, pathways, universe, seed=ls)
                r.update(scenario=LABEL[scen], arm=arm, graph=note, leiden_seed=ls,
                         resolution=1.5, row_type="single run (integer counts)")
                s2.append(r)

        # ---- S3: resolution ------------------------------------------------------
        for arm, key in ((AC.FULL, "C5_gat"), ("A2_topology_only", "C2_topology_only")):
            for res in GRID:
                r = score(sc, w42[key][0], w42[key][1], scen, pathways, universe, res=res)
                r.update(scenario=LABEL[scen], arm=arm, gat_seed=42, leiden_seed=42,
                         resolution=res, row_type="single run (integer counts)")
                s3.append(r)
        print("%s done" % LABEL[scen])

    d1 = pd.DataFrame(s1)
    d1 = pd.concat([d1, pd.DataFrame(summarise(d1, ["scenario", "arm"], "GAT seeds 42-51"))],
                   ignore_index=True)
    d1.to_csv(OUT / "S1_sensitivity_gat_seed.tsv", sep="\t", index=False)

    d2 = pd.DataFrame(s2)
    d2 = pd.concat([d2, pd.DataFrame(summarise(d2, ["scenario", "arm"], "Leiden seeds 42-46"))],
                   ignore_index=True)
    d2.to_csv(OUT / "S2_sensitivity_leiden_seed.tsv", sep="\t", index=False)

    pd.DataFrame(s3).to_csv(OUT / "S3_sensitivity_resolution.tsv", sep="\t", index=False)
    print("written -> tables/S1, S2, S3")


if __name__ == "__main__":
    main()
