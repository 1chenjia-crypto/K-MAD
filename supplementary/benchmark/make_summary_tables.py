#!/usr/bin/env python3
"""Consolidate the frozen evaluation into the two manuscript tables."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

PKG_ROOT = Path(__file__).resolve().parents[1]
RES = PKG_ROOT / "results"
SCEN = ["HCC", "colorectal adenocarcinoma", "melanoma"]
METHOD_ORDER = ["K-MAD (frozen GAT)", "PPI-Leiden", "Louvain", "MCL", "ClusterONE", "MCODE"]
ARM_ORDER = ["C0_candidate_ppi", "C1_node_priority", "C2_topology_only", "C3_prior_only",
             "C4_no_sparse", "C5_raw", "C5_gat", "C6_semantic_only_gat", "H_asrun"]


def main():
    b = pd.read_csv(RES / "benchmark_all_runs.tsv", sep="\t")
    rows = []
    for s in SCEN:
        for m in METHOD_ORDER:
            g = b[(b.scenario == s) & (b.method == m)]
            if not len(g):
                continue
            fr = g.supported_fraction.values
            rows.append(dict(
                scenario=s, method=m, n_runs=len(g),
                modules=round(float(g.modules.mean()), 1),
                genes=int(g.genes.iloc[0]),
                significant=int(round(g.significant_pathways.mean())),
                supported=int(round(g.supported_pathways.mean())),
                supported_fraction=round(float(fr.mean()), 4),
                sd=round(float(fr.std(ddof=1)), 4) if len(fr) > 1 else "",
                spread=("%.4f-%.4f over %d runs" % (fr.min(), fr.max(), len(fr))
                        if len(fr) > 1 else "%.4f [%.3f, %.3f]"
                        % (fr[0], g.wilson_low.iloc[0], g.wilson_high.iloc[0]))))
    t1 = pd.DataFrame(rows)
    t1.to_csv(RES / "TABLE1_benchmark.tsv", sep="\t", index=False)

    a = pd.read_csv(RES / "ablation_all_arms.tsv", sep="\t")
    t2 = a.pivot(index="arm", columns="scenario", values="supported_fraction")
    t2 = t2.reindex(ARM_ORDER)[SCEN].reset_index()
    desc = a.drop_duplicates("arm").set_index("arm").description
    runs = a.pivot(index="arm", columns="scenario", values="n_runs").reindex(ARM_ORDER)
    lo = a.pivot(index="arm", columns="scenario", values="fraction_min").reindex(ARM_ORDER)
    hi = a.pivot(index="arm", columns="scenario", values="fraction_max").reindex(ARM_ORDER)
    for s_ in SCEN:                       # spell out the spread wherever an arm is repeated
        t2[s_ + " (spread)"] = [
            "" if runs.loc[x, s_] == 1 else "%.4f-%.4f over %d runs"
            % (lo.loc[x, s_], hi.loc[x, s_], int(runs.loc[x, s_])) for x in t2.arm]
    t2.insert(1, "description", [desc.get(x, "") for x in t2.arm])
    t2.to_csv(RES / "TABLE2_ablation.tsv", sep="\t", index=False)

    pd.set_option("display.width", 250)
    print("=== TABLE 1 — benchmark ===")
    print(t1[["scenario", "method", "modules", "genes", "supported",
              "significant", "supported_fraction", "spread"]].to_string(index=False))
    print("\n=== TABLE 2 — ablation (supported fraction) ===")
    print(t2[["arm"] + SCEN].to_string(index=False))


if __name__ == "__main__":
    main()
