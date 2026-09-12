#!/usr/bin/env python3
"""Matched-node-set check, and the sensitivity analysis it requires.

Every baseline partition is checked against its scenario's candidate node set.  HCC and
colorectal adenocarcinoma match exactly.  In melanoma the frozen baseline partitions contain
12-13 genes (about 1.3%) that are not in the K-MAD candidate PPI -- a gene-symbol mapping
difference, the same handful of symbols across all five baselines.

Rather than assert that this is negligible, the baselines are re-evaluated restricted to the
candidate node set and both results are reported.
"""
import json
import sys
from pathlib import Path

import pandas as pd

PKG_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PKG_ROOT))

from agents.dewr_agent import dewr_gat_core as core                        # noqa: E402
from benchmark.kmad_gat_eval import baselines, evaluate, statistics as st  # noqa: E402

SCENARIOS = ["HCC", "CRC", "MEL"]
MIN_MODULE_SIZE = 3


def main():
    out = PKG_ROOT / "results"
    out.mkdir(parents=True, exist_ok=True)
    pathways, universe = evaluate.load_pathways()
    rows = []

    for scen in SCENARIOS:
        sc = core.Scenario(PKG_ROOT, scen)
        cand = sc.candidate_universe()
        runs = []
        for seed in core.GAT_SEEDS:
            p = json.load(open(PKG_ROOT / "frozen_outputs" / scen
                               / ("partition_gat_seed%d.json" % seed)))
            _, det = evaluate.evaluate([(k, set(v)) for k, v in p["modules"].items()],
                                       scen, pathways, universe)
            runs.append({d["reactome_term"]: int(d["disease_supported"]) for d in det})

        for method, mods in baselines.load(scen).items():
            genes = set().union(*[g for _, g in mods])
            outside = genes - cand
            s0, d0 = evaluate.evaluate(mods, scen, pathways, universe)
            restricted = [(m, g & cand) for m, g in mods]
            restricted = [(m, g) for m, g in restricted if len(g) >= MIN_MODULE_SIZE]
            s1, d1 = evaluate.evaluate(restricted, scen, pathways, universe)
            r0 = st.compare(runs, {d["reactome_term"]: int(d["disease_supported"]) for d in d0})
            r1 = st.compare(runs, {d["reactome_term"]: int(d["disease_supported"]) for d in d1})
            rows.append(dict(scenario=scen, baseline=method,
                             genes=len(genes), genes_outside_candidate_set=len(outside),
                             pct_outside=round(100.0 * len(outside) / len(genes), 2),
                             genes_outside=";".join(sorted(outside)),
                             fraction_as_frozen=round(s0["supported_fraction"], 4),
                             fraction_restricted=round(s1["supported_fraction"], 4),
                             p_marginal_as_frozen=r0["marginal_p_median"],
                             p_marginal_restricted=r1["marginal_p_median"]))

    df = pd.DataFrame(rows)
    for scen, g in df.groupby("scenario"):
        df.loc[g.index, "q_as_frozen"] = st.bh(g.p_marginal_as_frozen.values)
        df.loc[g.index, "q_restricted"] = st.bh(g.p_marginal_restricted.values)
    df["conclusion_unchanged"] = ((df.q_as_frozen < 0.05) == (df.q_restricted < 0.05))
    df.to_csv(PKG_ROOT / "results" / "matched_node_set_sensitivity.tsv", sep="\t", index=False)
    print(df[["scenario", "baseline", "genes_outside_candidate_set", "pct_outside",
              "fraction_as_frozen", "fraction_restricted", "q_as_frozen", "q_restricted",
              "conclusion_unchanged"]].round(4).to_string(index=False))
    bad = df[~df.conclusion_unchanged]
    print("\ncomparisons whose significance status changes when restricted: %d" % len(bad))


if __name__ == "__main__":
    main()
