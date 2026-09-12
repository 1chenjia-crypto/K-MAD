#!/usr/bin/env python3
"""Frozen evaluation — benchmark against the baselines and the full ablation, three scenarios.

    python benchmark/run_frozen_evaluation.py --out results

Consumes the partitions written by ``agents/dewr_agent/run_kmad_dewr_gat.py`` (the GAT
embeddings are reused, never retrained here), rebuilds every ablation arm, evaluates
everything with one evaluator and one support rule, and applies the prespecified tests.

Nothing is tuned and no run is selected.  Benjamini-Hochberg families are stated explicitly
in the output files: baseline comparisons are corrected within the 15 comparisons of the
three scenarios; ablation comparisons are corrected within each scenario's family of arms.
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

PKG_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PKG_ROOT))

from agents.dewr_agent import dewr_gat_core as core                    # noqa: E402
from benchmark.kmad_gat_eval import arms, baselines, evaluate, statistics as st   # noqa: E402

SCENARIOS = ["HCC", "CRC", "MEL"]
LABEL = {"HCC": "HCC", "CRC": "colorectal adenocarcinoma", "MEL": "melanoma"}
PRIMARY = "C5_gat"


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--frozen", default="frozen_outputs",
                    help="directory holding the per-scenario DEWR outputs")
    ap.add_argument("--out", default="results", help="output directory")
    args = ap.parse_args()

    frozen = PKG_ROOT / args.frozen
    out = PKG_ROOT / args.out
    out.mkdir(parents=True, exist_ok=True)

    pathways, universe = evaluate.load_pathways()
    print("Reactome universe: %d genes, %d pathways" % (len(universe), len(pathways)))

    bench_rows, abl_rows, flags = [], [], {}

    for scen in SCENARIOS:
        refname, ref = evaluate.load_reference(scen)
        z = np.load(frozen / scen / "gat_embeddings.npy")
        sc, arm_weights = arms.build(scen, z)
        cand = sc.candidate_universe()
        print("\n=== %s  (reference %s, %d genes; candidate node set %d genes) ==="
              % (LABEL[scen], refname, len(ref), len(cand)))

        # ---- ablation arms ------------------------------------------------
        # Every arm except the frozen pipeline is deterministic and is evaluated once.
        # C5_gat carries the GAT seed, so it is evaluated over the full seed list below and
        # reported as a mean with its range -- the same basis as the benchmark table.
        for arm, (pairs, w) in arm_weights.items():
            if arm == PRIMARY:
                continue
            mods, nv, ne = core.leiden_partition(_PairView(sc, pairs), w)
            mm = [("M%02d" % (i + 1), set(m)) for i, m in enumerate(mods)]
            s, det = evaluate.evaluate(mm, scen, pathways, universe)
            genes = set().union(*[g for _, g in mm]) if mm else set()
            abl_rows.append(dict(scenario=LABEL[scen], arm=arm,
                                 description=arms.DESCRIPTION[arm],
                                 modules=len(mm), genes=len(genes),
                                 genes_in_candidate_set=len(genes & cand),
                                 significant_pathways=s["unique_significant_pathways"],
                                 supported_pathways=s["unique_supported_pathways"],
                                 supported_fraction=round(s["supported_fraction"], 4),
                                 n_runs=1,
                                 fraction_min=round(s["supported_fraction"], 4),
                                 fraction_max=round(s["supported_fraction"], 4),
                                 wilson_low=round(s["wilson_low"], 4),
                                 wilson_high=round(s["wilson_high"], 4)))
            flags[(scen, "ABL:" + arm)] = {d["reactome_term"]: int(d["disease_supported"])
                                           for d in det}
            print("  %-22s %3d mods %5d genes  %4d/%-5d = %.4f"
                  % (arm, len(mm), len(genes), s["unique_supported_pathways"],
                     s["unique_significant_pathways"], s["supported_fraction"]))

        # ---- the frozen pipeline across its seeds --------------------------
        primary_fractions = []
        for seed in core.GAT_SEEDS:
            p = json.load(open(frozen / scen / ("partition_gat_seed%d.json" % seed)))
            mm = [(k, set(v)) for k, v in p["modules"].items()]
            s, det = evaluate.evaluate(mm, scen, pathways, universe)
            genes = set().union(*[g for _, g in mm])
            bench_rows.append(dict(scenario=LABEL[scen], method="K-MAD (frozen GAT)",
                                   run="gat_seed%d" % seed, modules=len(mm),
                                   genes=len(genes), genes_in_candidate_set=len(genes & cand),
                                   significant_pathways=s["unique_significant_pathways"],
                                   supported_pathways=s["unique_supported_pathways"],
                                   supported_fraction=round(s["supported_fraction"], 4),
                                   wilson_low=round(s["wilson_low"], 4),
                                   wilson_high=round(s["wilson_high"], 4)))
            flags[(scen, "KMAD:seed%d" % seed)] = {d["reactome_term"]: int(d["disease_supported"])
                                                   for d in det}
            primary_fractions.append((s["supported_fraction"], len(mm), len(genes),
                                      len(genes & cand),
                                      s["unique_significant_pathways"],
                                      s["unique_supported_pathways"]))
        f = np.array([x[0] for x in primary_fractions])
        abl_rows.append(dict(scenario=LABEL[scen], arm=PRIMARY,
                             description=arms.DESCRIPTION[PRIMARY],
                             modules=round(float(np.mean([x[1] for x in primary_fractions])), 1),
                             genes=int(np.mean([x[2] for x in primary_fractions])),
                             genes_in_candidate_set=int(np.mean([x[3] for x in primary_fractions])),
                             significant_pathways=int(round(np.mean([x[4] for x in primary_fractions]))),
                             supported_pathways=int(round(np.mean([x[5] for x in primary_fractions]))),
                             supported_fraction=round(float(f.mean()), 4),
                             n_runs=len(f),
                             fraction_min=round(float(f.min()), 4),
                             fraction_max=round(float(f.max()), 4),
                             wilson_low="", wilson_high=""))
        print("  %-22s %3.1f mods %5d genes  %.4f  (mean of %d GAT seeds, %.4f-%.4f)"
              % (PRIMARY, np.mean([x[1] for x in primary_fractions]),
                 int(np.mean([x[2] for x in primary_fractions])), f.mean(), len(f),
                 f.min(), f.max()))

        # ---- baselines -----------------------------------------------------
        for method, mods in baselines.load(scen).items():
            s, det = evaluate.evaluate(mods, scen, pathways, universe)
            genes = set().union(*[g for _, g in mods])
            bench_rows.append(dict(scenario=LABEL[scen], method=method, run="frozen",
                                   modules=len(mods), genes=len(genes),
                                   genes_in_candidate_set=len(genes & cand),
                                   significant_pathways=s["unique_significant_pathways"],
                                   supported_pathways=s["unique_supported_pathways"],
                                   supported_fraction=round(s["supported_fraction"], 4),
                                   wilson_low=round(s["wilson_low"], 4),
                                   wilson_high=round(s["wilson_high"], 4)))
            flags[(scen, "BASE:" + method)] = {d["reactome_term"]: int(d["disease_supported"])
                                              for d in det}
            print("  %-22s %3d mods %5d genes  %4d/%-5d = %.4f%s"
                  % (method, len(mods), len(genes), s["unique_supported_pathways"],
                     s["unique_significant_pathways"], s["supported_fraction"],
                     "" if len(genes & cand) == len(genes) else "   [!] genes outside candidate set"))

    bench = pd.DataFrame(bench_rows)
    bench.to_csv(out / "benchmark_all_runs.tsv", sep="\t", index=False)
    pd.DataFrame(abl_rows).to_csv(out / "ablation_all_arms.tsv", sep="\t", index=False)

    # ---- significance: K-MAD vs each baseline, BH over the 15 comparisons ----
    rows = []
    for scen in SCENARIOS:
        runs = [flags[(scen, "KMAD:seed%d" % s)] for s in core.GAT_SEEDS]
        for key in sorted(k for (sc_, k) in flags if sc_ == scen and k.startswith("BASE:")):
            r = st.compare(runs, flags[(scen, key)])
            r.update(scenario=LABEL[scen], baseline=key.split(":", 1)[1])
            rows.append(r)
    sig = pd.DataFrame(rows)
    sig["marginal_p_bh"] = st.bh(sig.marginal_p_median.values)
    sig["discordant_p_bh"] = st.bh(sig.discordant_p_median.values)
    sig["bh_family"] = "15 baseline comparisons (3 scenarios x 5 baselines)"
    sig.to_csv(out / "benchmark_significance.tsv", sep="\t", index=False)

    # ---- significance: frozen pipeline vs each ablation arm -----------------
    rows = []
    for scen in SCENARIOS:
        runs = [flags[(scen, "KMAD:seed%d" % s)] for s in core.GAT_SEEDS]
        for arm in arms.DESCRIPTION:
            if arm == PRIMARY:
                continue
            r = st.compare(runs, flags[(scen, "ABL:" + arm)])
            r.update(scenario=LABEL[scen], arm=arm)
            rows.append(r)
    for arm in arms.DESCRIPTION:
        if arm == PRIMARY:
            continue
        ps = []
        for i, seed in enumerate(core.GAT_SEEDS):
            tabs = [st.discordant_table(flags[(s, "KMAD:seed%d" % seed)],
                                        flags[(s, "ABL:" + arm)]) for s in SCENARIOS]
            ps.append(st.cochran_mantel_haenszel(tabs)[1])
        r = {"discordant_" + k: v for k, v in st.summarise_runs(ps).items()}
        r.update(scenario="POOLED (Cochran-Mantel-Haenszel)", arm=arm)
        rows.append(r)
    abl_sig = pd.DataFrame(rows)
    abl_sig["discordant_p_bh"] = np.nan
    for scen, g in abl_sig.groupby("scenario"):
        abl_sig.loc[g.index, "discordant_p_bh"] = st.bh(g.discordant_p_median.values)
    abl_sig["bh_family"] = "arms within one scenario"
    abl_sig.to_csv(out / "ablation_significance.tsv", sep="\t", index=False)

    print("\nwritten -> %s" % out)
    for f in sorted(out.iterdir()):
        print("  %s" % f.name)


class _PairView:
    """Lets an ablation arm on a different edge list reuse core.leiden_partition."""

    def __init__(self, scenario, pairs):
        self.pairs = pairs
        self._sc = scenario

    def __getattr__(self, k):
        return getattr(self._sc, k)


if __name__ == "__main__":
    main()
