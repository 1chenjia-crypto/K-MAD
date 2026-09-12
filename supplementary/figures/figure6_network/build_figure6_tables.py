#!/usr/bin/env python3
"""Figure 6 Step 1 + Step 5: assemble the plotting table from the FROZEN
degree-/strength-matched permutation outputs, emit tidy long null files, and run the
statistical checks against the frozen response.

Nothing is recomputed. The matching algorithm, seed, permutation count, empirical-P
definition and BH families are read as-is from benchmark/revision_minor10/. The only
derived quantities are the 25th/75th percentiles of the FROZEN 10,000 stored draws,
which the frozen summary table does not carry (it stores 2.5/97.5 only).
"""

import os
from pathlib import Path
import json
import sys

import numpy as np
import pandas as pd

ROOT = Path(os.environ.get("KMAD_PROJECT_ROOT", "."))
M10 = ROOT / "bib-kmad/benchmark/revision_minor10"
OUT = Path(__file__).resolve().parent
OUT.mkdir(parents=True, exist_ok=True)
LABELS = ROOT / "bib-kmad/revision_figures/figure5_cellcycle/module_id_to_final_label.tsv"

B = 10000
P_FLOOR = 1.0 / (B + 1)
BILE = "seed42_r1_5_module_10"
MATCH_CRITERION = 0.10          # frozen: |rel diff of mean matching statistic| <= 10%


def main():
    deg = pd.read_csv(M10 / "degree_matched_density_null_all_modules.tsv", sep="\t", float_precision="round_trip")
    stg = pd.read_csv(M10 / "strength_matched_density_null_all_modules.tsv", sep="\t", float_precision="round_trip")
    dgn = pd.read_csv(M10 / "degree_matching_diagnostics.tsv", sep="\t", float_precision="round_trip")
    sgn = pd.read_csv(M10 / "strength_matching_diagnostics.tsv", sep="\t", float_precision="round_trip")
    manifest = json.load(open(M10 / "density_null_manifest.json"))

    # Current standardized manuscript labels, joined by module_id (never by old label).
    lab = pd.read_csv(LABELS, sep="\t", float_precision="round_trip")
    labmap = dict(zip(lab["module_id"], lab["authoritative_label"]))
    assert set(deg["module"]) <= set(labmap), "module ids missing from the frozen label manifest"

    rows, long_rows = [], []
    for mid in sorted(deg["module"]):
        d = deg[deg["module"] == mid].iloc[0]
        s = stg[stg["module"] == mid].iloc[0]
        dq = dgn[dgn["module"] == mid].iloc[0]
        sq = sgn[sgn["module"] == mid].iloc[0]

        draws = {}
        for null, tag in (("degree", "degree_matched"), ("strength", "strength_matched")):
            z = np.load(M10 / "null_distributions" / ("%s_%s.npz" % (tag, mid)))
            v = np.asarray(z["weighted_density"], dtype=float)
            assert v.size == B, (mid, tag, v.size)
            draws[null] = v
            for x in v:
                long_rows.append((mid, labmap[mid], tag, float(x)))

        r = {
            "module_id": mid,
            "module_label": labmap[mid],
            "module_size": int(d["module_size"]),
            "internal_edge_count": int(d["observed_internal_edges"]),
            "observed_weighted_density": float(d["observed_weighted_density"]),
        }
        for null, src, dq_ in (("degree", d, dq), ("strength", s, sq)):
            v = draws[null]
            r["%s_null_mean" % null] = float(src["null_mean"])
            r["%s_null_median" % null] = float(src["null_median"])
            r["%s_null_sd" % null] = float(src["null_sd"])
            r["%s_null_q025" % null] = float(src["null_p2_5"])
            r["%s_null_q25" % null] = float(np.percentile(v, 25))
            r["%s_null_q75" % null] = float(np.percentile(v, 75))
            r["%s_null_q975" % null] = float(src["null_p97_5"])
            r["%s_fold_enrichment" % null] = float(src["fold_enrichment"])
            r["%s_empirical_p" % null] = float(src["empirical_p_raw"])
            r["%s_bh_q" % null] = float(src["empirical_p_bh_fdr"])
        rel = float(sq["rel_diff_mean_strength"])
        r["strength_matching_rel_diff_mean_strength"] = rel
        r["strength_matching_quality"] = ("satisfactory" if abs(rel) <= MATCH_CRITERION
                                          else "less satisfactory")
        r["degree_matching_rel_diff_mean_degree"] = float(dq["rel_diff_mean_degree"])
        r["degree_matching_quality"] = ("satisfactory"
                                        if abs(float(dq["rel_diff_mean_degree"])) <= MATCH_CRITERION
                                        else "less satisfactory")
        r["n_permutations"] = int(d["n_permutations"])
        r["random_seed"] = int(d["random_seed"])
        rows.append(r)

    t = pd.DataFrame(rows)
    t = t.sort_values("observed_weighted_density", ascending=False).reset_index(drop=True)
    t.to_csv(OUT / "figure6_network_characterization_stats.tsv", sep="\t", index=False,
             float_format="%.17g")

    ln = pd.DataFrame(long_rows, columns=["module_id", "module_label", "null_model",
                                          "weighted_density"])
    ln[ln.null_model == "degree_matched"].to_csv(OUT / "figure6_degree_null_long.tsv",
                                                 sep="\t", index=False, float_format="%.17g")
    ln[ln.null_model == "strength_matched"].to_csv(OUT / "figure6_strength_null_long.tsv",
                                                   sep="\t", index=False, float_format="%.17g")

    # ------------------------------------------------------------------ Step 5
    print("=== Step 5: statistical checks against the frozen response ===")
    problems = []
    n_mod = len(t)
    print("1. frozen modules                                : %d" % n_mod)
    if n_mod != 12:
        problems.append("module count %d != 12" % n_mod)

    sig_d = int((t.degree_bh_q < 0.05).sum())
    print("2. BH-significant, degree-matched null           : %d / 12" % sig_d)
    if sig_d != 12:
        problems.append("degree-matched BH-significant %d != 12" % sig_d)

    ok = t[t.strength_matching_quality == "satisfactory"]
    sig_s = int((ok.strength_bh_q < 0.05).sum())
    print("3. BH-significant, strength-matched null,\n"
          "   among %d modules with satisfactory matching   : %d / %d"
          % (len(ok), sig_s, len(ok)))
    if sig_s != len(ok):
        problems.append("strength-matched BH-significant %d != %d" % (sig_s, len(ok)))

    print("4. degree-matched fold enrichment  min / max     : %.2f (%s) / %.2f (%s)"
          % (t.degree_fold_enrichment.min(),
             t.loc[t.degree_fold_enrichment.idxmin(), "module_label"],
             t.degree_fold_enrichment.max(),
             t.loc[t.degree_fold_enrichment.idxmax(), "module_label"]))
    print("5. strength-matched fold enrichment min / max    : %.2f (%s) / %.2f (%s)"
          % (t.strength_fold_enrichment.min(),
             t.loc[t.strength_fold_enrichment.idxmin(), "module_label"],
             t.strength_fold_enrichment.max(),
             t.loc[t.strength_fold_enrichment.idxmax(), "module_label"]))

    b = t[t.module_id == BILE].iloc[0]
    print("6. bile-acid/sterol matching diagnostic          :")
    print("   %s (%s, n=%d)" % (b["module_label"], BILE, b["module_size"]))
    print("   strength rel. diff of mean strength = %+.4f (%+.2f%%) -> %s (criterion |x| <= %.2f)"
          % (b["strength_matching_rel_diff_mean_strength"],
             100 * b["strength_matching_rel_diff_mean_strength"],
             b["strength_matching_quality"], MATCH_CRITERION))
    print("   degree   rel. diff of mean degree   = %+.4f (%+.2f%%) -> %s"
          % (b["degree_matching_rel_diff_mean_degree"],
             100 * b["degree_matching_rel_diff_mean_degree"], b["degree_matching_quality"]))
    if b["strength_matching_quality"] != "less satisfactory":
        problems.append("bile-acid module no longer flagged as less satisfactory")
    if b["degree_matching_quality"] != "satisfactory":
        problems.append("bile-acid degree matching no longer satisfactory")

    print("7. minimum attainable empirical P = 1/%d          : %.6g" % (B + 1, P_FLOOR))
    at_floor_d = int(np.isclose(t.degree_empirical_p, P_FLOOR).sum())
    at_floor_s = int(np.isclose(t.strength_empirical_p, P_FLOOR).sum())
    print("   modules censored at the floor: degree %d/12, strength %d/12"
          % (at_floor_d, at_floor_s))
    if (t.degree_empirical_p < P_FLOOR - 1e-12).any() or (t.strength_empirical_p < P_FLOOR - 1e-12).any():
        problems.append("an empirical P lies below the 1/(B+1) floor")

    for name, seed, nperm in (("seed", int(t.random_seed.unique()[0]), None),
                              ("permutations", None, int(t.n_permutations.unique()[0]))):
        pass
    if set(t.random_seed) != {42}:
        problems.append("random seed is not 42 in every row")
    if set(t.n_permutations) != {B}:
        problems.append("permutation count is not %d in every row" % B)
    if manifest["frozen_network"]["n_nodes"] != 195 or manifest["frozen_network"]["n_edges"] != 752:
        problems.append("frozen network is not 195 nodes / 752 edges")
    if manifest["frozen_network"]["weight_column"] != "W_final":
        problems.append("weight column is not W_final")

    print("\n   frozen network: %d nodes / %d edges, weight %s; seed %s; B = %s"
          % (manifest["frozen_network"]["n_nodes"], manifest["frozen_network"]["n_edges"],
             manifest["frozen_network"]["weight_column"],
             sorted(set(t.random_seed)), sorted(set(t.n_permutations))))

    if problems:
        print("\nSTOP - mismatch with the frozen response:")
        for p in problems:
            print("  - " + p)
        sys.exit(2)
    print("\nALL CHECKS CONSISTENT WITH THE FROZEN RESPONSE AND SUPPLEMENTARY TABLE")
    print("\nwrote figure6_network_characterization_stats.tsv (%d rows)" % len(t))
    print("      figure6_degree_null_long.tsv / figure6_strength_null_long.tsv (%d rows each)"
          % (12 * B))


if __name__ == "__main__":
    main()
