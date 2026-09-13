#!/usr/bin/env python3
"""Main analysis: GAT seed 42, Leiden seed 42, resolution 1.5, three disease scenarios.

Every number in the main benchmark and ablation tables comes from this single run per
scenario.  Multi-seed and multi-resolution results are sensitivity analyses and live in
run_sensitivity.py; they are never mixed into these counts.

No K-Agent run and no GAT retraining: the frozen GAT embeddings written by the code package
are reused as-is.
"""
import csv
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "tables"
OUT.mkdir(parents=True, exist_ok=True)
PKG = HERE.parents[1] / "final-kmad-gat" / "K-MAD_GAT"
sys.path.insert(0, str(PKG))
sys.path.insert(0, str(HERE))

from agents.dewr_agent import dewr_gat_core as core                      # noqa: E402
from benchmark.kmad_gat_eval import arms as pkg_arms, baselines, evaluate  # noqa: E402
import arms_config as AC                                                 # noqa: E402
import stats_main as S                                                   # noqa: E402

SCEN = ["HCC", "CRC", "MEL"]
LABEL = {"HCC": "HCC", "CRC": "colorectal adenocarcinoma", "MEL": "melanoma"}
GAT_SEED, LEIDEN_SEED, RESOLUTION = 42, 42, 1.5

# arms_config name -> the weight key produced by the package's arm builder.
# A0 is not rebuilt here: it is the PPI-Leiden baseline partition, the same one plotted in
# Figure 2, so the two figures report the identical number for that configuration.
ARM_SOURCE = {"A1_node_priority": "C1_node_priority",
              "A2_topology_only": "C2_topology_only", "A3_semantic_prior": "C3_prior_only",
              "A4_topology_semantic": "C4_no_sparse", "A6_full_no_gat": "C5_raw",
              AC.FULL: "C5_gat", "A5_semantic_final": "C6_semantic_only_gat",
              "R_asrun": "H_asrun"}


class _PairView:
    def __init__(self, sc, pairs):
        self.pairs, self._sc = pairs, sc

    def __getattr__(self, k):
        return getattr(self._sc, k)


def main():
    pathways, universe = evaluate.load_pathways()
    print("Reactome universe %d genes, %d pathways" % (len(universe), len(pathways)))
    print("MAIN ANALYSIS: GAT seed %d, Leiden seed %d, resolution %.1f\n"
          % (GAT_SEED, LEIDEN_SEED, RESOLUTION))

    pd.DataFrame(list(AC.matrix_rows())).to_csv(
        OUT / "T1_ablation_configuration_matrix.tsv", sep="\t", index=False)

    bench_rows, abl_rows, thr_rows = [], [], []
    counts = {}                       # (scenario, method) -> (supported, total)

    for scen in SCEN:
        refname, ref = evaluate.load_reference(scen)
        z = np.load(PKG / "frozen_outputs" / scen / "gat_embeddings.npy")
        sc, weights = pkg_arms.build(scen, z)
        cand = sc.candidate_universe()
        print("=== %s (reference %s, %d genes) ===" % (LABEL[scen], refname, len(ref)))

        # ---- threshold diagnostics, directed entries vs unique undirected pairs -----
        n = len(sc.genes)
        for tag, emb in (("raw K-Agent embeddings", sc.X), ("GAT-refined (seed 42)", z)):
            _, diag = core.sparse_semantic_term(emb, sc.genes)
            thr_rows.append(dict(
                scenario=LABEL[scen], embeddings=tag, n_genes=n,
                offdiagonal_directed_entries=n * (n - 1),
                offdiagonal_unique_pairs=n * (n - 1) // 2,
                removed_directed_entries=diag["removed_by_threshold"],
                removed_unique_pairs=diag["removed_by_threshold"] // 2,
                retained_directed_entries_before_topk=diag["nonzero_after_threshold"],
                min_retained_similarity=round(diag["value_min_nonzero"], 4),
                retained_undirected_pairs_after_topk=diag["symmetric_undirected_pairs"]))

        # ---- ablation arms, single run each -----------------------------------------
        base_partition = baselines.load(scen)["PPI-Leiden"]
        for arm in AC.ORDER:
            if arm == AC.BASE:                      # the Figure 2 PPI-Leiden partition
                mm = [(m, set(g)) for m, g in base_partition]
                nv, ne = len(set().union(*[g for _, g in mm])), -1
            else:
                pairs, w = weights[ARM_SOURCE[arm]]
                mods, nv, ne = core.leiden_partition(_PairView(sc, pairs), w,
                                                     seed=LEIDEN_SEED, resolution=RESOLUTION)
                mm = [("M%02d" % (i + 1), set(m)) for i, m in enumerate(mods)]
            s, det = evaluate.evaluate(mm, scen, pathways, universe)
            genes = set().union(*[g for _, g in mm]) if mm else set()
            abl_rows.append(dict(
                scenario=LABEL[scen], arm=arm, label=AC.ARMS[arm]["label"],
                n_terms_changed_vs_full=len(AC.ARMS[arm]["changed"]),
                single_component_ablation=(len(AC.ARMS[arm]["changed"]) == 1),
                graph_nodes=nv, graph_edges=ne,
                modules=len(mm), genes_in_raw_communities=len(genes),
                genes_in_candidate_set=len(genes & cand),
                significant_pathways=s["unique_significant_pathways"],
                supported_pathways=s["unique_supported_pathways"],
                supported_fraction=round(s["supported_fraction"], 4),
                wilson_low=round(s["wilson_low"], 4), wilson_high=round(s["wilson_high"], 4)))
            counts[(scen, "ARM:" + arm)] = (s["unique_supported_pathways"],
                                            s["unique_significant_pathways"])
            if arm == AC.FULL:
                bench_rows.append(dict(
                    scenario=LABEL[scen], method="K-MAD", run="GAT seed 42 / Leiden seed 42",
                    modules=len(mm), genes_in_raw_communities=len(genes),
                    genes_in_candidate_set=len(genes & cand),
                    significant_pathways=s["unique_significant_pathways"],
                    supported_pathways=s["unique_supported_pathways"],
                    supported_fraction=round(s["supported_fraction"], 4),
                    wilson_low=round(s["wilson_low"], 4),
                    wilson_high=round(s["wilson_high"], 4)))
                counts[(scen, "K-MAD")] = (s["unique_supported_pathways"],
                                           s["unique_significant_pathways"])
            print("  %-18s %3d mods %5d genes  %4d/%-5d = %.4f"
                  % (arm, len(mm), len(genes), s["unique_supported_pathways"],
                     s["unique_significant_pathways"], s["supported_fraction"]))

        # ---- baselines ---------------------------------------------------------------
        for method, mods in baselines.load(scen).items():
            s, det = evaluate.evaluate(mods, scen, pathways, universe)
            genes = set().union(*[g for _, g in mods])
            bench_rows.append(dict(
                scenario=LABEL[scen], method=method, run="frozen partition",
                modules=len(mods), genes_in_raw_communities=len(genes),
                genes_in_candidate_set=len(genes & cand),
                significant_pathways=s["unique_significant_pathways"],
                supported_pathways=s["unique_supported_pathways"],
                supported_fraction=round(s["supported_fraction"], 4),
                wilson_low=round(s["wilson_low"], 4), wilson_high=round(s["wilson_high"], 4)))
            counts[(scen, method)] = (s["unique_supported_pathways"],
                                      s["unique_significant_pathways"])
            print("  %-18s %3d mods %5d genes  %4d/%-5d = %.4f"
                  % (method, len(mods), len(genes), s["unique_supported_pathways"],
                     s["unique_significant_pathways"], s["supported_fraction"]))
        print()

    pd.DataFrame(bench_rows).to_csv(OUT / "T2_benchmark_main_seed42.tsv", sep="\t", index=False)
    pd.DataFrame(abl_rows).to_csv(OUT / "T3_ablation_main_seed42.tsv", sep="\t", index=False)
    pd.DataFrame(thr_rows).to_csv(OUT / "T7_threshold_diagnostics.tsv", sep="\t", index=False)

    # ---- benchmark significance: one BH family per scenario, 5 baselines ------------
    BASE = ["PPI-Leiden", "Louvain", "MCL", "ClusterONE", "MCODE"]
    rows = []
    for scen in SCEN:
        a_sup, a_tot = counts[(scen, "K-MAD")]
        fam = [S.fisher_row("K-MAD", b, a_sup, a_tot, *counts[(scen, b)]) for b in BASE]
        for r in fam:
            r["scenario"] = LABEL[scen]
        rows += S.apply_bh(fam, "%s: K-MAD vs 5 baselines" % LABEL[scen])
    pd.DataFrame(rows).to_csv(OUT / "T4_benchmark_significance.tsv", sep="\t", index=False)

    # ---- ablation, family A: each arm vs the base PPI + Leiden configuration ---------
    rowsA, rowsB, rowsS = [], [], []
    for scen in SCEN:
        b_sup, b_tot = counts[(scen, "ARM:" + AC.BASE)]
        fam = [S.fisher_row(a, AC.BASE, *counts[(scen, "ARM:" + a)], b_sup, b_tot)
               for a in AC.FAMILY_A]
        for r in fam:
            r["scenario"] = LABEL[scen]
            r["question"] = "does this configuration differ from the base PPI + Leiden?"
        rowsA += S.apply_bh(fam, "%s: family A, %d arms vs B0" % (LABEL[scen], len(AC.FAMILY_A)))

        f_sup, f_tot = counts[(scen, "ARM:" + AC.FULL)]
        fam = [S.fisher_row(AC.FULL, a, f_sup, f_tot, *counts[(scen, "ARM:" + a)])
               for a in AC.FAMILY_B]
        for r, a in zip(fam, AC.FAMILY_B):
            r["scenario"] = LABEL[scen]
            r["question"] = "does the full pipeline differ from this configuration?"
            r["n_terms_changed"] = len(AC.ARMS[a]["changed"])
            r["single_component_ablation"] = (len(AC.ARMS[a]["changed"]) == 1)
        rowsB += S.apply_bh(fam, "%s: family B, %d arms vs F_full" % (LABEL[scen], len(AC.FAMILY_B)))
        # supplementary: the submitted implementation, outside both families
        for a in AC.SUPPLEMENTARY:
            r = S.fisher_row(AC.FULL, a, f_sup, f_tot, *counts[(scen, "ARM:" + a)])
            r.update(scenario=LABEL[scen], p_bh=float("nan"),
                     bh_family="supplementary: implementation contrast, outside both families",
                     bh_family_size_testable=1, bh_family_size_planned=1,
                     question="does the full pipeline differ from the submitted implementation?")
            rowsS.append(r)
    pd.DataFrame(rowsA).to_csv(OUT / "T5_ablation_familyA_vs_base.tsv", sep="\t", index=False)
    pd.DataFrame(rowsB).to_csv(OUT / "T6_ablation_familyB_vs_full.tsv", sep="\t", index=False)
    pd.DataFrame(rowsS).to_csv(OUT / "T6b_supplementary_vs_submitted.tsv", sep="\t", index=False)

    json.dump({(str(k)): v for k, v in counts.items()},
              open(HERE.parent / "logs" / "main_counts.json", "w"), indent=1)
    print("written -> tables/T1..T7")


if __name__ == "__main__":
    main()
