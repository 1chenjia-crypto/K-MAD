#!/usr/bin/env python3
"""Exploratory analyses, reported separately and never mixed with the main p-values.

E1  Unique-pathway (discordant-set) Fisher test.  Because disease support is a property of
    the pathway and not of the method, two methods differ in supported fraction only through
    the pathways they do not share.  This test asks a different question from the main
    comparison -- "among the pathways found by only one method, is one method's set more
    disease-supported?" -- and is exploratory.  It does not replace the main Fisher test and
    its p-values are not combined with them in any BH family.

E2  Cochran-Mantel-Haenszel pooling of the E1 tables across the three scenarios, with and
    without the continuity correction, so the effect of the correction is visible.  Also
    exploratory; the three scenarios use different references and different networks, so the
    common-odds-ratio assumption is not established.

Both are computed on the main-analysis run (GAT seed 42, Leiden seed 42, resolution 1.5).
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import chi2, fisher_exact

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "tables"
PKG = HERE.parents[1] / "final-kmad-gat" / "K-MAD_GAT"
sys.path.insert(0, str(PKG))
sys.path.insert(0, str(HERE))

from agents.dewr_agent import dewr_gat_core as core                          # noqa: E402
from benchmark.kmad_gat_eval import arms as pkg_arms, baselines, evaluate    # noqa: E402
import arms_config as AC                                                     # noqa: E402
from stats_main import bh_with_na                                            # noqa: E402

SCEN = ["HCC", "CRC", "MEL"]
LABEL = {"HCC": "HCC", "CRC": "colorectal adenocarcinoma", "MEL": "melanoma"}
BASE = ["PPI-Leiden", "Louvain", "MCL", "ClusterONE", "MCODE"]


class _PairView:
    def __init__(self, sc, pairs):
        self.pairs, self._sc = pairs, sc

    def __getattr__(self, k):
        return getattr(self._sc, k)


def discordant(a, b):
    oa, ob = set(a) - set(b), set(b) - set(a)
    a1 = sum(a[t] for t in oa)
    b1 = sum(b[t] for t in ob)
    return np.array([[a1, len(oa) - a1], [b1, len(ob) - b1]], dtype=int)


def cmh(tables, correction):
    num = var = 0.0
    used = 0
    for t in tables:
        n = t.sum()
        if n <= 1:
            continue
        used += 1
        r1, r2, c1 = t[0].sum(), t[1].sum(), t[:, 0].sum()
        num += t[0, 0] - r1 * c1 / n
        var += r1 * r2 * c1 * (n - c1) / (n * n * (n - 1))
    if var <= 0 or used == 0:
        return np.nan, np.nan, used
    k = max(abs(num) - 0.5, 0.0) if correction else abs(num)
    stat = k * k / var
    return float(stat), float(chi2.sf(stat, 1)), used


def main():
    pathways, universe = evaluate.load_pathways()
    flags = {}
    for scen in SCEN:
        z = np.load(PKG / "frozen_outputs" / scen / "gat_embeddings.npy")
        sc, w = pkg_arms.build(scen, z)
        pairs, ww = w["C5_gat"]
        mods, _, _ = core.leiden_partition(_PairView(sc, pairs), ww, seed=42, resolution=1.5)
        mm = [("M%02d" % (i + 1), set(m)) for i, m in enumerate(mods)]
        _, det = evaluate.evaluate(mm, scen, pathways, universe)
        flags[(scen, "K-MAD")] = {d["reactome_term"]: int(d["disease_supported"]) for d in det}
        for method, bm in baselines.load(scen).items():
            _, det = evaluate.evaluate(bm, scen, pathways, universe)
            flags[(scen, method)] = {d["reactome_term"]: int(d["disease_supported"])
                                     for d in det}

    rows = []
    for scen in SCEN:
        fam = []
        for b in BASE:
            t = discordant(flags[(scen, "K-MAD")], flags[(scen, b)])
            if t[0].sum() == 0 or t[1].sum() == 0:
                orr, p = np.nan, np.nan
                note = "degenerate: one method's significant set is nested in the other's"
            else:
                orr, p = fisher_exact(t, alternative="two-sided")
                note = ""
            fam.append(dict(analysis="E1 unique-pathway Fisher (EXPLORATORY)",
                            scenario=LABEL[scen], baseline=b,
                            kmad_only_supported=int(t[0, 0]), kmad_only_unsupported=int(t[0, 1]),
                            base_only_supported=int(t[1, 0]), base_only_unsupported=int(t[1, 1]),
                            odds_ratio=float(orr) if orr == orr else np.nan,
                            p_raw=float(p) if p == p else np.nan, note=note))
        q, n = bh_with_na([r["p_raw"] for r in fam])
        for r, qq in zip(fam, q):
            r["p_bh"] = float(qq) if qq == qq else np.nan
            r["bh_family"] = "%s: 5 exploratory comparisons (separate from the main family)" % LABEL[scen]
            r["bh_family_size_testable"] = n
        rows += fam
    pd.DataFrame(rows).to_csv(OUT / "E1_exploratory_unique_pathway.tsv", sep="\t", index=False)

    crows = []
    for b in BASE:
        tabs = [discordant(flags[(s, "K-MAD")], flags[(s, b)]) for s in SCEN]
        s_on, p_on, used = cmh(tabs, True)
        s_off, p_off, _ = cmh(tabs, False)
        crows.append(dict(analysis="E2 CMH pooling (EXPLORATORY)", baseline=b,
                          strata_used=used, strata_total=len(SCEN),
                          cmh_stat_with_correction=s_on, p_with_correction=p_on,
                          cmh_stat_without_correction=s_off, p_without_correction=p_off,
                          p_ratio_corrected_over_uncorrected=(p_on / p_off
                                                              if p_off and p_off == p_off
                                                              else np.nan),
                          caveat="different reference sets and networks per stratum; the "
                                 "common-odds-ratio assumption is not established"))
    pd.DataFrame(crows).to_csv(OUT / "E2_exploratory_cmh.tsv", sep="\t", index=False)

    pd.set_option("display.width", 250)
    print(pd.DataFrame(rows)[["scenario", "baseline", "kmad_only_supported",
                              "kmad_only_unsupported", "base_only_supported",
                              "base_only_unsupported", "p_raw", "p_bh", "note"]]
          .round(4).to_string(index=False))
    print()
    print(pd.DataFrame(crows)[["baseline", "strata_used", "p_with_correction",
                               "p_without_correction",
                               "p_ratio_corrected_over_uncorrected"]].round(5).to_string(index=False))


if __name__ == "__main__":
    main()
