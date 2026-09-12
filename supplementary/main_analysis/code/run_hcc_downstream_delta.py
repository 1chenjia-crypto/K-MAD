#!/usr/bin/env python3
"""Which HCC downstream results change under the main-analysis partition.

Compares the main-analysis HCC partition (GAT seed 42, Leiden seed 42, resolution 1.5)
with the partition the submitted manuscript was written from, module by module, and marks
every downstream result that depends on a module whose membership moves.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "tables"
PKG = HERE.parents[1] / "final-kmad-gat" / "K-MAD_GAT"
sys.path.insert(0, str(PKG))

from agents.dewr_agent import dewr_gat_core as core                 # noqa: E402
from benchmark.kmad_gat_eval import arms as pkg_arms                # noqa: E402

# Module names as used in the submitted manuscript, keyed by their published size.
PUBLISHED_NAMES = {
    30: "CYP / xenobiotic detoxification", 24: "stress-responsive transcription",
    21: "ECM / fibrosis / invasion", 16: "GH-IGF / JAK-STAT signalling",
    12: "amino acid / one-carbon / tryptophan", 7: "bile-acid / sterol transport",
    6: "checkpoint regulation", 3: "glycerolipid / monoacylglycerol",
}
CELL_CYCLE = set("""ASPM ATAD2 AURKA BUB1 CCNA2 CCNB1 CCNB2 CDC6 CDK1 CDKN3 CENPF DTL GMNN
HMMR KIF20A NDC80 NME1 NUSAP1 PHLDA1 PPP2R2A RRM2 TOP2A TPX2 TTK UBE2C UBE2S UBE2T ZWINT""".split())
CHECKPOINT = set("CDKN1A CDKN1C CDKN2C CSRNP1 GADD45B GADD45G".split())

DEPENDENTS = {
    "cell-cycle execution": ["Section 3.4 text", "Figure 5a-d", "module-pair correlation "
                             "(pooled / within-group / adjusted)", "TCGA-LIHC adjusted Cox "
                             "(HR per 1-SD)", "Kaplan-Meier median split",
                             "Figure 6 permutation panel", "Figure 7 external panel"],
    "checkpoint regulation": ["Section 3.4 text", "Figure 5a-d", "module-pair correlation",
                              "Figure 6 permutation panel", "Figure 7 external panel"],
    "_other": ["Figure 4c module inventory", "Figure 6 permutation panel",
               "Figure 7 external-cohort panel", "Section 3.3 module description",
               "all-12-module BH families (discovery, external, survival)"],
}


class _PairView:
    def __init__(self, sc, pairs):
        self.pairs, self._sc = pairs, sc

    def __getattr__(self, k):
        return getattr(self._sc, k)


def main():
    sc = core.Scenario(PKG, "HCC")
    z = np.load(PKG / "frozen_outputs" / "HCC" / "gat_embeddings.npy")
    _, w = pkg_arms.build("HCC", z)

    pairs, ww = w["H_asrun"]
    pub, _, _ = core.leiden_partition(_PairView(sc, pairs), ww, seed=42, resolution=1.5)
    pairs, ww = w["C5_gat"]
    new, _, _ = core.leiden_partition(_PairView(sc, pairs), ww, seed=42, resolution=1.5)

    def name_of(members):
        s = set(members)
        if len(s & CELL_CYCLE) / len(s | CELL_CYCLE) > 0.5:
            return "cell-cycle execution"
        if len(s & CHECKPOINT) / len(s | CHECKPOINT) > 0.5:
            return "checkpoint regulation"
        return PUBLISHED_NAMES.get(len(members), "module of %d genes" % len(members))

    rows = []
    for m in pub:
        s = set(m)
        best = max(new, key=lambda n: len(s & set(n)) / len(s | set(n)))
        j = len(s & set(best)) / len(s | set(best))
        nm = name_of(m)
        status = ("identical" if j == 1.0 else
                  "near-identical" if j >= 0.85 else
                  "changed" if j >= 0.5 else "substantially changed")
        dep = DEPENDENTS.get(nm, DEPENDENTS["_other"])
        rows.append(dict(
            published_module=nm, published_size=len(m),
            main_analysis_size=len(best), jaccard=round(j, 3), status=status,
            action_required=("none" if j == 1.0 else
                             "check numbers, membership differs" if j >= 0.85 else
                             "regenerate"),
            dependent_results="; ".join(dep) if j < 1.0 else "-"))
    df = pd.DataFrame(rows).sort_values("jaccard", ascending=False)
    df.to_csv(OUT / "T8_hcc_downstream_update_list.tsv", sep="\t", index=False)

    pd.set_option("display.width", 250)
    pd.set_option("display.max_colwidth", 46)
    print(df[["published_module", "published_size", "main_analysis_size", "jaccard",
              "status", "action_required"]].to_string(index=False))
    print("\nidentical: %d / %d modules; regenerate: %d"
          % ((df.jaccard == 1.0).sum(), len(df), (df.action_required == "regenerate").sum()))


if __name__ == "__main__":
    main()
