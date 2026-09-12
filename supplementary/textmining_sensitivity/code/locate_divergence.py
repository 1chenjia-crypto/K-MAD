#!/usr/bin/env python3
"""Where does Full (published score) diverge from Full (recombined score)?

Walks the two branches stage by stage and reports the first stage at which they differ, for
every scenario, under whichever build is passed on the command line:

    python locate_divergence.py runs          # v1, round-half
    python locate_divergence.py v2_floor/runs # v2, truncation
"""
import csv
import json
import sys
from pathlib import Path

import pandas as pd

E = Path(__file__).resolve().parents[1]
SCEN = ["HCC", "CRC", "MEL"]


def edges(path, cols=("gene1", "gene2")):
    d = pd.read_csv(path, sep=None, engine="python", encoding="utf-8-sig")
    return {tuple(sorted((str(a).upper(), str(b).upper())))
            for a, b in zip(d[cols[0]], d[cols[1]])}


def main():
    root = E / (sys.argv[1] if len(sys.argv) > 1 else "runs")
    out = []
    for scen in SCEN:
        a = root / scen / "full_published"
        b = root / scen / "full_recombined"
        rec = {"scenario": scen, "build": str(root.relative_to(E))}

        ca, cb = pd.read_csv(a / "candidate_ppi.tsv", sep="\t"), pd.read_csv(b / "candidate_ppi.tsv", sep="\t")
        rec["stage1_candidate_edges_identical"] = bool(len(ca) == len(cb))
        rec["stage1_scores_differing"] = int((ca.combined_score.values != cb.combined_score.values).sum())
        rec["stage1_max_score_diff"] = int(abs(ca.combined_score.values - cb.combined_score.values).max())

        ea, eb = edges(a / "candidate_ppi_score700.tsv"), edges(b / "candidate_ppi_score700.tsv")
        rec["stage2_ge700_edges"] = [len(ea), len(eb)]
        rec["stage2_only_published"] = len(ea - eb)
        rec["stage2_only_recombined"] = len(eb - ea)
        rec["stage2_identical"] = bool(ea == eb)

        ka, kb = edges(a / "NodePriority_output/core_score700_edges.csv"), \
                 edges(b / "NodePriority_output/core_score700_edges.csv")
        rec["stage3_core_edges"] = [len(ka), len(kb)]
        rec["stage3_identical"] = bool(ka == kb)

        da, db = edges(a / "DEWR_output/dewr_main_reconstructed_edges.csv"), \
                 edges(b / "DEWR_output/dewr_main_reconstructed_edges.csv")
        rec["stage4_dewr_edges"] = [len(da), len(db)]
        rec["stage4_identical"] = bool(da == db)

        first = "none - identical throughout"
        for st, key in ((1, "stage1_scores_differing"), (2, "stage2_identical"),
                        (3, "stage3_identical"), (4, "stage4_identical")):
            bad = rec[key] > 0 if st == 1 else not rec[key]
            if bad:
                first = {1: "score values (edge set unchanged)",
                         2: ">= 700 confidence filter",
                         3: "node-priority core",
                         4: "DEWR network"}[st]
                break
        rec["first_stage_that_differs"] = first
        out.append(rec)
        print(json.dumps(rec, indent=1))
    (E / (sys.argv[1] if len(sys.argv) > 1 else "runs")).parent.joinpath(
        "divergence_%s.json" % root.parent.name if root.parent != E else E / "audit" /
        "divergence_v1.json")
    tag = "v2_floor" if "v2" in str(root) else "v1_round"
    dest = (E / "v2_floor" if tag == "v2_floor" else E / "audit") / ("divergence_%s.json" % tag)
    dest.write_text(json.dumps(out, indent=1))
    print("written ->", dest)


if __name__ == "__main__":
    main()
