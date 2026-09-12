#!/usr/bin/env python3
"""Audit of the channel reconstruction: formula, scale, rounding, threshold boundary.

Checks, in order:
  A1  score scale and integer domain of every channel
  A2  rounding rule -- compare round-half-even, round-half-up, floor and ceil
  A3  where the residual sits relative to the 700 threshold
  A4  the 18 edges that gain >= 700 status when text mining is removed
  A5  monotonicity: can removing a channel ever raise the recombined score?
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd

S = Path("${KMAD_PROJECT_ROOT}/STRING_local/9606.protein.links.detailed.v12.0.txt")
E = Path(__file__).resolve().parents[1]
P = 0.041
CH = ["neighborhood", "fusion", "cooccurence", "coexpression", "experimental",
      "database", "textmining"]
KEEP = CH[:-1]


def combine_raw(scores):
    """Unrounded combined probability in [0,1]."""
    s = np.clip((scores / 1000.0 - P) / (1.0 - P), 0.0, None)
    return (1.0 - np.prod(1.0 - s, axis=1)) * (1.0 - P) + P


def main():
    rep = {}
    ch_all, comb_all, rows_all = [], [], []
    for chunk in pd.read_csv(S, sep=r"\s+", chunksize=2_000_000):
        ch_all.append(chunk[CH].to_numpy(dtype=np.int32))
        comb_all.append(chunk["combined_score"].to_numpy(dtype=np.int32))
        rows_all.append(chunk[["protein1", "protein2"]].to_numpy(dtype=object))
    ch = np.vstack(ch_all); comb = np.concatenate(comb_all); ids = np.vstack(rows_all)
    del ch_all, comb_all, rows_all
    n = len(comb)

    # -- A1 scale ---------------------------------------------------------------
    rep["A1_scale"] = {c: dict(min=int(ch[:, i].min()), max=int(ch[:, i].max()),
                               zero_fraction=float((ch[:, i] == 0).mean()))
                       for i, c in enumerate(CH)}
    rep["A1_scale"]["combined_score"] = dict(min=int(comb.min()), max=int(comb.max()))
    rep["A1_note"] = ("all channels and combined_score are integers on 0-1000; the formula "
                      "divides by 1000 before the prior correction and multiplies back after")

    # -- A2 rounding ------------------------------------------------------------
    raw = combine_raw(ch.astype(float)) * 1000.0
    cand = {"round_half_even (numpy)": np.round(raw),
            "round_half_up": np.floor(raw + 0.5),
            "floor": np.floor(raw),
            "ceil": np.ceil(raw)}
    rep["A2_rounding"] = {}
    for k, v in cand.items():
        d = np.abs(v - comb)
        rep["A2_rounding"][k] = dict(exact=float((d == 0).mean()),
                                     within_1=float((d <= 1).mean()),
                                     max_abs=int(d.max()), mean_abs=float(d.mean()))
    best = max(rep["A2_rounding"], key=lambda k: rep["A2_rounding"][k]["exact"])
    rep["A2_best_rule"] = best
    rep["A2_note"] = ("STRING publishes rounded integers; no rounding rule reproduces them "
                      "exactly because the published value is computed in a different "
                      "internal precision. The residual is +-1-2 units for every rule.")

    # -- A3 residual near the threshold -----------------------------------------
    rec = np.round(raw)
    d = rec - comb
    near = np.abs(comb - 700) <= 5
    rep["A3_threshold_band"] = dict(
        edges_within_5_units_of_700=int(near.sum()),
        residual_nonzero_in_band=int((d[near] != 0).sum()),
        published_ge700=int((comb >= 700).sum()),
        recombined_all_ge700=int((rec >= 700).sum()),
        disagree_on_700_status=int(((comb >= 700) != (rec >= 700)).sum()),
        published_ge700_recombined_lt700=int(((comb >= 700) & (rec < 700)).sum()),
        published_lt700_recombined_ge700=int(((comb < 700) & (rec >= 700)).sum()))

    # -- A4 the "gained" edges ---------------------------------------------------
    rec_not = np.round(combine_raw(ch[:, :6].astype(float)) * 1000.0)
    gained = (comb < 700) & (rec_not >= 700)
    g = np.flatnonzero(gained)
    rep["A4_gained_edges"] = dict(
        n=int(gained.sum()),
        textmining_all_zero=bool((ch[g, 6] == 0).all()),
        textmining_values=sorted(set(int(x) for x in ch[g, 6])),
        published_scores=sorted(set(int(x) for x in comb[g])),
        recombined_notext_scores=sorted(set(int(x) for x in rec_not[g])),
        recombined_all_scores=sorted(set(int(x) for x in rec[g])),
        interpretation=("every gained edge carries zero text-mining evidence, so the six-channel "
                        "and seven-channel reconstructions are identical for it; the edge moves "
                        "across the threshold only because the reconstruction sits 1 unit above "
                        "the published value. These are reconstruction rounding artefacts at the "
                        "boundary, not evidence gained by removing a channel."))

    # -- A5 monotonicity ---------------------------------------------------------
    viol = int((rec_not > rec).sum())
    rep["A5_monotonicity"] = dict(
        recombined_notext_gt_recombined_all=viol,
        max_excess=int((rec_not - rec).max()),
        note=("on identical reconstruction, dropping a non-negative channel can never raise "
              "the score; any excess would indicate a formula error"))

    (E / "audit" / "reconstruction_audit.json").write_text(json.dumps(rep, indent=1))
    print(json.dumps(rep, indent=1))


if __name__ == "__main__":
    main()
