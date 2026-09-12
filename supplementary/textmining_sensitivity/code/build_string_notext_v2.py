#!/usr/bin/env python3
"""Rebuild the local STRING symbol-level table with the text-mining channel removed.

STRING does not form `combined_score` by adding channel scores, so neither deleting the
text-mining column nor subtracting it from the combined score is a valid removal.  The
documented combination is used instead: each channel score has the random prior p removed,
the corrected channel probabilities are combined as independent evidence, and the prior is
added back:

    s'_c   = max(0, (s_c - p) / (1 - p))
    S'     = 1 - prod_c (1 - s'_c)
    S      = S' * (1 - p) + p

with p = 0.041, the prior STRING documents for v12.  The same procedure is applied twice:
once over all seven channels, which must reproduce the published `combined_score` and serves
as the control for the reconstruction itself, and once over the six channels excluding
text-mining.

Scope note: `9606.protein.links.detailed` is the only channel-resolved file available here.
In that file each channel score already merges direct and homology-transferred evidence, so
dropping the text-mining column removes direct *and* transferred text-mining together.  What
it cannot do is separate the two; an analysis that needed direct-only text mining would
require `links.full`, which is not present.  That limitation is recorded, not worked around.
"""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

STRING_DIR = Path("${KMAD_PROJECT_ROOT}/STRING_local")
LINKS = STRING_DIR / "9606.protein.links.detailed.v12.0.txt"
INFO = STRING_DIR / "9606.protein.info.v12.0.txt"
OUT = Path(__file__).resolve().parents[1] / "v2_floor" / "resources"
PRIOR = 0.041
CHANNELS = ["neighborhood", "fusion", "cooccurence", "coexpression",
            "experimental", "database", "textmining"]
CHUNK = 2_000_000


def sha256(path, n=1 << 20):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for c in iter(lambda: f.read(n), b""):
            h.update(c)
    return h.hexdigest()


def combine(scores):
    """scores: (n, k) array of 0-1000 channel scores -> combined 0-1000, STRING formula.

    Truncation, not rounding: STRING's published integers are reproduced exactly for 83.3%
    of edges by floor and only 50.3% by round-half, and rounding introduces a one-sided bias
    at the confidence threshold (860 edges cross upward, none downward).  See
    audit/reconstruction_audit.json.
    """
    s = np.clip((scores / 1000.0 - PRIOR) / (1.0 - PRIOR), 0.0, None)
    combined = 1.0 - np.prod(1.0 - s, axis=1)
    return np.floor((combined * (1.0 - PRIOR) + PRIOR) * 1000.0).astype(int)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    info = pd.read_csv(INFO, sep="\t")
    id2sym = dict(zip(info[info.columns[0]], info[info.columns[1]]))
    print("protein ids mapped to symbols: %d" % len(id2sym))

    keep = ["neighborhood", "fusion", "cooccurence", "coexpression", "experimental",
            "database"]                                   # text-mining excluded
    f_all = open(OUT / "human_string_all_recombined.tsv", "w")
    f_not = open(OUT / "human_string_notext.tsv", "w")
    f_all.write("gene1\tgene2\tcombined_score\n")
    f_not.write("gene1\tgene2\tcombined_score\n")

    n_rows = n_mapped = 0
    diff_all = []
    cross = dict(full_ge700=0, notext_ge700=0, both=0, lost=0, gained=0)
    for i, ch in enumerate(pd.read_csv(LINKS, sep=r"\s+", chunksize=CHUNK)):
        n_rows += len(ch)
        ch["gene1"] = ch["protein1"].map(id2sym)
        ch["gene2"] = ch["protein2"].map(id2sym)
        ch = ch.dropna(subset=["gene1", "gene2"])
        n_mapped += len(ch)
        sc = ch[CHANNELS].to_numpy(dtype=float)
        rec_all = combine(sc)
        rec_not = combine(ch[keep].to_numpy(dtype=float))
        published = ch["combined_score"].to_numpy(dtype=int)
        diff_all.append(np.abs(rec_all - published))

        a = published >= 700                  # the published Full branch
        b = rec_not >= 700
        cross["full_ge700"] += int(a.sum())
        cross["notext_ge700"] += int(b.sum())
        cross["both"] += int((a & b).sum())
        cross["lost"] += int((a & ~b).sum())
        cross["gained"] += int((~a & b).sum())

        out = ch[["gene1", "gene2"]].copy()
        out["combined_score"] = rec_all
        out.to_csv(f_all, sep="\t", header=False, index=False)
        out["combined_score"] = rec_not
        out.to_csv(f_not, sep="\t", header=False, index=False)
        print("  chunk %d: %d rows (%d mapped)" % (i + 1, len(ch), n_mapped), flush=True)
    f_all.close()
    f_not.close()

    d = np.concatenate(diff_all)
    audit = dict(
        source_links=str(LINKS), source_links_sha256=sha256(LINKS),
        source_info=str(INFO), source_info_sha256=sha256(INFO),
        string_version="v12.0", species="9606 Homo sapiens",
        prior=PRIOR, channels=CHANNELS, channels_kept_for_notext=keep,
        rows_total=int(n_rows), rows_mapped_to_symbols=int(n_mapped),
        reconstruction_control=dict(
            description="all seven channels recombined vs the published combined_score",
            exact_match_fraction=float((d == 0).mean()),
            within_1_fraction=float((d <= 1).mean()),
            max_abs_diff=int(d.max()), median_abs_diff=float(np.median(d))),
        threshold_700_effect=cross,
        limitation=("links.full is not available locally, so direct and homology-transferred "
                    "text-mining evidence cannot be separated; removing the text-mining "
                    "column removes both together."))
    (OUT / "string_notext_build_audit.json").write_text(json.dumps(audit, indent=1))
    print(json.dumps({k: v for k, v in audit.items()
                      if k in ("reconstruction_control", "threshold_700_effect",
                               "rows_total", "rows_mapped_to_symbols")}, indent=1))


if __name__ == "__main__":
    main()
