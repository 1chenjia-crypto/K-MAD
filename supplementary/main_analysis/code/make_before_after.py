#!/usr/bin/env python3
"""Revised versus previous numbers and significance conclusions.

"Previous" is the analysis circulated before this revision: the K-MAD row was the mean over
ten GAT seeds, benchmark p-values were the median of ten per-seed Fisher tests, and BH was
applied over all fifteen baseline comparisons pooled across the three scenarios; the
ablation used the unique-pathway (discordant) test with pooled CMH.

"Revised" is the main analysis specified this round: a single run (GAT seed 42, Leiden seed
42, resolution 1.5), a two-by-two Fisher exact test on de-duplicated pathway counts, and BH
within one disease scenario.
"""
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "tables"

PREV_BENCH_FRACTION = {"HCC": 0.4315, "colorectal adenocarcinoma": 0.3854, "melanoma": 0.2276}
PREV_BENCH_MODULES = {"HCC": "12.5 (mean)", "colorectal adenocarcinoma": "12.6 (mean)",
                      "melanoma": "20.4 (mean)"}
PREV_SIG = {                       # BH-adjusted, previous method
    ("HCC", "PPI-Leiden"): 0.1266, ("HCC", "Louvain"): 0.1648, ("HCC", "MCL"): 0.0284,
    ("HCC", "ClusterONE"): 0.0190, ("HCC", "MCODE"): 0.1648,
    ("colorectal adenocarcinoma", "PPI-Leiden"): 0.1648,
    ("colorectal adenocarcinoma", "Louvain"): 0.1129,
    ("colorectal adenocarcinoma", "MCL"): 0.1129,
    ("colorectal adenocarcinoma", "ClusterONE"): 0.1648,
    ("colorectal adenocarcinoma", "MCODE"): 0.0432,
    ("melanoma", "PPI-Leiden"): 0.0190, ("melanoma", "Louvain"): 0.0190,
    ("melanoma", "MCL"): 0.0023, ("melanoma", "ClusterONE"): 0.0013,
    ("melanoma", "MCODE"): 0.0190,
}


def verdict(q):
    return "significant" if q == q and q < 0.05 else "not significant"


def main():
    b = pd.read_csv(OUT / "T2_benchmark_main_seed42.tsv", sep="\t")
    s = pd.read_csv(OUT / "T4_benchmark_significance.tsv", sep="\t")

    rows = []
    for _, r in b[b.method == "K-MAD"].iterrows():
        rows.append(dict(item="K-MAD supported fraction", scenario=r.scenario,
                         previous="%.4f (mean of 10 GAT seeds)" % PREV_BENCH_FRACTION[r.scenario],
                         revised="%.4f (GAT seed 42, single run)" % r.supported_fraction,
                         changed=abs(PREV_BENCH_FRACTION[r.scenario] - r.supported_fraction) > 1e-9))
        rows.append(dict(item="K-MAD module count", scenario=r.scenario,
                         previous=PREV_BENCH_MODULES[r.scenario],
                         revised="%d (single run, integer)" % r.modules, changed=True))
        rows.append(dict(item="K-MAD supported / significant pathways", scenario=r.scenario,
                         previous="rounded mean of 10 runs",
                         revised="%d / %d (single run, integer)"
                                 % (r.supported_pathways, r.significant_pathways), changed=True))
    for _, r in s.iterrows():
        prev = PREV_SIG[(r.scenario, r.method_b)]
        rows.append(dict(item="K-MAD vs %s" % r.method_b, scenario=r.scenario,
                         previous="BH %.4f (%s) - median of 10 per-seed p, BH over 15"
                                  % (prev, verdict(prev)),
                         revised="BH %.4f (%s) - single-run Fisher, BH over 5"
                                 % (r.p_bh, verdict(r.p_bh)),
                         changed=(verdict(prev) != verdict(r.p_bh))))
    df = pd.DataFrame(rows)
    df.to_csv(OUT / "T9_revised_vs_previous.tsv", sep="\t", index=False)

    flip = df[(df.item.str.startswith("K-MAD vs")) & df.changed]
    pd.set_option("display.width", 250)
    pd.set_option("display.max_colwidth", 60)
    print("=== significance conclusions that changed ===")
    print(flip[["scenario", "item", "previous", "revised"]].to_string(index=False))
    print("\n%d of 15 baseline comparisons change verdict; all in the same direction "
          "(significant -> not significant)." % len(flip))


if __name__ == "__main__":
    main()
