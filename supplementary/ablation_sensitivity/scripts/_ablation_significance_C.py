#!/usr/bin/env python
"""Fisher's exact + BH-FDR on the ALREADY-COMPUTED A0-A6 ablation counts.

No module discovery, no partitioning, no re-evaluation. Reads frozen counts only.
Primary source: benchmark/cirrhosis-hcc/ablation/ablation_A0_A7_C_reference_HCC.tsv
  (C direct disease-specific reference, HCC MONDO_0007256, OT 26.06, 120 genes)
Secondary (reported in chat only, NOT written): the historical r1_5 ablation table.
"""
# --- K-MAD release: project-root resolution (added during packaging) -----------
import os as _os
PROJECT_ROOT = _os.environ.get(
    'KMAD_PROJECT_ROOT',
    _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')))
# -------------------------------------------------------------------------------
import csv, sys
from scipy.stats import fisher_exact

BASE = PROJECT_ROOT + "/bib-kmad"
PRIMARY = BASE + "/benchmark/cirrhosis-hcc/ablation/ablation_A0_A7_C_reference_HCC.tsv"
HIST = BASE + "/revision_frozen_benchmark_r1_5_20260901/corepeel_pathway_level_ablation_A0_A7_r1_5.tsv"
OUT = BASE + "/benchmark/cirrhosis-hcc/ablation/corepeel_ablation_significance_C.tsv"

LABEL = {
    "A0_original_ppi_leiden": "A0 original PPI-Leiden",
    "A1_node_priority_only": "A1 node-priority only",
    "A2_topology_only_dewr": "A2 topology-only DEWR",
    "A3_semantic_prior_only": "A3 semantic-prior only",
    "A4_topology_semantic_no_propagation": "A4 topology+semantic no propagation",
    "A5_semantic_propagation_only": "A5 semantic propagation only",
    "A7_full_kmad": "A7 full K-MAD",
}
ORDER = ["A1_node_priority_only", "A2_topology_only_dewr", "A3_semantic_prior_only",
         "A4_topology_semantic_no_propagation", "A5_semantic_propagation_only", "A7_full_kmad"]


def bh(pvals):
    n = len(pvals)
    idx = sorted(range(n), key=lambda i: pvals[i])
    adj = [0.0] * n
    prev = 1.0
    for rank, i in enumerate(reversed(idx), start=1):
        k = n - rank + 1
        val = min(prev, pvals[i] * n / k)
        adj[i] = val
        prev = val
    return adj


def load(path, sig_col, sup_col, disease_col=None, disease=None):
    d = {}
    with open(path) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if disease_col and row[disease_col] != disease:
                continue
            d[row["variant"]] = (int(row[sig_col]), int(row[sup_col]))
    return d


def run(counts, tag):
    tot0, sup0 = counts["A0_original_ppi_leiden"]
    base_frac = sup0 / tot0
    rows, ps = [], []
    for v in ORDER:
        tot, sup = counts[v]
        frac = sup / tot
        # 2x2: rows = A0 / comparator ; cols = supported / not supported
        table = [[sup0, tot0 - sup0], [sup, tot - sup]]
        p = fisher_exact(table)[1]
        ps.append(p)
        rows.append({
            "comparison": "%s vs %s" % (LABEL["A0_original_ppi_leiden"], LABEL[v]),
            "base_frac": round(base_frac, 4),
            "comparator_frac": round(frac, 4),
            "delta": round(frac - base_frac, 4),
            "p_fisher": round(p, 4),
            "_counts": "%d/%d vs %d/%d" % (sup0, tot0, sup, tot),
        })
    for r, q in zip(rows, bh(ps)):
        r["FDR"] = round(q, 4)
    print("### %s" % tag)
    for r in rows:
        print("  %-45s %s  base=%.4f comp=%.4f delta=%+.4f p=%.4f FDR=%.4f%s"
              % (r["comparison"], r["_counts"], r["base_frac"], r["comparator_frac"],
                 r["delta"], r["p_fisher"], r["FDR"], "  *" if r["FDR"] < 0.05 else ""))
    print("  significant (FDR<0.05): %d/6" % sum(1 for r in rows if r["FDR"] < 0.05))
    print()
    return rows


prim = run(load(PRIMARY, "unique_significant_pathways", "unique_supported_pathways"),
           "PRIMARY: C direct reference, HCC (ablation_A0_A7_C_reference_HCC.tsv)")

hist = run(load(HIST, "total_significant_pathways", "disease_supported_pathways",
                "disease", "HCC"),
           "SECONDARY (not written): historical r1_5 table, HCC rows")

FIELDS = ["comparison", "base_frac", "comparator_frac", "delta", "p_fisher", "FDR"]
with open(OUT, "w") as fh:
    w = csv.DictWriter(fh, fieldnames=FIELDS, delimiter="\t", lineterminator="\n",
                       extrasaction="ignore")
    w.writeheader()
    for r in prim:
        w.writerow(r)
print("written: %s" % OUT)
