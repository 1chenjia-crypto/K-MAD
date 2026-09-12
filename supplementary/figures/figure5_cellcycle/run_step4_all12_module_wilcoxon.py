# -*- coding: utf-8 -*-
"""Step 4: cirrhosis vs HCC Wilcoxon rank-sum on the 12 frozen K-MAD module-expression
scores, with Benjamini-Hochberg correction across the full 12-module family.
Frozen scores are read unchanged; no module is recomputed or reselected."""
import os
from __future__ import print_function
import csv, io, os
import numpy as np
from scipy.stats import mannwhitneyu

ROOT = os.environ.get("KMAD_HOME", ".")
SCORES = os.path.join(ROOT, "agent_protein/bib-kmad/benchmark/revision_minor09/module_scores_gse63898.tsv")
CHAR   = os.path.join(ROOT, "agent_protein/bib-kmad/benchmark/revision_c5/kmad_complete_module_characterization.tsv")
OUT    = os.path.join(ROOT, "agent_protein/bib-kmad/revision_figures/figure5_cellcycle",
                      "figure5_step4_all12_module_expression_wilcoxon.tsv")

# Revised (non-"brake") display labels; frozen ids are unchanged.
RELABEL = {"seed42_r1_5_module_11": "Checkpoint regulation module"}

meta = {}
with io.open(CHAR, encoding="utf-8-sig") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        meta[r["module_id"]] = (int(r["module_size"]),
                                RELABEL.get(r["module_id"], r["functional_label"]),
                                r["biological_axis"])

rows = list(csv.DictReader(io.open(SCORES, encoding="utf-8-sig"), delimiter="\t"))
mods = [c for c in rows[0].keys() if c.startswith("seed42_")]
mods.sort()
grp = np.array([r["group"] for r in rows])
n_cir = int((grp == "cirrhosis").sum()); n_hcc = int((grp == "HCC").sum())
assert n_cir == 168 and n_hcc == 228, (n_cir, n_hcc)

res = []
for m in mods:
    v = np.array([float(r[m]) for r in rows])
    a, b = v[grp == "cirrhosis"], v[grp == "HCC"]
    U, p = mannwhitneyu(a, b, alternative="two-sided")
    res.append(dict(module_id=m, module_label=meta[m][1], biological_axis=meta[m][2],
                    n_genes=meta[m][0], n_cirrhosis=n_cir, n_HCC=n_hcc,
                    wilcoxon_statistic_U=U, raw_P=p,
                    median_cirrhosis=float(np.median(a)), median_HCC=float(np.median(b)),
                    direction="higher in HCC" if np.median(b) > np.median(a) else "higher in cirrhosis"))

# Benjamini-Hochberg across the full family of 12 module comparisons
p = np.array([r["raw_P"] for r in res]); n = len(p)
order = np.argsort(p); adj = np.empty(n)
prev = 1.0
for rank, i in enumerate(order[::-1]):
    prev = min(prev, p[i] * n / float(n - rank))
    adj[i] = prev
for r, q in zip(res, adj):
    r["BH_adjusted_P"] = float(q)
    r["effect_summary"] = "%s (median %+.3f vs %+.3f)" % (r["direction"], r["median_cirrhosis"], r["median_HCC"])

cols = ["module_id","module_label","biological_axis","n_genes","n_cirrhosis","n_HCC",
        "wilcoxon_statistic_U","raw_P","BH_adjusted_P","median_cirrhosis","median_HCC",
        "direction","effect_summary"]
with io.open(OUT, "w", encoding="utf-8") as fh:
    fh.write(u"\t".join(cols) + u"\n")
    for r in res:
        fh.write(u"\t".join(u"%r" % r[c] if isinstance(r[c], float) else u"%s" % r[c] for c in cols) + u"\n")

print("family size (BH) =", n, " test = two-sided Mann-Whitney U / Wilcoxon rank-sum")
print("%-24s %-42s %6s %14s %14s  %s" % ("module_id","label","n","raw_P","BH_P","direction"))
for r in sorted(res, key=lambda x: x["raw_P"]):
    print("%-24s %-42s %6d %14.4e %14.4e  %s" % (r["module_id"], r["module_label"], r["n_genes"],
                                                 r["raw_P"], r["BH_adjusted_P"], r["direction"]))
print("\nwrote", OUT)
