#!/usr/bin/env python3
"""Step 9: recover the E1 ORA background numerically from the frozen raw P values.

Reads frozen enrichment tables only; nothing is recomputed upstream and no file is modified.
"""
import os
from __future__ import print_function
import csv, io, os
from scipy.stats import hypergeom
from scipy.optimize import brentq

ROOT = os.environ.get("KMAD_PROJECT_ROOT", ".")
ENR = os.path.join(ROOT, "runs/GSE63898/DEWR_result_main/leiden/resolution_1_5"
                         "/module_validation_step1/enrichment_results")
GD = os.path.join(ROOT, "KMAP/resources/enrichment_db")
GMT = {"GO_BP": "GO_Biological_Process_2023.gmt", "KEGG": "KEGG_2021_Human.gmt",
       "Hallmark": "MSigDB_Hallmark_2020.gmt", "Reactome": "Reactome_2022.gmt"}
MODULES = (("Leiden_r1_5_Module_3", 28), ("Leiden_r1_5_Module_11", 6))


def solve_B(k, K, n, p):
    f = lambda B: hypergeom.sf(k - 1, int(round(B)), K, n) - p
    lo, hi = max(K + n, k + 1) + 1.0, 5e5
    try:
        return brentq(f, lo, hi, xtol=0.5) if f(lo) * f(hi) < 0 else None
    except Exception:
        return None


print("=== background recovered per module x library ===")
for folder, n in MODULES:
    for db in GMT:
        rows = list(csv.DictReader(io.open(os.path.join(ENR, folder, "%s_%s.csv" % (folder, db)),
                                           encoding="utf-8-sig")))
        est = []
        for r in rows[:200]:
            k, K = (int(x) for x in r["Overlap"].split("/"))
            if k < 2:
                continue
            B = solve_B(k, K, n, float(r["P_value"]))
            if B:
                est.append(B)
        if est:
            est.sort()
            print("  %-22s %-9s n=%3d  B: %.0f / %.0f / %.0f"
                  % (folder, db, len(est), est[0], est[len(est) // 2], est[-1]))

print("\n=== exact reproduction with B = 20000 ===")
worst, ntot = 0.0, 0
for folder, n in MODULES:
    for db in GMT:
        for r in csv.DictReader(io.open(os.path.join(ENR, folder, "%s_%s.csv" % (folder, db)),
                                        encoding="utf-8-sig")):
            k, K = (int(x) for x in r["Overlap"].split("/"))
            p = float(r["P_value"])
            if p > 0:
                worst = max(worst, abs(hypergeom.sf(k - 1, 20000, K, n) - p) / p)
            ntot += 1
print("  terms checked: %d   worst relative deviation: %.3e" % (ntot, worst))

print("\n=== library gene universes (what 'database-specific' would have meant) ===")
for db, fn in GMT.items():
    g = set()
    for line in io.open(os.path.join(GD, fn), encoding="utf-8"):
        f = line.rstrip("\n").split("\t")
        if len(f) >= 3:
            g.update(x for x in f[2:] if x)
    print("  %-9s %6d genes   (E1 used 20000; ratio %.2fx)" % (db, len(g), 20000.0 / len(g)))
