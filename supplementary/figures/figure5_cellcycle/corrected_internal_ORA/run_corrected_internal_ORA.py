#!/usr/bin/env python3
"""Corrected Reactome-free internal ORA for the 12 frozen K-MAD modules.

Steps 1-2 of the E1-background correction pass.

Fixes the background only. The historical E1 characterization used Enrichr's implicit
fixed ~20,000-gene background for every library; the revised Methods specify
database-specific backgrounds equal to the complete gene union of each frozen local
GMT collection. This script implements that, offline, from the frozen GMT files.

Nothing upstream is rerun. The frozen 12-module partition, the network, the resolution
and the seed are read-only inputs. Reactome is never opened. No historical file is
modified; all outputs land in this directory.

Rules preserved from the frozen E1 specification (step1_enrichment_config.json and
run_module_enrichment_validation.py) -- only the background changes:
  * no minGSSize / maxGSSize filter;
  * terms enter the testing family only if they overlap the module by >= 1 gene
    (the set Enrichr returns);
  * Benjamini-Hochberg applied separately within each module x database family;
  * significance at adjusted P < 0.05;
  * modules with fewer than 3 genes are still reported (all 12 frozen modules have >= 3).
"""

import os
from pathlib import Path
import csv
import hashlib
import io

import numpy as np
import pandas as pd
from scipy.stats import hypergeom

ROOT = Path(os.environ.get("KMAD_PROJECT_ROOT", "."))
OUT = Path(__file__).resolve().parent
OUT.mkdir(parents=True, exist_ok=True)

A6 = ROOT / "bib-kmad/revision_frozen_benchmark_r1_5_20260901/03_ablation_A0_A6/source_partitions/A6_full_kmad/all_modules.csv"
GD = ROOT / "KMAP/resources/enrichment_db"
LABELS = OUT.parent / "module_id_to_final_label.tsv"

# Reactome is deliberately absent.
GMT = [("GO_BP", "GO_Biological_Process_2023.gmt"),
       ("KEGG", "KEGG_2021_Human.gmt"),
       ("Hallmark", "MSigDB_Hallmark_2020.gmt")]


def load_gmt(path):
    """term -> set(genes). Blank fields and the description column are dropped."""
    terms = {}
    with io.open(path, encoding="utf-8") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 3:
                continue
            genes = {g.strip() for g in f[2:] if g.strip()}
            if genes:
                terms[f[0]] = genes
    return terms


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def bh(pvals):
    """Benjamini-Hochberg, step-up with monotonicity enforcement."""
    p = np.asarray(pvals, dtype=float)
    n = len(p)
    if n == 0:
        return np.array([])
    order = np.argsort(p)
    adj = np.empty(n)
    prev = 1.0
    for rank, i in enumerate(order[::-1]):
        prev = min(prev, p[i] * n / float(n - rank))
        adj[i] = prev
    return adj


def main():
    # ---------------------------------------------------------------- Step 1
    libs, bg_rows = {}, []
    for db, fn in GMT:
        path = GD / fn
        terms = load_gmt(path)
        universe = set().union(*terms.values())
        libs[db] = {"terms": terms, "universe": universe}
        bg_rows.append({
            "database": db, "gmt_path": str(path), "number_of_terms": len(terms),
            "background_gene_count": len(universe),
            "background_definition": "complete gene union of the frozen local gene-set collection",
            "sha256": sha256(path)})
    bg = pd.DataFrame(bg_rows)
    bg.to_csv(OUT / "corrected_background_manifest.tsv", sep="\t", index=False)
    print("=== Step 1: derived backgrounds ===")
    for r in bg_rows:
        print("  %-9s terms=%5d  background=%6d" % (r["database"], r["number_of_terms"],
                                                    r["background_gene_count"]))
    expected = {"GO_BP": 14697, "KEGG": 8078, "Hallmark": 4383}
    mismatch = {r["database"]: (r["background_gene_count"], expected[r["database"]])
                for r in bg_rows if r["background_gene_count"] != expected[r["database"]]}
    if mismatch:
        raise SystemExit("STOP: derived background sizes differ from expectation: %r" % mismatch)
    print("  all three reproduce the expected sizes exactly")

    # ---------------------------------------------------------------- Step 2
    part = pd.read_csv(A6, encoding="utf-8-sig")
    labels = {}
    if LABELS.exists():
        lab = pd.read_csv(LABELS, sep="\t")
        labels = dict(zip(lab["module_id"], lab["authoritative_label"]))

    rows = []
    for _, m in part.iterrows():
        mid = m["Module"]
        genes = set(m["Genes"].split(";"))
        for db in libs:
            U = libs[db]["universe"]
            N = len(U)
            mod_in_bg = genes & U
            n = len(mod_in_bg)
            if n == 0:
                continue
            fam = []
            for term, tg in libs[db]["terms"].items():
                tg_bg = tg & U
                K = len(tg_bg)
                ov = mod_in_bg & tg_bg
                k = len(ov)
                if k < 1:          # frozen rule: only overlapping terms enter the family
                    continue
                fam.append({
                    "module_id": mid,
                    "final_module_label": labels.get(mid, ""),
                    "module_size_total": len(genes),
                    "database": db, "term": term,
                    "N_background": N,
                    "n_module_detected_in_background": n,
                    "K_term_size_in_background": K,
                    "k_overlap": k,
                    "gene_ratio": k / float(n),
                    "background_ratio": K / float(N),
                    "fold_enrichment": (k / float(n)) / (K / float(N)),
                    "raw_P": float(hypergeom.sf(k - 1, N, K, n)),
                    "overlap_genes": ";".join(sorted(ov))})
            if not fam:
                continue
            q = bh([x["raw_P"] for x in fam])
            for x, qi in zip(fam, q):
                x["BH_adjusted_P"] = float(qi)
            rows.extend(fam)

    cols = ["module_id", "final_module_label", "module_size_total", "database", "term",
            "N_background", "n_module_detected_in_background", "K_term_size_in_background",
            "k_overlap", "gene_ratio", "background_ratio", "fold_enrichment",
            "raw_P", "BH_adjusted_P", "overlap_genes"]
    allt = pd.DataFrame(rows)[cols].sort_values(
        ["module_id", "database", "BH_adjusted_P", "term"]).reset_index(drop=True)
    allt.to_csv(OUT / "corrected_internal_ORA_all_terms.tsv", sep="\t", index=False)
    sig = allt[allt["BH_adjusted_P"] < 0.05].copy()
    sig.to_csv(OUT / "corrected_internal_ORA_significant_terms.tsv", sep="\t", index=False)

    fam_rows = []
    for (mid, db), g in allt.groupby(["module_id", "database"]):
        top = g.sort_values(["BH_adjusted_P", "term"]).iloc[0]
        fam_rows.append({
            "module_id": mid, "database": db,
            "N_background": int(g["N_background"].iloc[0]),
            "module_size_total": int(g["module_size_total"].iloc[0]),
            "n_module_detected_in_background": int(g["n_module_detected_in_background"].iloc[0]),
            "n_terms_tested": len(g),
            "n_terms_significant": int((g["BH_adjusted_P"] < 0.05).sum()),
            "min_BH_adjusted_P": float(g["BH_adjusted_P"].min()),
            "top_term": top["term"]})
    fam = pd.DataFrame(fam_rows).sort_values(["module_id", "database"]).reset_index(drop=True)
    fam.to_csv(OUT / "corrected_internal_ORA_testing_family.tsv", sep="\t", index=False)

    print("\n=== Step 2: corrected ORA ===")
    print("  terms tested: %d   significant (BH<0.05): %d" % (len(allt), len(sig)))
    print("  %-24s %-9s %6s %6s %6s  %s" % ("module", "db", "n_bg", "tested", "sig", "min BH P"))
    for _, r in fam.iterrows():
        print("  %-24s %-9s %6d %6d %6d  %.3e" % (
            r["module_id"], r["database"], r["n_module_detected_in_background"],
            r["n_terms_tested"], r["n_terms_significant"], r["min_BH_adjusted_P"]))


if __name__ == "__main__":
    main()
