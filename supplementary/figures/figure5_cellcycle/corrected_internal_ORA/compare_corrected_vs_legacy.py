#!/usr/bin/env python3
"""Step 3: corrected (gene-union background) vs legacy E1 (Enrichr ~20,000) ORA,
plus a third-party cross-check against the independent E-Agent characterization
implementation in results/e_agent/, which uses the same corrected design.

Read-only with respect to every historical file.
"""

import os
from pathlib import Path
import io
import re

import pandas as pd

ROOT = Path(os.environ.get("KMAD_PROJECT_ROOT", "."))
OUT = Path(__file__).resolve().parent
LEGACY = ROOT / "runs/GSE63898/DEWR_result_main/leiden/resolution_1_5/module_validation_step1/enrichment_results"
EAGENT = ROOT / "results/e_agent/enrichment/enrichment_testing_family.tsv"
DBS = ["GO_BP", "KEGG", "Hallmark"]


def legacy_frame():
    rows = []
    for i in range(1, 13):
        mid = "seed42_r1_5_module_%02d" % i
        folder = "Leiden_r1_5_Module_%d" % i
        for db in DBS:
            p = LEGACY / folder / ("%s_%s.csv" % (folder, db))
            d = pd.read_csv(p, encoding="utf-8-sig")
            d["Adjusted_P_value"] = pd.to_numeric(d["Adjusted_P_value"], errors="coerce")
            d = d[d["Adjusted_P_value"].notna()]
            for _, r in d.iterrows():
                rows.append({"module_id": mid, "database": db, "term": str(r["Term"]),
                             "legacy_adjP": float(r["Adjusted_P_value"])})
    return pd.DataFrame(rows)


def main():
    corr = pd.read_csv(OUT / "corrected_internal_ORA_all_terms.tsv", sep="\t")
    leg = legacy_frame()

    rows = []
    for i in range(1, 13):
        mid = "seed42_r1_5_module_%02d" % i
        for db in DBS:
            c = corr[(corr.module_id == mid) & (corr.database == db)]
            l = leg[(leg.module_id == mid) & (leg.database == db)]
            cs = set(c[c.BH_adjusted_P < 0.05]["term"])
            ls = set(l[l.legacy_adjP < 0.05]["term"])
            ctop = (c.sort_values(["BH_adjusted_P", "term"]).iloc[0]["term"]
                    if len(c) else "")
            ltop = (l.sort_values(["legacy_adjP", "term"]).iloc[0]["term"]
                    if len(l) else "")
            rows.append({
                "module_id": mid, "database": db,
                "background_legacy": 20000,
                "background_corrected": int(c["N_background"].iloc[0]) if len(c) else 0,
                "legacy_significant_term_count": len(ls),
                "corrected_significant_term_count": len(cs),
                "delta_significant": len(cs) - len(ls),
                "shared_significant_terms": len(cs & ls),
                "legacy_only_significant_terms": len(ls - cs),
                "corrected_only_significant_terms": len(cs - ls),
                "legacy_top_term": ltop,
                "corrected_top_term": ctop,
                "top_term_changed": "yes" if ltop != ctop else "no",
                "legacy_only_examples": ";".join(sorted(ls - cs)[:5]),
                "corrected_only_examples": ";".join(sorted(cs - ls)[:5])})
    cmp = pd.DataFrame(rows)
    cmp.to_csv(OUT / "corrected_vs_legacy_ORA_comparison.tsv", sep="\t", index=False)

    # ------------------------------------------------ third-party cross-check
    ea = pd.read_csv(EAGENT, sep="\t")
    ea["module_id"] = ea["module_id"].map(
        lambda s: "seed42_r1_5_module_%02d" % int(re.search(r"(\d+)$", s).group(1)))
    mine = pd.read_csv(OUT / "corrected_internal_ORA_testing_family.tsv", sep="\t")
    j = mine.merge(ea, on=["module_id", "database"], suffixes=("_mine", "_eagent"))
    j["tested_match"] = j["n_terms_tested_mine"] == j["n_terms_tested_eagent"]
    j["sig_match"] = j["n_terms_significant_mine"] == j["n_terms_significant_eagent"]
    j["bg_match"] = j["N_background"] == j["background_size"]
    j["minP_rel_diff"] = (j["min_BH_adjusted_P"] - j["min_fdr"]).abs() / j["min_fdr"]
    keep = ["module_id", "database", "N_background", "background_size", "bg_match",
            "n_terms_tested_mine", "n_terms_tested_eagent", "tested_match",
            "n_terms_significant_mine", "n_terms_significant_eagent", "sig_match",
            "min_BH_adjusted_P", "min_fdr", "minP_rel_diff"]
    j[keep].to_csv(OUT / "corrected_ORA_vs_independent_eagent_crosscheck.tsv", sep="\t", index=False)

    print("=== legacy (B=20000) vs corrected (gene-union) ===")
    print("  %-24s %-9s %6s %6s %7s %7s  %s" % ("module", "db", "legacy", "corr", "shared", "delta", "top term changed"))
    for _, r in cmp.iterrows():
        print("  %-24s %-9s %6d %6d %7d %+7d  %s" % (
            r["module_id"], r["database"], r["legacy_significant_term_count"],
            r["corrected_significant_term_count"], r["shared_significant_terms"],
            r["delta_significant"], r["top_term_changed"]))
    print("\n  totals: legacy %d significant, corrected %d significant"
          % (cmp.legacy_significant_term_count.sum(), cmp.corrected_significant_term_count.sum()))

    print("\n=== third-party cross-check vs results/e_agent (independent implementation) ===")
    print("  rows compared        : %d" % len(j))
    print("  background matches   : %d/%d" % (j.bg_match.sum(), len(j)))
    print("  terms-tested matches : %d/%d" % (j.tested_match.sum(), len(j)))
    print("  sig-count matches    : %d/%d" % (j.sig_match.sum(), len(j)))
    print("  max relative diff in min BH-adjusted P: %.3e" % j.minP_rel_diff.max())
    bad = j[~(j.tested_match & j.sig_match & j.bg_match)]
    if len(bad):
        print("  MISMATCHES:")
        print(bad[keep].to_string(index=False))


if __name__ == "__main__":
    main()
