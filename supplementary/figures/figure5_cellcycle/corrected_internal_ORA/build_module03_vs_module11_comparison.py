#!/usr/bin/env python3
"""Split out the two cell-cycle modules' corrected significant terms and build a
side-by-side comparison. Read-only over the corrected ORA output; no new analysis."""
from pathlib import Path
import pandas as pd

OUT = Path(__file__).resolve().parent
allt = pd.read_csv(OUT / "corrected_internal_ORA_all_terms.tsv", sep="\t")
E, C = "seed42_r1_5_module_03", "seed42_r1_5_module_11"
LAB = {E: "Cell-cycle execution (n=28)", C: "Checkpoint regulation (n=6)"}

cols = ["database", "term", "k_overlap", "K_term_size_in_background", "N_background",
        "fold_enrichment", "raw_P", "BH_adjusted_P", "overlap_genes"]

# per-module significant lists
for mid, fn in ((E, "module03_cellcycle_execution_significant_terms.tsv"),
                (C, "module11_checkpoint_regulation_significant_terms.tsv")):
    d = allt[(allt.module_id == mid) & (allt.BH_adjusted_P < 0.05)].copy()
    d = d.sort_values(["database", "BH_adjusted_P"])[cols]
    d.insert(0, "module", LAB[mid])
    d.to_csv(OUT / fn, sep="\t", index=False)
    print("%-46s %3d terms" % (fn, len(d)))

# side-by-side comparison
def frame(mid):
    d = allt[allt.module_id == mid].set_index(["database", "term"])
    return d
fe, fc = frame(E), frame(C)
se = set(fe[fe.BH_adjusted_P < 0.05].index)
sc = set(fc[fc.BH_adjusted_P < 0.05].index)

rows = []
for key in sorted(se | sc):
    db, term = key
    status = ("shared (significant in both)" if key in se and key in sc
              else "execution-only" if key in se else "checkpoint-only")
    r = {"database": db, "term": term, "status": status}
    for tag, f, sig in (("execution", fe, se), ("checkpoint", fc, sc)):
        if key in f.index:
            x = f.loc[key]
            r["%s_significant" % tag] = "yes" if key in sig else "no"
            r["%s_overlap" % tag] = "%d/%d" % (x["k_overlap"], x["K_term_size_in_background"])
            r["%s_fold_enrichment" % tag] = round(float(x["fold_enrichment"]), 2)
            r["%s_BH_adjusted_P" % tag] = float(x["BH_adjusted_P"])
            r["%s_overlap_genes" % tag] = x["overlap_genes"]
        else:
            r["%s_significant" % tag] = "not tested (no gene overlap)"
            for c in ("overlap", "fold_enrichment", "BH_adjusted_P", "overlap_genes"):
                r["%s_%s" % (tag, c)] = ""
    rows.append(r)

order = ["database", "term", "status",
         "execution_significant", "execution_overlap", "execution_fold_enrichment",
         "execution_BH_adjusted_P", "execution_overlap_genes",
         "checkpoint_significant", "checkpoint_overlap", "checkpoint_fold_enrichment",
         "checkpoint_BH_adjusted_P", "checkpoint_overlap_genes"]
cmp = pd.DataFrame(rows)[order]
cmp["_o"] = cmp.status.map({"shared (significant in both)": 0, "execution-only": 1,
                            "checkpoint-only": 2})
cmp = cmp.sort_values(["_o", "database", "execution_BH_adjusted_P",
                       "checkpoint_BH_adjusted_P"]).drop(columns="_o")
cmp.to_csv(OUT / "module03_vs_module11_significant_term_comparison.tsv", sep="\t", index=False)

print("\nmodule03_vs_module11_significant_term_comparison.tsv  %d rows" % len(cmp))
print(cmp.status.value_counts().to_string())
print("\n=== the %d shared terms ===" % len(se & sc))
sh = cmp[cmp.status.str.startswith("shared")]
print("  %-9s %-52s %12s %12s" % ("db", "term", "exec adjP", "check adjP"))
for _, r in sh.iterrows():
    print("  %-9s %-52s %12.2e %12.2e" % (r["database"], str(r["term"])[:52],
                                          r["execution_BH_adjusted_P"],
                                          r["checkpoint_BH_adjusted_P"]))
