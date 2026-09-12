#!/usr/bin/env python3
"""Steps 4 and 5: re-select the Figure 5b representative terms from the corrected ORA,
and recompute the two redundancy statistics from the corrected complete significant-term
sets.

The representative-term selection rule is byte-for-byte the rule already used for the
final Figure 5b -- only its input changes. No term is added or removed by hand.
"""

import os
from pathlib import Path
import io
import math
import re

import pandas as pd

ROOT = Path(os.environ.get("KMAD_PROJECT_ROOT", "."))
OUT = Path(__file__).resolve().parent
FIG = OUT.parent
GD = ROOT / "KMAP/resources/enrichment_db"
U605 = ROOT / "GSE63898_cirrhosis_hcc/GSE63898_sig_genes_p0.01_logFC1.0.csv"

MOD_EXEC, MOD_CHECK = "seed42_r1_5_module_03", "seed42_r1_5_module_11"
LAB_EXEC, LAB_CHECK = "Cell-cycle execution", "Checkpoint regulation"
GMT = {"GO_BP": "GO_Biological_Process_2023.gmt", "KEGG": "KEGG_2021_Human.gmt",
       "Hallmark": "MSigDB_Hallmark_2020.gmt"}
DB_DISPLAY = {"GO_BP": "GO BP", "KEGG": "KEGG", "Hallmark": "Hallmark"}


# ---- selection-rule helpers, identical to build_final_figure5.py -------------
def clean_term(term):
    term = re.sub(r"\s*\(GO:\d+\)", "", str(term))
    term = re.sub(r"^HALLMARK_", "", term)
    term = term.replace("_", " ")
    for pat, rep in (("Tnfa", "TNF-alpha"), ("Nfkb", "NF-kB"), ("Tgfb", "TGF-beta"),
                     ("P53", "p53"), ("G1 S", "G1/S"), ("Dna", "DNA"), ("Rna", "RNA"),
                     ("Cdk", "CDK"), ("Sasp", "SASP")):
        term = re.sub(pat, rep, term, flags=re.IGNORECASE)
    return re.sub(r"\s+", " ", term).strip()


def token_set(term):
    stop = {"of", "the", "and", "in", "to", "by", "via", "process", "pathway", "regulation"}
    return {x for x in re.findall(r"[a-z0-9]+", clean_term(term).lower()) if x not in stop}


def token_jaccard(a, b):
    a, b = token_set(a), token_set(b)
    return len(a & b) / float(len(a | b)) if a or b else 1.0


def load_gmt(path):
    terms = {}
    with io.open(path, encoding="utf-8") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 3:
                g = {x.strip() for x in f[2:] if x.strip()}
                if g:
                    terms[f[0]] = g
    return terms


def main():
    corr = pd.read_csv(OUT / "corrected_internal_ORA_all_terms.tsv", sep="\t")
    sig = corr[corr["BH_adjusted_P"] < 0.05].copy()

    # ------------------------------------------------------------------ Step 4
    selected, inventory = [], []
    for mid, label, size in ((MOD_EXEC, LAB_EXEC, 28), (MOD_CHECK, LAB_CHECK, 6)):
        for db in ("GO_BP", "KEGG", "Hallmark"):
            d = sig[(sig.module_id == mid) & (sig.database == db)].copy()
            d = d.sort_values(["BH_adjusted_P", "term"])
            inventory.append({"module": label, "module_id": mid, "module_size": size,
                              "database": DB_DISPLAY[db],
                              "corrected_significant_term_count": len(d),
                              "background": int(corr[(corr.module_id == mid) &
                                                     (corr.database == db)]["N_background"].iloc[0]),
                              "source_file": str(OUT / "corrected_internal_ORA_all_terms.tsv")})
            chosen = []
            for _, row in d.iterrows():
                genes = str(row["overlap_genes"])
                if any((genes and genes == x["overlap_genes"]) or
                       token_jaccard(row["term"], x["term"]) >= 0.60 for x in chosen):
                    continue
                chosen.append({"term": row["term"], "overlap_genes": genes})
                selected.append({
                    "module": label, "module_id": mid, "module_size": size,
                    "database": DB_DISPLAY[db], "term": str(row["term"]),
                    "display_term": clean_term(row["term"]),
                    "adjusted_p": float(row["BH_adjusted_P"]),
                    "raw_p": float(row["raw_P"]),
                    "neg_log10_adjusted_p": -math.log10(max(float(row["BH_adjusted_P"]), 1e-300)),
                    "overlap": "%d/%d" % (int(row["k_overlap"]), int(row["K_term_size_in_background"])),
                    "fold_enrichment": float(row["fold_enrichment"]),
                    "overlap_genes": genes,
                    "N_background": int(row["N_background"]),
                    "rank_within_database_after_redundancy_filter": len(chosen),
                    "source_file": str(OUT / "corrected_internal_ORA_all_terms.tsv")})
                if len(chosen) == 2:
                    break
    sel = pd.DataFrame(selected)
    sel.to_csv(OUT / "panel_b_corrected_plot_data.tsv", sep="\t", index=False)
    pd.DataFrame(inventory).to_csv(OUT / "panel_b_corrected_complete_source_inventory.tsv",
                                   sep="\t", index=False)

    # did each displayed term change relative to the legacy Figure 5b?
    legacy = pd.read_csv(FIG / "panel_b_final_plot_data.tsv", sep="\t")
    lg = {(r["module"], r["database"]): [] for _, r in legacy.iterrows()}
    for _, r in legacy.iterrows():
        lg[(r["module"], r["database"])].append(r["term"])
    delta = []
    for (mod, db), grp in sel.groupby(["module", "database"]):
        new = list(grp.sort_values("rank_within_database_after_redundancy_filter")["term"])
        old = lg.get((mod, db), [])
        delta.append({"module": mod, "database": db,
                      "legacy_terms": " | ".join(old), "corrected_terms": " | ".join(new),
                      "changed": "yes" if old != new else "no",
                      "n_legacy_bars": len(old), "n_corrected_bars": len(new)})
    for (mod, db) in lg:
        if not ((sel["module"] == mod) & (sel["database"] == db)).any():
            delta.append({"module": mod, "database": db, "legacy_terms": " | ".join(lg[(mod, db)]),
                          "corrected_terms": "(no significant terms under corrected background)",
                          "changed": "yes", "n_legacy_bars": len(lg[(mod, db)]),
                          "n_corrected_bars": 0})
    pd.DataFrame(delta).to_csv(OUT / "panel_b_corrected_vs_legacy_terms.tsv", sep="\t", index=False)

    # ------------------------------------------------------------------ Step 5
    U = set()
    with io.open(U605, encoding="utf-8-sig") as fh:
        for row in __import__("csv").reader(fh):
            if row and row[0] and row[0] != "":
                U.add(row[0].strip('"'))
    U.discard("")

    gmt = {db: load_gmt(GD / fn) for db, fn in GMT.items()}
    A = {(r["database"], r["term"]) for _, r in sig[sig.module_id == MOD_EXEC].iterrows()}
    B = {(r["database"], r["term"]) for _, r in sig[sig.module_id == MOD_CHECK].iterrows()}
    shared, union = A & B, A | B
    tsj = len(shared) / float(len(union))

    def gs(t):
        db, name = t
        s = gmt[db].get(name)
        return None if s is None else (s & U)

    GA = [g for g in (gs(t) for t in sorted(A)) if g is not None]
    GB = [g for g in (gs(t) for t in sorted(B)) if g is not None]
    tot, npair = 0.0, 0
    for a in GA:
        for b in GB:
            u = len(a | b)
            tot += (len(a & b) / float(u)) if u else 0.0
            npair += 1
    mean_j = tot / npair

    LEG_TSJ, LEG_MJ = 0.0934959349593, 0.0275401792126
    red = pd.DataFrame([{
        "comparison": "primary_cell_cycle_execution_vs_checkpoint",
        "module_A": MOD_EXEC, "module_A_label_final": "Cell-cycle execution module",
        "module_B": MOD_CHECK, "module_B_label_final": "Checkpoint regulation module",
        "background_definition": "database-specific gene union of the frozen local GMT collection",
        "n_sig_terms_A": len(A), "n_sig_terms_B": len(B),
        "n_shared_sig_terms": len(shared), "n_union_sig_terms": len(union),
        "n_cross_term_pairs": npair,
        "term_set_jaccard": tsj,
        "mean_cross_term_underlying_geneset_jaccard": mean_j,
        "gene_set_universe_for_pairwise_jaccard": "605-gene DE candidate universe",
        "legacy_term_set_jaccard": LEG_TSJ,
        "legacy_mean_cross_term_underlying_geneset_jaccard": LEG_MJ,
        "abs_diff_term_set_jaccard": tsj - LEG_TSJ,
        "rel_diff_term_set_jaccard": (tsj - LEG_TSJ) / LEG_TSJ,
        "abs_diff_mean_cross_term_jaccard": mean_j - LEG_MJ,
        "rel_diff_mean_cross_term_jaccard": (mean_j - LEG_MJ) / LEG_MJ,
        "term_sources": "GO_BP;KEGG;Hallmark corrected significant terms; Reactome excluded",
    }])
    red.to_csv(OUT / "corrected_functional_sublayer_term_redundancy.tsv", sep="\t", index=False)

    print("=== Step 4: corrected representative terms ===")
    for _, r in sel.iterrows():
        print("  %-22s %-9s %-52s adjP=%.3e" % (r["module"], r["database"],
                                                r["display_term"][:52], r["adjusted_p"]))
    print("\n  bars: execution %d, checkpoint %d (legacy 6 and 6)"
          % ((sel.module == LAB_EXEC).sum(), (sel.module == LAB_CHECK).sum()))
    print("\n=== changed vs legacy ===")
    for d in delta:
        print("  %-22s %-9s changed=%-4s  %d -> %d bars" % (d["module"], d["database"],
                                                            d["changed"], d["n_legacy_bars"],
                                                            d["n_corrected_bars"]))
    print("\n=== Step 5: corrected redundancy statistics ===")
    print("  significant terms: execution %d (legacy 143), checkpoint %d (legacy 126)"
          % (len(A), len(B)))
    print("  shared %d (legacy 23), union %d (legacy 246), cross-term pairs %d (legacy 18018)"
          % (len(shared), len(union), npair))
    print("  term-set Jaccard                            : %.13f  (legacy %.13f, %+.1f%%)"
          % (tsj, LEG_TSJ, 100 * (tsj - LEG_TSJ) / LEG_TSJ))
    print("  mean cross-term underlying gene-set Jaccard : %.13f  (legacy %.13f, %+.1f%%)"
          % (mean_j, LEG_MJ, 100 * (mean_j - LEG_MJ) / LEG_MJ))


if __name__ == "__main__":
    main()
