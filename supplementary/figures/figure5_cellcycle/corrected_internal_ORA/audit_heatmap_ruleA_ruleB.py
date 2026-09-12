#!/usr/bin/env python3
"""READ-ONLY audit #2 for the proposed comparative Figure 5b heatmap.

Rule A: status-specific exact-overlap signatures. Shared terms keep the ordered pair
(execution genes, checkpoint genes); one-sided blocks use ONLY the significant module's
overlap genes, so incidental overlap in the non-significant module cannot keep two
otherwise-identical terms apart.

Rule B: identical filtering, wider caps (4/6/6).

Nothing is plotted, no ORA is rerun, and no corrected-ORA or Figure 5 file is modified.
"""

import os
from pathlib import Path
import csv
import io

import pandas as pd

ROOT = Path(os.environ.get("KMAD_PROJECT_ROOT", "."))
OUT = Path(__file__).resolve().parent
GD = ROOT / "KMAP/resources/enrichment_db"
U605 = ROOT / "GSE63898_cirrhosis_hcc/GSE63898_sig_genes_p0.01_logFC1.0.csv"
GMT = {"GO_BP": "GO_Biological_Process_2023.gmt", "KEGG": "KEGG_2021_Human.gmt",
       "Hallmark": "MSigDB_Hallmark_2020.gmt"}
E, C = "seed42_r1_5_module_03", "seed42_r1_5_module_11"

SHARED = "Shared significant terms"
EXEC_ONLY = "Significant only in cell-cycle execution"
CHECK_ONLY = "Significant only in checkpoint regulation"
BLOCKS = (SHARED, EXEC_ONLY, CHECK_ONLY)
CAPS_A = {SHARED: 4, EXEC_ONLY: 5, CHECK_ONLY: 5}
CAPS_B = {SHARED: 4, EXEC_ONLY: 6, CHECK_ONLY: 6}


def load_gmt(fn):
    t = {}
    for line in io.open(GD / fn, encoding="utf-8"):
        f = line.rstrip("\n").split("\t")
        if len(f) >= 3:
            g = {x.strip() for x in f[2:] if x.strip()}
            if g:
                t[f[0]] = g
    return t


def main():
    allt = pd.read_csv(OUT / "corrected_internal_ORA_all_terms.tsv", sep="\t")
    ex = allt[allt.module_id == E].set_index(["database", "term"])
    ck = allt[allt.module_id == C].set_index(["database", "term"])
    sig_e = set(ex[ex.BH_adjusted_P < 0.05].index)
    sig_c = set(ck[ck.BH_adjusted_P < 0.05].index)
    assert (len(sig_e), len(sig_c), len(sig_e & sig_c)) == (113, 95, 14)

    union = sorted(sig_e | sig_c)
    tested = set(ex.index) | set(ck.index)
    nonsig_both = tested - sig_e - sig_c

    def state(key, f, sig):
        if key not in f.index:
            return "no_overlap_not_tested"
        return "significant" if key in sig else "tested_nonsignificant"

    rec = {}
    for key in union:
        st = (SHARED if key in sig_e and key in sig_c
              else EXEC_ONLY if key in sig_e else CHECK_ONLY)
        r = {"database": key[0], "term": key[1], "status_block": st,
             "execution_state": state(key, ex, sig_e),
             "checkpoint_state": state(key, ck, sig_c)}
        for tag, f in (("execution", ex), ("checkpoint", ck)):
            if key in f.index:
                x = f.loc[key]
                r["%s_k_K" % tag] = "%d/%d" % (x["k_overlap"], x["K_term_size_in_background"])
                r["%s_overlap_genes" % tag] = str(x["overlap_genes"])
                r["%s_BH_adjusted_P" % tag] = float(x["BH_adjusted_P"])
            else:
                r["%s_k_K" % tag] = ""
                r["%s_overlap_genes" % tag] = ""
                r["%s_BH_adjusted_P" % tag] = float("nan")
        rec[key] = r

    blocks = {b: [k for k in union if rec[k]["status_block"] == b] for b in BLOCKS}

    gmt = {db: load_gmt(fn) for db, fn in GMT.items()}
    U = set()
    for row in csv.reader(io.open(U605, encoding="utf-8-sig")):
        if row and row[0]:
            U.add(row[0].strip('"'))
    U.discard("")

    def ann(key):
        s = gmt[key[0]].get(key[1])
        return (s & U) if s is not None else set()

    def rank_key(key):
        r = rec[key]
        b = r["status_block"]
        v = (max(r["execution_BH_adjusted_P"], r["checkpoint_BH_adjusted_P"]) if b == SHARED
             else r["execution_BH_adjusted_P"] if b == EXEC_ONLY
             else r["checkpoint_BH_adjusted_P"])
        return (v, r["database"], r["term"])

    def signature(key):
        """RULE A: one-sided blocks key on the significant module's genes only."""
        r = rec[key]
        b = r["status_block"]
        if b == SHARED:
            return (r["execution_overlap_genes"], r["checkpoint_overlap_genes"])
        if b == EXEC_ONLY:
            return r["execution_overlap_genes"]
        return r["checkpoint_overlap_genes"]

    # ---------------------------------------------------------------- Step 1
    removed, after1, dup_log = {}, {}, []
    for b in BLOCKS:
        by_sig = {}
        for k in sorted(blocks[b], key=rank_key):
            by_sig.setdefault(signature(k), []).append(k)
        keep = []
        for s, group in by_sig.items():
            keep.append(group[0])
            for k in group[1:]:
                removed[k] = ("exact overlap-gene signature identical to retained term", group[0])
                dup_log.append({"status_block": b, "signature_basis":
                                "pair (execution, checkpoint)" if b == SHARED else
                                "execution overlap genes only" if b == EXEC_ONLY else
                                "checkpoint overlap genes only",
                                "shared_signature": s if isinstance(s, str) else " || ".join(s),
                                "retained_database": group[0][0], "retained_term": group[0][1],
                                "retained_BH_adjusted_P": rank_key(group[0])[0],
                                "removed_database": k[0], "removed_term": k[1],
                                "removed_BH_adjusted_P": rank_key(k)[0]})
        after1[b] = sorted(keep, key=rank_key)

    # ---------------------------------------------------------------- Step 2
    after2, jac_log = {}, []
    for b in BLOCKS:
        keep = []
        for k in after1[b]:
            gk, drop = ann(k), None
            for kept in keep:
                gj = ann(kept)
                u = len(gk | gj)
                j = (len(gk & gj) / float(u)) if u else 0.0
                if j >= 0.80:
                    drop = (kept, j)
                    break
            if drop:
                removed[k] = ("underlying gene-set Jaccard %.3f >= 0.80" % drop[1], drop[0])
                jac_log.append({"status_block": b, "removed_database": k[0], "removed_term": k[1],
                                "retained_database": drop[0][0], "retained_term": drop[0][1],
                                "gene_set_jaccard": round(drop[1], 4)})
            else:
                keep.append(k)
        after2[b] = keep

    # ---------------------------------------------------------------- Step 3
    def build(caps, tag):
        selected = {b: after2[b][:caps[b]] for b in BLOCKS}
        rank_of = {k: i for b in BLOCKS for i, k in enumerate(selected[b], 1)}
        rows = []
        for b in BLOCKS:
            for k in sorted(blocks[b], key=rank_key):
                r = dict(rec[k])
                r["rule"] = tag
                r["display_rank"] = rank_of.get(k, "")
                if k in rank_of:
                    r.update(retained="yes", removal_reason="", representative_term_if_removed="")
                elif k in removed:
                    r.update(retained="no", removal_reason=removed[k][0],
                             representative_term_if_removed="%s: %s" % removed[k])
                else:
                    r.update(retained="no",
                             removal_reason="survived redundancy filters but outside the display cap",
                             representative_term_if_removed="")
                rows.append(r)
        cols = ["rule", "status_block", "display_rank", "database", "term",
                "execution_k_K", "execution_overlap_genes", "execution_BH_adjusted_P",
                "execution_state", "checkpoint_k_K", "checkpoint_overlap_genes",
                "checkpoint_BH_adjusted_P", "checkpoint_state",
                "retained", "removal_reason", "representative_term_if_removed"]
        return selected, rank_of, pd.DataFrame(rows)[cols]

    selA, rankA, dfA = build(CAPS_A, "A (4/5/5)")
    selB, rankB, dfB = build(CAPS_B, "B (4/6/6)")
    dfA.to_csv(OUT / "figure5b_heatmap_ruleA_selection.tsv", sep="\t", index=False)
    dfB.to_csv(OUT / "figure5b_heatmap_ruleB_selection.tsv", sep="\t", index=False)
    pd.DataFrame(dup_log).to_csv(OUT / "figure5b_heatmap_ruleA_removed_duplicates.tsv",
                                 sep="\t", index=False)
    pd.DataFrame(jac_log).to_csv(OUT / "figure5b_heatmap_ruleA_removed_jaccard.tsv",
                                 sep="\t", index=False)

    # ---------------------------------------------------------------- report
    print("=== Counts through the Rule A chain ===")
    print("  %-42s %7s %7s %7s" % ("status block", "step 1", "dedup", "jaccard"))
    for b in BLOCKS:
        print("  %-42s %7d %7d %7d" % (b, len(blocks[b]), len(after1[b]), len(after2[b])))
    print("  Nonsignificant in both (audit only): %d" % len(nonsig_both))
    print("  removed by exact-overlap: %d   by Jaccard: %d" % (len(dup_log), len(jac_log)))

    for tag, sel, rank_of in (("RULE A (4/5/5)", selA, rankA), ("RULE B (4/6/6)", selB, rankB)):
        print("\n=== %s ===" % tag)
        for b in BLOCKS:
            print("  [%s]" % b)
            for k in sel[b]:
                r = rec[k]
                pe = ("n/a" if r["execution_state"] == "no_overlap_not_tested"
                      else "%.3g" % r["execution_BH_adjusted_P"])
                pc = ("n/a" if r["checkpoint_state"] == "no_overlap_not_tested"
                      else "%.3g" % r["checkpoint_BH_adjusted_P"])
                genes = (r["execution_overlap_genes"] if b != CHECK_ONLY
                         else r["checkpoint_overlap_genes"])
                print("   %d. %-9s %-50s exec=%-10s check=%-10s genes=%s"
                      % (rank_of[k], r["database"], str(r["term"])[:50], pe, pc, genes[:52]))

    # ---------------------------------------------------------------- Step 4
    print("\n=== Step 4: collapsed families (Rule A) ===")
    fam = {}
    for d in dup_log:
        fam.setdefault((d["status_block"], d["retained_term"]), []).append(d)
    for (b, retained), members in sorted(fam.items(), key=lambda x: -len(x[1])):
        if len(members) < 2:
            continue
        print("  [%s] representative: %s (adj P = %.3g)"
              % (b, retained, members[0]["retained_BH_adjusted_P"]))
        print("      shared overlap genes: %s" % members[0]["shared_signature"])
        print("      collapsed (%d): %s" % (len(members),
                                            ", ".join(sorted(m["removed_term"] for m in members))))
    watch = ["Negative Regulation Of Cyclin-Dependent Protein Kinase Activity (GO:1904030)",
             "Regulation Of Cell Cycle (GO:0051726)",
             "Negative Regulation Of Cell Cycle (GO:0045786)",
             "Negative Regulation Of Cell Population Proliferation (GO:0008285)",
             "Positive Regulation Of p38MAPK Cascade (GO:1900745)"]
    print("\n=== Step 4: fate of the watched checkpoint terms ===")
    for name in watch:
        hits = [k for k in union if k[1] == name]
        if not hits:
            print("  %-62s not in the significant union" % name[:62])
            continue
        for k in hits:
            r = rec[k]
            pos = [i for i, kk in enumerate(after2[r["status_block"]], 1) if kk == k]
            fate = ("Rule A rank %d SELECTED" % rankA[k] if k in rankA
                    else "removed: %s" % removed[k][0] if k in removed
                    else "survived filters, post-filter position %s, outside both caps" % (pos or "?"))
            fateB = ("Rule B rank %d SELECTED" % rankB[k] if k in rankB else "not in Rule B")
            print("  %-62s %s | %s" % (name[:62], fate, fateB))
            print("      block=%s  check adjP=%s  exec state=%s"
                  % (r["status_block"],
                     "n/a" if r["checkpoint_state"] == "no_overlap_not_tested"
                     else "%.3g" % r["checkpoint_BH_adjusted_P"], r["execution_state"]))


if __name__ == "__main__":
    main()
