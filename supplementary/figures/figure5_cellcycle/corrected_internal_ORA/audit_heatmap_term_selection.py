#!/usr/bin/env python3
"""READ-ONLY term-selection audit for a proposed comparative heatmap version of Figure 5b.

Nothing is plotted. No ORA is rerun. No Figure 5 file and no corrected-ORA output is
modified. Only two new audit TSVs are written.

Selection is fully deterministic and data-defined: status classes come from
BH-adjusted P < 0.05 alone, redundancy filters operate on observed overlap-gene
signatures and on frozen GMT annotation gene sets, and display caps are fixed at 4/5/5.
No biological judgement enters the selection at any point.
"""

import os
from pathlib import Path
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
CAPS = {SHARED: 4, EXEC_ONLY: 5, CHECK_ONLY: 5}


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
    cmp_in = pd.read_csv(OUT / "module03_vs_module11_significant_term_comparison.tsv", sep="\t")

    ex = allt[allt.module_id == E].set_index(["database", "term"])
    ck = allt[allt.module_id == C].set_index(["database", "term"])
    sig_e = set(ex[ex.BH_adjusted_P < 0.05].index)
    sig_c = set(ck[ck.BH_adjusted_P < 0.05].index)

    # ------------------------------------------------------------------ Step 1
    print("=== Step 1: data-defined status classes (BH-adjusted P < 0.05) ===")
    assert len(sig_e) == 113, len(sig_e)
    assert len(sig_c) == 95, len(sig_c)
    assert len(sig_e & sig_c) == 14, len(sig_e & sig_c)
    print("  execution significant       : %d  (expected 113) OK" % len(sig_e))
    print("  checkpoint significant      : %d  (expected  95) OK" % len(sig_c))
    print("  shared significant          : %d  (expected  14) OK" % len(sig_e & sig_c))

    union = sorted(sig_e | sig_c)
    assert len(union) == len(cmp_in), (len(union), len(cmp_in))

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

    blocks = {b: [k for k in union if rec[k]["status_block"] == b]
              for b in (SHARED, EXEC_ONLY, CHECK_ONLY)}
    for b in (SHARED, EXEC_ONLY, CHECK_ONLY):
        print("  %-42s : %d" % (b, len(blocks[b])))

    # class 4, audit only: tested in at least one module, significant in neither
    tested = set(ex.index) | set(ck.index)
    nonsig_both = tested - sig_e - sig_c
    print("  Nonsignificant in both (audit only, not display candidates): %d" % len(nonsig_both))

    # ------------------------------------------------------------------ Step 2
    gmt = {db: load_gmt(fn) for db, fn in GMT.items()}
    U = set()
    for row in __import__("csv").reader(io.open(U605, encoding="utf-8-sig")):
        if row and row[0]:
            U.add(row[0].strip('"'))
    U.discard("")
    print("\n=== Step 2: redundancy signatures ===")
    print("  605-gene candidate universe: %d genes" % len(U))

    def ann(key):
        s = gmt[key[0]].get(key[1])
        return (s & U) if s is not None else set()

    def sig_signature(key):
        r = rec[key]
        return (r["execution_overlap_genes"], r["checkpoint_overlap_genes"])

    def rank_key(key):
        r = rec[key]
        b = r["status_block"]
        if b == SHARED:
            v = max(r["execution_BH_adjusted_P"], r["checkpoint_BH_adjusted_P"])
        elif b == EXEC_ONLY:
            v = r["execution_BH_adjusted_P"]
        else:
            v = r["checkpoint_BH_adjusted_P"]
        return (v, r["database"], r["term"])

    # ------------------------------------------------------------------ Step 3
    removed = {}
    after3 = {}
    dup_log = []
    for b, keys in blocks.items():
        by_sig = {}
        for k in sorted(keys, key=rank_key):
            by_sig.setdefault(sig_signature(k), []).append(k)
        keep = []
        for s, group in by_sig.items():
            keep.append(group[0])
            for k in group[1:]:
                removed[k] = ("exact duplicate overlap-gene signature", group[0])
                dup_log.append({"status_block": b, "removed_database": k[0], "removed_term": k[1],
                                "retained_database": group[0][0], "retained_term": group[0][1],
                                "shared_signature_execution": s[0], "shared_signature_checkpoint": s[1]})
        after3[b] = sorted(keep, key=rank_key)
    print("\n=== Step 3: exact duplicate-overlap filter ===")
    for b in (SHARED, EXEC_ONLY, CHECK_ONLY):
        print("  %-42s : %3d -> %3d" % (b, len(blocks[b]), len(after3[b])))
    print("  terms removed as exact duplicates: %d" % len(dup_log))

    # ------------------------------------------------------------------ Step 4
    after4 = {}
    jac_log = []
    for b, keys in after3.items():
        keep = []
        for k in keys:                      # already rank-ordered
            gk = ann(k)
            drop = None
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
                                "gene_set_jaccard": round(drop[1], 4),
                                "removed_annotation_size_in_605": len(gk),
                                "retained_annotation_size_in_605": len(ann(drop[0]))})
            else:
                keep.append(k)
        after4[b] = keep
    print("\n=== Step 4: high-redundancy filter (gene-set Jaccard >= 0.80) ===")
    for b in (SHARED, EXEC_ONLY, CHECK_ONLY):
        print("  %-42s : %3d -> %3d" % (b, len(after3[b]), len(after4[b])))
    print("  terms removed by Jaccard filter: %d" % len(jac_log))

    # ------------------------------------------------------------------ Step 5
    selected = {b: after4[b][:CAPS[b]] for b in after4}
    print("\n=== Step 5: fixed display caps 4 / 5 / 5 ===")
    for b in (SHARED, EXEC_ONLY, CHECK_ONLY):
        print("  %-42s : cap %d, selected %d" % (b, CAPS[b], len(selected[b])))
    total = sum(len(v) for v in selected.values())
    print("  total displayed rows: %d (maximum 14)" % total)

    # ------------------------------------------------------------------ Step 6
    rank_of = {}
    for b in selected:
        for i, k in enumerate(selected[b], 1):
            rank_of[k] = i
    rows = []
    for b in (SHARED, EXEC_ONLY, CHECK_ONLY):
        for k in sorted(blocks[b], key=rank_key):
            r = dict(rec[k])
            r["display_rank"] = rank_of.get(k, "")
            if k in rank_of:
                r["retained"] = "yes"
                r["removal_reason"] = ""
                r["representative_term_if_removed"] = ""
            elif k in removed:
                r["retained"] = "no"
                r["removal_reason"] = removed[k][0]
                r["representative_term_if_removed"] = "%s: %s" % removed[k]
            else:
                r["retained"] = "no"
                r["removal_reason"] = "survived redundancy filters but outside the fixed display cap"
                r["representative_term_if_removed"] = ""
            rows.append(r)
    cols = ["status_block", "display_rank", "database", "term",
            "execution_k_K", "execution_overlap_genes", "execution_BH_adjusted_P", "execution_state",
            "checkpoint_k_K", "checkpoint_overlap_genes", "checkpoint_BH_adjusted_P", "checkpoint_state",
            "retained", "removal_reason", "representative_term_if_removed"]
    audit = pd.DataFrame(rows)[cols]
    audit.to_csv(OUT / "figure5b_heatmap_term_selection_audit.tsv", sep="\t", index=False)
    sel = audit[audit.retained == "yes"].copy()
    sel.to_csv(OUT / "figure5b_heatmap_selected_terms.tsv", sep="\t", index=False)

    pd.DataFrame(dup_log).to_csv(OUT / "figure5b_heatmap_removed_exact_duplicates.tsv",
                                 sep="\t", index=False)
    pd.DataFrame(jac_log).to_csv(OUT / "figure5b_heatmap_removed_jaccard.tsv",
                                 sep="\t", index=False)

    print("\n=== Final selection ===")
    for b in (SHARED, EXEC_ONLY, CHECK_ONLY):
        print("\n  [%s]" % b)
        for k in selected[b]:
            r = rec[k]
            print("   %d. %-9s %-52s  exec %-22s check %s"
                  % (rank_of[k], r["database"], str(r["term"])[:52],
                     "%.3g (%s)" % (r["execution_BH_adjusted_P"], r["execution_state"][:4])
                     if r["execution_state"] != "no_overlap_not_tested" else "n/a (none)",
                     "%.3g (%s)" % (r["checkpoint_BH_adjusted_P"], r["checkpoint_state"][:4])
                     if r["checkpoint_state"] != "no_overlap_not_tested" else "n/a (none)"))

    # ------------------------------------------------------------------ Step 7
    print("\n=== Step 7: special checks ===")
    specials = ["G2-M Checkpoint", "E2F Targets", "Cell cycle", "p53 signaling pathway",
                "Mitotic Cell Cycle Phase Transition (GO:0044772)",
                "Mitotic Spindle Assembly Checkpoint Signaling (GO:0007094)",
                "Negative Regulation Of Cyclin-Dependent Protein Kinase Activity (GO:1904030)"]
    for name in specials:
        hits = [k for k in union if k[1] == name]
        if not hits:
            print("  %-58s NOT in the significant union" % name[:58])
            continue
        for k in hits:
            r = rec[k]
            fate = ("SELECTED (rank %d)" % rank_of[k] if k in rank_of
                    else "removed: %s" % removed[k][0] if k in removed
                    else "survived filters, outside cap")
            print("  %-58s %-42s %s" % (name[:58], r["status_block"], fate))
            print("      exec %s %s | check %s %s"
                  % (r["execution_state"],
                     "" if r["execution_state"] == "no_overlap_not_tested"
                     else "adjP=%.3g" % r["execution_BH_adjusted_P"],
                     r["checkpoint_state"],
                     "" if r["checkpoint_state"] == "no_overlap_not_tested"
                     else "adjP=%.3g" % r["checkpoint_BH_adjusted_P"]))

    cancer = ["Thyroid cancer", "Pancreatic cancer", "Melanoma", "Glioma",
              "Chronic myeloid leukemia", "Endometrial cancer", "Basal cell carcinoma",
              "Non-small cell lung cancer", "Prostate cancer", "Small cell lung cancer",
              "Bladder cancer", "Colorectal cancer", "Hepatocellular carcinoma",
              "Transcriptional misregulation in cancer", "Pathways in cancer", "MicroRNAs in cancer"]
    print("\n  KEGG cancer-pathway collapse:")
    coll = [d for d in dup_log if any(d["removed_term"].startswith(c) for c in cancer)]
    kept_cancer = [k for k in union if k[0] == "KEGG" and any(k[1].startswith(c) for c in cancer)
                   and k not in removed]
    print("    collapsed as exact duplicates : %d" % len(coll))
    if coll:
        print("    representative retained       : %s" % coll[0]["retained_term"])
        print("    collapsed into it             : %s"
              % ", ".join(sorted(d["removed_term"] for d in coll)))
    print("    cancer-pathway terms surviving to selection: %s"
          % (", ".join("%s (rank %s)" % (k[1], rank_of.get(k, "outside cap")) for k in kept_cancer)
             or "none"))


if __name__ == "__main__":
    main()
