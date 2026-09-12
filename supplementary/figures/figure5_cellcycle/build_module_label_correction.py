#!/usr/bin/env python3
"""Authoritative module_id -> final label map, and correction of the affected
manuscript-facing attributions.

No frozen file is edited. `semantic_coherence_size_matched.tsv` carries a cyclic
label shift for modules 06/07/08; a relabelled *copy* is written here instead,
with the frozen labels preserved alongside for provenance.
"""

from pathlib import Path
import csv
import glob
import os
import re

import pandas as pd

ROOT = Path(os.environ.get("KMAD_PROJECT_ROOT", "."))
OUT = ROOT / "bib-kmad/revision_figures/figure5_cellcycle"
CHAR = ROOT / "bib-kmad/benchmark/revision_c5/kmad_complete_module_characterization.tsv"
SEM = ROOT / "bib-kmad/benchmark/revision_c5/semantic_coherence_size_matched.tsv"

# Authoritative labels. Base = kmad_complete_module_characterization.tsv, which agrees with
# enrichment_specificity_size_matched.tsv and the whole density/null family. Two amendments:
#   module_11 - revised terminology, "Checkpoint-brake" is retired.
#   module_08 - the frozen label is not supportable (see figure5_step10_module_label_audit.md);
#               it is kept here but flagged, pending the author's biological sign-off.
AMEND = {
    "seed42_r1_5_module_11": ("Checkpoint regulation module",
                              "revised terminology; retires the legacy label 'Checkpoint-brake module'"),
    # Module 08: the corrected Reactome-free ORA returns 0 MET terms (the historical MET
    # evidence was Reactome-only, and Reactome is excluded from internal characterization),
    # and only weak 1-2 gene Wnt terms. The conservative label describes gene composition.
    "seed42_r1_5_module_08": ("Epithelial/ductular marker module",
                              "corrected Reactome-free ORA gives 0 MET terms and only weak "
                              "2-gene Wnt terms; descriptive of gene composition, not a claim "
                              "of histological ductular reaction"),
}
FLAG = {
    "seed42_r1_5_module_10": ("UNRESOLVED: 'transport' vs 'metabolism' wording; corrected ORA "
                              "favours metabolism (best adj P 6.22e-07) over transport "
                              "(7.43e-04); not renamed in this pass, see final report"),
}
# Historical label kept for provenance; the authoritative label supersedes it.
HISTORICAL = {"seed42_r1_5_module_08": "Oncofetal/progenitor-MET/Wnt module",
              "seed42_r1_5_module_11": "Checkpoint-brake module"}

LABCOLS = ("module_label", "functional_label", "label", "module_name")
IDCOLS = ("module_id", "module", "Module", "old_module_id")
MODRE = re.compile(r"^seed42_r1_5_module_\d+$")


def authoritative():
    char = pd.read_csv(CHAR, sep="\t")
    out = {}
    for _, r in char.iterrows():
        mid = r["module_id"]
        lab, note = AMEND.get(mid, (r["functional_label"], "as recorded in kmad_complete_module_characterization.tsv"))
        out[mid] = {"authoritative_label": lab, "biological_axis": r["biological_axis"],
                    "module_size": int(r["module_size"]), "genes": r["genes"], "basis": note}
    return out


def sweep_variants():
    """Collect every per-module label string used anywhere in the benchmark tree."""
    files = []
    for pat in ("bib-kmad/benchmark/**/*.tsv", "bib-kmad/benchmark/**/*.csv",
                "bib-kmad/revision_figures/**/*.tsv"):
        files += glob.glob(str(ROOT / pat), recursive=True)
    seen = {}
    for p in sorted(set(files)):
        try:
            with open(p, encoding="utf-8-sig") as fh:
                head = fh.readline()
                delim = "\t" if "\t" in head else ","
                fh.seek(0)
                rd = csv.DictReader(fh, delimiter=delim)
                cols = rd.fieldnames or []
                lc = [c for c in cols if c in LABCOLS]
                ic = [c for c in cols if c in IDCOLS]
                if not lc or not ic:
                    continue
                for row in rd:
                    mid = next((row[c].strip() for c in ic
                                if row.get(c) and MODRE.match(row[c].strip())), None)
                    if not mid:
                        continue
                    for c in lc:
                        v = (row.get(c) or "").strip()
                        if v and v != mid:
                            seen.setdefault(mid, {}).setdefault(v, set()).add(
                                os.path.relpath(p, ROOT))
        except Exception:
            continue
    return seen


STOP = {"module", "and", "of"}


def toks(s):
    return {t for t in re.findall(r"[a-z0-9]+", s.lower()) if t not in STOP}


def sim(a, b):
    ta, tb = toks(a), toks(b)
    return len(ta & tb) / float(len(ta | tb)) if ta | tb else 0.0


def classify(mid, variant, auth):
    """Distinguish a cosmetic variant from a genuine misattribution.

    A variant is a misattribution when it matches some *other* module's authoritative
    label better than it matches its own row's module.
    """
    # Compare against each module's authoritative label AND any historical label it
    # superseded, so a stale string still resolves to the module it really belongs to.
    def names(m):
        return [auth[m]["authoritative_label"]] + ([HISTORICAL[m]] if m in HISTORICAL else [])
    own_auth = sim(variant, auth[mid]["authoritative_label"])
    own_hist = sim(variant, HISTORICAL[mid]) if mid in HISTORICAL else 0.0
    # A string that matches this module's superseded label better than its authoritative
    # one is stale terminology, not a correct label.
    if own_hist > own_auth and own_hist >= .60:
        return "superseded label -> replace with authoritative label"
    own = max(own_auth, own_hist)
    if own == 1.0:
        return "identical"
    best_other, best_score = None, 0.0
    for other in auth:
        if other == mid:
            continue
        s = max(sim(variant, x) for x in names(other))
        if s > best_score:
            best_other, best_score = other, s
    if best_other and best_score > own and best_score >= .40:
        return "MISATTRIBUTION -> label of %s (match %.2f vs own %.2f)" % (
            best_other, best_score, own)
    if "brake" in variant.lower():
        return "legacy terminology"
    return "cosmetic variant" if own > .55 else "divergent wording"


def main():
    auth = authoritative()
    variants = sweep_variants()

    rows = []
    for mid in sorted(auth):
        a = auth[mid]
        for variant, files in sorted(variants.get(mid, {}).items()):
            kind = classify(mid, variant, auth)
            rows.append({
                "module_id": mid, "module_size": a["module_size"],
                "authoritative_label": a["authoritative_label"],
                "biological_axis": a["biological_axis"],
                "variant_found": variant, "variant_class": kind,
                "action": ("REPLACE with authoritative label" if kind.startswith("MISATTRIBUTION")
                           else "replace in manuscript-facing text"
                           if kind == "legacy terminology" or kind.startswith("superseded")
                           else "acceptable; harmonize for consistency" if kind in ("cosmetic variant", "identical")
                           else "review wording"),
                "files": " ; ".join(sorted(os.path.basename(f) for f in files)),
                "flag": FLAG.get(mid, ("",))[0],
            })
    df = pd.DataFrame(rows)
    df.to_csv(OUT / "module_label_authoritative_map.tsv", sep="\t", index=False)

    simple = pd.DataFrame([{
        "module_id": m, "module_size": auth[m]["module_size"],
        "authoritative_label": auth[m]["authoritative_label"],
        "biological_axis": auth[m]["biological_axis"],
        "basis": auth[m]["basis"],
        "historical_label_superseded": HISTORICAL.get(m, ""),
        "review_flag": FLAG.get(m, ("",))[0],
        "genes": auth[m]["genes"],
    } for m in sorted(auth)])
    simple.to_csv(OUT / "module_id_to_final_label.tsv", sep="\t", index=False)

    # Relabelled copy of the mislabelled frozen table. The frozen file is not touched.
    sem = pd.read_csv(SEM, sep="\t")
    sem["frozen_module_label_AS_RECORDED"] = sem["module_label"]
    sem["authoritative_label"] = sem["module_id"].map(
        lambda m: auth[m]["authoritative_label"] if m in auth else "")
    sem["label_status"] = [
        "CORRECTED" if classify(m, l, auth).startswith("MISATTRIBUTION") else
        "legacy terminology replaced" if "brake" in str(l).lower() else "unchanged"
        for m, l in zip(sem["module_id"], sem["module_label"])]
    sem["module_label"] = sem["authoritative_label"]
    cols = (["module_id", "module_label", "authoritative_label", "frozen_module_label_AS_RECORDED",
             "label_status"] + [c for c in sem.columns if c not in
                                ("module_id", "module_label", "authoritative_label",
                                 "frozen_module_label_AS_RECORDED", "label_status")])
    sem[cols].to_csv(OUT / "semantic_coherence_size_matched_RELABELLED.tsv", sep="\t", index=False)

    mis = df[df["variant_class"].str.startswith("MISATTRIBUTION")]
    print("authoritative labels written for %d modules" % len(auth))
    print("label strings swept: %d across %d modules" % (len(df), df.module_id.nunique()))
    print("\nMISATTRIBUTIONS (%d):" % len(mis))
    for _, r in mis.iterrows():
        print("  %s  '%s'  -> %s" % (r["module_id"], r["variant_found"], r["files"]))
    stale = df[df.variant_class.str.startswith("superseded") |
               (df.variant_class == "legacy terminology")]
    print("\nsuperseded/legacy label rows: %d" % len(stale))
    for _, r in stale.iterrows():
        print("  %s  '%s'  -> %s" % (r["module_id"], r["variant_found"], r["authoritative_label"]))
    print("corrected rows in relabelled semantic table: %d"
          % (sem["label_status"] == "CORRECTED").sum())


if __name__ == "__main__":
    main()
