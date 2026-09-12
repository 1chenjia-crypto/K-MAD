"""
Re-EVALUATE (not re-run) the frozen GAT ON/OFF partitions under the FINAL benchmark:
adapted-Core&Peel evaluator (final_adapted_corepeel) + C direct disease-specific reference.
HCC endpoint only (GAT ON/OFF was run on the HCC network). Discovery NOT re-run.
"""
# --- K-MAD release: project-root resolution (added during packaging) -----------
import os as _os
PROJECT_ROOT = _os.environ.get(
    'KMAD_PROJECT_ROOT',
    _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')))
# -------------------------------------------------------------------------------
import os, sys, json
import pandas as pd
sys.path.insert(0, PROJECT_ROOT + "/bib-kmad/benchmark")
import _run_reactome_full_universe as R
from _pathway_level_evaluator import read_gmt
from _run_final_benchmark import evaluate_reactomepa

OUTDIR = R.ROOT + "/bib-kmad/benchmark/cirrhosis-hcc/gat_on_off"
os.makedirs(OUTDIR, exist_ok=True)
ORDER = ["GAT_OFF", "GAT_ON"]


def load_gat_modules():
    tsv = R.ROOT + "/bib-kmad/revision_frozen_benchmark_r1_5_20260901/09_tables/complete_module_level_benchmark.tsv"
    d = pd.read_csv(tsv, sep="\t")
    d = d[d.analysis_group == "gat_on_off"]
    out = {}
    for cond, g in d.groupby("condition"):
        mods = {}
        for _, r in g.iterrows():
            mid = str(r["module_id"])
            if mid in mods:
                continue
            mods[mid] = {x.strip().upper() for x in str(r["genes"]).split(";") if x.strip()}
        out[cond] = list(mods.items())
    return out


def main():
    pathways = read_gmt(R.GMT)
    U = set().union(*[g for _, g in pathways])
    hcc_C = set(json.load(open(R.ROOT + "/bib-kmad/benchmark/direct_reference/ref_C_HCC.json")))
    print(f"C HCC direct reference = {len(hcc_C)} genes")

    mv = load_gat_modules()
    rows = []
    for cond in ORDER:
        if cond not in mv:
            print(f"WARN: {cond} not found; available={list(mv)}"); continue
        summ, _ = evaluate_reactomepa({cond: mv[cond]}, U, pathways, {"HCC": hcc_C})
        s = summ[0]
        rows.append({"variant": cond, "modules": s["module_count"],
                     "unique_significant_pathways": s["unique_significant_pathways"],
                     "unique_supported_pathways": s["unique_supported_pathways"],
                     "supported_fraction": round(s["supported_fraction"], 4),
                     "wilson_low": round(s["wilson_low"], 4), "wilson_high": round(s["wilson_high"], 4),
                     "bootstrap_low": round(s["bootstrap_low"], 4), "bootstrap_high": round(s["bootstrap_high"], 4)})
    df = pd.DataFrame(rows)
    off = df[df.variant == "GAT_OFF"].iloc[0]
    df["delta_fraction_vs_GAT_OFF"] = (df.supported_fraction - off.supported_fraction).round(4)
    df["delta_absolute_vs_GAT_OFF"] = df.unique_supported_pathways - off.unique_supported_pathways
    df.to_csv(f"{OUTDIR}/gat_on_off_C_reference_HCC.tsv", sep="\t", index=False)
    with open(f"{OUTDIR}/manifest.json", "w") as fh:
        json.dump({"analysis": "GAT ON/OFF RE-EVALUATED under final benchmark",
                   "evaluator": "final_adapted_corepeel", "reference": "C direct disease-specific HCC (MONDO_0007256), OT 26.06",
                   "reference_size": len(hcc_C), "endpoint": "HCC only", "no_rediscovery": True}, fh, indent=2)
    print("\n" + df.to_string(index=False))
    print(f"\nWrote {OUTDIR}/gat_on_off_C_reference_HCC.tsv")


if __name__ == "__main__":
    main()
