"""
Re-EVALUATE (not re-run) the frozen A0-A6 K-MAD component ablation under the FINAL
frozen benchmark: adapted-Core&Peel evaluator (final_adapted_corepeel) + C direct
disease-specific reference. HCC endpoint only (the ablation was performed on the HCC
network; CRC/melanoma have no ablation variants).

Frozen module memberships and parameters are unchanged; discovery is NOT re-run.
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

OUTDIR = R.ROOT + "/bib-kmad/benchmark/cirrhosis-hcc/ablation"
os.makedirs(OUTDIR, exist_ok=True)

ORDER = ["A0_original_ppi_leiden", "A1_node_priority_only", "A2_topology_only_dewr",
         "A3_semantic_prior_only", "A4_topology_semantic_no_propagation",
         "A5_semantic_propagation_only", "A7_full_kmad"]


def load_ablation_modules():
    tsv = R.ROOT + "/bib-kmad/revision_frozen_benchmark_r1_5_20260901/09_tables/complete_module_level_benchmark.tsv"
    d = pd.read_csv(tsv, sep="\t")
    d = d[d.analysis_group == "ablation_A0_A7"]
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
    print(f"C HCC direct reference = {len(hcc_C)} genes; universe={len(U)}")

    mods_by_variant = load_ablation_modules()
    rows = []
    for variant in ORDER:
        mm = {variant: mods_by_variant[variant]}
        summ, _ = evaluate_reactomepa(mm, U, pathways, {"HCC": hcc_C})
        s = summ[0]
        rows.append({"variant": variant,
                     "modules": s["module_count"],
                     "unique_significant_pathways": s["unique_significant_pathways"],
                     "unique_supported_pathways": s["unique_supported_pathways"],
                     "supported_fraction": s["supported_fraction"],
                     "wilson_low": s["wilson_low"], "wilson_high": s["wilson_high"],
                     "bootstrap_low": s["bootstrap_low"], "bootstrap_high": s["bootstrap_high"]})
    df = pd.DataFrame(rows)
    # ranks across variants
    df["rank_by_fraction"] = df.supported_fraction.rank(ascending=False, method="min").astype(int)
    df["rank_by_absolute"] = df.unique_supported_pathways.rank(ascending=False, method="min").astype(int)
    # deltas vs A0 and vs previous (in A0->A6 order)
    base_f = df.loc[df.variant == "A0_original_ppi_leiden", "supported_fraction"].iloc[0]
    base_a = df.loc[df.variant == "A0_original_ppi_leiden", "unique_supported_pathways"].iloc[0]
    df["delta_fraction_vs_A0"] = (df.supported_fraction - base_f).round(4)
    df["delta_absolute_vs_A0"] = df.unique_supported_pathways - base_a
    df["delta_fraction_vs_prev"] = df.supported_fraction.diff().round(4)
    df["delta_absolute_vs_prev"] = df.unique_supported_pathways.diff()
    for c in ["supported_fraction", "wilson_low", "wilson_high", "bootstrap_low", "bootstrap_high"]:
        df[c] = df[c].round(4)
    cols = ["variant", "modules", "unique_significant_pathways", "unique_supported_pathways",
            "supported_fraction", "wilson_low", "wilson_high", "bootstrap_low", "bootstrap_high",
            "rank_by_fraction", "rank_by_absolute",
            "delta_fraction_vs_A0", "delta_absolute_vs_A0",
            "delta_fraction_vs_prev", "delta_absolute_vs_prev"]
    df[cols].to_csv(f"{OUTDIR}/ablation_A0_A7_C_reference_HCC.tsv", sep="\t", index=False)

    with open(f"{OUTDIR}/manifest.json", "w") as fh:
        json.dump({"analysis": "A0-A6 component ablation RE-EVALUATED under final benchmark",
                   "evaluator": "final_adapted_corepeel (full Reactome universe, module-wise ReactomePA ORA, per-module BH FDR<0.05, minGSSize=10, maxGSSize=500, method-level unique pathway aggregation, full-pathway OT>=2 support)",
                   "reference": "C direct disease-specific, HCC (MONDO_0007256), OT release 26.06",
                   "reference_size": len(hcc_C),
                   "endpoint": "HCC only (ablation was performed on the HCC network; CRC/melanoma have no ablation variants)",
                   "no_rediscovery": True, "frozen_memberships": True,
                   "variant_order": ORDER,
                   "A0": "original PPI-Leiden", "A6": "full K-MAD"}, fh, indent=2)

    print("\n" + df[["variant", "modules", "unique_significant_pathways", "unique_supported_pathways",
                     "supported_fraction", "rank_by_fraction", "delta_fraction_vs_A0", "delta_fraction_vs_prev"]].to_string(index=False))
    print(f"\nWrote {OUTDIR}/ablation_A0_A7_C_reference_HCC.tsv")


if __name__ == "__main__":
    main()
