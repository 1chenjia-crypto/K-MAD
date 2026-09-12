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
from _pathway_level_evaluator import read_gmt, evaluate
from _build_disease_specific_refs import build_all

OUTDIR = R.ROOT + "/bib-kmad/benchmark/disease_specific_reference"
os.makedirs(OUTDIR, exist_ok=True)
METHOD_ORDER = R.METHOD_ORDER

pathways = read_gmt(R.GMT)
U_full = set().union(*[g for _, g in pathways])
refs_ds = build_all()


def ot_frozen(path):
    d = pd.read_csv(path, sep="\t"); d.columns = [str(c).strip() for c in d.columns]
    return {str(x).strip().upper() for x in d["symbol"]}

# pan-cancer ge1 refs (for side-by-side)
refs_pan = {
    "HCC": ot_frozen(R.ROOT + "/bib-kmad/benchmark-dataset/open-target/highconf_reference_audit_local_tsv/hcc_local_highconf_ge1_source_genes.tsv"),
    "Cirrhosis": ot_frozen(R.ROOT + "/bib-kmad/benchmark-dataset/open-target/highconf_reference_audit_local_tsv/cirrhosis_local_highconf_ge1_source_genes.tsv"),
    "colorectal_adenoma": R.ot_ge1(R.ROOT + "/multi-disease/colorectal-adenoma/colorectal-adenoma.tsv"),
    "colorectal_adenocarcinoma": R.ot_ge1(R.ROOT + "/multi-disease/colorectal-adenoma/colorectal-adenocarcinoma.tsv"),
    "melanocytic_nevus": R.ot_ge1(R.ROOT + "/multi-disease/melanoma/melanocytic nevus.tsv"),
    "melanoma": R.ot_ge1(R.ROOT + "/multi-disease/melanoma/cutaneous melanoma.tsv"),
}

scenarios = {
    "cirrhosis-hcc": (R.load_hcc_modules(), ["HCC", "Cirrhosis"]),
    "colorectal-adenoma": (R.load_membership(R.ROOT + "/bib-kmad/benchmark-v2/stage1_with_crc_mcode/all_method_module_membership.tsv",
                            "method", "module_id", "gene_symbol", scenario_filter="colorectal_adenocarcinoma"),
                           ["colorectal_adenoma", "colorectal_adenocarcinoma"]),
    "melanoma": (R.load_membership(R.ROOT + "/multi-disease/melanoma/six_method_benchmark_v2/all_method_module_membership.tsv",
                  "method", "module_id", "gene_symbol"),
                 ["melanocytic_nevus", "melanoma"]),
}


def rank(df):
    df = df.copy()
    df["rank_by_absolute"] = df.groupby("reference").unique_supported_pathways.rank(ascending=False, method="min").astype(int)
    df["rank_by_fraction"] = df.groupby("reference").supported_fraction.rank(ascending=False, method="min").astype(int)
    df["__m"] = df.method.apply(lambda m: METHOD_ORDER.index(m) if m in METHOD_ORDER else 99)
    return df.sort_values(["reference", "rank_by_fraction", "__m"]).drop(columns="__m")


rows_ds, rows_pan = [], []
for sc, (mods, reflist) in scenarios.items():
    ds = {r: refs_ds[r] for r in reflist}
    pan = {r: refs_pan[r] for r in reflist}
    s_ds, _ = evaluate(mods, U_full, pathways, ds, ot_geneset="full")
    s_pan, _ = evaluate(mods, U_full, pathways, pan, ot_geneset="full")
    d_ds = rank(pd.DataFrame(s_ds)); d_ds.insert(0, "scenario", sc)
    d_pan = rank(pd.DataFrame(s_pan)); d_pan.insert(0, "scenario", sc)
    rows_ds.append(d_ds); rows_pan.append(d_pan)

ds_all = pd.concat(rows_ds, ignore_index=True)
pan_all = pd.concat(rows_pan, ignore_index=True)

cols = ["scenario", "reference", "method", "module_count", "unique_significant_pathways",
        "unique_supported_pathways", "supported_fraction", "rank_by_absolute", "rank_by_fraction",
        "wilson_low", "wilson_high", "bootstrap_low", "bootstrap_high"]
ds_all[cols].to_csv(f"{OUTDIR}/disease_specific_full_universe.tsv", sep="\t", index=False)

# side-by-side comparison
comp = []
for _, r in ds_all.iterrows():
    p = pan_all[(pan_all.reference == r.reference) & (pan_all.method == r.method)].iloc[0]
    comp.append({"scenario": r.scenario, "reference": r.reference, "method": r.method,
                 "ref_size_pan": len(refs_pan[r.reference]), "ref_size_specific": len(refs_ds[r.reference]),
                 "pan_frac": round(float(p.supported_fraction), 4), "pan_abs": int(p.unique_supported_pathways), "pan_rank_frac": int(p.rank_by_fraction), "pan_rank_abs": int(p.rank_by_absolute),
                 "spec_frac": round(float(r.supported_fraction), 4), "spec_abs": int(r.unique_supported_pathways), "spec_rank_frac": int(r.rank_by_fraction), "spec_rank_abs": int(r.rank_by_absolute)})
pd.DataFrame(comp).to_csv(f"{OUTDIR}/pan_vs_specific_comparison.tsv", sep="\t", index=False)

with open(f"{OUTDIR}/manifest.json", "w") as fh:
    json.dump({"experiment": "disease-specific (germline/clinical) OT reference, option B",
               "changed_vs_pan": "OT reference only: dropped pan-cancer somatic sources (CGC/intogen/evaSomatic/cancerBiomarkers), kept germline/clinical",
               "background": "full Reactome-annotated universe", "support_rule": "full pathway contains >=2 disease-specific reference genes",
               "reference_sizes_specific": {k: len(v) for k, v in refs_ds.items()},
               "reference_sizes_pan": {k: len(v) for k, v in refs_pan.items()}}, fh, indent=2)

# console
for sc, (mods, reflist) in scenarios.items():
    print(f"\n===== {sc} (disease-specific reference, full Reactome universe) =====")
    g = ds_all[ds_all.scenario == sc]
    for ref in reflist:
        gg = g[g.reference == ref].sort_values("rank_by_fraction")
        km = gg[gg.method == "K-MAD"].iloc[0]
        panf = pan_all[(pan_all.reference == ref) & (pan_all.method == "K-MAD")].iloc[0]
        print(f"  [{ref}] ref {len(refs_pan[ref])}->{len(refs_ds[ref])} | "
              f"K-MAD rank_frac #{int(km.rank_by_frac if 'rank_by_frac' in km else km.rank_by_fraction)} "
              f"(pan #{int(panf.rank_by_fraction)})")
        order = " > ".join(f"{r.method}(#{int(r.rank_by_fraction)},{int(r.unique_supported_pathways)}/{int(r.unique_significant_pathways)}={r.supported_fraction:.3f})" for _, r in gg.iterrows())
        print(f"      by fraction: {order}")
        gg2 = gg.sort_values("rank_by_absolute")
        order2 = " > ".join(f"{r.method}(#{int(r.rank_by_absolute)},{int(r.unique_supported_pathways)})" for _, r in gg2.iterrows())
        print(f"      by absolute: {order2}")
print(f"\nWrote {OUTDIR}/")
