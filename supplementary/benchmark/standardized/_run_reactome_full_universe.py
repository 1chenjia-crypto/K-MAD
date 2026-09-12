"""
Controlled background experiment: swap ONLY the ORA universe to the full set of
Reactome-annotated human genes (ReactomePA/DOSE default), keeping every other rule
of the HCC-validated evaluator identical (module membership unchanged, OT ge1
references unchanged, full-grid BH FDR<0.05 within method, full-pathway OT>=2 support).

Outputs, for HCC / CRC / melanoma, per (reference x method):
    unique_significant_pathways
    unique_supported_pathways      <- Core&Peel-style ABSOLUTE count
    supported_fraction             <- our added scale-normalization
    rank_by_absolute               <- ranking on the original Core&Peel metric
    rank_by_fraction               <- ranking on the fraction
    Wilson + bootstrap CIs

NO module discovery rerun, NO baseline re-tuning, NO membership edits.
"""
# --- K-MAD release: project-root resolution (added during packaging) -----------
import os as _os
PROJECT_ROOT = _os.environ.get(
    'KMAD_PROJECT_ROOT',
    _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')))
# -------------------------------------------------------------------------------
import json
import sys
import pandas as pd
import numpy as np

sys.path.insert(0, PROJECT_ROOT + "/bib-kmad/benchmark")
from _pathway_level_evaluator import read_gmt, evaluate

ROOT = PROJECT_ROOT
GMT = ROOT + "/KMAP/resources/enrichment_db/Reactome_2022.gmt"
OUTDIR = ROOT + "/bib-kmad/benchmark/reactome_full_universe"
import os
os.makedirs(OUTDIR, exist_ok=True)

WHITE = {'gwasCredibleSets', 'geneBurden', 'eva', 'genomicsEngland', 'gene2Phenotype',
         'uniprotVariants', 'orphanet', 'clingen', 'cancerGeneCensus', 'intogen',
         'evaSomatic', 'cancerBiomarkers'}
METHOD_ORDER = ["K-MAD", "PPI-Leiden", "Louvain", "MCL", "ClusterONE", "MCODE"]


def ot_ge1(path):
    d = pd.read_csv(path, sep="\t"); d.columns = [str(c).strip() for c in d.columns]
    out = set()
    for _, r in d.iterrows():
        for c in WHITE:
            if c in d.columns:
                v = str(r[c])
                if v not in ("No data", "nan", "NaN", "None", ""):
                    try:
                        if float(v) > 0:
                            out.add(str(r["symbol"]).strip().upper()); break
                    except ValueError:
                        pass
    return out


def load_membership(tsv, method_col, module_col, gene_col, scenario_filter=None):
    d = pd.read_csv(tsv, sep="\t"); d.columns = [str(c).strip() for c in d.columns]
    if scenario_filter is not None:
        d = d[d["scenario"] == scenario_filter]
    out = {}
    for method, g in d.groupby(method_col):
        mods = {}
        for _, r in g.iterrows():
            mods.setdefault(str(r[module_col]), set()).add(str(r[gene_col]).strip().upper())
        out[str(method)] = list(mods.items())
    return out


def load_hcc_modules():
    tsv = ROOT + "/bib-kmad/revision_frozen_benchmark_r1_5_20260901/09_tables/complete_module_level_benchmark.tsv"
    d = pd.read_csv(tsv, sep="\t")
    d = d[d.analysis_group == "baseline"]
    out = {}
    for method, g in d.groupby("method"):
        mods = {}
        for _, r in g.iterrows():
            mid = str(r["module_id"])
            if mid in mods:
                continue
            mods[mid] = {x.strip().upper() for x in str(r["genes"]).split(";") if x.strip()}
        out[str(method)] = list(mods.items())
    return out


def ranked(df):
    df = df.copy()
    df["rank_by_fraction"] = df.groupby("reference")["supported_fraction"].rank(ascending=False, method="min").astype(int)
    df["rank_by_absolute"] = df.groupby("reference")["unique_supported_pathways"].rank(ascending=False, method="min").astype(int)
    df["__m"] = df["method"].apply(lambda m: METHOD_ORDER.index(m) if m in METHOD_ORDER else 99)
    return df.sort_values(["reference", "rank_by_absolute", "__m"]).drop(columns="__m")


def run(name, U, pathways, modules, ot_refs):
    summ, _ = evaluate(modules, U, pathways, ot_refs, ot_geneset="full")
    df = ranked(pd.DataFrame(summ))
    df.insert(0, "scenario", name)
    return df


def main():
    pathways = read_gmt(GMT)
    U_full = set().union(*[g for _, g in pathways])
    print(f"Full Reactome-annotated universe |U| = {len(U_full)}")
    n_elig = sum(1 for _, g in pathways if len(g & U_full) >= 3)
    print(f"eligible pathways (size>=3): {n_elig}")

    frames = []

    # HCC — OT references are PRE-FROZEN ge1 files (already filtered); read symbol column directly
    def ot_frozen(path):
        d = pd.read_csv(path, sep="\t"); d.columns = [str(c).strip() for c in d.columns]
        return {str(x).strip().upper() for x in d["symbol"]}
    hcc_mods = load_hcc_modules()
    hcc_ot = {"HCC": ot_frozen(ROOT + "/bib-kmad/benchmark-dataset/open-target/highconf_reference_audit_local_tsv/hcc_local_highconf_ge1_source_genes.tsv"),
              "Cirrhosis": ot_frozen(ROOT + "/bib-kmad/benchmark-dataset/open-target/highconf_reference_audit_local_tsv/cirrhosis_local_highconf_ge1_source_genes.tsv")}
    print("HCC OT sizes:", {k: len(v) for k, v in hcc_ot.items()})
    frames.append(run("cirrhosis-hcc", U_full, pathways, hcc_mods, hcc_ot))

    # CRC
    crc_mods = load_membership(ROOT + "/bib-kmad/benchmark-v2/stage1_with_crc_mcode/all_method_module_membership.tsv",
                               "method", "module_id", "gene_symbol", scenario_filter="colorectal_adenocarcinoma")
    crc_ot = {"colorectal_adenoma": ot_ge1(ROOT + "/multi-disease/colorectal-adenoma/colorectal-adenoma.tsv"),
              "colorectal_adenocarcinoma": ot_ge1(ROOT + "/multi-disease/colorectal-adenoma/colorectal-adenocarcinoma.tsv")}
    frames.append(run("colorectal-adenoma", U_full, pathways, crc_mods, crc_ot))

    # melanoma
    mel_mods = load_membership(ROOT + "/multi-disease/melanoma/six_method_benchmark_v2/all_method_module_membership.tsv",
                               "method", "module_id", "gene_symbol")
    mel_ot = {"melanocytic_nevus": ot_ge1(ROOT + "/multi-disease/melanoma/melanocytic nevus.tsv"),
              "melanoma": ot_ge1(ROOT + "/multi-disease/melanoma/cutaneous melanoma.tsv")}
    frames.append(run("melanoma", U_full, pathways, mel_mods, mel_ot))

    allb = pd.concat(frames, ignore_index=True)
    cols = ["scenario", "reference", "method", "module_count", "unique_significant_pathways",
            "unique_supported_pathways", "supported_fraction", "rank_by_absolute", "rank_by_fraction",
            "wilson_low", "wilson_high", "bootstrap_low", "bootstrap_high"]
    allb[cols].to_csv(f"{OUTDIR}/all_scenarios_reactome_full_universe.tsv", sep="\t", index=False)

    manifest = {
        "experiment": "full Reactome-annotated gene universe (ReactomePA/DOSE default) background",
        "rationale": "Core&Peel original ORA uses all Reactome-annotated genes as universe, not DE candidate genes",
        "universe_size": len(U_full),
        "eligible_pathways_size_ge3": n_elig,
        "changed_vs_de_primary": "ONLY the ORA universe; all other rules identical to HCC-validated evaluator",
        "unchanged": ["module membership", "OT ge1 references", "full-grid BH FDR<0.05 within method", "full-pathway OT>=2 support"],
        "note_on_full_faithfulness": "ReactomePA also restricts BH to overlap>=1 terms per module (minGSSize=10,maxGSSize=500); here BH scope stays full-grid to isolate the universe as the single changed variable",
        "metrics": {"unique_supported_pathways": "Core&Peel-style absolute count",
                    "supported_fraction": "our added scale-normalization"},
        "software": {"python": sys.version.split()[0], "numpy": np.__version__, "pandas": pd.__version__},
    }
    with open(f"{OUTDIR}/manifest.json", "w") as fh:
        json.dump(manifest, fh, indent=2)

    # console view
    for name, g in allb.groupby("scenario", sort=False):
        print(f"\n===== {name} =====")
        for ref, gg in g.groupby("reference", sort=False):
            print(f"  [{ref}]")
            for _, r in gg.iterrows():
                print(f"    {r['method']:10s} abs={int(r['unique_supported_pathways']):4d} "
                      f"sig={int(r['unique_significant_pathways']):4d} frac={r['supported_fraction']:.4f} "
                      f"rank_abs={int(r['rank_by_absolute'])} rank_frac={int(r['rank_by_fraction'])}")
    print(f"\nWrote {OUTDIR}/all_scenarios_reactome_full_universe.tsv")


if __name__ == "__main__":
    main()
