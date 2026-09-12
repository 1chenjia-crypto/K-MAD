"""
Run the FROZEN HCC-validated pathway-level Core&Peel-style evaluator on the
existing frozen CRC and melanoma module partitions.

Primary background = scenario-specific full DE candidate gene universe (same口径 as
the corrected HCC benchmark, which this evaluator reproduces exactly:
K-MAD HCC 113/151, K-MAD Cirrhosis 69/151).

Also emits a DE-vs-PPI background sensitivity table. NO module discovery rerun,
NO baseline re-tuning, NO membership edits.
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
OUT = ROOT + "/bib-kmad/benchmark"

WHITE = {'gwasCredibleSets', 'geneBurden', 'eva', 'genomicsEngland', 'gene2Phenotype',
         'uniprotVariants', 'orphanet', 'clingen', 'cancerGeneCensus', 'intogen',
         'evaSomatic', 'cancerBiomarkers'}

METHOD_ORDER = ["K-MAD", "PPI-Leiden", "Louvain", "MCL", "ClusterONE", "MCODE"]


def ot_ge1(path):
    """OT high-confidence ge1 reference: symbol with >=1 whitelisted source score>0."""
    d = pd.read_csv(path, sep="\t")
    d.columns = [str(c).strip() for c in d.columns]
    out = set()
    for _, r in d.iterrows():
        for c in WHITE:
            if c in d.columns:
                v = str(r[c])
                if v not in ("No data", "nan", "NaN", "None", ""):
                    try:
                        if float(v) > 0:
                            out.add(str(r["symbol"]).strip().upper())
                            break
                    except ValueError:
                        pass
    return out


def de_universe(csv_path, col=None):
    d = pd.read_csv(csv_path)
    d.columns = [str(c).strip() for c in d.columns]
    if col is None:
        col = "gene_symbol" if "gene_symbol" in d.columns else d.columns[0]
    return {str(x).strip().upper() for x in d[col] if str(x).strip() and str(x).strip().lower() != "nan"}


def ppi_universe(edges_path):
    d = pd.read_csv(edges_path, sep="\t")
    d.columns = [str(c).strip() for c in d.columns]
    a = next(c for c in d.columns if c.lower() == "gene1")
    b = next(c for c in d.columns if c.lower() == "gene2")
    return {str(x).strip().upper() for x in pd.concat([d[a], d[b]])}


def load_modules(membership_tsv, method_col, module_col, gene_col, scenario_filter=None,
                 scenario_col="scenario"):
    d = pd.read_csv(membership_tsv, sep="\t")
    d.columns = [str(c).strip() for c in d.columns]
    if scenario_filter is not None:
        d = d[d[scenario_col] == scenario_filter]
    out = {}
    for method, g in d.groupby(method_col):
        mods = {}
        for _, r in g.iterrows():
            mid = str(r[module_col])
            mods.setdefault(mid, set()).add(str(r[gene_col]).strip().upper())
        out[str(method)] = list(mods.items())
    return out


def add_rank(df):
    """Rank methods within each reference by supported_fraction desc (1 = best)."""
    df = df.copy()
    df["rank"] = df.groupby("reference")["supported_fraction"].rank(
        ascending=False, method="min").astype(int)
    return df


def order_df(df):
    df = df.copy()
    df["__m"] = df["method"].apply(lambda m: METHOD_ORDER.index(m) if m in METHOD_ORDER else 99)
    return df.sort_values(["reference", "rank", "__m"]).drop(columns="__m")


def run_scenario(name, out_dir, de_csv, membership_tsv, mcols, ot_map, ppi_edges,
                 scenario_filter=None):
    print(f"\n########## {name} ##########")
    U = de_universe(de_csv)
    print(f"DE candidate universe |U| = {len(U)}")
    mods = load_modules(membership_tsv, *mcols, scenario_filter=scenario_filter)
    print("module counts:", {m: len(v) for m, v in mods.items()})
    pathways = read_gmt(GMT)
    ot_refs = {k: ot_ge1(v) for k, v in ot_map.items()}
    print("OT ge1 sizes:", {k: len(v) for k, v in ot_refs.items()})
    n_elig = sum(1 for _, g in pathways if len(g & U) >= 3)
    print(f"eligible Reactome pathways (>=3 genes in U): {n_elig}")

    # ---- PRIMARY: DE candidate background ----
    summ, detail = evaluate(mods, U, pathways, ot_refs, ot_geneset="full")
    sdf = add_rank(pd.DataFrame(summ))
    sdf = order_df(sdf)
    cols = ["reference", "method", "module_count", "unique_significant_pathways",
            "unique_supported_pathways", "supported_fraction", "wilson_low", "wilson_high",
            "bootstrap_low", "bootstrap_high", "rank"]
    sdf[cols].to_csv(f"{out_dir}/benchmark_primary_summary.tsv", sep="\t", index=False)
    pd.DataFrame(detail).to_csv(f"{out_dir}/significant_pathway_detail.tsv", sep="\t", index=False)
    print(sdf[["reference", "method", "unique_supported_pathways",
               "unique_significant_pathways", "supported_fraction", "rank"]].to_string(index=False))

    manifest = {
        "scenario": name,
        "evaluator": "frozen HCC-validated pathway-level Core&Peel-style evaluator",
        "evaluator_validation": "reproduces corrected HCC baseline K-MAD HCC 113/151, K-MAD Cirrhosis 69/151",
        "no_module_discovery_rerun": True,
        "no_baseline_retuning": True,
        "no_membership_edits": True,
        "primary_background": "scenario-specific full DE candidate gene universe",
        "de_candidate_universe_file": de_csv,
        "de_candidate_universe_size": len(U),
        "module_membership_file": membership_tsv,
        "reactome_gmt": GMT,
        "eligible_pathways_min3_in_U": n_elig,
        "open_targets_reference": "high-confidence ge1 (>=1 whitelisted source, score>0)",
        "open_targets_files": ot_map,
        "open_targets_reference_sizes": {k: len(v) for k, v in ot_refs.items()},
        "significant_rule": "module x Reactome hypergeometric within U; FULL grid of valid-module x eligible-pathway pairs; BH FDR<0.05 within each method",
        "support_rule": "unique significant Reactome pathway is disease-supported if the full pathway gene set contains >=2 OT ge1 reference genes",
        "dedup_rule": "denominator = unique significant Reactome terms; numerator = OT-supported unique terms",
        "module_size_filter": "3 <= |module ∩ U| <= 100",
        "software": {"python": sys.version.split()[0], "numpy": np.__version__, "pandas": pd.__version__},
    }
    with open(f"{out_dir}/benchmark_manifest.json", "w") as fh:
        json.dump(manifest, fh, indent=2)

    # ---- SENSITIVITY: PPI-eligible background ----
    ppiU = ppi_universe(ppi_edges)
    summ_ppi, _ = evaluate(mods, ppiU, pathways, ot_refs, ot_geneset="full")
    pdf = add_rank(pd.DataFrame(summ_ppi))

    rows = []
    for ref in ot_refs:
        de_ref = sdf[sdf.reference == ref].set_index("method")
        pp_ref = pdf[pdf.reference == ref].set_index("method")
        for m in METHOD_ORDER:
            if m not in de_ref.index:
                continue
            rows.append({
                "disease_scenario": name, "reference": ref, "method": m,
                "de_supported_fraction": round(float(de_ref.loc[m, "supported_fraction"]), 6),
                "de_unique_supported": int(de_ref.loc[m, "unique_supported_pathways"]),
                "de_unique_significant": int(de_ref.loc[m, "unique_significant_pathways"]),
                "de_rank": int(de_ref.loc[m, "rank"]),
                "ppi_supported_fraction": round(float(pp_ref.loc[m, "supported_fraction"]), 6),
                "ppi_unique_supported": int(pp_ref.loc[m, "unique_supported_pathways"]),
                "ppi_unique_significant": int(pp_ref.loc[m, "unique_significant_pathways"]),
                "ppi_rank": int(pp_ref.loc[m, "rank"]),
                "rank_changed": int(de_ref.loc[m, "rank"]) != int(pp_ref.loc[m, "rank"]),
            })
    return sdf, rows


def main():
    sens = []

    _, r = run_scenario(
        "colorectal-adenoma", f"{OUT}/colorectal-adenoma",
        de_csv=ROOT + "/multi-disease/colorectal-adenoma/result/GSE20916_adenocarcinoma_vs_adenoma_gene_level_sig.csv",
        membership_tsv=ROOT + "/bib-kmad/benchmark-v2/stage1_with_crc_mcode/all_method_module_membership.tsv",
        mcols=("method", "module_id", "gene_symbol"),
        ot_map={"colorectal_adenoma": ROOT + "/multi-disease/colorectal-adenoma/colorectal-adenoma.tsv",
                "colorectal_adenocarcinoma": ROOT + "/multi-disease/colorectal-adenoma/colorectal-adenocarcinoma.tsv"},
        ppi_edges=ROOT + "/multi-disease/colorectal-adenoma/ppi/GSE20916_candidate_ppi_edges_score700.tsv",
        scenario_filter="colorectal_adenocarcinoma")
    sens += r

    _, r = run_scenario(
        "melanoma", f"{OUT}/melanoma",
        de_csv=ROOT + "/multi-disease/melanoma/result/GSE3189_melanoma_vs_nevus_gene_level_sig.csv",
        membership_tsv=ROOT + "/multi-disease/melanoma/six_method_benchmark_v2/all_method_module_membership.tsv",
        mcols=("method", "module_id", "gene_symbol"),
        ot_map={"melanocytic_nevus": ROOT + "/multi-disease/melanoma/melanocytic nevus.tsv",
                "melanoma": ROOT + "/multi-disease/melanoma/cutaneous melanoma.tsv"},
        ppi_edges=ROOT + "/multi-disease/melanoma/ppi/GSE3189_candidate_ppi_edges_score700.tsv",
        scenario_filter=None)
    sens += r

    pd.DataFrame(sens).to_csv(f"{OUT}/background_sensitivity_de_vs_ppi.tsv", sep="\t", index=False)
    print(f"\nWrote {OUT}/background_sensitivity_de_vs_ppi.tsv ({len(sens)} rows)")


if __name__ == "__main__":
    main()
