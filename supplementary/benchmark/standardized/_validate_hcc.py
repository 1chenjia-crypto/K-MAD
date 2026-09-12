# --- K-MAD release: project-root resolution (added during packaging) -----------
import os as _os
PROJECT_ROOT = _os.environ.get(
    'KMAD_PROJECT_ROOT',
    _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')))
# -------------------------------------------------------------------------------
import sys, csv
import pandas as pd
sys.path.insert(0, PROJECT_ROOT + "/bib-kmad/benchmark")
from _pathway_level_evaluator import read_gmt, evaluate

ROOT = PROJECT_ROOT
GMT = ROOT + "/KMAP/resources/enrichment_db/Reactome_2022.gmt"
BG = ROOT + "/GSE63898_cirrhosis_hcc/GSE63898_sig_genes_p0.01_logFC1.0.csv"
MOD = ROOT + "/bib-kmad/revision_frozen_benchmark_r1_5_20260901/09_tables/complete_module_level_benchmark.tsv"
OTDIR = ROOT + "/bib-kmad/benchmark-dataset/open-target/highconf_reference_audit_local_tsv"

# DE candidate universe (605)
dfbg = pd.read_csv(BG)
universe = {str(x).strip().upper() for x in dfbg.iloc[:, 0]}
print("universe size:", len(universe))

# modules
dm = pd.read_csv(MOD, sep="\t")
dm = dm[dm.analysis_group == "baseline"]
method_modules = {}
for method, g in dm.groupby("method"):
    seen = {}
    for _, r in g.iterrows():
        mid = str(r["module_id"])
        if mid in seen:
            continue
        seen[mid] = {x.strip().upper() for x in str(r["genes"]).split(";") if x.strip()}
    method_modules[method] = list(seen.items())
print("methods:", {m: len(v) for m, v in method_modules.items()})

pathways = read_gmt(GMT)
print("reactome terms:", len(pathways))

def ot(name):
    df = pd.read_csv(f"{OTDIR}/{name}", sep="\t")
    return {str(x).strip().upper() for x in df["symbol"]}

ot_refs = {"HCC": ot("hcc_local_highconf_ge1_source_genes.tsv"),
           "Cirrhosis": ot("cirrhosis_local_highconf_ge1_source_genes.tsv")}
print("OT sizes:", {k: len(v) for k, v in ot_refs.items()})

for mode in ("full", "capU"):
    print(f"\n===== ot_geneset={mode} =====")
    summ, _ = evaluate(method_modules, universe, pathways, ot_refs, ot_geneset=mode)
    df = pd.DataFrame(summ).sort_values(["reference", "method"])
    for _, r in df.iterrows():
        print(f"{r['reference']:10s} {r['method']:10s} "
              f"{int(r['unique_supported_pathways']):3d}/{int(r['unique_significant_pathways']):3d} "
              f"= {r['supported_fraction']:.4f}")
