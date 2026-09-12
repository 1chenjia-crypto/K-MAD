# --- K-MAD release: project-root resolution (added during packaging) -----------
import os as _os
PROJECT_ROOT = _os.environ.get(
    'KMAD_PROJECT_ROOT',
    _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')))
# -------------------------------------------------------------------------------
import sys, os
import pandas as pd
sys.path.insert(0, PROJECT_ROOT + "/bib-kmad/benchmark")
import _run_reactome_full_universe as R
from _pathway_level_evaluator import read_gmt, evaluate

pathways = read_gmt(R.GMT)
U_full = set().union(*[g for _, g in pathways])

def ot_frozen(path):
    d = pd.read_csv(path, sep="\t"); d.columns = [str(c).strip() for c in d.columns]
    return {str(x).strip().upper() for x in d["symbol"]}

scenarios = {
 "HCC": (R.load_hcc_modules(),
         {"HCC": ot_frozen(R.ROOT+"/bib-kmad/benchmark-dataset/open-target/highconf_reference_audit_local_tsv/hcc_local_highconf_ge1_source_genes.tsv"),
          "Cirrhosis": ot_frozen(R.ROOT+"/bib-kmad/benchmark-dataset/open-target/highconf_reference_audit_local_tsv/cirrhosis_local_highconf_ge1_source_genes.tsv")}),
 "CRC": (R.load_membership(R.ROOT+"/bib-kmad/benchmark-v2/stage1_with_crc_mcode/all_method_module_membership.tsv","method","module_id","gene_symbol",scenario_filter="colorectal_adenocarcinoma"),
         {"colorectal_adenoma": R.ot_ge1(R.ROOT+"/multi-disease/colorectal-adenoma/colorectal-adenoma.tsv"),
          "colorectal_adenocarcinoma": R.ot_ge1(R.ROOT+"/multi-disease/colorectal-adenoma/colorectal-adenocarcinoma.tsv")}),
 "melanoma": (R.load_membership(R.ROOT+"/multi-disease/melanoma/six_method_benchmark_v2/all_method_module_membership.tsv","method","module_id","gene_symbol"),
         {"melanocytic_nevus": R.ot_ge1(R.ROOT+"/multi-disease/melanoma/melanocytic nevus.tsv"),
          "melanoma": R.ot_ge1(R.ROOT+"/multi-disease/melanoma/cutaneous melanoma.tsv")}),
}

for sc,(mods,ot) in scenarios.items():
    print(f"\n############ {sc}  (full Reactome universe, identical significance) ############")
    for rule in ("full","module_overlap"):
        summ,_ = evaluate(mods, U_full, pathways, ot, ot_geneset=rule)
        df = pd.DataFrame(summ)
        df["rank"] = df.groupby("reference").supported_fraction.rank(ascending=False,method="min").astype(int)
        tag = "NEW full-pathway∩OT>=2" if rule=="full" else "OLD module∩pathway∩OT>=2"
        print(f"  --- support rule: {tag} ---")
        for ref,g in df.groupby("reference"):
            g=g.sort_values("rank")
            order=" > ".join(f"{r.method}(#{int(r['rank'])},{int(r.unique_supported_pathways)}/{int(r.unique_significant_pathways)})" for _,r in g.iterrows())
            km=g[g.method=="K-MAD"].iloc[0]
            print(f"    [{ref}] K-MAD rank #{int(km['rank'])}  |  {order}")
