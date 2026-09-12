"""
Q2 — module-level disease-gene concentration analysis.

Directly measures how well each method concentrates disease-SPECIFIC Open Targets
reference genes INTO its modules (no pathways involved). All six methods cluster the
SAME scenario PPI network, so the node background is identical across methods within a
scenario -> fair cross-method comparison.

Per (method, disease reference):
  background N       = scenario PPI network nodes (genes available to be clustered)
  D                  = disease-specific OT reference ∩ background   (capturable disease genes)
  per module M       : hypergeometric enrichment of D in M, population N; BH within method
  n_enriched_modules (FDR<0.05)
  recovery_in_enriched = |disease genes in enriched modules| / |D|
  concentration        = |disease genes in enriched modules| / |disease genes in ANY module|
  mean_purity_enriched = mean over enriched modules of |M∩D|/|M|
  best module          : lowest-FDR module's disease-gene count, purity, fold-enrichment

Uses the disease-specific (germline/clinical) references built in option B.
"""
# --- K-MAD release: project-root resolution (added during packaging) -----------
import os as _os
PROJECT_ROOT = _os.environ.get(
    'KMAD_PROJECT_ROOT',
    _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')))
# -------------------------------------------------------------------------------
import os, sys, json
import numpy as np
import pandas as pd
from scipy.stats import hypergeom

sys.path.insert(0, PROJECT_ROOT + "/bib-kmad/benchmark")
import _run_reactome_full_universe as R
from _pathway_level_evaluator import bh, wilson
from _build_disease_specific_refs import build_all

OUTDIR = R.ROOT + "/bib-kmad/benchmark/q2_disease_gene_concentration"
os.makedirs(OUTDIR, exist_ok=True)
METHOD_ORDER = R.METHOD_ORDER
refs_ds = build_all()


def net_nodes(edges, sep="\t"):
    d = pd.read_csv(edges, sep=sep); d.columns = [str(c).strip() for c in d.columns]
    a = next(c for c in d.columns if c.lower() in ("gene1", "source", "protein1", "node1"))
    b = next(c for c in d.columns if c.lower() in ("gene2", "target", "protein2", "node2"))
    return {str(x).strip().upper() for x in pd.concat([d[a], d[b]])}


SCEN = {
    "cirrhosis-hcc": (R.load_hcc_modules(),
                      net_nodes(R.ROOT + "/bib-kmad/new_baseline/results/louvain/input_edges.csv", sep=","),
                      ["HCC", "Cirrhosis"]),
    "colorectal-adenoma": (R.load_membership(R.ROOT + "/bib-kmad/benchmark-v2/stage1_with_crc_mcode/all_method_module_membership.tsv",
                            "method", "module_id", "gene_symbol", scenario_filter="colorectal_adenocarcinoma"),
                           net_nodes(R.ROOT + "/multi-disease/colorectal-adenoma/ppi/GSE20916_candidate_ppi_edges_score700.tsv"),
                           ["colorectal_adenoma", "colorectal_adenocarcinoma"]),
    "melanoma": (R.load_membership(R.ROOT + "/multi-disease/melanoma/six_method_benchmark_v2/all_method_module_membership.tsv",
                  "method", "module_id", "gene_symbol"),
                 net_nodes(R.ROOT + "/multi-disease/melanoma/ppi/GSE3189_candidate_ppi_edges_score700.tsv"),
                 ["melanocytic_nevus", "melanoma"]),
}


def analyze(mods, bg, D):
    N = len(bg)
    K = len(D)
    recs = []
    for method, mlist in mods.items():
        modules = [(mid, ({g.strip().upper() for g in genes} & bg)) for mid, genes in mlist]
        modules = [(mid, M) for mid, M in modules if len(M) >= 3]
        if not modules:
            continue
        ks = [len(M & D) for _, M in modules]
        ns = [len(M) for _, M in modules]
        ps = [float(hypergeom.sf(k - 1, N, K, n)) if k >= 1 else 1.0 for k, n in zip(ks, ns)]
        q = bh(ps)
        enriched = [i for i in range(len(modules)) if q[i] < 0.05]
        d_in_enriched = set()
        for i in enriched:
            d_in_enriched |= (modules[i][1] & D)
        d_in_any = set()
        for _, M in modules:
            d_in_any |= (M & D)
        # best (lowest-fdr) module
        bi = int(np.argmin(q))
        bM = modules[bi][1]
        bk = len(bM & D)
        bpurity = bk / len(bM) if bM else 0
        expected = len(bM) * K / N if N else 0
        bfold = (bk / expected) if expected else np.nan
        purities = [len(modules[i][1] & D) / len(modules[i][1]) for i in enriched]
        recovery = len(d_in_enriched) / K if K else np.nan
        conc = (len(d_in_enriched) / len(d_in_any)) if d_in_any else np.nan
        lo, hi = wilson(len(d_in_enriched), K)
        recs.append({
            "method": method, "n_modules": len(modules),
            "D_capturable": K,
            "n_enriched_modules": len(enriched),
            "disease_genes_in_enriched": len(d_in_enriched),
            "recovery_in_enriched": recovery,
            "recovery_wilson_low": lo, "recovery_wilson_high": hi,
            "disease_genes_in_any_module": len(d_in_any),
            "concentration": conc,
            "mean_purity_enriched": float(np.mean(purities)) if purities else 0.0,
            "best_module_disease_genes": bk,
            "best_module_size": len(bM),
            "best_module_purity": bpurity,
            "best_module_fold_enrichment": bfold,
            "best_module_fdr": float(q[bi]),
        })
    return pd.DataFrame(recs)


def ot_frozen(path):
    d = pd.read_csv(path, sep="\t"); d.columns = [str(c).strip() for c in d.columns]
    return {str(x).strip().upper() for x in d["symbol"]}


REFS_PAN = {
    "HCC": ot_frozen(R.ROOT + "/bib-kmad/benchmark-dataset/open-target/highconf_reference_audit_local_tsv/hcc_local_highconf_ge1_source_genes.tsv"),
    "Cirrhosis": ot_frozen(R.ROOT + "/bib-kmad/benchmark-dataset/open-target/highconf_reference_audit_local_tsv/cirrhosis_local_highconf_ge1_source_genes.tsv"),
    "colorectal_adenoma": R.ot_ge1(R.ROOT + "/multi-disease/colorectal-adenoma/colorectal-adenoma.tsv"),
    "colorectal_adenocarcinoma": R.ot_ge1(R.ROOT + "/multi-disease/colorectal-adenoma/colorectal-adenocarcinoma.tsv"),
    "melanocytic_nevus": R.ot_ge1(R.ROOT + "/multi-disease/melanoma/melanocytic nevus.tsv"),
    "melanoma": R.ot_ge1(R.ROOT + "/multi-disease/melanoma/cutaneous melanoma.tsv"),
}
REFSETS = {"disease_specific": refs_ds, "pan_cancer_ge1": REFS_PAN}


def main():
    frames = []
    for refset_name, refset in REFSETS.items():
      for sc, (mods, bg, reflist) in SCEN.items():
        for ref in reflist:
            D = refset[ref] & bg
            df = analyze(mods, bg, D)
            df.insert(0, "reference_set", refset_name)
            df.insert(0, "reference", ref)
            df.insert(0, "scenario", sc)
            df["network_nodes"] = len(bg)
            nm = len(df)
            df["rank_recovery"] = df["recovery_in_enriched"].rank(ascending=False, method="min").fillna(nm).astype(int)
            df["rank_concentration"] = df["concentration"].rank(ascending=False, method="min").fillna(nm).astype(int)
            df["rank_purity"] = df["mean_purity_enriched"].rank(ascending=False, method="min").fillna(nm).astype(int)
            frames.append(df)
    allb = pd.concat(frames, ignore_index=True)
    allb["__m"] = allb.method.apply(lambda m: METHOD_ORDER.index(m) if m in METHOD_ORDER else 99)
    allb = allb.sort_values(["reference_set", "scenario", "reference", "rank_recovery", "__m"]).drop(columns="__m")
    cols = ["reference_set", "scenario", "reference", "method", "network_nodes", "n_modules", "D_capturable",
            "n_enriched_modules", "disease_genes_in_enriched", "recovery_in_enriched",
            "recovery_wilson_low", "recovery_wilson_high", "concentration", "mean_purity_enriched",
            "best_module_disease_genes", "best_module_size", "best_module_purity",
            "best_module_fold_enrichment", "best_module_fdr",
            "rank_recovery", "rank_concentration", "rank_purity"]
    allb[cols].to_csv(f"{OUTDIR}/q2_module_disease_concentration.tsv", sep="\t", index=False)

    with open(f"{OUTDIR}/manifest.json", "w") as fh:
        json.dump({"analysis": "Q2 module-level disease-gene concentration",
                   "reference": "disease-specific (germline/clinical) OT ge1",
                   "background": "scenario PPI network node universe (shared across methods)",
                   "per_module_test": "hypergeometric enrichment of reference genes in module, BH FDR<0.05 within method",
                   "primary_metric": "recovery_in_enriched = disease genes in FDR<0.05 modules / capturable disease genes",
                   "network_nodes": {sc: len(bg) for sc, (_, bg, _) in SCEN.items()},
                   "reference_sizes_in_network": "see D_capturable column"}, fh, indent=2)

    print(f"Wrote {OUTDIR}/q2_module_disease_concentration.tsv ({len(allb)} rows)")


if __name__ == "__main__":
    main()
