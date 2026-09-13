"""STEP 2 — score the resolution-1.0/1.5/2.0 A6 partitions with the FROZEN evaluator.

Evaluator: final_adapted_corepeel (full Reactome-annotated universe, module-wise
ReactomePA-style ORA, BH within module, padj<0.05, minGSSize=10 maxGSSize=500,
method-level unique-pathway aggregation, support = full pathway gene set contains >=2
reference genes). Reference: C direct disease-specific, HCC (MONDO_0007256), OT 26.06,
120 genes. All identical to the main analysis; only the Leiden resolution differs.

Gate: resolution 1.5 must reproduce the frozen A7_full_kmad (Full K-MAD) result for
HCC. The expected counts are the finalized ones reported in Supplementary Table S4.
If the gate fails, this script stops before reporting 1.0 and 2.0.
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
from _pathway_level_evaluator import read_gmt, wilson
from _run_final_benchmark import evaluate_reactomepa

SENS = R.ROOT + "/bib-kmad/benchmark/cirrhosis-hcc/resolution_sensitivity"
MODCSV = SENS + "/leiden/A7_full_kmad/all_modules.csv"
FROZEN = R.ROOT + "/bib-kmad/revision_frozen_benchmark_r1_5_20260901/09_tables/complete_module_level_benchmark.tsv"
OUT = SENS + "/corepeel_resolution_sensitivity_r1_0_1_5_2_0.tsv"

# Finalized HCC Full K-MAD counts (Supplementary Table S4).
TARGET = {"sig": 258, "sup": 109, "frac": 0.4225}
RESOLUTIONS = [1.0, 1.5, 2.0]


def load_new_modules():
    df = pd.read_csv(MODCSV)
    out = {}
    for res, g in df.groupby("Resolution"):
        mods = [(r["Module"], {x.strip().upper() for x in str(r["Genes"]).split(";") if x.strip()})
                for _, r in g.iterrows()]
        out[round(float(res), 2)] = mods
    return out


def load_frozen_A6():
    d = pd.read_csv(FROZEN, sep="\t")
    d = d[(d.analysis_group == "ablation_A0_A7") & (d.condition == "A7_full_kmad")]
    mods, seen = [], set()
    for _, r in d.iterrows():
        mid = str(r["module_id"])
        if mid in seen:
            continue
        seen.add(mid)
        mods.append((mid, {x.strip().upper() for x in str(r["genes"]).split(";") if x.strip()}))
    return mods


new = load_new_modules()
frozen = load_frozen_A6()

# --- membership sanity check: r=1.5 must reproduce the frozen A6 partition ---
a = sorted(tuple(sorted(s)) for _, s in new[1.5])
b = sorted(tuple(sorted(s)) for _, s in frozen)
same = (a == b)
print("membership check r=1.5 vs frozen A6: %d modules new / %d frozen -> %s"
      % (len(a), len(b), "IDENTICAL" if same else "DIFFERENT"))
if not same:
    print("  new-only modules :", [len(x) for x in a if x not in b])
    print("  frozen-only mods :", [len(x) for x in b if x not in a])

pathways = read_gmt(R.GMT)
U = set().union(*[g for _, g in pathways])
ref = set(json.load(open(R.ROOT + "/bib-kmad/benchmark/direct_reference/ref_C_HCC.json")))
print("universe = %d genes; C direct HCC reference = %d genes" % (len(U), len(ref)))

N_NETWORK = 195  # A6 DEWR graph node count (frozen)

rows = []
for res in RESOLUTIONS:
    mods = new[res]
    assigned = set().union(*[s for _, s in mods]) if mods else set()
    summ, _ = evaluate_reactomepa({"K-MAD": mods}, U, pathways, {"HCC": ref})
    s = summ[0]
    lo, hi = wilson(s["unique_supported_pathways"], s["unique_significant_pathways"])
    rows.append({
        "resolution": res,
        "seed": 42,
        "modules": s["module_count"],
        "genes_in_network": N_NETWORK,
        "genes_assigned": len(assigned),
        "gene_coverage": round(len(assigned) / N_NETWORK, 4),
        "unassigned_genes": N_NETWORK - len(assigned),
        "total_significant_pathways": s["unique_significant_pathways"],
        "disease_supported_pathways": s["unique_supported_pathways"],
        "supported_fraction": round(s["supported_fraction"], 4),
        "wilson_ci_low": round(lo, 4),
        "wilson_ci_high": round(hi, 4),
        "is_frozen_main_result": "yes" if res == 1.5 else "no",
    })
    print("  r=%.1f  modules=%d  cov=%d/%d  sig=%d  sup=%d  frac=%.4f  Wilson[%.4f,%.4f]"
          % (res, s["module_count"], len(assigned), N_NETWORK,
             s["unique_significant_pathways"], s["unique_supported_pathways"],
             s["supported_fraction"], lo, hi))

# --- gate: r=1.5 must reproduce the finalized Full K-MAD counts ---
g = [r for r in rows if r["resolution"] == 1.5][0]
ok = (g["total_significant_pathways"] == TARGET["sig"]
      and g["disease_supported_pathways"] == TARGET["sup"]
      and abs(g["supported_fraction"] - TARGET["frac"]) < 5e-4)
print("\nGATE r=1.5 reproduces %d/%d/%.3f : %s (got %d/%d/%.4f)"
      % (TARGET["sig"], TARGET["sup"], TARGET["frac"], "PASS" if ok else "FAIL",
         g["total_significant_pathways"], g["disease_supported_pathways"],
         g["supported_fraction"]))
if not (ok and same):
    sys.exit("STOPPED: resolution 1.5 did not reproduce the frozen main result; "
             "1.0 and 2.0 results are NOT reported.")

pd.DataFrame(rows)[["resolution","seed","modules","genes_in_network","genes_assigned","gene_coverage","unassigned_genes","total_significant_pathways","disease_supported_pathways","supported_fraction","wilson_ci_low","wilson_ci_high","is_frozen_main_result"]].to_csv(OUT, sep="\t", index=False)
json.dump({
    "analysis": "Leiden resolution sensitivity for the HCC main analysis (Reviewer 2 MC3)",
    "varied": "leidenalg RBConfigurationVertexPartition resolution_parameter only",
    "held_fixed": ["DEWR coefficients (dewr_main_config.json)", "K-Agent parameters",
                   "candidate gene universe", "disease reference (C direct, HCC, 120 genes)",
                   "evaluator (final_adapted_corepeel)", "min_module_size=3", "seed=42"],
    "resolutions": RESOLUTIONS,
    "seed": 42,
    "reference": "C direct disease-specific, HCC (MONDO_0007256), OT release 26.06, 120 genes",
    "sanity_check": {"resolution": 1.5,
                     "membership_identical_to_frozen_A7_full_kmad": bool(same),
                     "reproduces_finalized_full_kmad_counts": bool(ok)},
    "leiden_env": "python3.11 + bib-kmad/pydeps (igraph 0.11.6, leidenalg 0.10.2)",
    "eval_env": "python3.6 + scipy 1.5.4 (frozen evaluator env)",
}, open(SENS + "/manifest.json", "w"), indent=2)
print("\nWrote", OUT)
