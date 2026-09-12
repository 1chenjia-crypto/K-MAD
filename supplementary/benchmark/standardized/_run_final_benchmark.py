"""
FINAL frozen benchmark — "adapted Core&Peel pathway-recovery benchmark".

Faithful to Core&Peel / ReactomePA where possible; two explicit minimal adaptations:
  (A1) module-wise enrichment + method-level unique-pathway aggregation
       (methods are alternative partitions of the SAME network; unioning all modules
        before enrichment would erase method-specific community structure).
  (A2) high-confidence Open Targets instead of DisGeNET (reproducible, non-literature).

Pipeline per (method, disease reference):
  universe U        = all Reactome-annotated human genes (ReactomePA/DOSE default).
  pathway filter    = minGSSize=10, maxGSSize=500 on |P ∩ U|.
  per module M      : ReactomePA-style ORA over pathways with >=1 gene from (M ∩ U);
                      hypergeometric p; BH within THAT module; padj<0.05 -> significant.
  method aggregate  : union of significant pathways over the method's modules (dedup).
  support           : full pathway gene set contains >=2 disease-reference genes.
  metrics           : unique_supported (Core&Peel-like ABSOLUTE count) and
                      supported_fraction = supported/significant (fairness supplement),
                      each with a rank; Wilson + bootstrap CIs on the fraction.

Primary background = full Reactome universe. DE / PPI backgrounds are sensitivity only.
NO module discovery rerun, NO baseline re-tuning, NO membership edits.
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
from _pathway_level_evaluator import read_gmt, bh, wilson
from _build_disease_specific_refs import build_all

OUTDIR = R.ROOT + "/bib-kmad/benchmark/final_adapted_corepeel"
os.makedirs(OUTDIR, exist_ok=True)
METHOD_ORDER = R.METHOD_ORDER
MIN_GS, MAX_GS = 10, 500


def evaluate_reactomepa(method_modules, universe, pathways, ot_refs,
                        min_gs=MIN_GS, max_gs=MAX_GS, min_module=3, boot_B=2000, seed=42):
    U = {g.strip().upper() for g in universe}
    NU = len(U)
    # eligible pathways by ReactomePA size filter on |P ∩ U|
    elig = []
    for term, pw in pathways:
        pwU = pw & U
        if min_gs <= len(pwU) <= max_gs:
            elig.append((term, pw, pwU))
    summaries, detail = [], []
    for method, mods in method_modules.items():
        # module-wise ORA, BH within each module, collect significant pathways
        sig_terms = {}                 # term -> best padj across modules
        term_modules = {}              # term -> set of module ids
        valid = 0
        for mid, genes in mods:
            M = {g.strip().upper() for g in genes} & U
            if len(M) < min_module:
                continue
            valid += 1
            tested = []
            for term, pw, pwU in elig:
                ov = len(M & pwU)
                if ov >= 1:
                    p = float(hypergeom.sf(ov - 1, NU, len(pwU), len(M)))
                    tested.append((term, p))
            if not tested:
                continue
            padj = bh([p for _, p in tested])
            for (term, p), q in zip(tested, padj):
                if q < 0.05:
                    if term not in sig_terms or q < sig_terms[term]:
                        sig_terms[term] = q
                    term_modules.setdefault(term, set()).add(mid)
        unique_sig = set(sig_terms)
        pw_full = {term: pw for term, pw, _ in elig}
        for ref, ref_genes in ot_refs.items():
            RG = {g.strip().upper() for g in ref_genes}
            supported = {t for t in unique_sig if len(pw_full[t] & RG) >= 2}
            n, kk = len(unique_sig), len(supported)
            lo, hi = wilson(kk, n)
            sig_list = sorted(unique_sig)
            flags = np.array([1 if t in supported else 0 for t in sig_list])
            rng = np.random.RandomState(seed)
            vals = [flags[rng.randint(0, n, size=n)].mean() for _ in range(boot_B)] if n else []
            summaries.append({
                "reference": ref, "method": method, "module_count": valid,
                "unique_significant_pathways": n, "unique_supported_pathways": kk,
                "supported_fraction": kk / n if n else np.nan,
                "wilson_low": lo, "wilson_high": hi,
                "bootstrap_low": float(np.percentile(vals, 2.5)) if len(vals) else np.nan,
                "bootstrap_high": float(np.percentile(vals, 97.5)) if len(vals) else np.nan,
            })
            for t in sorted(unique_sig):
                hit = sorted(pw_full[t] & RG)
                detail.append({"reference": ref, "method": method, "reactome_term": t,
                               "best_padj": sig_terms[t], "n_modules": len(term_modules[t]),
                               "ot_gene_count": len(hit), "ot_genes": ";".join(hit),
                               "disease_supported": t in supported})
    return summaries, detail


def ot_frozen(path):
    d = pd.read_csv(path, sep="\t"); d.columns = [str(c).strip() for c in d.columns]
    return {str(x).strip().upper() for x in d["symbol"]}


def main():
    pathways = read_gmt(R.GMT)
    U_full = set().union(*[g for _, g in pathways])
    n_elig = sum(1 for _, pw in pathways if MIN_GS <= len(pw & U_full) <= MAX_GS)
    print(f"universe={len(U_full)}  eligible pathways (10<=size<=500)={n_elig}")

    refs_ds = build_all()
    refs_pan = {
        "HCC": ot_frozen(R.ROOT + "/bib-kmad/benchmark-dataset/open-target/highconf_reference_audit_local_tsv/hcc_local_highconf_ge1_source_genes.tsv"),
        "Cirrhosis": ot_frozen(R.ROOT + "/bib-kmad/benchmark-dataset/open-target/highconf_reference_audit_local_tsv/cirrhosis_local_highconf_ge1_source_genes.tsv"),
        "colorectal_adenoma": R.ot_ge1(R.ROOT + "/multi-disease/colorectal-adenoma/colorectal-adenoma.tsv"),
        "colorectal_adenocarcinoma": R.ot_ge1(R.ROOT + "/multi-disease/colorectal-adenoma/colorectal-adenocarcinoma.tsv"),
        "melanocytic_nevus": R.ot_ge1(R.ROOT + "/multi-disease/melanoma/melanocytic nevus.tsv"),
        "melanoma": R.ot_ge1(R.ROOT + "/multi-disease/melanoma/cutaneous melanoma.tsv"),
    }
    scen = {
        "cirrhosis-hcc": (R.load_hcc_modules(), ["HCC", "Cirrhosis"]),
        "colorectal-adenoma": (R.load_membership(R.ROOT + "/bib-kmad/benchmark-v2/stage1_with_crc_mcode/all_method_module_membership.tsv",
                                "method", "module_id", "gene_symbol", scenario_filter="colorectal_adenocarcinoma"),
                               ["colorectal_adenoma", "colorectal_adenocarcinoma"]),
        "melanoma": (R.load_membership(R.ROOT + "/multi-disease/melanoma/six_method_benchmark_v2/all_method_module_membership.tsv",
                      "method", "module_id", "gene_symbol"),
                     ["melanocytic_nevus", "melanoma"]),
    }

    for refset_name, refset in [("disease_specific", refs_ds), ("pan_cancer_ge1", refs_pan)]:
        frames = []
        for sc, (mods, reflist) in scen.items():
            ot = {r: refset[r] for r in reflist}
            summ, detail = evaluate_reactomepa(mods, U_full, pathways, ot)
            df = pd.DataFrame(summ)
            df["rank_by_absolute"] = df.groupby("reference").unique_supported_pathways.rank(ascending=False, method="min").astype(int)
            df["rank_by_fraction"] = df.groupby("reference").supported_fraction.rank(ascending=False, method="min").astype(int)
            df.insert(0, "scenario", sc)
            df["__m"] = df.method.apply(lambda m: METHOD_ORDER.index(m) if m in METHOD_ORDER else 99)
            df = df.sort_values(["reference", "rank_by_fraction", "__m"]).drop(columns="__m")
            frames.append(df)
            pd.DataFrame(detail).to_csv(f"{OUTDIR}/detail_{refset_name}_{sc}.tsv", sep="\t", index=False)
        allb = pd.concat(frames, ignore_index=True)
        cols = ["scenario", "reference", "method", "module_count", "unique_significant_pathways",
                "unique_supported_pathways", "supported_fraction", "rank_by_absolute", "rank_by_fraction",
                "wilson_low", "wilson_high", "bootstrap_low", "bootstrap_high"]
        allb[cols].to_csv(f"{OUTDIR}/benchmark_{refset_name}.tsv", sep="\t", index=False)

        print(f"\n########## reference set: {refset_name} ##########")
        for sc, (_, reflist) in scen.items():
            for ref in reflist:
                g = allb[(allb.scenario == sc) & (allb.reference == ref)].sort_values("rank_by_fraction")
                km = g[g.method == "K-MAD"].iloc[0]
                print(f"  [{ref}] K-MAD: {int(km.unique_supported_pathways)}/{int(km.unique_significant_pathways)}="
                      f"{km.supported_fraction:.3f}  rank_frac #{int(km.rank_by_fraction)} rank_abs #{int(km.rank_by_absolute)}")
                order = " > ".join(f"{r.method}(#{int(r.rank_by_fraction)},{int(r.unique_supported_pathways)}/{int(r.unique_significant_pathways)})" for _, r in g.iterrows())
                print(f"       by fraction: {order}")

    with open(f"{OUTDIR}/manifest.json", "w") as fh:
        json.dump({"benchmark": "adapted Core&Peel pathway-recovery benchmark (FINAL frozen)",
                   "faithful": ["Reactome ORA", "full Reactome annotated universe", "BH FDR<0.05",
                                "minGSSize=10", "maxGSSize=500", "per-module ORA + per-module BH",
                                "pathway-level evaluation", "full-pathway disease support >=2", "absolute supported count"],
                   "adaptations": {"A1": "module-wise enrichment + method-level unique-pathway aggregation (methods are alternative partitions of the same network)",
                                    "A2": "high-confidence Open Targets instead of DisGeNET (reproducibility, reduce literature circularity)"},
                   "supplementary_metric": "supported_fraction = supported/significant (normalizes pathway yield across methods)",
                   "primary_background": "full Reactome annotated universe",
                   "sensitivity_backgrounds": ["DE candidate", "PPI-eligible"],
                   "reference_sets": {"disease_specific": {k: len(v) for k, v in refs_ds.items()},
                                       "pan_cancer_ge1": {k: len(v) for k, v in refs_pan.items()}},
                   "note": "supersedes earlier DE-background/full-grid-BH numbers (e.g. HCC 113/151), which were intermediate",
                   "software": {"python": sys.version.split()[0], "numpy": np.__version__, "pandas": pd.__version__}}, fh, indent=2)
    print(f"\nWrote {OUTDIR}/")


if __name__ == "__main__":
    main()
