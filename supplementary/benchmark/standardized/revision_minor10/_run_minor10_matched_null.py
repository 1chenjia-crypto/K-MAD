#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
BIB-26-1116 Reviewer 2 Minor Comment 10
Degree- / strength-matched null models for K-MAD module topology enrichment.

Fixed analysis. No module rediscovery, no module redefinition, no module reselection,
no benchmark-driven parameter tuning, manuscript untouched.
"""
# --- K-MAD release: project-root resolution (added during packaging) -----------
import os as _os
PROJECT_ROOT = _os.environ.get('KMAD_PROJECT_ROOT', _os.path.abspath(
    _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')))
# -------------------------------------------------------------------------------
import os, sys, json, csv, hashlib, datetime, platform
from collections import Counter
import numpy as np
import pandas as pd
import networkx as nx

BASE = PROJECT_ROOT
OUT  = os.path.join(BASE, "bib-kmad/benchmark/revision_minor10")
NULLDIR = os.path.join(OUT, "null_distributions")
os.makedirs(NULLDIR, exist_ok=True)

EDGE_FILE   = os.path.join(BASE, "runs/PPI_verify/module/dewr_main_reconstructed_edges.csv")
FROZEN      = os.path.join(BASE, "bib-kmad/revision_frozen_benchmark_r1_5_20260901/03_ablation_A0_A6/source_partitions/A6_full_kmad/all_modules.csv")
HIST_PERM   = os.path.join(BASE, "runs/PPI_verify/module/ppi_module_structure_results/permutation_results.csv")
ORIG_SCRIPT = os.path.join(BASE, "runs/PPI_verify/code/ppi_module_structure_analysis.py")

N_PERM = 10000
SEED   = 42
N_QUANTILE_BINS = 10          # declared a priori, before any density result was inspected

LABEL = {
    "seed42_r1_5_module_01": "CYP detoxification",
    "seed42_r1_5_module_02": "Chemokine recruitment",
    "seed42_r1_5_module_03": "Cell-cycle execution",
    "seed42_r1_5_module_04": "Stress-responsive transcription",
    "seed42_r1_5_module_05": "ECM/fibrosis/invasion",
    "seed42_r1_5_module_06": "GH-IGF/JAK-STAT signaling",
    "seed42_r1_5_module_07": "Amino-acid/one-carbon/tryptophan metabolism",
    "seed42_r1_5_module_08": "Oncofetal/progenitor",
    "seed42_r1_5_module_09": "Lipoprotein/cholesterol remodeling",
    "seed42_r1_5_module_10": "Bile-acid/sterol transport",
    "seed42_r1_5_module_11": "Checkpoint-brake",
    "seed42_r1_5_module_12": "Glycerolipid/AKR1B10-GK-MGLL",
}

def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for c in iter(lambda: f.read(1 << 20), b""):
            h.update(c)
    return h.hexdigest()

def normalize_gene(g):
    if pd.isna(g):
        return ""
    return str(g).replace("﻿", "").strip().upper()

# ============================================================
# 1. Rebuild the frozen DEWR network exactly as the original script does
#    (runs/PPI_verify/code/ppi_module_structure_analysis.py :: read_edge_file)
# ============================================================
def read_edge_file(path):
    df = pd.read_csv(path)
    df.columns = [str(c).replace("﻿", "").strip() for c in df.columns]
    weight_col = next(c for c in ["W_final", "weight_clipped", "weight", "score_norm"] if c in df.columns)
    df["gene1"] = df["gene1"].map(normalize_gene)
    df["gene2"] = df["gene2"].map(normalize_gene)
    df[weight_col] = pd.to_numeric(df[weight_col], errors="coerce")
    df = df.dropna(subset=["gene1", "gene2", weight_col])
    df = df[(df["gene1"] != "") & (df["gene2"] != "")]
    df = df[df["gene1"] != df["gene2"]]                       # self-loops excluded
    df["edge_weight"] = df[weight_col].astype(float)
    df["u"] = df[["gene1", "gene2"]].min(axis=1)
    df["v"] = df[["gene1", "gene2"]].max(axis=1)
    df = df.sort_values(["u", "v", "edge_weight"], ascending=[True, True, False])
    df = df.drop_duplicates(subset=["u", "v"], keep="first")   # undirected, max weight kept
    return df.reset_index(drop=True), weight_col

edges, weight_col = read_edge_file(EDGE_FILE)
G = nx.Graph()
for _, r in edges.iterrows():
    G.add_edge(r["u"], r["v"], weight=float(r["edge_weight"]))
nodes = sorted(G.nodes())
N = len(nodes)
idx_of = {g: i for i, g in enumerate(nodes)}
print(f"[1] frozen DEWR network: {N} nodes, {G.number_of_edges()} edges, weight column = {weight_col}")
assert (N, G.number_of_edges()) == (195, 752), (N, G.number_of_edges())

A = np.zeros((N, N), dtype=np.float64)   # binary adjacency
W = np.zeros((N, N), dtype=np.float64)   # weighted adjacency
for u, v, d in G.edges(data=True):
    i, j = idx_of[u], idx_of[v]
    A[i, j] = A[j, i] = 1.0
    W[i, j] = W[j, i] = d["weight"]

degree   = A.sum(axis=1)                 # unweighted degree, self-loops absent
strength = W.sum(axis=1)                 # strength_i = sum_j w_ij

# ============================================================
# 2. Density definitions — reproduced verbatim from the original script
#    compute_pair_density(n,e)      = 2e / (n(n-1))
#    compute_weighted_density(n,tw) = 2*tw / (n(n-1))   [= sum internal weights / #possible pairs]
# ============================================================
def densities(idx):
    n = len(idx)
    sub_a = A[np.ix_(idx, idx)]
    sub_w = W[np.ix_(idx, idx)]
    e = sub_a.sum() / 2.0
    tw = sub_w.sum() / 2.0
    denom = n * (n - 1)
    return 2.0 * e / denom, 2.0 * tw / denom, e, tw

# ============================================================
# 3. Frozen 12-module partition
# ============================================================
frozen = [r for r in csv.DictReader(open(FROZEN, encoding="utf-8-sig"))
          if float(r["Resolution"]) == 1.5]
modules = {r["Module"]: [normalize_gene(g) for g in r["Genes"].split(";") if normalize_gene(g)]
           for r in frozen}
module_ids = sorted(modules)
assert len(module_ids) == 12
missing_report = {m: [g for g in gs if g not in idx_of] for m, gs in modules.items()}
assert all(len(v) == 0 for v in missing_report.values()), missing_report
print(f"[2] frozen partition: {len(module_ids)} modules, "
      f"{sum(len(v) for v in modules.values())} assigned genes, all present in the network")

# ============================================================
# 4. Reproduction of the historical observed densities (5 representative modules)
# ============================================================
hist = pd.read_csv(HIST_PERM, encoding="utf-8-sig")
name2id = {v: k for k, v in LABEL.items()}
rep_rows = []
for _, h in hist.iterrows():
    mid = name2id[h["Module"]]
    idx = [idx_of[g] for g in modules[mid]]
    pd_, wd_, e_, tw_ = densities(idx)
    rep_rows.append(dict(
        module=mid, module_label=h["Module"], n_nodes=len(idx),
        historical_internal_edges=int(h["Observed_Internal_Edges"]), reproduced_internal_edges=int(e_),
        historical_pair_density=h["Observed_PairDensity"], reproduced_pair_density=pd_,
        abs_diff_pair_density=abs(h["Observed_PairDensity"] - pd_),
        historical_weighted_density=h["Observed_WeightedDensity"], reproduced_weighted_density=wd_,
        abs_diff_weighted_density=abs(h["Observed_WeightedDensity"] - wd_),
        historical_fold_size_matched=h["Fold_WeightedDensity_vs_Random"],
        historical_empirical_p=h["Empirical_P_WeightedDensity"],
        historical_n_permutation=int(h["N_Permutation"])))
rep = pd.DataFrame(rep_rows)
rep.to_csv(os.path.join(OUT, "original_density_reproduction_check.tsv"), sep="\t", index=False)
max_wd_diff = float(rep["abs_diff_weighted_density"].max())
max_pd_diff = float(rep["abs_diff_pair_density"].max())
edges_exact = bool((rep["historical_internal_edges"] == rep["reproduced_internal_edges"]).all())
print(f"[3] historical reproduction: internal edges exact={edges_exact}, "
      f"max |Δ weighted density|={max_wd_diff:.3e}, max |Δ pair density|={max_pd_diff:.3e}")

# ============================================================
# 5. Matched-null machinery
# ============================================================
def make_bins(values, n_bins):
    """Quantile strata over the eligible universe. Tied quantile edges are collapsed,
    so the effective number of strata can be < n_bins on a heavily tied statistic."""
    qs = np.quantile(values, np.linspace(0, 1, n_bins + 1))
    cuts = np.unique(qs)[1:-1]
    return np.searchsorted(cuts, values, side="left"), len(np.unique(qs)) - 1

def resolve_strata(need, members, fallbacks):
    """need: {bin: count}. If a stratum cannot supply its count, merge it with the
    nearest adjacent stratum (by bin index) and record the event. Never silent."""
    need = dict(need)
    members = {b: list(v) for b, v in members.items()}
    changed = True
    while changed:
        changed = False
        for b in sorted(need):
            if need[b] > len(members.get(b, [])):
                cands = [c for c in sorted(members) if c != b]
                if not cands:
                    raise RuntimeError("no stratum available for fallback merge")
                nb = min(cands, key=lambda c: (abs(c - b), c))
                fallbacks.append({"from_bin": int(b), "merged_into_bin": int(nb),
                                  "required": int(need[b]), "available": int(len(members.get(b, [])))})
                merged = sorted(set(members.get(b, [])) | set(members[nb]))
                need[nb] = need.get(nb, 0) + need.pop(b)
                for c in (b, nb):
                    members.pop(c, None)
                members[nb] = merged
                changed = True
                break
    return need, members

def run_matched_null(match_values, match_name):
    bin_of, n_eff_bins = make_bins(match_values, N_QUANTILE_BINS)
    members_all = {}
    for i in range(N):
        members_all.setdefault(int(bin_of[i]), []).append(i)
    rng = np.random.RandomState(SEED)          # single stream, modules in fixed sorted order
    rows, diag_rows, fallback_log = [], [], []
    for mid in module_ids:
        obs_idx = np.array([idx_of[g] for g in modules[mid]])
        n = len(obs_idx)
        obs_pd, obs_wd, obs_e, obs_tw = densities(obs_idx)
        fb = []
        need, members = resolve_strata(Counter(int(bin_of[i]) for i in obs_idx), members_all, fb)
        fallback_log.extend([dict(module=mid, **f) for f in fb])
        pools = {b: np.array(members[b]) for b in need}
        null_wd = np.empty(N_PERM); null_pd = np.empty(N_PERM)
        null_deg = np.empty(N_PERM); null_str = np.empty(N_PERM)
        null_degmed = np.empty(N_PERM); null_strmed = np.empty(N_PERM)
        for b_ in range(N_PERM):
            picks = [rng.choice(pools[b], size=k, replace=False) for b, k in need.items()]
            samp = np.concatenate(picks)       # no replacement within a random set
            p_, w_, _, _ = densities(samp)
            null_pd[b_] = p_; null_wd[b_] = w_
            null_deg[b_] = degree[samp].mean(); null_str[b_] = strength[samp].mean()
            null_degmed[b_] = np.median(degree[samp]); null_strmed[b_] = np.median(strength[samp])
        np.savez_compressed(os.path.join(NULLDIR, f"{match_name}_{mid}.npz"),
                            weighted_density=null_wd.astype(np.float32),
                            pair_density=null_pd.astype(np.float32))
        p_wd = (1 + int((null_wd >= obs_wd).sum())) / (N_PERM + 1)
        p_pd = (1 + int((null_pd >= obs_pd).sum())) / (N_PERM + 1)
        rows.append(dict(
            module=mid, module_label=LABEL[mid], null_model=match_name,
            module_size=n, observed_internal_edges=int(obs_e), observed_total_internal_weight=obs_tw,
            observed_weighted_density=obs_wd,
            null_mean=float(null_wd.mean()), null_sd=float(null_wd.std(ddof=1)),
            null_median=float(np.median(null_wd)),
            null_p2_5=float(np.percentile(null_wd, 2.5)), null_p97_5=float(np.percentile(null_wd, 97.5)),
            fold_enrichment=obs_wd / null_wd.mean() if null_wd.mean() > 0 else np.inf,
            empirical_p_raw=p_wd,
            observed_pair_density=obs_pd, pair_null_mean=float(null_pd.mean()),
            pair_null_sd=float(null_pd.std(ddof=1)), pair_null_median=float(np.median(null_pd)),
            pair_null_p2_5=float(np.percentile(null_pd, 2.5)),
            pair_null_p97_5=float(np.percentile(null_pd, 97.5)),
            pair_fold_enrichment=obs_pd / null_pd.mean() if null_pd.mean() > 0 else np.inf,
            pair_empirical_p_raw=p_pd,
            n_permutations=N_PERM, random_seed=SEED,
            n_strata_requested=N_QUANTILE_BINS, n_strata_effective=n_eff_bins,
            n_fallback_merges=len(fb)))
        diag_rows.append(dict(
            module=mid, module_label=LABEL[mid], null_model=match_name, module_size=n,
            observed_mean_degree=float(degree[obs_idx].mean()),
            null_mean_of_mean_degree=float(null_deg.mean()),
            diff_mean_degree=float(degree[obs_idx].mean() - null_deg.mean()),
            rel_diff_mean_degree=float((degree[obs_idx].mean() - null_deg.mean()) / degree[obs_idx].mean()),
            observed_median_degree=float(np.median(degree[obs_idx])),
            null_mean_of_median_degree=float(null_degmed.mean()),
            observed_mean_strength=float(strength[obs_idx].mean()),
            null_mean_of_mean_strength=float(null_str.mean()),
            diff_mean_strength=float(strength[obs_idx].mean() - null_str.mean()),
            rel_diff_mean_strength=float((strength[obs_idx].mean() - null_str.mean()) / strength[obs_idx].mean()),
            observed_median_strength=float(np.median(strength[obs_idx])),
            null_mean_of_median_strength=float(null_strmed.mean()),
            n_fallback_merges=len(fb)))
    return pd.DataFrame(rows), pd.DataFrame(diag_rows), fallback_log, n_eff_bins

def run_size_matched_null():
    """Reproduction of the ORIGINAL null (size matching only), extended to all 12 modules
    and to B = 10,000, for a like-for-like comparison. Not the primary analysis."""
    rng = np.random.RandomState(SEED)
    rows = []
    for mid in module_ids:
        obs_idx = np.array([idx_of[g] for g in modules[mid]])
        n = len(obs_idx)
        obs_pd, obs_wd, obs_e, obs_tw = densities(obs_idx)
        null_wd = np.empty(N_PERM); null_pd = np.empty(N_PERM)
        for b_ in range(N_PERM):
            samp = rng.choice(N, size=n, replace=False)
            p_, w_, _, _ = densities(samp)
            null_pd[b_] = p_; null_wd[b_] = w_
        rows.append(dict(
            module=mid, module_label=LABEL[mid], null_model="size_matched_only",
            module_size=n, observed_weighted_density=obs_wd,
            null_mean=float(null_wd.mean()), null_sd=float(null_wd.std(ddof=1)),
            null_median=float(np.median(null_wd)),
            null_p2_5=float(np.percentile(null_wd, 2.5)), null_p97_5=float(np.percentile(null_wd, 97.5)),
            fold_enrichment=obs_wd / null_wd.mean(),
            empirical_p_raw=(1 + int((null_wd >= obs_wd).sum())) / (N_PERM + 1),
            observed_pair_density=obs_pd, pair_null_mean=float(null_pd.mean()),
            pair_fold_enrichment=obs_pd / null_pd.mean(),
            pair_empirical_p_raw=(1 + int((null_pd >= obs_pd).sum())) / (N_PERM + 1),
            n_permutations=N_PERM, random_seed=SEED))
    return pd.DataFrame(rows)

def bh(p):
    p = np.asarray(p, float); m = len(p)
    o = np.argsort(p); r = p[o] * m / np.arange(1, m + 1)
    r = np.clip(np.minimum.accumulate(r[::-1])[::-1], 0, 1)
    out = np.empty(m); out[o] = r
    return out

# ============================================================
# 6. Run
# ============================================================
print(f"[4] degree-matched null   : B={N_PERM}, seed={SEED}")
deg_df, deg_diag, deg_fb, deg_bins = run_matched_null(degree, "degree_matched")
print(f"[5] strength-matched null : B={N_PERM}, seed={SEED}")
str_df, str_diag, str_fb, str_bins = run_matched_null(strength, "strength_matched")
print(f"[6] size-matched null (original rule, reproduced at B={N_PERM})")
size_df = run_size_matched_null()

for d in (deg_df, str_df, size_df):
    d["empirical_p_bh_fdr"] = bh(d["empirical_p_raw"].values)          # family = 12 modules
    d["pair_empirical_p_bh_fdr"] = bh(d["pair_empirical_p_raw"].values)
    d["bh_family_size"] = len(d)

order = ["module", "module_label", "null_model", "module_size", "observed_internal_edges",
         "observed_weighted_density", "null_mean", "null_sd", "null_median", "null_p2_5",
         "null_p97_5", "fold_enrichment", "empirical_p_raw", "empirical_p_bh_fdr",
         "observed_pair_density", "pair_null_mean", "pair_null_sd", "pair_null_median",
         "pair_null_p2_5", "pair_null_p97_5", "pair_fold_enrichment", "pair_empirical_p_raw",
         "pair_empirical_p_bh_fdr", "n_permutations", "random_seed", "n_strata_requested",
         "n_strata_effective", "n_fallback_merges", "bh_family_size"]
deg_df[[c for c in order if c in deg_df]].to_csv(
    os.path.join(OUT, "degree_matched_density_null_all_modules.tsv"), sep="\t", index=False)
str_df[[c for c in order if c in str_df]].to_csv(
    os.path.join(OUT, "strength_matched_density_null_all_modules.tsv"), sep="\t", index=False)
size_df.to_csv(os.path.join(OUT, "size_matched_null_reproduction_all_modules.tsv"), sep="\t", index=False)
deg_diag.to_csv(os.path.join(OUT, "degree_matching_diagnostics.tsv"), sep="\t", index=False)
str_diag.to_csv(os.path.join(OUT, "strength_matching_diagnostics.tsv"), sep="\t", index=False)

cmp = size_df[["module", "module_label", "module_size", "observed_weighted_density"]].copy()
for nm, d in [("size_matched", size_df), ("degree_matched", deg_df), ("strength_matched", str_df)]:
    s = d.set_index("module")
    cmp[f"{nm}_null_mean"] = cmp["module"].map(s["null_mean"])
    cmp[f"{nm}_fold"] = cmp["module"].map(s["fold_enrichment"])
    cmp[f"{nm}_p_raw"] = cmp["module"].map(s["empirical_p_raw"])
    cmp[f"{nm}_fdr"] = cmp["module"].map(s["empirical_p_bh_fdr"])
cmp.to_csv(os.path.join(OUT, "null_model_comparison_all_modules.tsv"), sep="\t", index=False)

# ============================================================
# 7. Manifest
# ============================================================
DEG_TOL, STR_TOL = 0.10, 0.10   # |relative difference| threshold for "matching reliable"
deg_bad = deg_diag.loc[deg_diag["rel_diff_mean_degree"].abs() > DEG_TOL, "module"].tolist()
str_bad = str_diag.loc[str_diag["rel_diff_mean_strength"].abs() > STR_TOL, "module"].tolist()

manifest = {
    "generated": datetime.datetime.now().astimezone().isoformat(timespec="seconds"),
    "task": "BIB-26-1116 Reviewer 2 Minor Comment 10 — degree-/strength-matched null for module topology enrichment",
    "manuscript_modified": False,
    "response_letter_modified": False,
    "module_discovery_rerun": False,
    "modules_redefined": False,
    "modules_reselected": False,
    "benchmark_driven_parameter_tuning": False,
    "analysis_type": "topology-matched network characterization of the reconstructed DEWR graph",
    "independent_external_validation": False,
    "concern_2_consistency_statement": (
        "This is a topology-matched network-characterization analysis on the reconstructed DEWR "
        "graph, not an independent external validation."),
    "frozen_network": {
        "path": EDGE_FILE, "sha256": sha256(EDGE_FILE),
        "n_nodes": int(N), "n_edges": int(G.number_of_edges()),
        "weight_column": weight_col, "undirected": True,
        "self_loops": "excluded (gene1 == gene2 rows dropped, as in the original script)",
        "duplicate_pairs": "collapsed to one undirected edge keeping the maximum weight (original rule)",
    },
    "frozen_module_membership": {
        "path": FROZEN, "sha256": sha256(FROZEN),
        "method": "A6_full_kmad", "leiden_resolution": 1.5, "partition_seed": 42,
        "n_modules": len(module_ids), "n_assigned_genes": int(sum(len(v) for v in modules.values())),
        "genes_absent_from_network": 0,
        "modules_analysed": "all 12 retained modules (not only the 5 representative modules)",
    },
    "original_metric_audit": {
        "original_script": ORIG_SCRIPT, "original_script_sha256": sha256(ORIG_SCRIPT),
        "historical_results": HIST_PERM, "historical_results_sha256": sha256(HIST_PERM),
        "primary_metric_in_manuscript": "WeightedDensity",
        "pair_density_formula": "D_pair(M) = 2 * E_M / (|M| * (|M| - 1))",
        "weighted_density_formula": ("D_w(M) = 2 * sum(internal edge weights) / (|M| * (|M| - 1)) "
                                     "= sum of internal edge weights / number of possible undirected pairs"),
        "original_null": "size-matched only; random.sample(sorted(G.nodes()), |M|) without replacement",
        "original_background": "all nodes of the reconstructed DEWR network (195 nodes)",
        "original_n_permutations": 1000, "original_seed": 42,
        "original_empirical_p": "(1 + #(null >= observed)) / (1 + B), one-sided",
        "original_modules_covered": 5,
        "reproduction": {
            "internal_edge_counts_exact": edges_exact,
            "max_abs_diff_weighted_density": max_wd_diff,
            "max_abs_diff_pair_density": max_pd_diff,
            "reproduced": bool(edges_exact and max_wd_diff < 1e-12 and max_pd_diff < 1e-12),
        },
    },
    "degree_definition": "degree_i = number of distinct undirected neighbours in the frozen DEWR graph (self-loops excluded)",
    "strength_definition": "strength_i = sum_j w_ij over incident edges, w = W_final",
    "matching_algorithm": {
        "type": "size-preserving, stratified quantile-bin composition matching",
        "eligible_universe": "all 195 nodes of the frozen DEWR network (identical to the original background)",
        "binning": (f"{N_QUANTILE_BINS} quantile strata of the matching statistic over the eligible "
                    "universe; tied quantile edges are collapsed, so the effective number of strata "
                    "can be smaller on a heavily tied statistic"),
        "n_strata_effective_degree": int(deg_bins),
        "n_strata_effective_strength": int(str_bins),
        "per_permutation_rule": ("for each stratum, draw without replacement exactly the number of "
                                 "nodes the observed module contributes to that stratum; the union "
                                 "reproduces the module size and its stratum composition exactly"),
        "sampling": "without replacement within each random set",
        "fallback_rule": ("if a stratum cannot supply the required count, it is merged with the "
                          "nearest adjacent stratum by bin index and the event is logged in this "
                          "manifest; never applied silently"),
        "fallback_events_degree": deg_fb,
        "fallback_events_strength": str_fb,
        "n_bins_chosen_a_priori": True,
        "n_bins_selection_note": ("10 quantile strata fixed before any null density was computed; "
                                  "feasibility for all 12 modules was checked on the degree/strength "
                                  "distributions only, never on density or P values"),
    },
    "permutations": N_PERM,
    "random_seed": SEED,
    "rng": ("numpy.random.RandomState(42) (legacy Mersenne-Twister, required by the pinned numpy "
            "1.16.6), one stream per null model, modules consumed in ascending "
            "module-id order; fully deterministic"),
    "empirical_p_formula": "P = (1 + #(null_density >= observed_density)) / (B + 1), one-sided, B = 10000",
    "p_floor": 1.0 / (N_PERM + 1),
    "bh_testing_family": {
        "definition": "all 12 frozen modules",
        "families": ["degree_matched (12 modules)", "strength_matched (12 modules)",
                     "size_matched_only reproduction (12 modules)"],
        "note": "degree-matched and strength-matched are corrected as independent 12-test families",
    },
    "primary_vs_sensitivity": {
        "primary": "degree-matched null, WeightedDensity (the manuscript's primary density metric)",
        "complementary_sensitivity": "strength-matched null, WeightedDensity",
        "supplementary_metric": "unweighted pair density under both nulls",
        "reference": "size-matched-only null reproduced at B=10000 for like-for-like comparison",
        "selection_rule": "primary fixed a priori; NOT chosen on the basis of which null gave better results",
    },
    "matching_quality": {
        "criterion": "|observed module mean - mean of random-set means| / observed module mean <= 0.10",
        "degree_modules_failing": deg_bad,
        "strength_modules_failing": str_bad,
        "max_abs_rel_diff_degree": float(deg_diag["rel_diff_mean_degree"].abs().max()),
        "max_abs_rel_diff_strength": float(str_diag["rel_diff_mean_strength"].abs().max()),
    },
    "outputs": sorted(os.listdir(OUT)),
    "null_distributions": "null_distributions/<null_model>_<module>.npz (float32 weighted_density, pair_density)",
    "software": {
        "python": platform.python_version(), "numpy": np.__version__,
        "pandas": pd.__version__, "networkx": nx.__version__, "platform": platform.platform(),
    },
}
with open(os.path.join(OUT, "density_null_manifest.json"), "w", encoding="utf-8") as f:
    json.dump(manifest, f, indent=2, ensure_ascii=False)

pd.set_option("display.width", 250)
show = ["module_label", "module_size", "observed_weighted_density", "null_mean", "null_sd",
        "fold_enrichment", "empirical_p_raw", "empirical_p_bh_fdr"]
print("\n=== DEGREE-MATCHED (primary) ===")
print(deg_df[show].to_string(index=False))
print("\n=== STRENGTH-MATCHED (sensitivity) ===")
print(str_df[show].to_string(index=False))
print("\n=== SIZE-MATCHED ONLY (original rule, B=10000) ===")
print(size_df[show].to_string(index=False))
print("\n=== matching diagnostics (degree) max |rel diff| = %.4f ; failing: %s"
      % (deg_diag["rel_diff_mean_degree"].abs().max(), deg_bad or "none"))
print("=== matching diagnostics (strength) max |rel diff| = %.4f ; failing: %s"
      % (str_diag["rel_diff_mean_strength"].abs().max(), str_bad or "none"))
print("=== fallback merges: degree=%d strength=%d" % (len(deg_fb), len(str_fb)))
print("\nDone ->", OUT)
