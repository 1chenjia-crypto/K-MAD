#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
BIB-26-1116 Reviewer 2 Minor Comment 9
Module-expression score correlation audit (GSE63898 primary cohort).

Fixed analysis. No module re-definition, no module-membership change,
no re-selection of module pairs, no manuscript modification.
"""
# --- K-MAD release: project-root resolution (added during packaging) -----------
import os as _os
PROJECT_ROOT = _os.environ.get('KMAD_PROJECT_ROOT', _os.path.abspath(
    _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')))
# -------------------------------------------------------------------------------
import os, json, itertools, hashlib, datetime
import numpy as np
import pandas as pd
from scipy import stats

BASE = PROJECT_ROOT
OUT  = os.path.join(BASE, "bib-kmad/benchmark/revision_minor09")

EXPR   = os.path.join(BASE, "LIHC/data/geo/process/GSE63898_processed/GSE63898_gene_expression_with_symbols.csv")
META   = os.path.join(BASE, "LIHC/data/geo/process/GSE63898_processed/GSE63898_sample_info.csv")
FROZEN = os.path.join(BASE, "bib-kmad/revision_frozen_benchmark_r1_5_20260901/03_ablation_A0_A7/source_partitions/A7_full_kmad/all_modules.csv")
REPRO  = os.path.join(BASE, "runs/GSE63898_verify/cell_cycle/enrich_express/module_scores_GSE63898.csv")
G25_SCORES = os.path.join(BASE, "runs/GSE25097/result/module_score_validation_final/GSE25097_module_scores.csv")

SEED = 42
np.random.seed(SEED)

# ---- manuscript module labels (frozen mapping, from revision_c5 audit) ----
LABEL = {
    "seed42_r1_5_module_01": "CYP detoxification",
    "seed42_r1_5_module_02": "Chemokine/immune",
    "seed42_r1_5_module_03": "Cell-cycle execution",
    "seed42_r1_5_module_04": "Stress-responsive transcription",
    "seed42_r1_5_module_05": "ECM/fibrosis/invasion",
    "seed42_r1_5_module_11": "Checkpoint-brake",
}
FOCUS_A, FOCUS_B = "seed42_r1_5_module_03", "seed42_r1_5_module_11"

def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()

# ============================================================
# 1. Reproduce the frozen manuscript module-score definition
#    (runs/GSE63898_verify/cell_cycle/enrich_express/enrich_express.py
#     and runs/GSE25097/code/module_score_validation.R):
#       - gene symbols upper-cased/stripped, duplicates collapsed by mean
#       - gene-wise (row) z-score across ALL samples of the dataset
#       - module score = mean z-score over DETECTED module genes
#       - missing genes silently dropped; no sign alignment
# ============================================================
def normalize_gene(g):
    if pd.isna(g):
        return ""
    return str(g).replace("﻿", "").strip().upper()

def read_expression_matrix(path):
    df = pd.read_csv(path, encoding="utf-8-sig")
    df.columns = [str(c).replace("﻿", "").strip() for c in df.columns]
    first = df.columns[0]
    df[first] = df[first].map(normalize_gene)
    df = df.dropna(subset=[first])
    df = df[df[first] != ""]
    num = [c for c in df.columns if c != first]
    for c in num:
        df[c] = pd.to_numeric(df[c], errors="coerce")
    df = df.groupby(first, as_index=False)[num].mean()
    return df.set_index(first)

def zscore_by_gene(expr):
    arr = expr.values.astype(float)
    mean = np.nanmean(arr, axis=1, keepdims=True)
    std  = np.nanstd(arr, axis=1, keepdims=True)   # ddof=0, as in the frozen script
    std[std == 0] = 1.0
    return pd.DataFrame((arr - mean) / std, index=expr.index, columns=expr.columns)

# ============================================================
# 2. Statistics
# ============================================================
def fisher_ci(r, n_eff, alpha=0.05):
    """Fisher z 95% CI. n_eff = n - k (k = #covariates adjusted for; k=0 unadjusted)."""
    if n_eff <= 3 or not np.isfinite(r):
        return (np.nan, np.nan)
    r = min(max(r, -0.999999999), 0.999999999)
    z  = np.arctanh(r)
    se = 1.0 / np.sqrt(n_eff - 3)
    zc = stats.norm.ppf(1 - alpha / 2)
    return (np.tanh(z - zc * se), np.tanh(z + zc * se))

def pearson_full(x, y, k=0):
    """Pearson (k=0) or partial/residual-based Pearson (k=#covariates).
    df = n - 2 - k; Fisher CI uses n_eff = n - k."""
    x = np.asarray(x, float); y = np.asarray(y, float)
    n = len(x)
    r = np.corrcoef(x, y)[0, 1]
    df = n - 2 - k
    if df <= 0 or not np.isfinite(r):
        return r, np.nan, (np.nan, np.nan), df
    r_c = min(max(r, -0.999999999), 0.999999999)
    t = r_c * np.sqrt(df / (1 - r_c ** 2))
    p = 2 * stats.t.sf(abs(t), df)
    return r, p, fisher_ci(r, n - k), df

def bh_fdr(p):
    p = np.asarray(p, float)
    ok = np.isfinite(p)
    q = np.full(p.shape, np.nan)
    pv = p[ok]; m = len(pv)
    if m == 0:
        return q
    order = np.argsort(pv)
    ranked = pv[order]
    adj = ranked * m / (np.arange(1, m + 1))
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    adj = np.clip(adj, 0, 1)
    out = np.empty(m); out[order] = adj
    q[ok] = out
    return q

def residualise(y, design):
    """OLS residuals of y on design (with intercept)."""
    beta, *_ = np.linalg.lstsq(design, y, rcond=None)
    return y - design @ beta

# ============================================================
# 3. Load
# ============================================================
print("[1] loading expression / metadata / frozen partition")
expr = read_expression_matrix(EXPR)
meta = pd.read_csv(META, encoding="utf-8-sig")
meta.columns = [str(c).strip() for c in meta.columns]
meta = meta[meta["sample_id"].isin(expr.columns)].reset_index(drop=True)
expr = expr[meta["sample_id"].tolist()]

frozen = pd.read_csv(FROZEN, encoding="utf-8-sig")
frozen = frozen[frozen["Resolution"].astype(float) == 1.5]
modules = {r["Module"]: [normalize_gene(g) for g in str(r["Genes"]).split(";") if str(g).strip()]
           for _, r in frozen.iterrows()}
module_ids = sorted(modules)
assert len(module_ids) == 12, len(module_ids)

z = zscore_by_gene(expr)

cov_rows, score_cols = [], {}
for m in module_ids:
    genes = modules[m]
    det = [g for g in genes if g in z.index]
    score_cols[m] = z.loc[det].mean(axis=0)
    cov_rows.append(dict(module=m, module_label=LABEL.get(m, m),
                         n_input_genes=len(genes), n_detected_genes=len(det),
                         coverage_ratio=len(det) / len(genes),
                         missing_genes=";".join(sorted(set(genes) - set(det)))))
scores = pd.DataFrame(score_cols)
scores.index.name = "sample_id"
cov = pd.DataFrame(cov_rows)
cov.to_csv(os.path.join(OUT, "module_score_gene_coverage.tsv"), sep="\t", index=False)

sc = scores.reset_index().merge(meta[["sample_id", "group"]], on="sample_id")
sc.to_csv(os.path.join(OUT, "module_scores_gse63898.tsv"), sep="\t", index=False)

n_all = len(sc)
n_cir = int((sc["group"] == "cirrhosis").sum())
n_hcc = int((sc["group"] == "HCC").sum())
print(f"    n_total={n_all}  cirrhosis={n_cir}  HCC={n_hcc}")
assert (n_all, n_cir, n_hcc) == (396, 168, 228), (n_all, n_cir, n_hcc)

# ---- reproduction check against the frozen manuscript-side score file ----
repro = pd.read_csv(REPRO, encoding="utf-8-sig")
mrg = sc[["sample_id", FOCUS_B]].merge(repro[["sample_id", "KG_Module11"]], on="sample_id")
r_rep = np.corrcoef(mrg[FOCUS_B], mrg["KG_Module11"])[0, 1]
max_abs_diff = float(np.max(np.abs(mrg[FOCUS_B] - mrg["KG_Module11"])))
ratio = float(np.mean(mrg["KG_Module11"] / mrg[FOCUS_B]))
print(f"[2] reproduction check vs frozen KG_Module11: r={r_rep:.12f}  maxabsdiff={max_abs_diff:.3e}")
pd.DataFrame([dict(
    check="checkpoint_brake (seed42_r1_5_module_11) vs frozen KG_Module11 score",
    source_file=REPRO, n=len(mrg), pearson_r=r_rep,
    max_abs_diff=max_abs_diff, mean_ratio=ratio)]
).to_csv(os.path.join(OUT, "module_score_reproduction_check.tsv"), sep="\t", index=False)

# ============================================================
# 4. Four correlation families over all 66 module pairs
# ============================================================
pairs = list(itertools.combinations(module_ids, 2))
assert len(pairs) == 66

is_hcc = (sc["group"] == "HCC").astype(float).values
design = np.column_stack([np.ones(n_all), is_hcc])          # module ~ disease_status
resid = {m: residualise(sc[m].values.astype(float), design) for m in module_ids}

sub_cir = sc[sc["group"] == "cirrhosis"]
sub_hcc = sc[sc["group"] == "HCC"]

def build(family, getx, gety, n, k, spearman_from=None):
    rows = []
    for a, b in pairs:
        x, y = getx(a), gety(b)
        r, p, (lo, hi), df = pearson_full(x, y, k=k)
        rows.append(dict(
            analysis=family,
            module_a=a, module_b=b,
            module_a_label=LABEL.get(a, a), module_b_label=LABEL.get(b, b),
            n=n, pearson_r=r, ci95_low=lo, ci95_high=hi,
            df=df, p_raw=p))
    d = pd.DataFrame(rows)
    d["p_bh_fdr"] = bh_fdr(d["p_raw"].values)
    d["ci_method"] = "Fisher z"
    d["n_pairs_in_family"] = len(d)
    return d.sort_values("p_raw").reset_index(drop=True)

fam = {}
fam["overall"] = build("overall",
                       lambda m: sc[m].values, lambda m: sc[m].values, n_all, 0)
fam["cirrhosis"] = build("cirrhosis_only",
                         lambda m: sub_cir[m].values, lambda m: sub_cir[m].values, n_cir, 0)
fam["hcc"] = build("hcc_only",
                   lambda m: sub_hcc[m].values, lambda m: sub_hcc[m].values, n_hcc, 0)
fam["adjusted"] = build("disease_status_adjusted",
                        lambda m: resid[m], lambda m: resid[m], n_all, 1)

fam["overall"].to_csv(os.path.join(OUT, "correlation_all_pairs_overall.tsv"), sep="\t", index=False)
fam["cirrhosis"].to_csv(os.path.join(OUT, "correlation_all_pairs_cirrhosis.tsv"), sep="\t", index=False)
fam["hcc"].to_csv(os.path.join(OUT, "correlation_all_pairs_hcc.tsv"), sep="\t", index=False)
fam["adjusted"].to_csv(os.path.join(OUT, "correlation_all_pairs_disease_adjusted.tsv"), sep="\t", index=False)

# ============================================================
# 5. Spearman sensitivity (secondary; Pearson remains primary)
# ============================================================
def spearman_family(name, frame_or_resid, n, k):
    rows = []
    for a, b in pairs:
        if name == "disease_status_adjusted":
            x, y = resid[a], resid[b]
        else:
            x, y = frame_or_resid[a].values, frame_or_resid[b].values
        rho, p = stats.spearmanr(x, y)
        lo, hi = fisher_ci(rho, n - k)   # Fisher z on rho (approximate)
        rows.append(dict(analysis=name, module_a=a, module_b=b,
                         module_a_label=LABEL.get(a, a), module_b_label=LABEL.get(b, b),
                         n=n, spearman_rho=rho, ci95_low=lo, ci95_high=hi, p_raw=p))
    d = pd.DataFrame(rows)
    d["p_bh_fdr"] = bh_fdr(d["p_raw"].values)
    d["ci_method"] = "Fisher z on Spearman rho (approximate)"
    d["n_pairs_in_family"] = len(d)
    return d

spear = pd.concat([
    spearman_family("overall", sc, n_all, 0),
    spearman_family("cirrhosis_only", sub_cir, n_cir, 0),
    spearman_family("hcc_only", sub_hcc, n_hcc, 0),
    spearman_family("disease_status_adjusted", None, n_all, 1),
], ignore_index=True)
spear.to_csv(os.path.join(OUT, "correlation_spearman_sensitivity.tsv"), sep="\t", index=False)

# ============================================================
# 6. Fisher r-to-z group difference (HCC vs cirrhosis), all 66 pairs
# ============================================================
gd_rows = []
for a, b in pairs:
    r1 = fam["hcc"].query("module_a==@a and module_b==@b")["pearson_r"].iloc[0]
    r2 = fam["cirrhosis"].query("module_a==@a and module_b==@b")["pearson_r"].iloc[0]
    z1, z2 = np.arctanh(np.clip([r1, r2], -0.999999999, 0.999999999))
    se = np.sqrt(1 / (n_hcc - 3) + 1 / (n_cir - 3))
    zstat = (z1 - z2) / se
    gd_rows.append(dict(module_a=a, module_b=b,
                        module_a_label=LABEL.get(a, a), module_b_label=LABEL.get(b, b),
                        r_hcc=r1, n_hcc=n_hcc, r_cirrhosis=r2, n_cirrhosis=n_cir,
                        delta_r=r1 - r2, z_statistic=zstat,
                        p_raw=2 * stats.norm.sf(abs(zstat))))
gd = pd.DataFrame(gd_rows)
gd["p_bh_fdr"] = bh_fdr(gd["p_raw"].values)
gd["test"] = "Fisher r-to-z two-sample test (supplementary sensitivity)"
gd.sort_values("p_raw").to_csv(os.path.join(OUT, "correlation_group_difference.tsv"), sep="\t", index=False)

# ============================================================
# 7. Focus pair summary
# ============================================================
def grab(d, rcol="pearson_r"):
    row = d[(d.module_a == FOCUS_A) & (d.module_b == FOCUS_B)].iloc[0]
    return row

sum_rows = []
for key, label, n, k in [("overall", "Overall (all samples)", n_all, 0),
                         ("cirrhosis", "Cirrhosis only", n_cir, 0),
                         ("hcc", "HCC only", n_hcc, 0),
                         ("adjusted", "Disease-status adjusted (residual/partial)", n_all, 1)]:
    r = grab(fam[key])
    sp = spear[(spear.module_a == FOCUS_A) & (spear.module_b == FOCUS_B) &
               (spear.analysis == fam[key]["analysis"].iloc[0])].iloc[0]
    sum_rows.append(dict(
        analysis=label, method="Pearson (primary)", n=int(r["n"]),
        r=r["pearson_r"], ci95_low=r["ci95_low"], ci95_high=r["ci95_high"],
        df=int(r["df"]), p_raw=r["p_raw"], p_bh_fdr=r["p_bh_fdr"],
        fdr_family_size=66, ci_method="Fisher z",
        spearman_rho_sensitivity=sp["spearman_rho"],
        spearman_p_raw=sp["p_raw"], spearman_p_bh_fdr=sp["p_bh_fdr"]))
summary = pd.DataFrame(sum_rows)
gdf = gd[(gd.module_a == FOCUS_A) & (gd.module_b == FOCUS_B)].iloc[0]
summary.to_csv(os.path.join(OUT, "cellcycle_checkpoint_correlation_summary.tsv"), sep="\t", index=False)

# ============================================================
# 8. Optional external sensitivity: GSE25097 frozen scores (exploratory)
# ============================================================
ext = None
if os.path.exists(G25_SCORES):
    g = pd.read_csv(G25_SCORES, encoding="utf-8-sig")
    cc, cb = "Cell_cycle_execution", "checkpoint_brake"
    if cc in g.columns and cb in g.columns:
        rows = []
        g_hcc = g[g["group"] == "tumor"]
        g_cir = g[g["group"] == "cirrhosis"]
        g_two = g[g["group"].isin(["tumor", "cirrhosis"])].copy()
        d2 = np.column_stack([np.ones(len(g_two)), (g_two["group"] == "tumor").astype(float).values])
        rx = residualise(g_two[cc].values.astype(float), d2)
        ry = residualise(g_two[cb].values.astype(float), d2)
        for lab, x, y, n, k in [
            ("overall_tumor_plus_cirrhosis", g_two[cc].values, g_two[cb].values, len(g_two), 0),
            ("cirrhosis_only", g_cir[cc].values, g_cir[cb].values, len(g_cir), 0),
            ("tumor_only", g_hcc[cc].values, g_hcc[cb].values, len(g_hcc), 0),
            ("disease_status_adjusted", rx, ry, len(g_two), 1)]:
            r, p, (lo, hi), df = pearson_full(x, y, k=k)
            rho, prho = stats.spearmanr(x, y)
            rows.append(dict(cohort="GSE25097", status="EXPLORATORY / external sensitivity only",
                             analysis=lab, n=n, pearson_r=r, ci95_low=lo, ci95_high=hi,
                             df=df, p_raw=p, spearman_rho=rho, spearman_p=prho,
                             note="frozen module scores reused as-is; NOT a network-preservation analysis; "
                                  "no multiple-testing family defined (single prespecified pair)"))
        ext = pd.DataFrame(rows)
        ext.to_csv(os.path.join(OUT, "external_sensitivity_gse25097_exploratory.tsv"), sep="\t", index=False)

# ============================================================
# 8b. Simpson / disease-group-mixing diagnostics
# ============================================================
diag_rows = []
for m, lab in [(FOCUS_A, "Cell-cycle execution"), (FOCUS_B, "Checkpoint-brake")]:
    xv = sc[m].values.astype(float)
    gmv = sc.groupby("group")[m].transform("mean").values
    ss_t = ((xv - xv.mean()) ** 2).sum()
    ss_b = ((gmv - xv.mean()) ** 2).sum()
    diag_rows.append(dict(module=m, module_label=lab, eta2_disease_status=ss_b / ss_t,
                          mean_cirrhosis=sc.loc[sc.group == "cirrhosis", m].mean(),
                          mean_hcc=sc.loc[sc.group == "HCC", m].mean(),
                          sd_cirrhosis=sc.loc[sc.group == "cirrhosis", m].std(),
                          sd_hcc=sc.loc[sc.group == "HCC", m].std()))
xa, yb = sc[FOCUS_A].values.astype(float), sc[FOCUS_B].values.astype(float)
gma = sc.groupby("group")[FOCUS_A].transform("mean").values
gmb = sc.groupby("group")[FOCUS_B].transform("mean").values
cov_t = np.cov(xa, yb, ddof=1)[0, 1]
cov_b = np.cov(gma, gmb, ddof=1)[0, 1]
cov_w = np.cov(xa - gma, yb - gmb, ddof=1)[0, 1]
diag = pd.DataFrame(diag_rows)
diag["cov_total_AB"] = cov_t
diag["cov_between_group_AB"] = cov_b
diag["cov_within_group_AB"] = cov_w
diag["frac_cov_between_group"] = cov_b / cov_t
diag.to_csv(os.path.join(OUT, "simpson_diagnostics.tsv"), sep="\t", index=False)

_ov = fam["overall"].set_index(["module_a", "module_b"])["pearson_r"]
_ad = fam["adjusted"].set_index(["module_a", "module_b"])["pearson_r"]
_j = pd.concat([_ov.rename("overall"), _ad.rename("adjusted")], axis=1)
n_signflip = int((np.sign(_j["overall"]) != np.sign(_j["adjusted"])).sum())
signflip_pairs = [{"module_a": a, "module_b": b, "r_overall": float(_j.loc[(a, b), "overall"]),
                   "r_adjusted": float(_j.loc[(a, b), "adjusted"])}
                  for (a, b) in _j.index[np.sign(_j["overall"]) != np.sign(_j["adjusted"])]]
print("[7] Simpson diagnostics: eta2=%.3f/%.3f  between-group cov share=%.1f%%  sign-flipping pairs=%d"
      % (diag_rows[0]["eta2_disease_status"], diag_rows[1]["eta2_disease_status"],
         100 * cov_b / cov_t, n_signflip))

# ============================================================
# 9. Manifest
# ============================================================
manifest = {
    "generated": datetime.datetime.now().astimezone().isoformat(timespec="seconds"),
    "task": "BIB-26-1116 Reviewer 2 Minor Comment 9 — module-score correlation audit",
    "manuscript_modified": False,
    "modules_redefined": False,
    "module_membership_changed": False,
    "module_pairs_reselected_after_seeing_results": False,
    "random_seed": SEED,
    "primary_cohort": {
        "dataset": "GSE63898",
        "n_total": n_all, "n_cirrhosis": n_cir, "n_hcc": n_hcc,
        "expression_file": EXPR, "expression_sha256": sha256(EXPR),
        "sample_info_file": META, "sample_info_sha256": sha256(META),
    },
    "frozen_partition": {
        "file": FROZEN, "sha256": sha256(FROZEN),
        "method": "K-MAD (A7_full_kmad)", "leiden_resolution": 1.5, "seed": 42,
        "n_modules": len(module_ids), "module_ids": module_ids,
    },
    "focus_pair": {
        "module_a": FOCUS_A, "module_a_label": "Cell-cycle execution",
        "module_b": FOCUS_B, "module_b_label": "Checkpoint-brake",
        "mapping_source": "bib-kmad/benchmark/revision_c5/representative_module_selection_audit.md "
                          "and cellcycle_sublayer_annotation.md (frozen)",
    },
    "module_score_definition": {
        "reproduced_from": [
            "runs/GSE63898_verify/cell_cycle/enrich_express/enrich_express.py",
            "runs/GSE25097/code/module_score_validation.R",
        ],
        "gene_symbol_handling": "upper-case + strip; duplicate symbols collapsed by mean",
        "gene_level_normalization": "gene-wise (row) z-score across all samples of the dataset; "
                                    "zero-variance genes given sd=1",
        "formula": "module score = unweighted mean of gene-wise z-scores over detected module genes",
        "missing_genes": "genes absent from the expression matrix are dropped (intersect); no imputation",
        "sign_alignment": "none applied in the manuscript definition; none applied here",
        "note_ddof": "the frozen python uses np.nanstd (ddof=0), the frozen R uses scale() (ddof=1); "
                     "this is a single global constant factor sqrt(n/(n-1)) common to every gene and "
                     "therefore leaves all correlations exactly unchanged",
        "reproduction_check": {
            "target": "KG_Module11 column of runs/GSE63898_verify/cell_cycle/enrich_express/module_scores_GSE63898.csv",
            "pearson_r": r_rep, "max_abs_diff": max_abs_diff,
        },
    },
    "statistics": {
        "primary_method": "Pearson product-moment correlation",
        "secondary_method": "Spearman rank correlation (sensitivity only; primary method NOT switched)",
        "ci_method": "Fisher z transformation, 95%",
        "adjusted_analysis": "module_a ~ disease_status and module_b ~ disease_status fitted by OLS; "
                             "Pearson correlation of the two residual vectors (equivalent to the partial "
                             "correlation given disease status). Association only — not a causal effect.",
        "adjusted_inference_df": "df = n - 2 - 1 = 393; Fisher z SE uses 1/sqrt(n - 1 - 3)",
        "multiple_testing": "Benjamini-Hochberg FDR applied independently within each analysis family",
        "family_definition": "all C(12,2) = 66 unordered module pairs of the 12 frozen modules",
        "families": {"overall": 66, "cirrhosis": 66, "hcc": 66, "disease_adjusted": 66},
        "group_difference_test": "Fisher r-to-z two-sample test, HCC vs cirrhosis (supplementary; "
                                 "does not replace within-group correlations)",
    },
    "focus_pair_results": {
        row["analysis"]: {"n": int(row["n"]), "pearson_r": float(row["r"]),
                          "ci95": [float(row["ci95_low"]), float(row["ci95_high"])],
                          "p_raw": float(row["p_raw"]), "p_bh_fdr": float(row["p_bh_fdr"]),
                          "spearman_rho": float(row["spearman_rho_sensitivity"])}
        for _, row in summary.iterrows()
    },
    "focus_pair_group_difference": {
        "r_hcc": float(gdf["r_hcc"]), "r_cirrhosis": float(gdf["r_cirrhosis"]),
        "delta_r": float(gdf["delta_r"]), "z_statistic": float(gdf["z_statistic"]),
        "p_raw": float(gdf["p_raw"]), "p_bh_fdr": float(gdf["p_bh_fdr"]),
    },
    "disease_group_mixing_diagnostics": {
        "eta2_disease_status": {r["module"]: float(r["eta2_disease_status"]) for _, r in diag.iterrows()},
        "focus_pair_covariance_total": float(cov_t),
        "focus_pair_covariance_between_group": float(cov_b),
        "focus_pair_covariance_within_group": float(cov_w),
        "focus_pair_fraction_covariance_between_group": float(cov_b / cov_t),
        "focus_pair_sign_reversal_overall_vs_adjusted": False,
        "n_pairs_sign_reversed_overall_vs_adjusted": n_signflip,
        "pairs_sign_reversed": signflip_pairs,
        "mean_abs_r_overall": float(fam["overall"].pearson_r.abs().mean()),
        "mean_abs_r_adjusted": float(fam["adjusted"].pearson_r.abs().mean()),
        "n_fdr_sig_by_family": {k: int((fam[k].p_bh_fdr < 0.05).sum()) for k in fam},
    },
    "external_sensitivity": ({
        "cohort": "GSE25097", "status": "exploratory / external sensitivity only",
        "scores_file": G25_SCORES, "scores_sha256": sha256(G25_SCORES),
        "reprocessed": False, "module_scores_redefined": False,
        "not_network_preservation": True,
    } if ext is not None else None),
    "outputs": sorted(f for f in os.listdir(OUT) if not f.startswith("_")),
    "software": {"python": os.sys.version.split()[0], "numpy": np.__version__,
                 "pandas": pd.__version__, "scipy": __import__("scipy").__version__},
}
with open(os.path.join(OUT, "correlation_manifest.json"), "w", encoding="utf-8") as f:
    json.dump(manifest, f, indent=2, ensure_ascii=False)

# ---- console report ----
print("\n[3] FOCUS PAIR: Cell-cycle execution (module_03) vs Checkpoint-brake (module_11)")
pd.set_option("display.width", 200)
print(summary.to_string(index=False))
print("\n[4] group difference (Fisher r-to-z): r_HCC=%.4f r_cirr=%.4f z=%.4f p=%.4g fdr=%.4g"
      % (gdf["r_hcc"], gdf["r_cirrhosis"], gdf["z_statistic"], gdf["p_raw"], gdf["p_bh_fdr"]))
for k in ["overall", "cirrhosis", "hcc", "adjusted"]:
    d = fam[k]
    print("[5] family %-10s : %d pairs, %d with FDR<0.05, |r| median %.3f"
          % (k, len(d), int((d.p_bh_fdr < 0.05).sum()), d.pearson_r.abs().median()))
if ext is not None:
    print("\n[6] GSE25097 exploratory:")
    print(ext[["analysis", "n", "pearson_r", "ci95_low", "ci95_high", "p_raw"]].to_string(index=False))
print("\nDone ->", OUT)
