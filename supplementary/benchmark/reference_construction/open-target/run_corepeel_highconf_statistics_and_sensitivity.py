#!/usr/bin/env python3
"""Statistical and sensitivity analyses for the Core&Peel-style high-confidence benchmark."""

from __future__ import annotations
# --- K-MAD release: project-root resolution (added during packaging) -----------
import os as _os
PROJECT_ROOT = _os.environ.get(
    'KMAD_PROJECT_ROOT',
    _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')))
# -------------------------------------------------------------------------------

import math
from pathlib import Path

import numpy as np
import pandas as pd

try:
    from scipy.stats import fisher_exact, norm
except Exception:  # pragma: no cover
    fisher_exact = None
    norm = None


BIB_ROOT = Path(PROJECT_ROOT + "/bib-kmad")
OT_DIR = BIB_ROOT / "benchmark-dataset" / "open-target"
BENCH_DIR = OT_DIR / "corepeel_highconf_local_tsv_benchmark"
REF_DIR = OT_DIR / "highconf_reference_audit_local_tsv"
OUT_DIR = OT_DIR / "corepeel_highconf_statistics_sensitivity"
DETAIL = BENCH_DIR / "corepeel_highconf_pathway_detail.tsv"
SUMMARY = BENCH_DIR / "corepeel_highconf_pathway_summary.tsv"
MODULE_SUMMARY = BENCH_DIR / "module_source_summary.tsv"
REACTOME_GMT = Path(PROJECT_ROOT + "/KMAP/resources/enrichment_db/Reactome_2022.gmt")

METHOD_ORDER = ["K-MAD", "Leiden", "Louvain", "MCODE", "MCL", "ClusterONE"]
PRIMARY_REFERENCE = "local_highconf_ge1_source"
PRIMARY_PATHWAY_MIN_GENES = 2
BOOTSTRAPS = 2000
RNG_SEED = 20260827


def norm_gene(value: object) -> str:
    if pd.isna(value):
        return ""
    return str(value).replace("\ufeff", "").strip().upper()


def write_tsv(df: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, sep="\t", index=False)


def wilson_ci(k: int, n: int, z: float = 1.959963984540054) -> tuple[float, float]:
    if n == 0:
        return (np.nan, np.nan)
    p = k / n
    denom = 1 + z * z / n
    center = (p + z * z / (2 * n)) / denom
    half = z * math.sqrt((p * (1 - p) + z * z / (4 * n)) / n) / denom
    return (max(0.0, center - half), min(1.0, center + half))


def two_proportion_z_test(k1: int, n1: int, k2: int, n2: int) -> tuple[float, float]:
    if min(n1, n2) == 0:
        return (np.nan, np.nan)
    pooled = (k1 + k2) / (n1 + n2)
    se = math.sqrt(pooled * (1 - pooled) * (1 / n1 + 1 / n2))
    if se == 0:
        return (np.nan, np.nan)
    z = (k1 / n1 - k2 / n2) / se
    if norm is not None:
        p = 2 * (1 - norm.cdf(abs(z)))
    else:
        p = math.erfc(abs(z) / math.sqrt(2))
    return (z, p)


def fisher_p(k1: int, n1: int, k2: int, n2: int) -> float:
    if min(n1, n2) == 0:
        return np.nan
    table = [[k1, n1 - k1], [k2, n2 - k2]]
    if fisher_exact is None:
        return np.nan
    return float(fisher_exact(table, alternative="two-sided").pvalue)


def bh_fdr(pvals: list[float]) -> list[float]:
    n = len(pvals)
    order = sorted(range(n), key=lambda i: math.inf if pd.isna(pvals[i]) else pvals[i])
    out = [np.nan] * n
    prev = 1.0
    for rank_from_end, idx in enumerate(reversed(order), start=1):
        rank = n - rank_from_end + 1
        p = 1.0 if pd.isna(pvals[idx]) else float(pvals[idx])
        val = min(prev, p * n / rank)
        out[idx] = min(1.0, val)
        prev = val
    return out


def load_reference(path: Path) -> set[str]:
    df = pd.read_csv(path, sep="\t", dtype=str)
    return {norm_gene(x) for x in df["symbol"].dropna() if norm_gene(x)}


def reactome_support_counts(refs: dict[tuple[str, str], set[str]]) -> pd.DataFrame:
    rows = []
    with REACTOME_GMT.open("r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3:
                continue
            term = parts[0]
            genes = {norm_gene(x) for x in parts[2:] if norm_gene(x)}
            row = {"reactome_term": term}
            for (reference, disease), ref_genes in refs.items():
                overlap = sorted(genes & ref_genes)
                row[f"{reference}__{disease}__support_count"] = len(overlap)
                row[f"{reference}__{disease}__support_genes"] = ";".join(overlap)
            rows.append(row)
    return pd.DataFrame(rows)


def build_primary_ci(summary: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for row in summary.to_dict("records"):
        n = int(row["n_significant_reactome_pathways"])
        k = int(row["n_disease_supported_pathways"])
        lo, hi = wilson_ci(k, n)
        rows.append({
            **row,
            "pathway_min_disease_genes": PRIMARY_PATHWAY_MIN_GENES,
            "wilson_95ci_low": lo,
            "wilson_95ci_high": hi,
        })
    return pd.DataFrame(rows)


def comparison_tests(ci_summary: pd.DataFrame) -> pd.DataFrame:
    rows = []
    kmad = ci_summary[ci_summary["method"].eq("K-MAD")]
    for disease in ["HCC", "Cirrhosis"]:
        krow = kmad[kmad["disease"].eq(disease)].iloc[0]
        k1 = int(krow["n_disease_supported_pathways"])
        n1 = int(krow["n_significant_reactome_pathways"])
        for method in METHOD_ORDER:
            if method == "K-MAD":
                continue
            brow = ci_summary[(ci_summary["method"].eq(method)) & (ci_summary["disease"].eq(disease))].iloc[0]
            k2 = int(brow["n_disease_supported_pathways"])
            n2 = int(brow["n_significant_reactome_pathways"])
            z, zp = two_proportion_z_test(k1, n1, k2, n2)
            fp = fisher_p(k1, n1, k2, n2)
            rows.append({
                "contrast": f"K-MAD_vs_{method}",
                "disease": disease,
                "K-MAD_supported": k1,
                "K-MAD_total": n1,
                "baseline": method,
                "baseline_supported": k2,
                "baseline_total": n2,
                "delta_fraction": k1 / n1 - k2 / n2,
                "two_proportion_z": z,
                "two_proportion_p": zp,
                "fisher_exact_p": fp,
                "note": "Treats significant pathways as independent; interpret together with bootstrap CI because pathways share genes/modules.",
            })
    out = pd.DataFrame(rows)
    out["two_proportion_FDR"] = bh_fdr(out["two_proportion_p"].tolist())
    out["fisher_exact_FDR"] = bh_fdr(out["fisher_exact_p"].tolist())
    return out


def bootstrap_modules(detail: pd.DataFrame, support_counts: pd.DataFrame) -> pd.DataFrame:
    rng = np.random.default_rng(RNG_SEED)
    compact = detail[["method", "module", "reactome_term", "hypergeom_p"]].merge(
        support_counts[[
            "reactome_term",
            f"{PRIMARY_REFERENCE}__HCC__support_count",
            f"{PRIMARY_REFERENCE}__Cirrhosis__support_count",
        ]],
        on="reactome_term",
        how="left",
    )
    rows = []
    for method in METHOD_ORDER:
        method_df = compact[compact["method"].eq(method)].copy()
        modules = np.array(sorted(method_df["module"].unique()))
        module_to_idx = {m: method_df.index[method_df["module"].eq(m)].to_numpy() for m in modules}
        observed = {}
        for disease in ["HCC", "Cirrhosis"]:
            observed[disease] = []
        for _ in range(BOOTSTRAPS):
            sampled = rng.choice(modules, size=len(modules), replace=True)
            idx = np.concatenate([module_to_idx[m] for m in sampled])
            boot = method_df.loc[idx, ["reactome_term", "hypergeom_p", f"{PRIMARY_REFERENCE}__HCC__support_count", f"{PRIMARY_REFERENCE}__Cirrhosis__support_count"]].copy()
            boot["reactome_FDR_bootstrap"] = bh_fdr(boot["hypergeom_p"].tolist())
            sig = boot[boot["reactome_FDR_bootstrap"] < 0.05]
            sig_terms = set(sig["reactome_term"])
            denom = len(sig_terms)
            for disease in ["HCC", "Cirrhosis"]:
                col = f"{PRIMARY_REFERENCE}__{disease}__support_count"
                supported = set(sig.loc[sig[col] >= PRIMARY_PATHWAY_MIN_GENES, "reactome_term"])
                observed[disease].append(len(supported) / denom if denom else np.nan)
        for disease in ["HCC", "Cirrhosis"]:
            vals = np.array(observed[disease], dtype=float)
            vals = vals[~np.isnan(vals)]
            rows.append({
                "method": method,
                "disease": disease,
                "bootstrap_unit": "modules_with_recomputed_BH_FDR",
                "n_bootstrap": BOOTSTRAPS,
                "bootstrap_mean": float(np.mean(vals)) if len(vals) else np.nan,
                "bootstrap_sd": float(np.std(vals, ddof=1)) if len(vals) > 1 else np.nan,
                "bootstrap_95ci_low": float(np.quantile(vals, 0.025)) if len(vals) else np.nan,
                "bootstrap_95ci_high": float(np.quantile(vals, 0.975)) if len(vals) else np.nan,
            })
    return pd.DataFrame(rows)


def characterization_table(ci_summary: pd.DataFrame, module_summary: pd.DataFrame, bootstrap: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for method in METHOD_ORDER:
        ms = module_summary[module_summary["method"].eq(method)].iloc[0].to_dict()
        for disease in ["HCC", "Cirrhosis"]:
            s = ci_summary[(ci_summary["method"].eq(method)) & (ci_summary["disease"].eq(disease))].iloc[0].to_dict()
            b = bootstrap[(bootstrap["method"].eq(method)) & (bootstrap["disease"].eq(disease))].iloc[0].to_dict()
            rows.append({
                "method": method,
                "disease": disease,
                "module_count": ms["number_of_modules"],
                "assigned_genes": ms["unique_genes_assigned"],
                "assigned_gene_fraction_of_605": ms["unique_genes_assigned"] / 605,
                "module_size_min": ms["module_size_min"],
                "module_size_Q1": ms["module_size_Q1"],
                "module_size_median": ms["module_size_median"],
                "module_size_Q3": ms["module_size_Q3"],
                "module_size_max": ms["module_size_max"],
                "significant_reactome_pathways": s["n_significant_reactome_pathways"],
                "disease_supported_pathways": s["n_disease_supported_pathways"],
                "supported_fraction": s["supported_fraction"],
                "wilson_95ci_low": s["wilson_95ci_low"],
                "wilson_95ci_high": s["wilson_95ci_high"],
                "module_bootstrap_mean": b["bootstrap_mean"],
                "module_bootstrap_sd": b["bootstrap_sd"],
                "module_bootstrap_95ci_low": b["bootstrap_95ci_low"],
                "module_bootstrap_95ci_high": b["bootstrap_95ci_high"],
            })
    return pd.DataFrame(rows)


def threshold_sensitivity(detail: pd.DataFrame, support_counts: pd.DataFrame) -> pd.DataFrame:
    compact = detail[["method", "reactome_term", "significant_reactome_pathway"]].merge(
        support_counts,
        on="reactome_term",
        how="left",
    )
    refs = ["local_highconf_ge1_source", "local_highconf_ge2_sources"]
    diseases = ["HCC", "Cirrhosis"]
    rows = []
    for reference in refs:
        for disease in diseases:
            count_col = f"{reference}__{disease}__support_count"
            for min_genes in [1, 2, 3]:
                for method in METHOD_ORDER:
                    sub = compact[(compact["method"].eq(method)) & compact["significant_reactome_pathway"]]
                    sig_terms = set(sub["reactome_term"])
                    supported = set(sub.loc[sub[count_col].fillna(0) >= min_genes, "reactome_term"])
                    denom = len(sig_terms)
                    rows.append({
                        "method": method,
                        "disease": disease,
                        "reference": reference,
                        "pathway_min_disease_genes": min_genes,
                        "n_significant_reactome_pathways": denom,
                        "n_disease_supported_pathways": len(supported),
                        "supported_fraction": len(supported) / denom if denom else np.nan,
                    })
    out = pd.DataFrame(rows)
    ranks = []
    for keys, sub in out.groupby(["disease", "reference", "pathway_min_disease_genes"], dropna=False):
        sub = sub.copy()
        sub["rank_supported_fraction_desc"] = sub["supported_fraction"].rank(ascending=False, method="min")
        ranks.append(sub)
    out = pd.concat(ranks, ignore_index=True)
    return out.sort_values(["reference", "pathway_min_disease_genes", "disease", "rank_supported_fraction_desc", "method"])


def granularity_correlations(characterization: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for disease, sub in characterization.groupby("disease"):
        for predictor in ["module_count", "assigned_genes", "module_size_median", "significant_reactome_pathways"]:
            x = pd.to_numeric(sub[predictor], errors="coerce")
            y = pd.to_numeric(sub["supported_fraction"], errors="coerce")
            rows.append({
                "disease": disease,
                "predictor": predictor,
                "pearson_r": float(x.corr(y, method="pearson")),
                "spearman_r": float(x.corr(y, method="spearman")),
                "n_methods": len(sub),
                "note": "Exploratory across six methods; use as granularity/confounding characterization, not formal causal evidence.",
            })
    return pd.DataFrame(rows)


def reviewer_gap_audit() -> pd.DataFrame:
    rows = [
        {
            "concern": "repeated_runs_across_random_seeds",
            "status": "not_available_as_frozen_outputs",
            "local_evidence": "Current frozen module benchmark uses seed 42 for Leiden/K-MAD ablation outputs; no multi-seed benchmark result directories were found for the six-method Open Targets run.",
            "recommended_handling": "Report current analysis as frozen-output benchmark; add a separate seed-robustness experiment if new runs are allowed.",
        },
        {
            "concern": "GAT_on_off_ablation",
            "status": "not_available_as_explicit_frozen_contrast",
            "local_evidence": "A0-A6 covers node-priority, topology-only DEWR, semantic-prior, topology+semantic without propagation, semantic propagation only, and full K-MAD; no explicit GAT on/off output was identified.",
            "recommended_handling": "Do not claim direct GAT ablation unless a dedicated frozen contrast is generated.",
        },
        {
            "concern": "MACP_feedback_on_off_ablation",
            "status": "not_available_as_explicit_frozen_contrast",
            "local_evidence": "No explicit feedback on/off or forced-trigger benchmark output was identified in the current result tree.",
            "recommended_handling": "Downgrade feedback to optional/proposed safeguard in the revision unless a dedicated triggered-feedback experiment is run.",
        },
    ]
    return pd.DataFrame(rows)


def main() -> int:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    detail = pd.read_csv(DETAIL, sep="\t")
    summary = pd.read_csv(SUMMARY, sep="\t")
    module_summary = pd.read_csv(MODULE_SUMMARY, sep="\t")

    refs = {
        ("local_highconf_ge1_source", "HCC"): load_reference(REF_DIR / "hcc_local_highconf_ge1_source_genes.tsv"),
        ("local_highconf_ge1_source", "Cirrhosis"): load_reference(REF_DIR / "cirrhosis_local_highconf_ge1_source_genes.tsv"),
        ("local_highconf_ge2_sources", "HCC"): load_reference(REF_DIR / "hcc_local_highconf_ge2_sources_genes.tsv"),
        ("local_highconf_ge2_sources", "Cirrhosis"): load_reference(REF_DIR / "cirrhosis_local_highconf_ge2_sources_genes.tsv"),
    }
    support_counts = reactome_support_counts(refs)

    ci_summary = build_primary_ci(summary)
    tests = comparison_tests(ci_summary)
    bootstrap = bootstrap_modules(detail, support_counts)
    characterization = characterization_table(ci_summary, module_summary, bootstrap)
    sensitivity = threshold_sensitivity(detail, support_counts)
    correlations = granularity_correlations(characterization)
    gaps = reviewer_gap_audit()

    write_tsv(support_counts, OUT_DIR / "reactome_highconf_support_counts_by_reference.tsv")
    write_tsv(ci_summary, OUT_DIR / "primary_supported_fraction_wilson_ci.tsv")
    write_tsv(tests, OUT_DIR / "kmad_vs_baseline_proportion_tests.tsv")
    write_tsv(bootstrap, OUT_DIR / "module_bootstrap_supported_fraction_ci.tsv")
    write_tsv(characterization, OUT_DIR / "method_characterization_with_uncertainty.tsv")
    write_tsv(sensitivity, OUT_DIR / "threshold_sensitivity_summary.tsv")
    write_tsv(correlations, OUT_DIR / "granularity_correlation_audit.tsv")
    write_tsv(gaps, OUT_DIR / "reviewer_requested_experiment_gap_audit.tsv")

    readme = "\n".join([
        "# Core&Peel-style benchmark statistics and sensitivity",
        "",
        "Adds uncertainty quantification and robustness checks to the frozen six-method benchmark.",
        f"Bootstrap iterations: {BOOTSTRAPS}",
        f"Bootstrap seed: {RNG_SEED}",
        "Primary reference: local_highconf_ge1_source",
        "Primary pathway support threshold: at least 2 disease genes per significant Reactome pathway.",
        "",
        "Notes:",
        "- Wilson and Fisher/two-proportion tests treat significant pathways as independent.",
        "- Module bootstrap resamples modules and recomputes BH FDR as a dependence-aware robustness check.",
        "- Multi-seed, GAT on/off, and feedback on/off are audited as unavailable unless new frozen runs are generated.",
    ])
    (OUT_DIR / "README.md").write_text(readme + "\n", encoding="utf-8")

    print("\nCore&Peel high-confidence statistics and sensitivity complete")
    print("\n1. Primary CI summary:")
    print(ci_summary.to_string(index=False))
    print("\n2. K-MAD vs baseline tests:")
    print(tests.to_string(index=False))
    print("\n3. Characterization with uncertainty:")
    print(characterization.to_string(index=False))
    print("\n4. Threshold sensitivity:")
    print(sensitivity.to_string(index=False))
    print("\n5. Reviewer-requested experiment gap audit:")
    print(gaps.to_string(index=False))
    print("\n6. Outputs:")
    for path in [
        OUT_DIR / "primary_supported_fraction_wilson_ci.tsv",
        OUT_DIR / "kmad_vs_baseline_proportion_tests.tsv",
        OUT_DIR / "module_bootstrap_supported_fraction_ci.tsv",
        OUT_DIR / "method_characterization_with_uncertainty.tsv",
        OUT_DIR / "threshold_sensitivity_summary.tsv",
        OUT_DIR / "granularity_correlation_audit.tsv",
        OUT_DIR / "reviewer_requested_experiment_gap_audit.tsv",
        OUT_DIR / "README.md",
    ]:
        print(f"   {path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
