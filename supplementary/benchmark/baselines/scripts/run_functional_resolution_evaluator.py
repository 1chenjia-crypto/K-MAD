#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""Functional-resolution evaluator for fixed HCC benchmark module collections.

The evaluator reuses the frozen enrichment output from hcc_benchmark_v1. It does
not rerun module discovery, tune parameters, or introduce new gene-set resources.
"""
# --- K-MAD release: project-root resolution (added during packaging) -----------
import os as _os
PROJECT_ROOT = _os.environ.get('KMAD_PROJECT_ROOT', _os.path.abspath(
    _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')))
# -------------------------------------------------------------------------------

import argparse
import hashlib
import json
import os
import re
from itertools import combinations

import numpy as np
import pandas as pd


ROOT = PROJECT_ROOT
BENCHMARK_DIR = os.path.join(ROOT, "bib-kmad", "new_baseline", "results", "hcc_benchmark_v1")
MODULE_METRICS = os.path.join(BENCHMARK_DIR, "benchmark_module_metrics.csv")
ENRICHMENT_DETAIL = os.path.join(BENCHMARK_DIR, "benchmark_enrichment_detail.csv")
OUTPUT_DIR = os.path.join(ROOT, "bib-kmad", "new_baseline", "results", "functional_resolution_v1")

STOPWORDS = {
    "GO",
    "R",
    "HSA",
    "WP",
    "HOMO",
    "SAPIENS",
    "REGULATION",
    "POSITIVE",
    "NEGATIVE",
    "PROCESS",
    "PATHWAY",
    "SIGNALING",
    "SIGNALLING",
    "RESPONSE",
    "MEDIATED",
    "ACTIVITY",
    "CELLULAR",
    "BIOLOGICAL",
}


def ensure_dir(path):
    os.makedirs(path, exist_ok=True)


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def tokenize_term(term):
    base = re.sub(r"\([^)]*\)", " ", str(term).upper())
    tokens = re.findall(r"[A-Z0-9]+", base)
    return set(t for t in tokens if len(t) >= 3 and t not in STOPWORDS)


def jaccard(a, b):
    a = set(a)
    b = set(b)
    if not a and not b:
        return np.nan
    return len(a & b) / len(a | b) if a | b else np.nan


def bh_adjust(p_values):
    p = np.asarray([1.0 if pd.isna(x) else float(x) for x in p_values], dtype=float)
    n = len(p)
    order = np.argsort(p)
    out = np.empty(n, dtype=float)
    prev = 1.0
    for rank in range(n, 0, -1):
        idx = order[rank - 1]
        val = min(prev, p[idx] * n / rank)
        out[idx] = val
        prev = val
    return out


def load_significant_terms(path, top_n, fdr_cutoff):
    detail = pd.read_csv(path)
    detail = detail[pd.to_numeric(detail["FDR"], errors="coerce").le(fdr_cutoff)].copy()
    detail["MinusLog10FDR"] = -np.log10(detail["FDR"].clip(lower=1e-300))
    detail = detail.sort_values(["Method", "Module", "FDR", "P_Value", "Term"])
    detail["Rank_In_Module"] = detail.groupby(["Method", "Module"]).cumcount() + 1
    top = detail[detail["Rank_In_Module"].le(top_n)].copy()
    top["Term_Key"] = top["Database"].astype(str) + "::" + top["Term"].astype(str)
    top["Term_Tokens"] = top["Term"].map(lambda x: ";".join(sorted(tokenize_term(x))))
    return top


def module_term_sets(top_terms):
    rows = []
    for (method, module), sub in top_terms.groupby(["Method", "Module"], sort=False):
        term_keys = set(sub["Term_Key"])
        token_sets = [set(str(x).split(";")) if str(x) else set() for x in sub["Term_Tokens"]]
        merged_tokens = set()
        for token_set in token_sets:
            merged_tokens |= token_set
        rows.append(
            {
                "Method": method,
                "Module": module,
                "Top_Significant_Terms": len(term_keys),
                "Term_Key_Set": term_keys,
                "Functional_Token_Set": merged_tokens,
                "Best_FDR": float(sub["FDR"].min()),
                "Best_Term": sub.sort_values(["FDR", "P_Value", "Term"]).iloc[0]["Term"],
            }
        )
    return pd.DataFrame(rows)


def pairwise_redundancy(module_terms):
    rows = []
    for method, sub in module_terms.groupby("Method", sort=False):
        records = sub.to_dict("records")
        for a, b in combinations(records, 2):
            term_j = jaccard(a["Term_Key_Set"], b["Term_Key_Set"])
            token_j = jaccard(a["Functional_Token_Set"], b["Functional_Token_Set"])
            rows.append(
                {
                    "Method": method,
                    "Module_A": a["Module"],
                    "Module_B": b["Module"],
                    "Term_Jaccard": term_j,
                    "Functional_Token_Jaccard": token_j,
                }
            )
    return pd.DataFrame(rows)


def summarize(module_metrics, top_terms, module_terms, pairs, top_n):
    summaries = []
    significant_modules = set(zip(module_terms["Method"], module_terms["Module"]))
    for method, metrics in module_metrics.groupby("Method", sort=False):
        valid_modules = metrics["Module"].nunique()
        terms = top_terms[top_terms["Method"].eq(method)]
        mt = module_terms[module_terms["Method"].eq(method)]
        pp = pairs[pairs["Method"].eq(method)] if len(pairs) else pd.DataFrame()
        unique_terms = terms["Term_Key"].nunique()
        total_top_terms = len(terms)
        unique_token_count = len(set().union(*mt["Functional_Token_Set"].tolist())) if len(mt) else 0
        nonredundant_ratio = unique_terms / total_top_terms if total_top_terms else np.nan
        if len(pp):
            median_term_j = float(pp["Term_Jaccard"].median())
            median_token_j = float(pp["Functional_Token_Jaccard"].median())
            high_redundancy_rate = float(pp["Functional_Token_Jaccard"].ge(0.5).mean())
        else:
            median_term_j = np.nan
            median_token_j = np.nan
            high_redundancy_rate = np.nan
        summaries.append(
            {
                "Method": method,
                "Num_Modules": valid_modules,
                "Num_Functional_Modules": len(significant_modules & set(zip(metrics["Method"], metrics["Module"]))),
                "Functional_Module_Rate": len(significant_modules & set(zip(metrics["Method"], metrics["Module"])))
                / valid_modules
                if valid_modules
                else np.nan,
                "Total_Top_Terms": total_top_terms,
                "Unique_Top_Terms": unique_terms,
                "Unique_Term_Ratio": nonredundant_ratio,
                "Unique_Functional_Tokens": unique_token_count,
                "Median_Module_Functional_Specificity": float(metrics["Functional_Specificity"].median()),
                "Median_TopTerm_MinusLog10FDR": float(terms["MinusLog10FDR"].median()) if len(terms) else np.nan,
                "Median_Pairwise_Term_Jaccard": median_term_j,
                "Median_Pairwise_Token_Jaccard": median_token_j,
                "High_Redundancy_ModulePair_Rate_TokenJaccard_ge_0_5": high_redundancy_rate,
                "Top_N_Terms_Per_Module": top_n,
            }
        )
    return pd.DataFrame(summaries)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--module-metrics", default=MODULE_METRICS)
    parser.add_argument("--enrichment-detail", default=ENRICHMENT_DETAIL)
    parser.add_argument("--output-dir", default=OUTPUT_DIR)
    parser.add_argument("--top-n", type=int, default=10)
    parser.add_argument("--fdr-cutoff", type=float, default=0.05)
    args = parser.parse_args()

    ensure_dir(args.output_dir)
    module_metrics = pd.read_csv(args.module_metrics)
    top_terms = load_significant_terms(args.enrichment_detail, args.top_n, args.fdr_cutoff)
    module_terms = module_term_sets(top_terms)
    pairs = pairwise_redundancy(module_terms)
    summary = summarize(module_metrics, top_terms, module_terms, pairs, args.top_n)

    serializable_module_terms = module_terms.copy()
    serializable_module_terms["Term_Key_Set"] = serializable_module_terms["Term_Key_Set"].map(
        lambda x: ";".join(sorted(x))
    )
    serializable_module_terms["Functional_Token_Set"] = serializable_module_terms["Functional_Token_Set"].map(
        lambda x: ";".join(sorted(x))
    )

    top_terms.drop(columns=["Term_Tokens"]).to_csv(
        os.path.join(args.output_dir, "functional_resolution_top_terms.csv"), index=False
    )
    serializable_module_terms.to_csv(
        os.path.join(args.output_dir, "functional_resolution_module_terms.csv"), index=False
    )
    pairs.to_csv(os.path.join(args.output_dir, "functional_resolution_pairwise_redundancy.csv"), index=False)
    summary.to_csv(os.path.join(args.output_dir, "functional_resolution_method_summary.csv"), index=False)

    manifest = {
        "analysis": "functional_resolution_v1",
        "module_metrics": args.module_metrics,
        "enrichment_detail": args.enrichment_detail,
        "output_dir": args.output_dir,
        "top_n_terms_per_module": args.top_n,
        "fdr_cutoff": args.fdr_cutoff,
        "input_sha256": {
            "module_metrics": sha256_file(args.module_metrics),
            "enrichment_detail": sha256_file(args.enrichment_detail),
        },
        "metrics": {
            "Unique_Term_Ratio": "unique top significant term keys divided by all retained top significant module terms",
            "Median_Pairwise_Token_Jaccard": "median pairwise Jaccard similarity of tokenized enriched-term labels within a method",
            "High_Redundancy_ModulePair_Rate": "fraction of module pairs with token Jaccard >= 0.5",
        },
    }
    with open(os.path.join(args.output_dir, "functional_resolution_manifest.json"), "w", encoding="utf-8") as handle:
        json.dump(manifest, handle, indent=2, sort_keys=True)

    print(summary.to_string(index=False))


if __name__ == "__main__":
    main()
