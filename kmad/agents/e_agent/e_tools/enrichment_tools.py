# tools/e_tools/enrichment_tools.py
# -*- coding: utf-8 -*-

import os
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import hypergeom

from tools.shared.text_utils import normalize_gene


def bh_adjust(pvals):
    pvals = np.array(pvals, dtype=float)
    n = len(pvals)

    if n == 0:
        return np.array([])

    order = np.argsort(pvals)
    ranked = pvals[order]

    adj = np.empty(n, dtype=float)
    prev = 1.0

    for i in range(n - 1, -1, -1):
        rank = i + 1
        val = ranked[i] * n / rank
        prev = min(prev, val)
        adj[i] = prev

    out = np.empty(n, dtype=float)
    out[order] = np.clip(adj, 0.0, 1.0)

    return out


def load_gmt(gmt_file):
    gene_sets = {}

    with open(gmt_file, "r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3:
                continue

            term = parts[0]
            genes = sorted(set([normalize_gene(g) for g in parts[2:] if normalize_gene(g)]))

            if genes:
                gene_sets[term] = set(genes)

    return gene_sets


def load_enrichment_manifest(manifest_file):
    """
    Support:
      1. {"gmt_sets": {"GO_BP": "xxx.gmt"}}
      2. {"GO_BP": "xxx.gmt"}
    """
    if not manifest_file or not os.path.exists(manifest_file):
        return {}

    with open(manifest_file, "r", encoding="utf-8") as f:
        data = json.load(f)

    base = Path(manifest_file).parent

    if "gmt_sets" in data and isinstance(data["gmt_sets"], dict):
        raw = data["gmt_sets"]
    else:
        raw = data

    out = {}

    for name, path in raw.items():
        if not isinstance(path, str):
            continue

        p = Path(path)
        if not p.is_absolute():
            p = base / p

        if p.exists():
            out[name] = str(p)

    return out


def run_enrichment_for_db(module_genes, background_genes, gene_sets, db_name, adj_p_cutoff=0.05):
    module = set([normalize_gene(g) for g in module_genes if normalize_gene(g)])
    background = set([normalize_gene(g) for g in background_genes if normalize_gene(g)])

    module = module & background

    M = len(background)
    N = len(module)

    rows = []

    if M == 0 or N == 0:
        return pd.DataFrame()

    for term, genes in gene_sets.items():
        term_genes = set(genes) & background

        K = len(term_genes)
        x = len(module & term_genes)

        if K == 0 or x == 0:
            continue

        pval = hypergeom.sf(x - 1, M, K, N)

        rows.append({
            "Database": db_name,
            "Term": term,
            "Overlap": int(x),
            "Term_Size": int(K),
            "Module_Size": int(N),
            "Background_Size": int(M),
            "P_value": float(pval),
            "Overlap_Genes": ",".join(sorted(module & term_genes)),
        })

    if not rows:
        return pd.DataFrame()

    df = pd.DataFrame(rows)
    df["Adjusted_P_value"] = bh_adjust(df["P_value"].values)
    df = df.sort_values(["Adjusted_P_value", "P_value", "Overlap"], ascending=[True, True, False])
    df["Significant"] = df["Adjusted_P_value"] < adj_p_cutoff

    return df.reset_index(drop=True)


def summarize_enrichment(enrich_df, db_name, adj_p_cutoff=0.05, max_terms=10):
    if enrich_df is None or len(enrich_df) == 0:
        return {
            f"{db_name}_nSig": 0,
            f"{db_name}_minAdjP": 1.0,
            f"{db_name}_TopTerms": "",
            f"{db_name}_TopAdjPs": "",
        }

    sig = enrich_df[enrich_df["Adjusted_P_value"] < adj_p_cutoff].copy()

    if len(sig) == 0:
        return {
            f"{db_name}_nSig": 0,
            f"{db_name}_minAdjP": float(enrich_df["Adjusted_P_value"].min()),
            f"{db_name}_TopTerms": "",
            f"{db_name}_TopAdjPs": "",
        }

    top = sig.head(max_terms)

    return {
        f"{db_name}_nSig": int(len(sig)),
        f"{db_name}_minAdjP": float(sig["Adjusted_P_value"].min()),
        f"{db_name}_TopTerms": "; ".join(top["Term"].astype(str).tolist()),
        f"{db_name}_TopAdjPs": "; ".join([f"{x:.3e}" for x in top["Adjusted_P_value"].tolist()]),
    }


def score_enrichment_summary(summary_dict, db_names):
    n_sig_total = 0
    best_adj = 1.0

    for db in db_names:
        n_sig_total += int(summary_dict.get(f"{db}_nSig", 0))
        best_adj = min(best_adj, float(summary_dict.get(f"{db}_minAdjP", 1.0)))

    neglog = -math.log10(max(best_adj, 1e-300))
    raw = math.log1p(n_sig_total) + neglog

    return {
        "Enrichment_nSig_Total": int(n_sig_total),
        "Enrichment_BestAdjP": float(best_adj),
        "Enrichment_RawScore": float(raw),
    }
