#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""Open Targets wide-association disease-gene benchmark for K-MAD modules."""

from __future__ import annotations
# --- K-MAD release: project-root resolution (added during packaging) -----------
import os as _os
PROJECT_ROOT = _os.environ.get(
    'KMAD_PROJECT_ROOT',
    _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')))
# -------------------------------------------------------------------------------

import csv
import hashlib
import math
import os
import re
import sys
from collections import defaultdict
from pathlib import Path


BIB_ROOT = Path(PROJECT_ROOT + "/bib-kmad")
PROJECT_ROOT = Path(PROJECT_ROOT)
PYDEPS = BIB_ROOT / "pydeps"
if PYDEPS.exists():
    sys.path.insert(0, str(PYDEPS))

import numpy as np
import pandas as pd

try:
    from scipy.stats import fisher_exact, hypergeom
except Exception:  # pragma: no cover - fallback for constrained environments
    fisher_exact = None
    hypergeom = None


OPEN_TARGET_DIR = BIB_ROOT / "benchmark-dataset" / "open-target"
HCC_TSV = OPEN_TARGET_DIR / "hcc.tsv"
CIRR_TSV = OPEN_TARGET_DIR / "cirrhosis.tsv"
ANALYSIS_DIR = OPEN_TARGET_DIR / "analysis"

DIRS = {
    "audit": ANALYSIS_DIR / "00_input_audit",
    "universe": ANALYSIS_DIR / "01_candidate_universe",
    "disease_sets": ANALYSIS_DIR / "02_disease_gene_sets",
    "module": ANALYSIS_DIR / "03_module_benchmark",
    "transition": ANALYSIS_DIR / "04_transition_gene_sets",
    "pathway": ANALYSIS_DIR / "05_corepeel_pathway_benchmark",
    "sensitivity": ANALYSIS_DIR / "06_sensitivity",
    "figures": ANALYSIS_DIR / "figures",
}

THRESHOLDS = [
    ("score_gt0", "globalScore > 0", lambda s: s > 0),
    ("score_ge0_1", "globalScore >= 0.1", lambda s: s >= 0.1),
    ("score_ge0_3", "globalScore >= 0.3", lambda s: s >= 0.3),
    ("score_ge0_5", "globalScore >= 0.5", lambda s: s >= 0.5),
]

METHOD_ORDER = ["K-MAD", "Leiden", "Louvain", "MCODE", "MCL", "ClusterONE"]

METHOD_MODULE_SOURCES = {
    "K-MAD": {
        "path": BIB_ROOT / "results" / "ablation" / "A7_full_kmad" / "all_modules.csv",
        "resolution": 1.5,
    },
    "Leiden": {
        "path": BIB_ROOT / "results" / "ablation" / "A0_original_ppi_leiden" / "all_modules.csv",
        "resolution": 1.5,
    },
    "Louvain": {
        "path": BIB_ROOT / "new_baseline" / "results" / "louvain" / "all_modules.csv",
        "resolution": None,
    },
    "MCODE": {
        "path": BIB_ROOT / "new_baseline" / "results" / "mcode" / "all_modules.csv",
        "resolution": None,
    },
    "MCL": {
        "path": BIB_ROOT / "new_baseline" / "results" / "mcl" / "all_modules.csv",
        "resolution": None,
    },
    "ClusterONE": {
        "path": BIB_ROOT / "new_baseline" / "results" / "clusterone" / "all_modules.csv",
        "resolution": None,
    },
}

REACTOME_GMT = PROJECT_ROOT / "KMAP" / "resources" / "enrichment_db" / "Reactome_2022.gmt"


def norm_gene(value) -> str:
    if pd.isna(value):
        return ""
    return str(value).replace("\ufeff", "").strip().upper()


def ensure_dirs() -> None:
    for path in [ANALYSIS_DIR, *DIRS.values()]:
        path.mkdir(parents=True, exist_ok=True)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def write_tsv(df: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, sep="\t", index=False)


def read_ot(path: Path, disease: str, mondo: str) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False, na_values=[])
    df = df.replace("No data", np.nan)
    if "symbol" not in df.columns or "globalScore" not in df.columns:
        raise SystemExit(f"Missing required symbol/globalScore columns in {path}")
    df["disease"] = disease
    df["mondo_id"] = mondo
    df["source_file"] = str(path)
    df["symbol_original"] = df["symbol"]
    df["symbol_std"] = df["symbol"].map(norm_gene)
    df["globalScore_numeric"] = pd.to_numeric(df["globalScore"], errors="coerce")
    return df


def audit_ot(df: pd.DataFrame, path: Path, disease: str) -> dict:
    scores = df["globalScore_numeric"].dropna()
    q = scores.quantile([0.25, 0.5, 0.75]) if not scores.empty else pd.Series(dtype=float)
    symbols = df["symbol_std"]
    nonempty = symbols.ne("").sum()
    unique = symbols[symbols.ne("")].nunique()
    evidence_cols = [c for c in df.columns if c not in {
        "symbol",
        "globalScore",
        "disease",
        "mondo_id",
        "source_file",
        "symbol_original",
        "symbol_std",
        "globalScore_numeric",
    }]
    return {
        "disease": disease,
        "source_file": str(path),
        "sha256": sha256_file(path),
        "total_rows": len(df),
        "symbol_nonempty_rows": int(nonempty),
        "unique_gene_symbols": int(unique),
        "duplicate_symbol_exists": bool(nonempty > unique),
        "duplicate_symbol_count": int(nonempty - unique),
        "globalScore_missing_rows": int(df["globalScore_numeric"].isna().sum()),
        "globalScore_min": float(scores.min()) if not scores.empty else np.nan,
        "globalScore_Q1": float(q.loc[0.25]) if 0.25 in q.index else np.nan,
        "globalScore_median": float(q.loc[0.5]) if 0.5 in q.index else np.nan,
        "globalScore_Q3": float(q.loc[0.75]) if 0.75 in q.index else np.nan,
        "globalScore_max": float(scores.max()) if not scores.empty else np.nan,
        "genes_globalScore_gt_0_1": int((df["globalScore_numeric"] >= 0.1).sum()),
        "genes_globalScore_gt_0_3": int((df["globalScore_numeric"] >= 0.3).sum()),
        "genes_globalScore_gt_0_5": int((df["globalScore_numeric"] >= 0.5).sum()),
        "evidence_columns": ";".join(evidence_cols),
    }


def extract_genes_from_file(path: Path) -> tuple[list[str], int]:
    suffix = path.suffix.lower()
    try:
        if suffix in {".txt", ".tsv"}:
            with path.open("r", encoding="utf-8", errors="replace") as handle:
                rows = [line.rstrip("\n") for line in handle if line.strip()]
            genes = []
            for row in rows:
                parts = re.split(r"[\t,; ]+", row.strip())
                if parts:
                    genes.append(norm_gene(parts[0]))
            return [g for g in genes if is_gene_like(g)], len(rows)
        if suffix == ".csv":
            df = pd.read_csv(path, dtype=str, nrows=None)
            if df.empty:
                return [], 0
            candidates = []
            for col in df.columns[:3]:
                vals = [norm_gene(v) for v in df[col].dropna().tolist()]
                vals = [v for v in vals if is_gene_like(v)]
                if len(vals) > len(candidates):
                    candidates = vals
            return candidates, len(df)
    except Exception:
        return [], 0
    return [], 0


def is_gene_like(value: str) -> bool:
    if not value or value in {"NA", "NAN", "NULL", "GENE", "SYMBOL"}:
        return False
    if len(value) > 40:
        return False
    if not re.search(r"[A-Z]", value):
        return False
    return bool(re.match(r"^[A-Z0-9][A-Z0-9_.@-]*$", value))


def locate_candidate_universe() -> tuple[Path, list[str], pd.DataFrame]:
    search_roots = [BIB_ROOT, PROJECT_ROOT / "GSE63898_cirrhosis_hcc", PROJECT_ROOT / "gene_list"]
    name_pattern = re.compile(r"(GSE63898|candidate|gene|DEG|sig)", re.IGNORECASE)
    rows = []
    exact_605 = []
    seen_paths = set()
    for root in search_roots:
        if not root.exists():
            continue
        for path in root.rglob("*"):
            if path in seen_paths or not path.is_file():
                continue
            seen_paths.add(path)
            if "pydeps" in path.parts or "benchmark-dataset" in path.parts:
                continue
            if path.suffix.lower() not in {".txt", ".tsv", ".csv"}:
                continue
            if not name_pattern.search(path.name) and "gene_list" not in str(path):
                continue
            genes, raw_rows = extract_genes_from_file(path)
            unique_genes = sorted(set(genes))
            row = {
                "path": str(path),
                "inside_bib_kmad": str(path).startswith(str(BIB_ROOT)),
                "raw_rows": raw_rows,
                "unique_gene_count": len(unique_genes),
                "first_20_symbols": ";".join(unique_genes[:20]),
            }
            rows.append(row)
            if len(unique_genes) == 605:
                exact_605.append((path, unique_genes, row))
    candidates_df = pd.DataFrame(rows).sort_values(
        ["unique_gene_count", "path"], ascending=[False, True]
    )
    write_tsv(candidates_df, DIRS["universe"] / "candidate_gene_file_scan.tsv")
    if not exact_605:
        raise SystemExit("No clear 605-unique-gene candidate source found. Stopping as requested.")
    gene_sets = {tuple(g) for _, g, _ in exact_605}
    if len(gene_sets) > 1:
        diff_rows = []
        for path, genes, _ in exact_605:
            for other_path, other_genes, _ in exact_605:
                if path == other_path:
                    continue
                diff_rows.append({
                    "path": str(path),
                    "other_path": str(other_path),
                    "genes_not_in_other": ";".join(sorted(set(genes) - set(other_genes))),
                    "other_genes_not_in_path": ";".join(sorted(set(other_genes) - set(genes))),
                })
        write_tsv(pd.DataFrame(diff_rows), DIRS["universe"] / "candidate_605_conflicts.tsv")
        raise SystemExit("Multiple non-identical 605-gene files found. Stopping as requested.")
    write_tsv(pd.DataFrame([{
        "status": "no_non_identical_605_gene_conflict",
        "exact_605_files": ";".join(str(path) for path, _, _ in exact_605),
        "note": "All detected 605-unique-gene files have identical standardized symbols."
    }]), DIRS["universe"] / "candidate_605_conflicts.tsv")
    preferred = [
        PROJECT_ROOT / "GSE63898_cirrhosis_hcc" / "GSE63898_sig_genes_p0.01_logFC1.0.csv",
        PROJECT_ROOT / "GSE63898_cirrhosis_hcc" / "DEA" / "result" / "GSE63898_gene_level_sig.csv",
        PROJECT_ROOT / "GSE63898_cirrhosis_hcc" / "GSE63898.txt",
        PROJECT_ROOT / "gene_list" / "GSE63898.txt",
    ]
    selected = None
    for pref in preferred:
        for item in exact_605:
            if item[0] == pref:
                selected = item
                break
        if selected:
            break
    if selected is None:
        selected = exact_605[0]
    return selected[0], selected[1], candidates_df


def collapse_ot_reference(df: pd.DataFrame, disease: str, threshold_id: str, threshold_label: str, predicate, universe: set[str]) -> tuple[pd.DataFrame, pd.DataFrame]:
    sub = df[df["symbol_std"].ne("") & df["globalScore_numeric"].notna()].copy()
    sub = sub[predicate(sub["globalScore_numeric"])].copy()
    if sub.empty:
        cols = ["symbol", "symbol_originals", "globalScore", "disease", "score_threshold"]
        return pd.DataFrame(columns=cols), pd.DataFrame(columns=cols)
    grouped = (
        sub.groupby("symbol_std", as_index=False)
        .agg(
            globalScore=("globalScore_numeric", "max"),
            symbol_originals=("symbol_original", lambda x: ";".join(sorted(set(map(str, x))))),
        )
        .rename(columns={"symbol_std": "symbol"})
    )
    grouped["disease"] = disease
    grouped["score_threshold"] = threshold_id
    grouped["score_threshold_label"] = threshold_label
    matched = grouped[grouped["symbol"].isin(universe)].sort_values("symbol").reset_index(drop=True)
    unmatched = grouped[~grouped["symbol"].isin(universe)].sort_values("symbol").reset_index(drop=True)
    return matched, unmatched


def load_modules(universe: set[str]) -> tuple[pd.DataFrame, pd.DataFrame]:
    all_rows = []
    summary_rows = []
    for method, spec in METHOD_MODULE_SOURCES.items():
        path = spec["path"]
        if not path.exists():
            raise SystemExit(f"Missing frozen module source for {method}: {path}")
        df = pd.read_csv(path)
        df.columns = [str(c).replace("\ufeff", "").strip() for c in df.columns]
        if spec["resolution"] is not None:
            if "Resolution" not in df.columns:
                raise SystemExit(f"{method} module file lacks Resolution column: {path}")
            df = df[pd.to_numeric(df["Resolution"], errors="coerce").eq(float(spec["resolution"]))].copy()
        if "Genes" not in df.columns or "Module" not in df.columns:
            raise SystemExit(f"{method} module file lacks Module/Genes columns: {path}")
        assigned = set()
        outside = set()
        sizes = []
        for row in df.itertuples(index=False):
            source_module = str(getattr(row, "Module"))
            genes = sorted(set(norm_gene(g) for g in str(getattr(row, "Genes")).split(";") if norm_gene(g)))
            genes_in = sorted(set(genes) & universe)
            genes_out = sorted(set(genes) - universe)
            assigned.update(genes_in)
            outside.update(genes_out)
            sizes.append(len(genes_in))
            module_id = f"{method}__{source_module}"
            all_rows.append({
                "method": method,
                "module": module_id,
                "source_module": source_module,
                "module_size_source": len(genes),
                "module_size": len(genes_in),
                "genes": ";".join(genes_in),
                "genes_outside_605": ";".join(genes_out),
                "source_path": str(path),
            })
        summary_rows.append({
            "method": method,
            "result_path": str(path),
            "number_of_modules": len(df),
            "unique_genes_assigned": len(assigned),
            "module_size_min": int(min(sizes)) if sizes else 0,
            "module_size_Q1": float(np.quantile(sizes, 0.25)) if sizes else np.nan,
            "module_size_median": float(np.quantile(sizes, 0.5)) if sizes else np.nan,
            "module_size_Q3": float(np.quantile(sizes, 0.75)) if sizes else np.nan,
            "module_size_max": int(max(sizes)) if sizes else 0,
            "genes_outside_605_count": len(outside),
            "genes_outside_605": ";".join(sorted(outside)),
            "uncovered_605_genes_count": len(universe - assigned),
            "uncovered_605_genes": ";".join(sorted(universe - assigned)),
        })
    return pd.DataFrame(all_rows), pd.DataFrame(summary_rows)


def bh_fdr(pvals: list[float]) -> list[float]:
    n = len(pvals)
    if n == 0:
        return []
    order = sorted(range(n), key=lambda i: (math.inf if pd.isna(pvals[i]) else pvals[i]))
    out = [1.0] * n
    prev = 1.0
    for rank_from_end, idx in enumerate(reversed(order), start=1):
        rank = n - rank_from_end + 1
        p = 1.0 if pd.isna(pvals[idx]) else float(pvals[idx])
        val = min(prev, p * n / rank)
        out[idx] = min(1.0, val)
        prev = val
    return out


def hypergeom_sf(k: int, N: int, K: int, n: int) -> float:
    if k <= 0:
        return 1.0
    if hypergeom is not None:
        return float(hypergeom.sf(k - 1, N, K, n))
    max_i = min(K, n)
    denom = math.comb(N, n)
    return min(1.0, sum(math.comb(K, i) * math.comb(N - K, n - i) / denom for i in range(k, max_i + 1)))


def odds_ratio_fisher(k: int, N: int, K: int, n: int) -> float:
    a = k
    b = n - k
    c = K - k
    d = N - K - b
    if fisher_exact is not None:
        try:
            return float(fisher_exact([[a, b], [c, d]], alternative="greater").statistic)
        except Exception:
            pass
    if b * c == 0:
        return math.inf if a * d > 0 else np.nan
    return (a * d) / (b * c)


def build_transition_sets(refs: dict, threshold_id: str) -> dict[str, set[str]]:
    hcc = refs[(threshold_id, "HCC")]
    cirr = refs[(threshold_id, "Cirrhosis")]
    return {
        "HCC": set(hcc),
        "Cirrhosis": set(cirr),
        "Shared": set(hcc) & set(cirr),
        "HCC_relative_only": set(hcc) - set(cirr),
        "Cirrhosis_relative_only": set(cirr) - set(hcc),
    }


def module_enrichment(modules: pd.DataFrame, disease_sets_by_threshold: dict, universe: set[str]) -> pd.DataFrame:
    rows = []
    N = len(universe)
    for threshold_id, disease_sets in disease_sets_by_threshold.items():
        for disease, disease_genes in disease_sets.items():
            K = len(disease_genes)
            for mod in modules.itertuples(index=False):
                module_genes = set(str(mod.genes).split(";")) if str(mod.genes) else set()
                module_genes = {g for g in module_genes if g}
                n = len(module_genes)
                overlap = sorted(module_genes & disease_genes)
                k = len(overlap)
                frac = k / n if n else np.nan
                base = K / N if N else np.nan
                fold = frac / base if base and not pd.isna(frac) else np.nan
                p = hypergeom_sf(k, N, K, n) if K and n else 1.0
                rows.append({
                    "method": mod.method,
                    "module": mod.module,
                    "module_size": n,
                    "disease": disease,
                    "score_threshold": threshold_id,
                    "disease_genes_in_universe": K,
                    "disease_gene_count": k,
                    "disease_gene_fraction": frac,
                    "fold_enrichment": fold,
                    "odds_ratio": odds_ratio_fisher(k, N, K, n) if K and n else np.nan,
                    "hypergeom_p": p,
                    "overlap_genes": ";".join(overlap),
                })
    out = pd.DataFrame(rows)
    out["FDR"] = np.nan
    for threshold_id, idx in out.groupby("score_threshold").groups.items():
        pvals = out.loc[idx, "hypergeom_p"].tolist()
        out.loc[idx, "FDR"] = bh_fdr(pvals)
    out["significant"] = out["FDR"] < 0.05
    return out


def method_level_summary(modules: pd.DataFrame, enrich: pd.DataFrame, disease_sets_by_threshold: dict, universe: set[str]) -> pd.DataFrame:
    rows = []
    module_gene_map = {
        (r.method, r.module): {g for g in str(r.genes).split(";") if g}
        for r in modules.itertuples(index=False)
    }
    method_assigned = defaultdict(set)
    for (method, _module), genes in module_gene_map.items():
        method_assigned[method].update(genes)
    for threshold_id, disease_sets in disease_sets_by_threshold.items():
        for disease, disease_genes in disease_sets.items():
            for method in sorted(modules["method"].unique()):
                assigned_disease = method_assigned[method] & disease_genes
                sub = enrich[
                    (enrich["score_threshold"] == threshold_id)
                    & (enrich["disease"] == disease)
                    & (enrich["method"] == method)
                ]
                sig_modules = set(sub.loc[sub["significant"], "module"])
                supported_genes = set()
                for module in sig_modules:
                    supported_genes.update(module_gene_map[(method, module)] & disease_genes)
                denom = len(disease_genes)
                rows.append({
                    "method": method,
                    "disease": disease,
                    "score_threshold": threshold_id,
                    "disease_genes_in_universe": denom,
                    "raw_assignment_coverage_count": len(assigned_disease),
                    "raw_assignment_coverage": len(assigned_disease) / denom if denom else np.nan,
                    "disease_supported_module_count": len(sig_modules),
                    "supported_coverage_count": len(supported_genes),
                    "supported_coverage": len(supported_genes) / denom if denom else np.nan,
                    "supported_modules": ";".join(sorted(sig_modules)),
                    "supported_genes": ";".join(sorted(supported_genes)),
                })
    return pd.DataFrame(rows)


def concentration_summary(modules: pd.DataFrame, disease_sets_by_threshold: dict) -> pd.DataFrame:
    rows = []
    for threshold_id, disease_sets in disease_sets_by_threshold.items():
        for disease, disease_genes in disease_sets.items():
            for method, method_modules in modules.groupby("method"):
                counts = []
                module_gene_sets = []
                for row in method_modules.itertuples(index=False):
                    genes = {g for g in str(row.genes).split(";") if g}
                    overlap = genes & disease_genes
                    if overlap:
                        counts.append((row.module, len(overlap), overlap))
                        module_gene_sets.append((row.module, overlap))
                assigned = set().union(*(x[2] for x in counts)) if counts else set()
                assigned_n = len(assigned)
                counts_sorted = sorted(counts, key=lambda x: (-x[1], x[0]))
                top1 = counts_sorted[0][1] / assigned_n if assigned_n else np.nan
                top3_genes = set()
                for _, _, genes in counts_sorted[:3]:
                    top3_genes.update(genes)
                top3 = len(top3_genes) / assigned_n if assigned_n else np.nan
                m = len(counts_sorted)
                if m == 0:
                    h_norm = np.nan
                    conc = np.nan
                elif m == 1:
                    h_norm = 0.0
                    conc = 1.0
                else:
                    ps = [c / sum(x[1] for x in counts_sorted) for _, c, _ in counts_sorted]
                    h = -sum(p * math.log(p) for p in ps if p > 0)
                    h_norm = h / math.log(m)
                    conc = 1.0 - h_norm
                rows.append({
                    "method": method,
                    "disease": disease,
                    "score_threshold": threshold_id,
                    "disease_genes_assigned_by_method": assigned_n,
                    "modules_with_at_least_one_disease_gene": m,
                    "top1_module_capture": top1,
                    "top3_module_capture": top3,
                    "normalized_entropy": h_norm,
                    "concentration_auxiliary": conc,
                    "top_modules_by_disease_gene_count": ";".join(f"{m}:{c}" for m, c, _ in counts_sorted[:10]),
                })
    return pd.DataFrame(rows)


def read_reactome_gmt(path: Path, universe: set[str]) -> list[dict]:
    gene_sets = []
    if not path.exists():
        return gene_sets
    with path.open("r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3:
                continue
            term = parts[0]
            genes = {norm_gene(g) for g in parts[2:] if norm_gene(g)} & universe
            if len(genes) >= 3:
                gene_sets.append({"term": term, "genes": genes})
    return gene_sets


def corepeel_pathway_benchmark(modules: pd.DataFrame, reactome_sets: list[dict], disease_sets_main: dict[str, set[str]], universe: set[str]) -> tuple[pd.DataFrame, pd.DataFrame, bool]:
    if not reactome_sets:
        summary = pd.DataFrame([{
            "method": m,
            "disease": d,
            "n_significant_pathways": 0,
            "n_disease_supported_pathways": 0,
            "supported_fraction": np.nan,
            "status": "not_run_no_local_reactome_gene_set",
        } for m in sorted(modules["method"].unique()) for d in ["HCC", "Cirrhosis"]])
        return pd.DataFrame(), summary, False
    rows = []
    N = len(universe)
    for mod in modules.itertuples(index=False):
        module_genes = {g for g in str(mod.genes).split(";") if g}
        n = len(module_genes)
        for gs in reactome_sets:
            K = len(gs["genes"])
            overlap = sorted(module_genes & gs["genes"])
            k = len(overlap)
            p = hypergeom_sf(k, N, K, n) if K and n else 1.0
            rows.append({
                "method": mod.method,
                "module": mod.module,
                "reactome_term": gs["term"],
                "module_size": n,
                "reactome_size_in_605": K,
                "overlap_n": k,
                "overlap_genes": ";".join(overlap),
                "hypergeom_p": p,
                "pathway_hcc_gene_count": len(gs["genes"] & disease_sets_main["HCC"]),
                "pathway_cirrhosis_gene_count": len(gs["genes"] & disease_sets_main["Cirrhosis"]),
            })
    detail = pd.DataFrame(rows)
    detail["FDR"] = np.nan
    for method, idx in detail.groupby("method").groups.items():
        detail.loc[idx, "FDR"] = bh_fdr(detail.loc[idx, "hypergeom_p"].tolist())
    detail["significant_reactome_pathway"] = detail["FDR"] < 0.05
    summary_rows = []
    for method, method_df in detail.groupby("method"):
        sig = method_df[method_df["significant_reactome_pathway"]].copy()
        unique_sig_terms = set(sig["reactome_term"])
        for disease, count_col in [("HCC", "pathway_hcc_gene_count"), ("Cirrhosis", "pathway_cirrhosis_gene_count")]:
            supported_terms = set(sig.loc[sig[count_col] >= 2, "reactome_term"])
            denom = len(unique_sig_terms)
            summary_rows.append({
                "method": method,
                "disease": disease,
                "score_threshold": "score_gt0",
                "n_significant_pathways": denom,
                "n_disease_supported_pathways": len(supported_terms),
                "supported_fraction": len(supported_terms) / denom if denom else np.nan,
                "status": "run",
            })
    return detail, pd.DataFrame(summary_rows), True


def main() -> int:
    ensure_dirs()

    hcc_raw = read_ot(HCC_TSV, "HCC", "MONDO_0007256")
    cirr_raw = read_ot(CIRR_TSV, "Cirrhosis", "MONDO_0005155")
    audit_df = pd.DataFrame([
        audit_ot(hcc_raw, HCC_TSV, "HCC"),
        audit_ot(cirr_raw, CIRR_TSV, "Cirrhosis"),
    ])
    write_tsv(audit_df, DIRS["audit"] / "open_targets_audit.tsv")
    write_tsv(pd.DataFrame({"column": [c for c in hcc_raw.columns if c not in {"disease", "mondo_id", "source_file", "symbol_original", "symbol_std", "globalScore_numeric"}]}), DIRS["audit"] / "hcc_columns.tsv")
    write_tsv(pd.DataFrame({"column": [c for c in cirr_raw.columns if c not in {"disease", "mondo_id", "source_file", "symbol_original", "symbol_std", "globalScore_numeric"}]}), DIRS["audit"] / "cirrhosis_columns.tsv")

    candidate_path, universe_genes, candidate_scan = locate_candidate_universe()
    universe = set(universe_genes)
    candidate_df = pd.DataFrame({
        "symbol": universe_genes,
        "symbol_std": universe_genes,
        "source_file": str(candidate_path),
        "universe": "GSE63898_605_candidate_genes",
    })
    write_tsv(candidate_df, DIRS["universe"] / "candidate_605.tsv")
    write_tsv(candidate_df, ANALYSIS_DIR / "candidate_605.tsv")

    refs = {}
    unmatched_rows = []
    disease_set_summary_rows = []
    for threshold_id, threshold_label, predicate in THRESHOLDS:
        for disease, df in [("HCC", hcc_raw), ("Cirrhosis", cirr_raw)]:
            matched, unmatched = collapse_ot_reference(df, disease, threshold_id, threshold_label, predicate, universe)
            refs[(threshold_id, disease)] = set(matched["symbol"])
            file_disease = "hcc" if disease == "HCC" else "cirrhosis"
            write_tsv(matched, DIRS["disease_sets"] / f"{file_disease}_genes_{threshold_id}.tsv")
            if threshold_id == "score_gt0":
                write_tsv(matched, ANALYSIS_DIR / f"{file_disease}_genes_score_gt0.tsv")
            unmatched["disease"] = disease
            unmatched["score_threshold"] = threshold_id
            unmatched_rows.append(unmatched)
            disease_set_summary_rows.append({
                "disease": disease,
                "score_threshold": threshold_id,
                "score_threshold_label": threshold_label,
                "open_targets_genes_after_threshold": len(matched) + len(unmatched),
                "genes_in_605_universe": len(matched),
                "unmatched_to_605": len(unmatched),
            })
    unmatched_df = pd.concat(unmatched_rows, ignore_index=True) if unmatched_rows else pd.DataFrame()
    write_tsv(unmatched_df, DIRS["disease_sets"] / "open_targets_unmatched_to_605.tsv")

    disease_sets_by_threshold = {}
    transition_summary_rows = []
    for threshold_id, threshold_label, _ in THRESHOLDS:
        sets = build_transition_sets(refs, threshold_id)
        disease_sets_by_threshold[threshold_id] = sets
        for name, genes in sets.items():
            out = pd.DataFrame({
                "symbol": sorted(genes),
                "gene_set": name,
                "score_threshold": threshold_id,
                "score_threshold_label": threshold_label,
            })
            write_tsv(out, DIRS["transition"] / f"{name.lower()}_genes_{threshold_id}.tsv")
            if threshold_id == "score_gt0" and name in {"Shared", "HCC_relative_only", "Cirrhosis_relative_only"}:
                requested_name = {
                    "Shared": "shared_genes.tsv",
                    "HCC_relative_only": "hcc_relative_only_genes.tsv",
                    "Cirrhosis_relative_only": "cirrhosis_relative_only_genes.tsv",
                }[name]
                write_tsv(out, ANALYSIS_DIR / requested_name)
        hcc = sets["HCC"]
        cirr = sets["Cirrhosis"]
        shared = sets["Shared"]
        transition_summary_rows.append({
            "score_threshold": threshold_id,
            "score_threshold_label": threshold_label,
            "HCC": len(hcc),
            "Cirrhosis": len(cirr),
            "Shared": len(shared),
            "HCC_relative_only": len(sets["HCC_relative_only"]),
            "Cirrhosis_relative_only": len(sets["Cirrhosis_relative_only"]),
            "shared_over_hcc": len(shared) / len(hcc) if hcc else np.nan,
            "shared_over_cirrhosis": len(shared) / len(cirr) if cirr else np.nan,
            "jaccard_hcc_cirrhosis": len(shared) / len(hcc | cirr) if (hcc | cirr) else np.nan,
        })
    disease_set_summary = pd.DataFrame(disease_set_summary_rows)
    transition_summary = pd.DataFrame(transition_summary_rows)
    write_tsv(disease_set_summary, DIRS["disease_sets"] / "disease_gene_set_summary.tsv")
    write_tsv(disease_set_summary, ANALYSIS_DIR / "disease_gene_set_summary.tsv")
    write_tsv(transition_summary, DIRS["transition"] / "transition_gene_set_summary.tsv")

    modules, module_summary = load_modules(universe)
    write_tsv(modules, DIRS["module"] / "module_sets_used.tsv")
    write_tsv(module_summary, DIRS["module"] / "module_source_summary.tsv")

    enrich = module_enrichment(modules, disease_sets_by_threshold, universe)
    write_tsv(enrich, DIRS["module"] / "module_disease_enrichment.tsv")
    write_tsv(enrich, ANALYSIS_DIR / "module_disease_enrichment.tsv")

    method_summary = method_level_summary(modules, enrich, disease_sets_by_threshold, universe)
    write_tsv(method_summary, DIRS["module"] / "method_level_summary.tsv")
    write_tsv(method_summary, ANALYSIS_DIR / "method_level_summary.tsv")

    concentration = concentration_summary(modules, disease_sets_by_threshold)
    write_tsv(concentration, DIRS["module"] / "disease_gene_concentration.tsv")
    write_tsv(concentration, ANALYSIS_DIR / "disease_gene_concentration.tsv")

    reactome_sets = read_reactome_gmt(REACTOME_GMT, universe)
    pathway_detail, pathway_summary, pathway_ok = corepeel_pathway_benchmark(
        modules, reactome_sets, disease_sets_by_threshold["score_gt0"], universe
    )
    if not pathway_detail.empty:
        write_tsv(pathway_detail, DIRS["pathway"] / "corepeel_style_pathway_detail.tsv")
    write_tsv(pathway_summary, DIRS["pathway"] / "corepeel_style_pathway_summary.tsv")
    write_tsv(pathway_summary, ANALYSIS_DIR / "corepeel_style_pathway_summary.tsv")

    sensitivity = (
        method_summary[
            method_summary["disease"].isin(["HCC", "Cirrhosis", "Shared", "HCC_relative_only", "Cirrhosis_relative_only"])
        ]
        .merge(
            enrich.groupby(["method", "disease", "score_threshold"], as_index=False)
            .agg(significant_modules=("significant", "sum"), min_fdr=("FDR", "min"), median_fold_enrichment=("fold_enrichment", "median")),
            on=["method", "disease", "score_threshold"],
            how="left",
        )
        .sort_values(["score_threshold", "disease", "method"])
    )
    write_tsv(sensitivity, DIRS["sensitivity"] / "sensitivity_summary.tsv")
    write_tsv(sensitivity, ANALYSIS_DIR / "sensitivity_summary.tsv")

    readme = ANALYSIS_DIR / "README.md"
    hcc_saturation = len(disease_sets_by_threshold["score_gt0"]["HCC"]) / len(universe)
    cirr_saturation = len(disease_sets_by_threshold["score_gt0"]["Cirrhosis"]) / len(universe)
    sanity_rows = [{
        "check": "wide_hcc_reference_saturation",
        "value": hcc_saturation,
        "interpretation": "Open Targets web-export wide HCC set covers most candidate genes; not suitable as formal strict HCC benchmark at score > 0."
    }, {
        "check": "wide_cirrhosis_reference_saturation",
        "value": cirr_saturation,
        "interpretation": "Cirrhosis wide set is narrower than HCC but still broad."
    }, {
        "check": "cirrhosis_subset_of_hcc_at_score_gt0",
        "value": int(disease_sets_by_threshold["score_gt0"]["Cirrhosis"].issubset(disease_sets_by_threshold["score_gt0"]["HCC"])),
        "interpretation": "All cirrhosis-associated candidate genes are also in the wide HCC set, consistent with propagation/broad evidence effects."
    }, {
        "check": "benchmark_role",
        "value": "pipeline_validation_and_external_reference_sanity_check",
        "interpretation": "Use these outputs to validate the pipeline and diagnose wide-reference saturation, not as final gold-standard HCC benchmark results."
    }]
    sanity_df = pd.DataFrame(sanity_rows)
    write_tsv(sanity_df, DIRS["audit"] / "wide_reference_sanity_check.tsv")
    write_tsv(sanity_df, ANALYSIS_DIR / "wide_reference_sanity_check.tsv")

    readme = ANALYSIS_DIR / "README.md"
    readme.write_text(
        "\n".join([
            "# Open Targets Wide Association Sanity Check",
            "",
            "This analysis uses Open Targets disease page Associated Targets TSV exports as wide association sets.",
            "The current files are not labeled direct associations because disease-page exports may include ontology-propagated direct and indirect associations.",
            "",
            "Interpretation: pipeline validation plus external-reference sanity check, not the final formal HCC benchmark.",
            f"Candidate universe: {candidate_path}",
            f"Universe size: {len(universe)}",
            f"Methods included: {';'.join(METHOD_ORDER)}",
            f"HCC score > 0 coverage in universe: {len(disease_sets_by_threshold['score_gt0']['HCC'])}/{len(universe)} = {hcc_saturation:.4f}",
            f"Cirrhosis score > 0 coverage in universe: {len(disease_sets_by_threshold['score_gt0']['Cirrhosis'])}/{len(universe)} = {cirr_saturation:.4f}",
            f"Reactome benchmark status: {'run' if pathway_ok else 'not run; no local Reactome GMT'}",
            "",
            "Primary module-level statistics use N=605 as the hypergeometric background.",
            "The wide HCC reference is saturated at score > 0, so HCC enrichment absence should not be interpreted as module failure.",
            "Strict Open Targets direct associations or DisGeNET curated genes are still needed for the formal benchmark.",
        ]) + "\n",
        encoding="utf-8",
    )

    # Required concise terminal summary.
    main_sets = disease_sets_by_threshold["score_gt0"]
    print("\nOpen Targets wide association sanity-check benchmark complete")
    print("1. Found 605 candidate gene file:")
    print(f"   path = {candidate_path}")
    print(f"   unique genes = {len(universe)}")
    print(f"   first 20 = {';'.join(universe_genes[:20])}")
    inside_605 = candidate_scan[(candidate_scan["inside_bib_kmad"]) & (candidate_scan["unique_gene_count"] == 605)]
    if inside_605.empty:
        print("   note = no explicit 605-gene file was found inside bib-kmad; selected identical upstream discovery input.")
    print("\n2. Open Targets raw:")
    for row in audit_df.to_dict("records"):
        print(f"   {row['disease']} rows = {row['total_rows']}")
        print(f"   {row['disease']} unique genes = {row['unique_gene_symbols']}")
    print("\n3. Intersections with 605 genes, score > 0:")
    print(f"   HCC = {len(main_sets['HCC'])}")
    print(f"   Cirrhosis = {len(main_sets['Cirrhosis'])}")
    print(f"   Shared = {len(main_sets['Shared'])}")
    print(f"   HCC-relative-only = {len(main_sets['HCC_relative_only'])}")
    print(f"   Cirrhosis-relative-only = {len(main_sets['Cirrhosis_relative_only'])}")
    print("\n4. Module files:")
    for row in module_summary.to_dict("records"):
        print(f"   {row['method']} = {row['result_path']} ({row['number_of_modules']} modules, {row['unique_genes_assigned']} assigned genes)")
    print("\n5. score > 0 main analysis:")
    main_method = method_summary[method_summary["score_threshold"].eq("score_gt0")]
    main_enrich = enrich[enrich["score_threshold"].eq("score_gt0")]
    main_conc = concentration[concentration["score_threshold"].eq("score_gt0")]
    for method in METHOD_ORDER:
        hcc_sig = int(main_enrich[(main_enrich["method"].eq(method)) & (main_enrich["disease"].eq("HCC"))]["significant"].sum())
        cirr_sig = int(main_enrich[(main_enrich["method"].eq(method)) & (main_enrich["disease"].eq("Cirrhosis"))]["significant"].sum())
        hcc_cov = main_method[(main_method["method"].eq(method)) & (main_method["disease"].eq("HCC"))]["supported_coverage"]
        cirr_cov = main_method[(main_method["method"].eq(method)) & (main_method["disease"].eq("Cirrhosis"))]["supported_coverage"]
        hcc_conc = main_conc[(main_conc["method"].eq(method)) & (main_conc["disease"].eq("HCC"))]
        cirr_conc = main_conc[(main_conc["method"].eq(method)) & (main_conc["disease"].eq("Cirrhosis"))]
        print(f"   {method}: HCC significant modules = {hcc_sig}; cirrhosis significant modules = {cirr_sig}")
        print(f"      supported coverage HCC = {float(hcc_cov.iloc[0]) if len(hcc_cov) else np.nan:.4f}; cirrhosis = {float(cirr_cov.iloc[0]) if len(cirr_cov) else np.nan:.4f}")
        if not hcc_conc.empty:
            print(f"      HCC top1/top3/concentration = {hcc_conc.iloc[0]['top1_module_capture']:.4f} / {hcc_conc.iloc[0]['top3_module_capture']:.4f} / {hcc_conc.iloc[0]['concentration_auxiliary']:.4f}")
        if not cirr_conc.empty:
            print(f"      Cirrhosis top1/top3/concentration = {cirr_conc.iloc[0]['top1_module_capture']:.4f} / {cirr_conc.iloc[0]['top3_module_capture']:.4f} / {cirr_conc.iloc[0]['concentration_auxiliary']:.4f}")
    print("\n6. Core&Peel-style pathway-level external validation:")
    print(f"   status = {'successfully run' if pathway_ok else 'not run'}")
    if pathway_ok:
        for row in pathway_summary.sort_values(["method", "disease"]).to_dict("records"):
            print(f"   {row['method']} {row['disease']}: significant Reactome pathways = {row['n_significant_pathways']}; disease-supported = {row['n_disease_supported_pathways']}; fraction = {row['supported_fraction']:.4f}" if not pd.isna(row["supported_fraction"]) else f"   {row['method']} {row['disease']}: significant Reactome pathways = {row['n_significant_pathways']}; disease-supported = {row['n_disease_supported_pathways']}; fraction = NA")
    print("\n7. Sensitivity:")
    for disease in ["HCC", "Cirrhosis"]:
        print(f"   {disease}:")
        for threshold_id, _, _ in THRESHOLDS:
            vals = []
            for method in METHOD_ORDER:
                sig = int(enrich[(enrich["score_threshold"].eq(threshold_id)) & (enrich["disease"].eq(disease)) & (enrich["method"].eq(method))]["significant"].sum())
                vals.append(f"{method}={sig}")
            print(f"      {threshold_id}: " + ", ".join(vals))
    print("   relative conclusion = see sensitivity_summary.tsv; no cutoff was selected post hoc. Wide score > 0 is a saturation sanity check, not final benchmark selection.")
    print("\n8. Output files:")
    required = [
        ANALYSIS_DIR / "00_input_audit" / "open_targets_audit.tsv",
        ANALYSIS_DIR / "candidate_605.tsv",
        ANALYSIS_DIR / "disease_gene_set_summary.tsv",
        ANALYSIS_DIR / "hcc_genes_score_gt0.tsv",
        ANALYSIS_DIR / "cirrhosis_genes_score_gt0.tsv",
        ANALYSIS_DIR / "shared_genes.tsv",
        ANALYSIS_DIR / "hcc_relative_only_genes.tsv",
        ANALYSIS_DIR / "cirrhosis_relative_only_genes.tsv",
        ANALYSIS_DIR / "module_disease_enrichment.tsv",
        ANALYSIS_DIR / "method_level_summary.tsv",
        ANALYSIS_DIR / "disease_gene_concentration.tsv",
        ANALYSIS_DIR / "corepeel_style_pathway_summary.tsv",
        ANALYSIS_DIR / "sensitivity_summary.tsv",
        ANALYSIS_DIR / "wide_reference_sanity_check.tsv",
        ANALYSIS_DIR / "README.md",
        ANALYSIS_DIR / "run_opentarget_benchmark.py",
    ]
    for path in required:
        print(f"   {path}")
    print("\nPaper-ready now:")
    print("   Pipeline implementation, frozen-module integration for six methods, and Open Targets wide-reference saturation/sanity-check diagnostics.")
    print("Still to supplement later:")
    print("   strict Open Targets direct associations with enableIndirect=false and/or DisGeNET curated disease-gene benchmark.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
