#!/usr/bin/env python3
"""A0-A6 ablation benchmark with frozen Open Targets high-confidence references."""

from __future__ import annotations
# --- K-MAD release: project-root resolution (added during packaging) -----------
import os as _os
PROJECT_ROOT = _os.environ.get(
    'KMAD_PROJECT_ROOT',
    _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')))
# -------------------------------------------------------------------------------

import importlib.util
import sys
from pathlib import Path

import numpy as np
import pandas as pd


BIB_ROOT = Path(PROJECT_ROOT + "/bib-kmad")
PROJECT_ROOT = Path(PROJECT_ROOT)
OPEN_TARGET_DIR = BIB_ROOT / "benchmark-dataset" / "open-target"
LOCAL_REF_DIR = OPEN_TARGET_DIR / "highconf_reference_audit_local_tsv"
OUT_DIR = OPEN_TARGET_DIR / "corepeel_highconf_ablation_benchmark"
WIDE_PIPELINE = OPEN_TARGET_DIR / "analysis" / "run_opentarget_benchmark.py"
REACTOME_GMT = PROJECT_ROOT / "KMAP" / "resources" / "enrichment_db" / "Reactome_2022.gmt"
CANDIDATE_605 = PROJECT_ROOT / "GSE63898_cirrhosis_hcc" / "GSE63898_sig_genes_p0.01_logFC1.0.csv"
RESOLUTION = 1.5

ABLATION_ORDER = [
    "A0_original_ppi_leiden",
    "A1_node_priority_only",
    "A2_topology_only_dewr",
    "A3_semantic_prior_only",
    "A4_topology_semantic_no_propagation",
    "A5_semantic_propagation_only",
    "A7_full_kmad",
]

ABLATION_LABELS = {
    "A0_original_ppi_leiden": "A0 original PPI Leiden",
    "A1_node_priority_only": "A1 node-priority only",
    "A2_topology_only_dewr": "A2 topology-only DEWR",
    "A3_semantic_prior_only": "A3 semantic-prior only",
    "A4_topology_semantic_no_propagation": "A4 topology+semantic no propagation",
    "A5_semantic_propagation_only": "A5 semantic propagation only",
    "A7_full_kmad": "A7 full K-MAD",
}


def load_helpers():
    spec = importlib.util.spec_from_file_location("wide_ot_pipeline", WIDE_PIPELINE)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Could not import helper functions from {WIDE_PIPELINE}")
    module = importlib.util.module_from_spec(spec)
    sys.modules["wide_ot_pipeline"] = module
    spec.loader.exec_module(module)
    return module


def write_tsv(df: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, sep="\t", index=False)


def load_candidate_symbols(norm_gene) -> list[str]:
    df = pd.read_csv(CANDIDATE_605)
    gene_col = df.columns[0]
    genes = sorted({norm_gene(x) for x in df[gene_col].dropna() if norm_gene(x)})
    if len(genes) != 605:
        raise ValueError(f"Expected 605 candidate genes, found {len(genes)} in {CANDIDATE_605}")
    return genes


def load_reference(path: Path) -> set[str]:
    df = pd.read_csv(path, sep="\t", dtype=str)
    return {str(x).strip().upper() for x in df["symbol"].dropna() if str(x).strip()}


def load_ablation_modules(norm_gene, universe: set[str]) -> tuple[pd.DataFrame, pd.DataFrame]:
    rows = []
    summary = []
    for ablation in ABLATION_ORDER:
        path = BIB_ROOT / "results" / "ablation" / ablation / "all_modules.csv"
        if not path.exists():
            raise FileNotFoundError(path)
        df = pd.read_csv(path)
        df.columns = [str(c).replace("\ufeff", "").strip() for c in df.columns]
        df = df[pd.to_numeric(df["Resolution"], errors="coerce").eq(RESOLUTION)].copy()
        if df.empty:
            raise ValueError(f"No modules at resolution {RESOLUTION} in {path}")
        assigned = set()
        outside = set()
        sizes = []
        for record in df.itertuples(index=False):
            source_module = str(getattr(record, "Module"))
            genes = sorted({norm_gene(g) for g in str(getattr(record, "Genes")).split(";") if norm_gene(g)})
            genes_in = sorted(set(genes) & universe)
            genes_out = sorted(set(genes) - universe)
            assigned.update(genes_in)
            outside.update(genes_out)
            sizes.append(len(genes_in))
            rows.append(
                {
                    "method": ablation,
                    "method_label": ABLATION_LABELS[ablation],
                    "module": f"{ablation}__{source_module}",
                    "source_module": source_module,
                    "resolution": RESOLUTION,
                    "module_size_source": len(genes),
                    "module_size": len(genes_in),
                    "genes": ";".join(genes_in),
                    "genes_outside_605": ";".join(genes_out),
                    "source_path": str(path),
                }
            )
        summary.append(
            {
                "method": ablation,
                "method_label": ABLATION_LABELS[ablation],
                "result_path": str(path),
                "resolution": RESOLUTION,
                "number_of_modules": len(df),
                "unique_genes_assigned": len(assigned),
                "module_size_min": int(min(sizes)),
                "module_size_Q1": float(np.quantile(sizes, 0.25)),
                "module_size_median": float(np.quantile(sizes, 0.5)),
                "module_size_Q3": float(np.quantile(sizes, 0.75)),
                "module_size_max": int(max(sizes)),
                "genes_outside_605_count": len(outside),
                "uncovered_605_genes_count": len(universe - assigned),
            }
        )
    return pd.DataFrame(rows), pd.DataFrame(summary)


def read_reactome(path: Path, universe: set[str], norm_gene) -> list[dict]:
    gene_sets = []
    with path.open("r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3:
                continue
            term = parts[0]
            all_genes = {norm_gene(g) for g in parts[2:] if norm_gene(g)}
            universe_genes = all_genes & universe
            if len(universe_genes) >= 3:
                gene_sets.append({"term": term, "all_genes": all_genes, "universe_genes": universe_genes})
    return gene_sets


def run_benchmark(helpers, modules: pd.DataFrame, reactome_sets: list[dict], refs: dict[str, set[str]], universe: set[str]) -> tuple[pd.DataFrame, pd.DataFrame]:
    rows = []
    N = len(universe)
    for mod in modules.itertuples(index=False):
        module_genes = {g for g in str(mod.genes).split(";") if g}
        n = len(module_genes)
        for gs in reactome_sets:
            K = len(gs["universe_genes"])
            overlap = sorted(module_genes & gs["universe_genes"])
            k = len(overlap)
            p = helpers.hypergeom_sf(k, N, K, n) if K and n else 1.0
            row = {
                "method": mod.method,
                "method_label": mod.method_label,
                "module": mod.module,
                "reactome_term": gs["term"],
                "module_size": n,
                "reactome_size_in_605": K,
                "overlap_n": k,
                "overlap_genes": ";".join(overlap),
                "hypergeom_p": p,
            }
            for disease, genes in refs.items():
                support = sorted(gs["all_genes"] & genes)
                row[f"{disease.lower()}_highconf_gene_count"] = len(support)
                row[f"{disease.lower()}_highconf_genes"] = ";".join(support)
            rows.append(row)
    detail = pd.DataFrame(rows)
    detail["reactome_FDR"] = np.nan
    for method, idx in detail.groupby("method").groups.items():
        detail.loc[idx, "reactome_FDR"] = helpers.bh_fdr(detail.loc[idx, "hypergeom_p"].tolist())
    detail["significant_reactome_pathway"] = detail["reactome_FDR"] < 0.05

    summary_rows = []
    for method in ABLATION_ORDER:
        sig = detail[detail["method"].eq(method) & detail["significant_reactome_pathway"]].copy()
        sig_terms = set(sig["reactome_term"])
        for disease in ["HCC", "Cirrhosis"]:
            col = f"{disease.lower()}_highconf_gene_count"
            supported = set(sig.loc[sig[col] >= 2, "reactome_term"])
            summary_rows.append(
                {
                    "method": method,
                    "method_label": ABLATION_LABELS[method],
                    "disease": disease,
                    "reference": "local_highconf_ge1_source",
                    "n_significant_reactome_pathways": len(sig_terms),
                    "n_disease_supported_pathways": len(supported),
                    "supported_fraction": len(supported) / len(sig_terms) if sig_terms else np.nan,
                }
            )
    return detail, pd.DataFrame(summary_rows)


def build_contrast_summary(summary: pd.DataFrame) -> pd.DataFrame:
    rows = []
    full = summary[summary["method"].eq("A7_full_kmad")]
    for comparator in ABLATION_ORDER:
        if comparator == "A7_full_kmad":
            continue
        comp = summary[summary["method"].eq(comparator)]
        for disease in ["HCC", "Cirrhosis"]:
            f = full[full["disease"].eq(disease)].iloc[0]
            c = comp[comp["disease"].eq(disease)].iloc[0]
            rows.append(
                {
                    "contrast": f"A7_full_kmad_vs_{comparator}",
                    "comparator": comparator,
                    "comparator_label": ABLATION_LABELS[comparator],
                    "disease": disease,
                    "A6_supported_fraction": f["supported_fraction"],
                    "comparator_supported_fraction": c["supported_fraction"],
                    "delta_supported_fraction": f["supported_fraction"] - c["supported_fraction"],
                    "A6_supported_pathways": f["n_disease_supported_pathways"],
                    "comparator_supported_pathways": c["n_disease_supported_pathways"],
                    "delta_supported_pathways": f["n_disease_supported_pathways"] - c["n_disease_supported_pathways"],
                    "A6_significant_reactome_pathways": f["n_significant_reactome_pathways"],
                    "comparator_significant_reactome_pathways": c["n_significant_reactome_pathways"],
                }
            )
    return pd.DataFrame(rows)


def main() -> int:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    helpers = load_helpers()
    universe_genes = load_candidate_symbols(helpers.norm_gene)
    universe = set(universe_genes)
    modules, module_summary = load_ablation_modules(helpers.norm_gene, universe)
    refs = {
        "HCC": load_reference(LOCAL_REF_DIR / "hcc_local_highconf_ge1_source_genes.tsv"),
        "Cirrhosis": load_reference(LOCAL_REF_DIR / "cirrhosis_local_highconf_ge1_source_genes.tsv"),
    }
    reactome_sets = read_reactome(REACTOME_GMT, universe, helpers.norm_gene)
    detail, summary = run_benchmark(helpers, modules, reactome_sets, refs, universe)
    contrast = build_contrast_summary(summary)

    write_tsv(modules, OUT_DIR / "ablation_module_sets_used.tsv")
    write_tsv(module_summary, OUT_DIR / "ablation_module_source_summary.tsv")
    write_tsv(detail, OUT_DIR / "ablation_corepeel_highconf_pathway_detail.tsv")
    write_tsv(summary, OUT_DIR / "ablation_corepeel_highconf_pathway_summary.tsv")
    write_tsv(contrast, OUT_DIR / "A6_vs_ablation_contrast_summary.tsv")

    readme = "\n".join(
        [
            "# A0-A6 Core&Peel-style Open Targets high-confidence benchmark",
            "",
            f"Resolution: {RESOLUTION}",
            "Reactome enrichment background: 605 GSE63898 candidate genes.",
            "Significant pathway: module-Reactome BH FDR < 0.05.",
            "Disease-supported pathway: significant Reactome pathway containing at least two complete Open Targets local high-confidence disease genes.",
            "Primary contrast: A7 full K-MAD vs A2 topology-only DEWR for the contribution of semantic knowledge in the final K-MAD design.",
        ]
    )
    (OUT_DIR / "README.md").write_text(readme + "\n", encoding="utf-8")

    print("\nA0-A6 Core&Peel-style high-confidence ablation benchmark complete")
    print("\n1. Module inputs:")
    print(module_summary[["method", "method_label", "number_of_modules", "unique_genes_assigned", "module_size_median"]].to_string(index=False))
    print("\n2. Pathway benchmark summary:")
    print(summary.to_string(index=False))
    print("\n3. A6 full vs ablation contrasts:")
    print(contrast.to_string(index=False))
    print("\n4. Key semantic contrast:")
    key = contrast[contrast["comparator"].eq("A2_topology_only_dewr")]
    print(key.to_string(index=False))
    print("\n5. Outputs:")
    for path in [
        OUT_DIR / "ablation_module_source_summary.tsv",
        OUT_DIR / "ablation_corepeel_highconf_pathway_summary.tsv",
        OUT_DIR / "ablation_corepeel_highconf_pathway_detail.tsv",
        OUT_DIR / "A6_vs_ablation_contrast_summary.tsv",
        OUT_DIR / "README.md",
    ]:
        print(f"   {path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
