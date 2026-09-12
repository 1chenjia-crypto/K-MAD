#!/usr/bin/env python3
"""Core&Peel-style pathway benchmark using local high-confidence Open Targets TSV subsets."""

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
OUT_DIR = OPEN_TARGET_DIR / "corepeel_highconf_local_tsv_benchmark"
WIDE_PIPELINE = OPEN_TARGET_DIR / "analysis" / "run_opentarget_benchmark.py"
REACTOME_GMT = PROJECT_ROOT / "KMAP" / "resources" / "enrichment_db" / "Reactome_2022.gmt"


def load_wide_pipeline_module():
    spec = importlib.util.spec_from_file_location("wide_ot_pipeline", WIDE_PIPELINE)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Could not import helper pipeline from {WIDE_PIPELINE}")
    module = importlib.util.module_from_spec(spec)
    sys.modules["wide_ot_pipeline"] = module
    spec.loader.exec_module(module)
    return module


def write_tsv(df: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, sep="\t", index=False)


def load_reference(path: Path) -> set[str]:
    df = pd.read_csv(path, sep="\t", dtype=str)
    if "symbol" not in df.columns:
        raise ValueError(f"Missing symbol column in {path}")
    return {str(x).strip().upper() for x in df["symbol"].dropna() if str(x).strip()}


def read_reactome_full_and_universe(path: Path, universe: set[str], norm_gene) -> list[dict]:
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
                gene_sets.append(
                    {
                        "term": term,
                        "all_genes": all_genes,
                        "universe_genes": universe_genes,
                    }
                )
    return gene_sets


def run_pathway_benchmark(helpers, modules: pd.DataFrame, reactome_sets: list[dict], refs: dict[str, set[str]], universe: set[str]) -> tuple[pd.DataFrame, pd.DataFrame]:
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
                "module": mod.module,
                "reactome_term": gs["term"],
                "module_size": n,
                "reactome_size_in_605": K,
                "overlap_n": k,
                "overlap_genes": ";".join(overlap),
                "hypergeom_p": p,
            }
            for disease, genes in refs.items():
                support_genes = sorted(gs["all_genes"] & genes)
                row[f"{disease.lower()}_highconf_gene_count"] = len(support_genes)
                row[f"{disease.lower()}_highconf_genes"] = ";".join(support_genes)
            rows.append(row)

    detail = pd.DataFrame(rows)
    detail["reactome_FDR"] = np.nan
    for method, idx in detail.groupby("method").groups.items():
        detail.loc[idx, "reactome_FDR"] = helpers.bh_fdr(detail.loc[idx, "hypergeom_p"].tolist())
    detail["significant_reactome_pathway"] = detail["reactome_FDR"] < 0.05

    summary_rows = []
    for method in helpers.METHOD_ORDER:
        method_df = detail[detail["method"].eq(method)]
        sig = method_df[method_df["significant_reactome_pathway"]].copy()
        unique_sig_terms = set(sig["reactome_term"])
        for disease in ["HCC", "Cirrhosis"]:
            count_col = f"{disease.lower()}_highconf_gene_count"
            supported_terms = set(sig.loc[sig[count_col] >= 2, "reactome_term"])
            denom = len(unique_sig_terms)
            summary_rows.append(
                {
                    "method": method,
                    "disease": disease,
                    "reference": "local_highconf_ge1_source",
                    "n_significant_reactome_pathways": denom,
                    "n_disease_supported_pathways": len(supported_terms),
                    "supported_fraction": len(supported_terms) / denom if denom else np.nan,
                }
            )
    summary = pd.DataFrame(summary_rows)
    return detail, summary


def source_composition_decision(ref_sizes: dict[str, int]) -> pd.DataFrame:
    source = pd.read_csv(LOCAL_REF_DIR / "local_highconf_source_composition.tsv", sep="\t")
    highconf = source[~source["source_group"].astype(str).str.startswith("excluded_main:")].copy()
    highconf["reference_genes"] = highconf["disease"].map(ref_sizes)
    highconf["share_of_ge1_reference"] = highconf["genes_with_source"] / highconf["reference_genes"]
    highconf["flag_single_source_dominance"] = highconf["share_of_ge1_reference"] >= 0.90
    return highconf


def main() -> int:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    helpers = load_wide_pipeline_module()

    candidate_path, universe_genes, _candidate_scan = helpers.locate_candidate_universe()
    universe = set(universe_genes)
    modules, module_summary = helpers.load_modules(universe)
    reactome_sets = read_reactome_full_and_universe(REACTOME_GMT, universe, helpers.norm_gene)

    refs = {
        "HCC": load_reference(LOCAL_REF_DIR / "hcc_local_highconf_ge1_source_genes.tsv"),
        "Cirrhosis": load_reference(LOCAL_REF_DIR / "cirrhosis_local_highconf_ge1_source_genes.tsv"),
    }
    ref_sizes = {k: len(v) for k, v in refs.items()}

    composition = source_composition_decision(ref_sizes)
    write_tsv(composition, OUT_DIR / "source_composition_highconf_ge1_audit.tsv")

    freeze_decision = pd.DataFrame(
        [
            {
                "reference": "HCC local_highconf_ge1_source",
                "genes": ref_sizes["HCC"],
                "genes_in_605": int(pd.read_csv(LOCAL_REF_DIR / "hcc_local_highconf_ge1_source_genes.tsv", sep="\t")["symbol"].str.upper().isin(universe).sum()),
                "decision": "freeze_as_primary_reference",
                "rationale": "The set is defined by pre-specified genetic, curated disease/variant and somatic cancer evidence. The largest contributor is cancerGeneCensus, a planned somatic cancer source, not an excluded literature/pathway/expression source.",
            },
            {
                "reference": "Cirrhosis local_highconf_ge1_source",
                "genes": ref_sizes["Cirrhosis"],
                "genes_in_605": int(pd.read_csv(LOCAL_REF_DIR / "cirrhosis_local_highconf_ge1_source_genes.tsv", sep="\t")["symbol"].str.upper().isin(universe).sum()),
                "decision": "freeze_as_primary_reference",
                "rationale": "The set is mainly supported by GWAS credible sets, a planned high-confidence genetic source, with no excluded literature/pathway/expression source included.",
            },
        ]
    )
    write_tsv(freeze_decision, OUT_DIR / "frozen_reference_decision.tsv")

    detail, summary = run_pathway_benchmark(helpers, modules, reactome_sets, refs, universe)
    write_tsv(detail, OUT_DIR / "corepeel_highconf_pathway_detail.tsv")
    write_tsv(summary, OUT_DIR / "corepeel_highconf_pathway_summary.tsv")
    write_tsv(module_summary, OUT_DIR / "module_source_summary.tsv")

    readme = "\n".join(
        [
            "# Core&Peel-style Open Targets high-confidence local TSV benchmark",
            "",
            "This benchmark uses frozen modules from K-MAD, Leiden, Louvain, MCODE, MCL and ClusterONE.",
            "Reactome enrichment is computed with the 605 candidate genes as the statistical universe.",
            "A significant pathway is a module-Reactome enrichment with BH FDR < 0.05.",
            "A disease-supported pathway contains at least two genes from the complete local Open Targets high-confidence reference.",
            "",
            "Primary references:",
            f"- HCC local_highconf_ge1_source: {ref_sizes['HCC']} genes",
            f"- Cirrhosis local_highconf_ge1_source: {ref_sizes['Cirrhosis']} genes",
            "",
            "The local web-export wide associations are not called direct associations.",
        ]
    )
    (OUT_DIR / "README.md").write_text(readme + "\n", encoding="utf-8")

    print("\nCore&Peel-style high-confidence local TSV benchmark complete")
    print("\n1. Frozen high-confidence references:")
    for row in freeze_decision.to_dict("records"):
        print(f"   {row['reference']}: genes = {row['genes']}; genes in 605 = {row['genes_in_605']}; decision = {row['decision']}")
    print("\n2. Source composition audit:")
    keep_cols = ["disease", "datasource", "source_group", "genes_with_source", "share_of_ge1_reference", "flag_single_source_dominance"]
    print(composition[keep_cols].to_string(index=False))
    print("\n3. Reactome benchmark summary:")
    print(summary.to_string(index=False))
    print("\n4. Outputs:")
    for path in [
        OUT_DIR / "source_composition_highconf_ge1_audit.tsv",
        OUT_DIR / "frozen_reference_decision.tsv",
        OUT_DIR / "corepeel_highconf_pathway_detail.tsv",
        OUT_DIR / "corepeel_highconf_pathway_summary.tsv",
        OUT_DIR / "module_source_summary.tsv",
        OUT_DIR / "README.md",
    ]:
        print(f"   {path}")
    print("\n5. Inputs:")
    print(f"   candidate universe = {candidate_path}")
    print(f"   Reactome GMT = {REACTOME_GMT}")
    print(f"   HCC reference = {LOCAL_REF_DIR / 'hcc_local_highconf_ge1_source_genes.tsv'}")
    print(f"   Cirrhosis reference = {LOCAL_REF_DIR / 'cirrhosis_local_highconf_ge1_source_genes.tsv'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
