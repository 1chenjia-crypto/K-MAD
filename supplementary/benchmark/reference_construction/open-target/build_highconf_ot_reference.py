#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""Build high-confidence Open Targets direct disease-gene reference audit.

This script does not run module/pathway benchmarks. It only audits whether a
predefined evidence-source subset yields disease references of usable size.
"""

from __future__ import annotations
# --- K-MAD release: project-root resolution (added during packaging) -----------
import os as _os
PROJECT_ROOT = _os.environ.get(
    'KMAD_PROJECT_ROOT',
    _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')))
# -------------------------------------------------------------------------------

import json
import math
import time
import urllib.error
import urllib.request
from collections import defaultdict
from pathlib import Path

import pandas as pd


ROOT = Path(PROJECT_ROOT + "/bib-kmad/benchmark-dataset/open-target")
PROJECT_ROOT = Path(PROJECT_ROOT)
OUT = ROOT / "highconf_reference_audit"
GRAPHQL_URL = "https://api.platform.opentargets.org/api/v4/graphql"
PAGE_SIZE = 2000

DISEASES = {
    "HCC": {
        "id": "MONDO_0007256",
        "name": "hepatocellular carcinoma",
    },
    "Cirrhosis": {
        "id": "MONDO_0005155",
        "name": "cirrhosis of liver",
    },
}

CANDIDATE_605 = PROJECT_ROOT / "GSE63898_cirrhosis_hcc" / "GSE63898_sig_genes_p0.01_logFC1.0.csv"

HIGHCONF_SOURCES = [
    ("gwas_credible_sets", "genetic"),
    ("gene_burden", "genetic"),
    ("eva", "curated_disease_or_variant"),
    ("genomics_england", "curated_disease_or_variant"),
    ("gene2phenotype", "curated_disease_or_variant"),
    ("uniprot_variants", "curated_disease_or_variant"),
    ("orphanet", "curated_disease_or_variant"),
    ("clingen", "curated_disease_or_variant"),
    ("cancer_gene_census", "somatic_cancer"),
    ("intogen", "somatic_cancer"),
    ("eva_somatic", "somatic_cancer"),
    ("cancer_biomarkers", "somatic_cancer"),
]

EXCLUDED_MAIN_SOURCES = [
    ("europepmc", "literature_text_mining"),
    ("uniprot_literature", "literature"),
    ("reactome", "pathway_circularity_risk"),
    ("expression_atlas", "expression_circularity_risk"),
    ("impc", "animal_model"),
]

QUERY = """
query AssociatedTargets($efoId: String!, $index: Int!, $size: Int!, $enableIndirect: Boolean!, $datasources: [DatasourceSettingsInput!]) {
  disease(efoId: $efoId) {
    id
    name
    associatedTargets(page: {index: $index, size: $size}, enableIndirect: $enableIndirect, datasources: $datasources) {
      count
      rows {
        score
        target {
          id
          approvedSymbol
          approvedName
        }
      }
    }
  }
}
"""


def norm_symbol(value) -> str:
    if pd.isna(value):
        return ""
    return str(value).replace("\ufeff", "").strip().upper()


def post_graphql(variables: dict) -> dict:
    payload = json.dumps({"query": QUERY, "variables": variables}).encode("utf-8")
    req = urllib.request.Request(
        GRAPHQL_URL,
        data=payload,
        headers={"Content-Type": "application/json", "Accept": "application/json"},
        method="POST",
    )
    last_error = None
    for attempt in range(5):
        try:
            with urllib.request.urlopen(req, timeout=90) as response:
                data = json.loads(response.read().decode("utf-8"))
            if "errors" in data:
                raise RuntimeError(json.dumps(data["errors"]))
            return data["data"]["disease"]
        except (urllib.error.URLError, TimeoutError, RuntimeError) as exc:
            last_error = exc
            time.sleep(2 * (attempt + 1))
    raise RuntimeError(f"Open Targets GraphQL request failed after retries: {last_error}")


def datasource_settings(datasource_id: str | None) -> list[dict] | None:
    if datasource_id is None:
        return None
    return [{"id": datasource_id, "weight": 1.0, "propagate": False, "required": True}]


def fetch_targets(disease_id: str, datasource_id: str | None) -> tuple[int, pd.DataFrame]:
    variables = {
        "efoId": disease_id,
        "index": 0,
        "size": PAGE_SIZE,
        "enableIndirect": False,
        "datasources": datasource_settings(datasource_id),
    }
    first = post_graphql(variables)
    assoc = first["associatedTargets"]
    count = int(assoc["count"])
    rows = list(assoc["rows"])
    pages = math.ceil(count / PAGE_SIZE)
    for page_idx in range(1, pages):
        variables["index"] = page_idx
        page = post_graphql(variables)
        rows.extend(page["associatedTargets"]["rows"])
    records = []
    for row in rows:
        target = row.get("target") or {}
        records.append({
            "target_id": target.get("id"),
            "symbol": target.get("approvedSymbol"),
            "symbol_std": norm_symbol(target.get("approvedSymbol")),
            "approved_name": target.get("approvedName"),
            "api_score": row.get("score"),
        })
    df = pd.DataFrame(records)
    if df.empty:
        df = pd.DataFrame(columns=["target_id", "symbol", "symbol_std", "approved_name", "api_score"])
    df = df[df["symbol_std"].ne("")].drop_duplicates(subset=["target_id", "symbol_std"]).copy()
    df["api_score"] = pd.to_numeric(df["api_score"], errors="coerce")
    return count, df


def read_candidate_605() -> set[str]:
    df = pd.read_csv(CANDIDATE_605, dtype=str)
    symbols = df.iloc[:, 0].map(norm_symbol)
    symbols = {s for s in symbols if s}
    if len(symbols) != 605:
        raise RuntimeError(f"Expected 605 unique candidate genes, found {len(symbols)} from {CANDIDATE_605}")
    return symbols


def write_tsv(df: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, sep="\t", index=False)


def build_reference_rows(source_targets: pd.DataFrame, min_sources: int, disease: str, universe: set[str]) -> pd.DataFrame:
    if source_targets.empty:
        return pd.DataFrame(columns=[
            "disease", "symbol", "target_id", "approved_name", "n_highconf_sources",
            "highconf_sources", "highconf_source_groups", "max_filtered_api_score", "in_605_universe",
        ])
    grouped = (
        source_targets.groupby(["symbol_std", "target_id"], as_index=False)
        .agg(
            symbol=("symbol", "first"),
            approved_name=("approved_name", "first"),
            n_highconf_sources=("datasource_id", "nunique"),
            highconf_sources=("datasource_id", lambda x: ";".join(sorted(set(x)))),
            highconf_source_groups=("source_group", lambda x: ";".join(sorted(set(x)))),
            max_filtered_api_score=("api_score", "max"),
        )
    )
    out = grouped[grouped["n_highconf_sources"] >= min_sources].copy()
    out.insert(0, "disease", disease)
    out["in_605_universe"] = out["symbol_std"].isin(universe)
    out = out.rename(columns={"symbol_std": "symbol_normalized"})
    return out.sort_values(["n_highconf_sources", "max_filtered_api_score", "symbol"], ascending=[False, False, True])


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    universe = read_candidate_605()

    source_target_tables = []
    all_direct_tables = []
    source_composition_rows = []
    summary_rows = []

    for disease, spec in DISEASES.items():
        print(f"Fetching all direct associated targets: {disease} {spec['id']}", flush=True)
        all_count, all_df = fetch_targets(spec["id"], None)
        all_df.insert(0, "disease", disease)
        all_df.insert(1, "disease_id", spec["id"])
        all_df["in_605_universe"] = all_df["symbol_std"].isin(universe)
        all_direct_tables.append(all_df)

        disease_source_tables = []
        for datasource_id, source_group in HIGHCONF_SOURCES:
            print(f"Fetching high-confidence source: {disease} {datasource_id}", flush=True)
            api_count, df = fetch_targets(spec["id"], datasource_id)
            df.insert(0, "disease", disease)
            df.insert(1, "disease_id", spec["id"])
            df.insert(2, "datasource_id", datasource_id)
            df.insert(3, "source_group", source_group)
            df["api_count_for_source"] = api_count
            df["in_605_universe"] = df["symbol_std"].isin(universe)
            disease_source_tables.append(df)
            source_composition_rows.append({
                "disease": disease,
                "disease_id": spec["id"],
                "datasource_id": datasource_id,
                "source_group": source_group,
                "api_associatedTargets_count": api_count,
                "unique_symbols": int(df["symbol_std"].nunique()),
                "symbols_in_605": int(df.loc[df["in_605_universe"], "symbol_std"].nunique()),
            })

        source_targets = pd.concat(disease_source_tables, ignore_index=True) if disease_source_tables else pd.DataFrame()
        source_target_tables.append(source_targets)

        ref_ge1 = build_reference_rows(source_targets, 1, disease, universe)
        ref_ge2 = build_reference_rows(source_targets, 2, disease, universe)
        write_tsv(ref_ge1, OUT / f"{disease.lower()}_highconf_ge1_source_genes.tsv")
        write_tsv(ref_ge2, OUT / f"{disease.lower()}_highconf_ge2_sources_genes.tsv")
        write_tsv(all_df, OUT / f"{disease.lower()}_all_direct_targets.tsv")

        for reference_name, df_ref in [
            ("all_direct", all_df.rename(columns={"symbol_std": "symbol_normalized"})),
            ("highconf_ge1_source", ref_ge1),
            ("highconf_ge2_sources", ref_ge2),
        ]:
            symbol_col = "symbol_normalized" if "symbol_normalized" in df_ref.columns else "symbol_std"
            symbols = set(df_ref[symbol_col]) if symbol_col in df_ref.columns else set()
            summary_rows.append({
                "reference": reference_name,
                "disease": disease,
                "disease_id": spec["id"],
                "genes": len(symbols),
                "genes_in_605": len(symbols & universe),
                "fraction_of_605": len(symbols & universe) / len(universe),
            })

    all_direct = pd.concat(all_direct_tables, ignore_index=True)
    all_source_targets = pd.concat(source_target_tables, ignore_index=True)
    source_composition = pd.DataFrame(source_composition_rows)
    summary = pd.DataFrame(summary_rows)

    write_tsv(all_direct, OUT / "all_direct_targets_enableIndirect_false.tsv")
    write_tsv(all_source_targets, OUT / "highconf_datasource_target_sets.tsv")
    write_tsv(source_composition, OUT / "highconf_source_composition.tsv")
    write_tsv(summary, OUT / "highconf_reference_summary.tsv")
    write_tsv(pd.DataFrame(HIGHCONF_SOURCES, columns=["datasource_id", "source_group"]), OUT / "included_highconf_sources.tsv")
    write_tsv(pd.DataFrame(EXCLUDED_MAIN_SOURCES, columns=["datasource_id", "exclusion_reason"]), OUT / "excluded_main_sources.tsv")

    pivot = summary.pivot(index="reference", columns="disease", values=["genes", "genes_in_605", "fraction_of_605"])
    print("\nHigh-confidence Open Targets reference audit complete")
    print("1. Reference size summary:")
    print(summary.to_string(index=False))
    print("\n2. Per-source composition:")
    print(source_composition.sort_values(["disease", "source_group", "datasource_id"]).to_string(index=False))
    print("\n3. Output files:")
    for path in [
        OUT / "highconf_reference_summary.tsv",
        OUT / "highconf_source_composition.tsv",
        OUT / "highconf_datasource_target_sets.tsv",
        OUT / "all_direct_targets_enableIndirect_false.tsv",
        OUT / "hcc_highconf_ge1_source_genes.tsv",
        OUT / "hcc_highconf_ge2_sources_genes.tsv",
        OUT / "cirrhosis_highconf_ge1_source_genes.tsv",
        OUT / "cirrhosis_highconf_ge2_sources_genes.tsv",
        OUT / "included_highconf_sources.tsv",
        OUT / "excluded_main_sources.tsv",
    ]:
        print(f"   {path}")
    print("\nInterpretation checkpoint:")
    print("   Use highconf_ge1_source as the planned primary Core&Peel-style reference only if it substantially reduces HCC saturation versus all_direct.")
    print("   Use highconf_ge2_sources as the predefined sensitivity reference if ge1 remains too broad.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
