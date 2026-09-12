#!/usr/bin/env python3
"""
Build high-confidence Open Targets disease-gene references from local web-export TSVs.

This script intentionally does not call the Open Targets API. The local TSVs are
web-exported wide association tables, so the high-confidence references are named
as evidence-filtered subsets of the local export rather than direct-only targets.
"""

from __future__ import annotations
# --- K-MAD release: project-root resolution (added during packaging) -----------
import os as _os
PROJECT_ROOT = _os.environ.get(
    'KMAD_PROJECT_ROOT',
    _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')))
# -------------------------------------------------------------------------------

import math
from pathlib import Path

import pandas as pd


ROOT = Path(PROJECT_ROOT + "/bib-kmad")
OT_DIR = ROOT / "benchmark-dataset" / "open-target"
OUT_DIR = OT_DIR / "highconf_reference_audit_local_tsv"

INPUTS = {
    "HCC": {
        "disease_id": "MONDO_0007256",
        "path": OT_DIR / "hcc.tsv",
        "prefix": "hcc",
    },
    "Cirrhosis": {
        "disease_id": "MONDO_0005155",
        "path": OT_DIR / "cirrhosis.tsv",
        "prefix": "cirrhosis",
    },
}

CANDIDATE_605 = Path(
    PROJECT_ROOT + "/GSE63898_cirrhosis_hcc/"
    "GSE63898_sig_genes_p0.01_logFC1.0.csv"
)

HIGHCONF_SOURCES = {
    "gwasCredibleSets": "genetic",
    "geneBurden": "genetic",
    "eva": "curated_disease_or_variant",
    "genomicsEngland": "curated_disease_or_variant",
    "gene2Phenotype": "curated_disease_or_variant",
    "uniprotVariants": "curated_disease_or_variant",
    "orphanet": "curated_disease_or_variant",
    "clingen": "curated_disease_or_variant",
    "cancerGeneCensus": "somatic_cancer",
    "intogen": "somatic_cancer",
    "evaSomatic": "somatic_cancer",
    "cancerBiomarkers": "somatic_cancer",
}

EXCLUDED_MAIN_SOURCES = {
    "europepmc": "literature",
    "uniprotLiterature": "literature",
    "reactome": "pathway",
    "expressionAtlas": "expression",
    "impc": "animal_model",
}


def norm_symbol(value: object) -> str:
    if pd.isna(value):
        return ""
    return str(value).strip().upper()


def to_numeric(series: pd.Series) -> pd.Series:
    return pd.to_numeric(series.replace({"No data": pd.NA, "": pd.NA}), errors="coerce")


def load_candidate_symbols(path: Path) -> set[str]:
    df = pd.read_csv(path)
    gene_col = None
    for col in df.columns:
        lower = col.lower()
        if lower in {"symbol", "gene", "gene_symbol", "genesymbol"} or "gene" in lower:
            gene_col = col
            break
    if gene_col is None and len(df.columns) > 0:
        first_col = df.columns[0]
        first_values = df[first_col].dropna().astype(str)
        if first_col.startswith("Unnamed") or first_col == "":
            gene_col = first_col
        elif first_values.str.fullmatch(r"[A-Za-z0-9_.-]+").mean() > 0.9:
            gene_col = first_col
    if gene_col is None:
        raise ValueError(f"Could not identify gene column in {path}")
    genes = {norm_symbol(x) for x in df[gene_col]}
    genes.discard("")
    if len(genes) != 605:
        raise ValueError(f"Expected 605 candidate genes, found {len(genes)} in {path}")
    return genes


def read_ot_table(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t", dtype=str)
    if "symbol" not in df.columns:
        raise ValueError(f"Missing symbol column in {path}")
    df["symbol_original"] = df["symbol"]
    df["symbol_norm"] = df["symbol"].map(norm_symbol)
    df = df[df["symbol_norm"] != ""].copy()
    if "globalScore" in df.columns:
        df["globalScore_numeric"] = to_numeric(df["globalScore"])
    else:
        df["globalScore_numeric"] = math.nan
    for source in set(HIGHCONF_SOURCES) | set(EXCLUDED_MAIN_SOURCES):
        if source in df.columns:
            df[f"{source}_numeric"] = to_numeric(df[source])
    return df


def collapse_by_symbol(df: pd.DataFrame) -> pd.DataFrame:
    rows = []
    numeric_source_cols = [
        f"{source}_numeric"
        for source in sorted(set(HIGHCONF_SOURCES) | set(EXCLUDED_MAIN_SOURCES))
        if f"{source}_numeric" in df.columns
    ]
    for symbol, sub in df.groupby("symbol_norm", sort=True):
        row = {
            "symbol": symbol,
            "symbol_original_examples": ";".join(sorted(set(sub["symbol_original"].dropna().astype(str))))[:500],
            "globalScore": sub["globalScore_numeric"].max(skipna=True),
        }
        for col in numeric_source_cols:
            row[col.replace("_numeric", "")] = sub[col].max(skipna=True)
        rows.append(row)
    return pd.DataFrame(rows)


def add_reference_flags(collapsed: pd.DataFrame) -> pd.DataFrame:
    out = collapsed.copy()
    present_cols = []
    for source in HIGHCONF_SOURCES:
        if source not in out.columns:
            out[source] = pd.NA
        flag_col = f"{source}_present"
        out[flag_col] = to_numeric(out[source]).fillna(0) > 0
        present_cols.append(flag_col)
    out["n_highconf_sources"] = out[present_cols].sum(axis=1).astype(int)
    out["highconf_source_ids"] = out.apply(
        lambda row: ";".join([s for s in HIGHCONF_SOURCES if bool(row[f"{s}_present"])]),
        axis=1,
    )
    out["highconf_source_groups"] = out["highconf_source_ids"].map(
        lambda value: ";".join(sorted({HIGHCONF_SOURCES[s] for s in value.split(";") if s}))
    )
    return out


def score_stats(values: pd.Series) -> dict[str, float | int]:
    x = pd.to_numeric(values, errors="coerce").dropna()
    if x.empty:
        return {
            "score_min": math.nan,
            "score_q1": math.nan,
            "score_median": math.nan,
            "score_q3": math.nan,
            "score_max": math.nan,
        }
    return {
        "score_min": x.min(),
        "score_q1": x.quantile(0.25),
        "score_median": x.quantile(0.50),
        "score_q3": x.quantile(0.75),
        "score_max": x.max(),
    }


def write_gene_set(df: pd.DataFrame, disease: str, reference: str, out_path: Path) -> None:
    cols = [
        "symbol",
        "globalScore",
        "n_highconf_sources",
        "highconf_source_ids",
        "highconf_source_groups",
    ]
    gene_set = df.loc[:, cols].copy()
    gene_set.insert(1, "disease", disease)
    gene_set.insert(2, "reference", reference)
    gene_set.to_csv(out_path, sep="\t", index=False)


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    universe = load_candidate_symbols(CANDIDATE_605)

    summary_rows = []
    source_rows = []
    matrix_rows = []
    score_rows = []

    for disease, meta in INPUTS.items():
        raw = read_ot_table(meta["path"])
        collapsed = add_reference_flags(collapse_by_symbol(raw))
        collapsed["disease"] = disease
        collapsed["disease_id"] = meta["disease_id"]
        collapsed["in_605"] = collapsed["symbol"].isin(universe)
        matrix_rows.append(collapsed)

        references = {
            "local_web_wide_all_symbols": collapsed,
            "local_highconf_ge1_source": collapsed[collapsed["n_highconf_sources"] >= 1],
            "local_highconf_ge2_sources": collapsed[collapsed["n_highconf_sources"] >= 2],
        }
        for reference, ref_df in references.items():
            stats = score_stats(ref_df["globalScore"])
            summary_rows.append(
                {
                    "reference": reference,
                    "disease": disease,
                    "disease_id": meta["disease_id"],
                    "genes": len(ref_df),
                    "genes_in_605": int(ref_df["in_605"].sum()),
                    "fraction_of_605": int(ref_df["in_605"].sum()) / 605,
                    **stats,
                }
            )

        write_gene_set(
            references["local_highconf_ge1_source"],
            disease,
            "local_highconf_ge1_source",
            OUT_DIR / f"{meta['prefix']}_local_highconf_ge1_source_genes.tsv",
        )
        write_gene_set(
            references["local_highconf_ge2_sources"],
            disease,
            "local_highconf_ge2_sources",
            OUT_DIR / f"{meta['prefix']}_local_highconf_ge2_sources_genes.tsv",
        )

        for source, group in HIGHCONF_SOURCES.items():
            if source in collapsed.columns:
                has_source = to_numeric(collapsed[source]).fillna(0) > 0
                values = collapsed.loc[has_source, source]
            else:
                has_source = pd.Series(False, index=collapsed.index)
                values = pd.Series(dtype=float)
            source_rows.append(
                {
                    "disease": disease,
                    "disease_id": meta["disease_id"],
                    "datasource": source,
                    "source_group": group,
                    "genes_with_source": int(has_source.sum()),
                    "genes_with_source_in_605": int(collapsed.loc[has_source, "in_605"].sum()),
                    **score_stats(values),
                }
            )

        for source, group in EXCLUDED_MAIN_SOURCES.items():
            if source in collapsed.columns:
                has_source = to_numeric(collapsed[source]).fillna(0) > 0
                values = collapsed.loc[has_source, source]
            else:
                has_source = pd.Series(False, index=collapsed.index)
                values = pd.Series(dtype=float)
            source_rows.append(
                {
                    "disease": disease,
                    "disease_id": meta["disease_id"],
                    "datasource": source,
                    "source_group": f"excluded_main:{group}",
                    "genes_with_source": int(has_source.sum()),
                    "genes_with_source_in_605": int(collapsed.loc[has_source, "in_605"].sum()),
                    **score_stats(values),
                }
            )

    summary = pd.DataFrame(summary_rows)
    source_summary = pd.DataFrame(source_rows)
    matrix = pd.concat(matrix_rows, ignore_index=True)

    included = pd.DataFrame(
        [{"datasource": k, "source_group": v} for k, v in HIGHCONF_SOURCES.items()]
    )
    excluded = pd.DataFrame(
        [{"datasource": k, "exclusion_reason": v} for k, v in EXCLUDED_MAIN_SOURCES.items()]
    )

    summary.to_csv(OUT_DIR / "local_highconf_reference_summary.tsv", sep="\t", index=False)
    source_summary.to_csv(OUT_DIR / "local_highconf_source_composition.tsv", sep="\t", index=False)
    matrix.to_csv(OUT_DIR / "local_highconf_gene_source_matrix.tsv", sep="\t", index=False)
    included.to_csv(OUT_DIR / "included_highconf_sources.tsv", sep="\t", index=False)
    excluded.to_csv(OUT_DIR / "excluded_main_sources.tsv", sep="\t", index=False)

    readme = f"""# Local TSV Open Targets high-confidence reference audit

Inputs:
- `{INPUTS['HCC']['path']}`
- `{INPUTS['Cirrhosis']['path']}`
- candidate universe: `{CANDIDATE_605}`

These references are built from local Open Targets web-export TSVs. They are not
called direct associations. `local_web_wide_all_symbols` is the full local web
export after symbol normalization. `local_highconf_ge1_source` and
`local_highconf_ge2_sources` retain genes with at least one or at least two
predefined high-confidence evidence-source columns with value > 0.

High-confidence evidence sources are genetic, curated disease/variant, and
somatic cancer sources. Literature, Reactome, expression, and animal-model
sources are excluded from the main reference definition.
"""
    (OUT_DIR / "README.md").write_text(readme)

    display = summary.pivot(index="reference", columns="disease", values=["genes", "genes_in_605"])
    print("\nLocal TSV high-confidence Open Targets reference audit complete")
    print("\n1. Reference size summary:")
    print(summary.to_string(index=False))
    print("\n2. Compact table:")
    print(display.to_string())
    print("\n3. Evidence-source composition:")
    print(source_summary.to_string(index=False))
    print("\n4. Output directory:")
    print(OUT_DIR)


if __name__ == "__main__":
    main()
