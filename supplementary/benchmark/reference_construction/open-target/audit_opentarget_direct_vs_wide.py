#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""Audit Open Targets direct/indirect API targets against local web-export TSVs."""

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
from pathlib import Path

import pandas as pd


ROOT = Path(PROJECT_ROOT + "/bib-kmad/benchmark-dataset/open-target")
OUT = ROOT / "api_audit"
GRAPHQL_URL = "https://api.platform.opentargets.org/api/v4/graphql"
PAGE_SIZE = 2000

DISEASES = {
    "HCC": {
        "id": "MONDO_0007256",
        "name": "hepatocellular carcinoma",
        "web_tsv": ROOT / "hcc.tsv",
    },
    "Cirrhosis": {
        "id": "MONDO_0005155",
        "name": "cirrhosis of liver",
        "web_tsv": ROOT / "cirrhosis.tsv",
    },
}

QUERY = """
query AssociatedTargets($efoId: String!, $index: Int!, $size: Int!, $enableIndirect: Boolean!) {
  disease(efoId: $efoId) {
    id
    name
    associatedTargets(page: {index: $index, size: $size}, enableIndirect: $enableIndirect) {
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


def ensure_out() -> None:
    OUT.mkdir(parents=True, exist_ok=True)


def post_graphql(variables: dict) -> dict:
    payload = json.dumps({"query": QUERY, "variables": variables}).encode("utf-8")
    req = urllib.request.Request(
        GRAPHQL_URL,
        data=payload,
        headers={"Content-Type": "application/json", "Accept": "application/json"},
        method="POST",
    )
    last_error = None
    for attempt in range(4):
        try:
            with urllib.request.urlopen(req, timeout=60) as response:
                data = json.loads(response.read().decode("utf-8"))
            if "errors" in data:
                raise RuntimeError(json.dumps(data["errors"]))
            return data["data"]["disease"]
        except (urllib.error.URLError, TimeoutError, RuntimeError) as exc:
            last_error = exc
            time.sleep(2 * (attempt + 1))
    raise RuntimeError(f"Open Targets GraphQL request failed after retries: {last_error}")


def fetch_associated_targets(efo_id: str, enable_indirect: bool) -> tuple[dict, pd.DataFrame]:
    first = post_graphql({
        "efoId": efo_id,
        "index": 0,
        "size": PAGE_SIZE,
        "enableIndirect": enable_indirect,
    })
    assoc = first["associatedTargets"]
    count = int(assoc["count"])
    rows = assoc["rows"]
    pages = math.ceil(count / PAGE_SIZE)
    for page_idx in range(1, pages):
        page = post_graphql({
            "efoId": efo_id,
            "index": page_idx,
            "size": PAGE_SIZE,
            "enableIndirect": enable_indirect,
        })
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
    df = pd.DataFrame(records).drop_duplicates(subset=["target_id", "symbol_std"])
    df["api_score"] = pd.to_numeric(df["api_score"], errors="coerce")
    meta = {"api_count": count, "api_rows_returned": len(rows), "unique_symbols": int(df["symbol_std"].nunique())}
    return meta, df


def read_web_tsv(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False, na_values=[])
    if "symbol" not in df.columns or "globalScore" not in df.columns:
        raise RuntimeError(f"Missing symbol/globalScore in {path}")
    df["symbol_std"] = df["symbol"].map(norm_symbol)
    df["web_score"] = pd.to_numeric(df["globalScore"].replace("No data", pd.NA), errors="coerce")
    return df[df["symbol_std"].ne("")].copy()


def score_stats(prefix: str, scores: pd.Series) -> dict:
    scores = pd.to_numeric(scores, errors="coerce").dropna()
    if scores.empty:
        return {
            f"{prefix}_score_min": pd.NA,
            f"{prefix}_score_q1": pd.NA,
            f"{prefix}_score_median": pd.NA,
            f"{prefix}_score_q3": pd.NA,
            f"{prefix}_score_max": pd.NA,
            f"{prefix}_score_ge_0_1": 0,
            f"{prefix}_score_ge_0_3": 0,
            f"{prefix}_score_ge_0_5": 0,
        }
    q = scores.quantile([0.25, 0.5, 0.75])
    return {
        f"{prefix}_score_min": float(scores.min()),
        f"{prefix}_score_q1": float(q.loc[0.25]),
        f"{prefix}_score_median": float(q.loc[0.5]),
        f"{prefix}_score_q3": float(q.loc[0.75]),
        f"{prefix}_score_max": float(scores.max()),
        f"{prefix}_score_ge_0_1": int((scores >= 0.1).sum()),
        f"{prefix}_score_ge_0_3": int((scores >= 0.3).sum()),
        f"{prefix}_score_ge_0_5": int((scores >= 0.5).sum()),
    }


def compare_symbol_sets(disease: str, mode: str, api_df: pd.DataFrame, web_df: pd.DataFrame) -> tuple[dict, pd.DataFrame]:
    api_symbols = set(api_df["symbol_std"])
    web_symbols = set(web_df["symbol_std"])
    inter = api_symbols & web_symbols
    api_only = api_symbols - web_symbols
    web_only = web_symbols - api_symbols
    rows = []
    for category, symbols in [
        ("intersection", inter),
        ("api_only", api_only),
        ("web_tsv_only", web_only),
    ]:
        for symbol in sorted(symbols):
            rows.append({"disease": disease, "api_mode": mode, "category": category, "symbol": symbol})
    summary = {
        "disease": disease,
        "api_mode": mode,
        "api_unique_symbols": len(api_symbols),
        "web_unique_symbols": len(web_symbols),
        "intersection_symbols": len(inter),
        "api_only_symbols": len(api_only),
        "web_tsv_only_symbols": len(web_only),
        "jaccard_api_vs_web": len(inter) / len(api_symbols | web_symbols) if (api_symbols | web_symbols) else pd.NA,
    }
    return summary, pd.DataFrame(rows)


def main() -> int:
    ensure_out()
    count_rows = []
    compare_rows = []
    diff_tables = []
    score_rows = []

    for disease, spec in DISEASES.items():
        web = read_web_tsv(spec["web_tsv"])
        web_collapsed = web.sort_values("web_score", ascending=False).drop_duplicates("symbol_std")
        web_collapsed.to_csv(OUT / f"{disease.lower()}_web_tsv_symbols.tsv", sep="\t", index=False)

        for enable_indirect in [False, True]:
            mode = "enableIndirect_false_direct_api" if not enable_indirect else "enableIndirect_true_api"
            meta, api_df = fetch_associated_targets(spec["id"], enable_indirect)
            api_df.insert(0, "disease", disease)
            api_df.insert(1, "disease_id", spec["id"])
            api_df.insert(2, "api_mode", mode)
            api_df.to_csv(OUT / f"{disease.lower()}_{mode}_targets.tsv", sep="\t", index=False)

            count_rows.append({
                "disease": disease,
                "disease_id": spec["id"],
                "disease_name": spec["name"],
                "api_mode": mode,
                "api_associatedTargets_count": meta["api_count"],
                "api_rows_returned": meta["api_rows_returned"],
                "api_unique_symbols": meta["unique_symbols"],
                "web_tsv_rows": len(web),
                "web_tsv_unique_symbols": int(web["symbol_std"].nunique()),
            })
            summary, diff = compare_symbol_sets(disease, mode, api_df, web)
            compare_rows.append(summary)
            diff_tables.append(diff)

            score_row = {"disease": disease, "api_mode": mode}
            score_row.update(score_stats("api", api_df["api_score"]))
            score_row.update(score_stats("web", web_collapsed["web_score"]))
            score_rows.append(score_row)

    counts = pd.DataFrame(count_rows)
    compare = pd.DataFrame(compare_rows)
    diffs = pd.concat(diff_tables, ignore_index=True) if diff_tables else pd.DataFrame()
    scores = pd.DataFrame(score_rows)

    counts.to_csv(OUT / "api_enableIndirect_counts.tsv", sep="\t", index=False)
    compare.to_csv(OUT / "api_vs_web_symbol_set_summary.tsv", sep="\t", index=False)
    diffs.to_csv(OUT / "api_vs_web_symbol_differences.tsv", sep="\t", index=False)
    scores.to_csv(OUT / "api_vs_web_score_distribution.tsv", sep="\t", index=False)

    print("\nOpen Targets API direct/indirect vs web TSV audit complete")
    print("1. associatedTargets counts:")
    for row in counts.to_dict("records"):
        print(
            f"   {row['disease']} {row['api_mode']}: "
            f"api_count={row['api_associatedTargets_count']}, "
            f"api_unique_symbols={row['api_unique_symbols']}, "
            f"web_unique_symbols={row['web_tsv_unique_symbols']}"
        )
    print("\n2. API vs web symbol set comparison:")
    for row in compare.to_dict("records"):
        print(
            f"   {row['disease']} {row['api_mode']}: "
            f"intersection={row['intersection_symbols']}, "
            f"api_only={row['api_only_symbols']}, "
            f"web_only={row['web_tsv_only_symbols']}, "
            f"jaccard={row['jaccard_api_vs_web']:.6f}"
        )
    print("\n3. Score distribution files:")
    print(f"   {OUT / 'api_vs_web_score_distribution.tsv'}")
    print("\n4. Output files:")
    for path in [
        OUT / "api_enableIndirect_counts.tsv",
        OUT / "api_vs_web_symbol_set_summary.tsv",
        OUT / "api_vs_web_symbol_differences.tsv",
        OUT / "api_vs_web_score_distribution.tsv",
    ]:
        print(f"   {path}")
    print("\nInterpretation checkpoint:")
    print("   If enableIndirect=false is nearly identical to the web TSV, Open Targets direct/indirect toggling does not solve the wide-reference saturation issue for this use case.")
    print("   The next benchmark definition should then use a high-confidence evidence subset rather than all Open Targets disease-associated targets.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
