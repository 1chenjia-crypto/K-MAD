# tools/dewr_tools/ppi_tools.py
# -*- coding: utf-8 -*-

import os
import numpy as np
import pandas as pd

from tools.shared.text_utils import normalize_gene


def load_ppi(ppi_file: str) -> pd.DataFrame:
    """
    Robust PPI loader.

    Supported formats:
      1. gene1,gene2,combined_score,weight
      2. gene1,gene2,score,weight
      3. gene1,gene2,combined_score
      4. gene1,gene2,weight
      5. preferredName_A,preferredName_B,score

    Standard output columns:
      gene1, gene2, score, weight, score_norm
    """
    if not os.path.exists(ppi_file):
        raise FileNotFoundError(f"PPI file not found: {ppi_file}")

    df = pd.read_csv(ppi_file, sep=None, engine="python", encoding="utf-8-sig")
    df.columns = [str(c).replace("\ufeff", "").strip() for c in df.columns]

    # Compatibility with STRING-like naming
    if "gene1" not in df.columns or "gene2" not in df.columns:
        if "preferredName_A" in df.columns and "preferredName_B" in df.columns:
            df = df.rename(columns={
                "preferredName_A": "gene1",
                "preferredName_B": "gene2",
                "score": "combined_score",
            })
        elif "protein1" in df.columns and "protein2" in df.columns:
            df = df.rename(columns={
                "protein1": "gene1",
                "protein2": "gene2",
            })
        elif "node1" in df.columns and "node2" in df.columns:
            df = df.rename(columns={
                "node1": "gene1",
                "node2": "gene2",
            })
        else:
            raise ValueError(
                f"PPI file missing gene1/gene2 columns: {ppi_file}, columns={df.columns.tolist()}"
            )

    df["gene1"] = df["gene1"].map(normalize_gene)
    df["gene2"] = df["gene2"].map(normalize_gene)

    # Build score
    if "score" in df.columns:
        df["score"] = pd.to_numeric(df["score"], errors="coerce")
    elif "combined_score" in df.columns:
        df["score"] = pd.to_numeric(df["combined_score"], errors="coerce")
    elif "weight" in df.columns:
        w = pd.to_numeric(df["weight"], errors="coerce")
        if w.max() <= 1.0:
            df["score"] = w * 1000.0
        else:
            df["score"] = w
    else:
        raise ValueError(
            f"PPI file missing score/combined_score/weight columns: {ppi_file}, columns={df.columns.tolist()}"
        )

    # Build weight
    if "weight" in df.columns:
        df["weight"] = pd.to_numeric(df["weight"], errors="coerce")
    else:
        if df["score"].max() > 1.0:
            df["weight"] = df["score"] / 1000.0
        else:
            df["weight"] = df["score"]

    df = df.dropna(subset=["gene1", "gene2", "score", "weight"]).copy()
    df = df[(df["gene1"] != "") & (df["gene2"] != "")].copy()
    df = df[df["gene1"] != df["gene2"]].copy()

    # STRING combined_score: 0-1000 -> 0-1
    score_vals = df["score"].astype(float).values
    if len(score_vals) == 0:
        raise ValueError(f"PPI file has no valid edges after cleaning: {ppi_file}")

    if np.nanmax(score_vals) > 1.0:
        df["score_norm"] = df["score"] / 1000.0
    else:
        df["score_norm"] = df["score"]

    df["score_norm"] = pd.to_numeric(df["score_norm"], errors="coerce").clip(0.0, 1.0)
    df["weight"] = pd.to_numeric(df["weight"], errors="coerce").clip(0.0, 1.0)

    df = df.dropna(subset=["score_norm", "weight"]).copy()

    return df[["gene1", "gene2", "score", "weight", "score_norm"]].reset_index(drop=True)


def deduplicate_undirected_edges(df: pd.DataFrame, weight_col: str = "weight") -> pd.DataFrame:
    """
    Deduplicate undirected edges and keep the edge with the largest weight_col.
    """
    out = df.copy()
    out = out[out["gene1"] != out["gene2"]].copy()

    g1_std = []
    g2_std = []

    for a, b in zip(out["gene1"], out["gene2"]):
        a = normalize_gene(a)
        b = normalize_gene(b)
        if a <= b:
            g1_std.append(a)
            g2_std.append(b)
        else:
            g1_std.append(b)
            g2_std.append(a)

    out["gene1_std"] = g1_std
    out["gene2_std"] = g2_std

    if weight_col in out.columns:
        out = out.sort_values(
            ["gene1_std", "gene2_std", weight_col],
            ascending=[True, True, False],
        )
    else:
        out = out.sort_values(["gene1_std", "gene2_std"])

    out = out.drop_duplicates(subset=["gene1_std", "gene2_std"], keep="first").copy()
    out["gene1"] = out["gene1_std"]
    out["gene2"] = out["gene2_std"]
    out = out.drop(columns=["gene1_std", "gene2_std"])

    return out.reset_index(drop=True)


def align_ppi_to_genes(ppi_df: pd.DataFrame, genes_order: list) -> pd.DataFrame:
    """
    Keep edges whose two endpoint genes are both in genes_order.
    """
    genes_set = set([normalize_gene(g) for g in genes_order])

    out = ppi_df.copy()
    out["gene1"] = out["gene1"].map(normalize_gene)
    out["gene2"] = out["gene2"].map(normalize_gene)

    out = out[
        out["gene1"].isin(genes_set) &
        out["gene2"].isin(genes_set)
    ].copy()

    out = deduplicate_undirected_edges(out, weight_col="weight")

    if len(out) == 0:
        raise ValueError("过滤后 PPI 边数为 0，请检查 gene symbol 是否一致")

    return out.reset_index(drop=True)


def build_adjacency(filtered_ppi: pd.DataFrame, genes_order: list, gene2idx: dict, use_col: str = "score_norm"):
    """
    Build dense weighted adjacency matrix.
    """
    N = len(genes_order)
    adj_dense = np.zeros((N, N), dtype=np.float32)

    for _, row in filtered_ppi.iterrows():
        g1 = normalize_gene(row["gene1"])
        g2 = normalize_gene(row["gene2"])

        if g1 not in gene2idx or g2 not in gene2idx:
            continue

        i = gene2idx[g1]
        j = gene2idx[g2]
        w = float(row.get(use_col, row.get("weight", 1.0)))

        adj_dense[i, j] = max(adj_dense[i, j], w)
        adj_dense[j, i] = max(adj_dense[j, i], w)

    return adj_dense


# Alias for compatibility with your standalone main-result script
def build_adjacency_from_ppi(ppi_df: pd.DataFrame, genes_order: list, gene2idx: dict, use_col: str = "score_norm"):
    return build_adjacency(ppi_df, genes_order, gene2idx, use_col=use_col)
