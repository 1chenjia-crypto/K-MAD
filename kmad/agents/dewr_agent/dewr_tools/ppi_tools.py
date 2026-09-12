# tools/dewr_tools/ppi_tools.py
# -*- coding: utf-8 -*-

import os
import numpy as np
import pandas as pd

from tools.shared.text_utils import normalize_gene
from tools.shared.math_utils import minmax_normalize


def load_ppi(ppi_file: str):
    if not os.path.exists(ppi_file):
        raise FileNotFoundError(f"PPI file not found: {ppi_file}")

    try:
        ppi_df = pd.read_csv(ppi_file, sep="\t")
        cols_lower = [str(c).strip().lower() for c in ppi_df.columns]

        if len(ppi_df.columns) >= 2 and (
            "gene1" in cols_lower or "protein1" in cols_lower or "node1" in cols_lower
        ):
            if len(ppi_df.columns) == 2:
                ppi_df.columns = ["gene1", "gene2"]
                ppi_df["score"] = 1.0
            else:
                ppi_df = ppi_df.iloc[:, :3]
                ppi_df.columns = ["gene1", "gene2", "score"]
        else:
            raise ValueError("unrecognized header")
    except Exception:
        ppi_df = pd.read_csv(ppi_file, sep="\t", header=None)
        if ppi_df.shape[1] == 2:
            ppi_df.columns = ["gene1", "gene2"]
            ppi_df["score"] = 1.0
        else:
            ppi_df = ppi_df.iloc[:, :3]
            ppi_df.columns = ["gene1", "gene2", "score"]

    ppi_df["gene1"] = ppi_df["gene1"].map(normalize_gene)
    ppi_df["gene2"] = ppi_df["gene2"].map(normalize_gene)
    ppi_df["score"] = pd.to_numeric(ppi_df["score"], errors="coerce")
    ppi_df.dropna(subset=["score"], inplace=True)

    return ppi_df


def align_ppi_to_genes(ppi_df: pd.DataFrame, genes_order: list):
    genes_set = set(genes_order)

    filtered_ppi = ppi_df[
        ppi_df["gene1"].isin(genes_set) &
        ppi_df["gene2"].isin(genes_set)
    ].copy()

    if len(filtered_ppi) == 0:
        raise ValueError("过滤后 PPI 边数为 0，请检查 gene symbol 是否一致")

    filtered_ppi["key"] = filtered_ppi.apply(
        lambda r: "|".join(sorted([r["gene1"], r["gene2"]])),
        axis=1
    )
    filtered_ppi.drop_duplicates(subset=["key"], inplace=True)
    filtered_ppi.reset_index(drop=True, inplace=True)

    scores = filtered_ppi["score"].values.astype(np.float32)
    filtered_ppi["score_norm"] = minmax_normalize(scores)

    return filtered_ppi


def build_adjacency(filtered_ppi: pd.DataFrame, genes_order: list, gene2idx: dict):
    N = len(genes_order)
    adj_dense = np.zeros((N, N), dtype=np.float32)

    for _, row in filtered_ppi.iterrows():
        i = gene2idx[row["gene1"]]
        j = gene2idx[row["gene2"]]
        adj_dense[i, j] = row["score_norm"]
        adj_dense[j, i] = row["score_norm"]

    return adj_dense