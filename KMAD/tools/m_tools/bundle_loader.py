# tools/magent_tools/bundle_loader.py
# -*- coding: utf-8 -*-

import os
import json
import numpy as np
import pandas as pd

from tools.shared.io_utils import load_pickle


def normalize_gene(g):
    if pd.isna(g):
        return ""
    return str(g).strip().upper()


def safe_load_json(path):
    if path and os.path.exists(path):
        with open(path, "r", encoding="utf-8") as f:
            return json.load(f)
    return None


def load_magent_bundle(dewr_output_dir: str, kagent_output_dir: str):
    dewr_frame_path = os.path.join(dewr_output_dir, "DEWR_Frame.json")
    if not os.path.exists(dewr_frame_path):
        raise FileNotFoundError(f"找不到 DEWR_Frame.json: {dewr_frame_path}")

    dewr_frame = safe_load_json(dewr_frame_path)
    dewr_config = safe_load_json(os.path.join(dewr_output_dir, "dewr_config.json")) or {}

    weighted_edge_file = os.path.join(dewr_output_dir, dewr_frame["weighted_edge_file"])
    delta_report_file = os.path.join(dewr_output_dir, dewr_frame.get("delta_report_file", "delta_report.csv"))
    edge_evidence_file = os.path.join(dewr_output_dir, dewr_frame["edge_evidence_file"])
    genes_index_file = os.path.join(dewr_output_dir, dewr_frame.get("genes_index_file", "genes_index.csv"))

    if not os.path.exists(weighted_edge_file):
        raise FileNotFoundError(f"找不到 weighted edge file: {weighted_edge_file}")

    edges_df = pd.read_csv(weighted_edge_file)
    edges_df["gene1"] = edges_df["gene1"].astype(str).map(normalize_gene)
    edges_df["gene2"] = edges_df["gene2"].astype(str).map(normalize_gene)

    if "W_final" in edges_df.columns and "weight" not in edges_df.columns:
        edges_df["weight"] = pd.to_numeric(edges_df["W_final"], errors="coerce")
    elif "weight" in edges_df.columns:
        edges_df["weight"] = pd.to_numeric(edges_df["weight"], errors="coerce")
    elif "W_semantic" in edges_df.columns:
        edges_df["weight"] = pd.to_numeric(edges_df["W_semantic"], errors="coerce")
    else:
        raise ValueError("dewr_reconstructed_edges.csv 中找不到可用权重列")

    edges_df = edges_df.dropna(subset=["weight"])
    edges_df = edges_df[edges_df["gene1"] != edges_df["gene2"]]
    edges_df = edges_df[edges_df["weight"] > 0].copy()

    delta_report = pd.read_csv(delta_report_file) if os.path.exists(delta_report_file) else None
    if delta_report is not None:
        delta_report["gene1"] = delta_report["gene1"].astype(str).map(normalize_gene)
        delta_report["gene2"] = delta_report["gene2"].astype(str).map(normalize_gene)

    edge_evidence = safe_load_json(edge_evidence_file) or {}

    genes_index = pd.read_csv(genes_index_file) if os.path.exists(genes_index_file) else None
    if genes_index is not None:
        genes_index["gene"] = genes_index["gene"].astype(str).map(normalize_gene)

    gene_embeddings = load_pickle(os.path.join(kagent_output_dir, "gene_embeddings.pkl")) or {}
    W_semantic_node = load_pickle(os.path.join(kagent_output_dir, "W_semantic.pkl")) or {}
    intent_vec = np.load(os.path.join(kagent_output_dir, "intent_vec.npy")) \
        if os.path.exists(os.path.join(kagent_output_dir, "intent_vec.npy")) else None

    gene_embeddings = {normalize_gene(k): np.array(v) for k, v in gene_embeddings.items()}
    W_semantic_node = {normalize_gene(k): float(v) for k, v in W_semantic_node.items()}

    return {
        "dewr_frame": dewr_frame,
        "dewr_config": dewr_config,
        "edges_df": edges_df,
        "delta_report": delta_report,
        "edge_evidence": edge_evidence,
        "genes_index": genes_index,
        "gene_embeddings": gene_embeddings,
        "W_semantic_node": W_semantic_node,
        "intent_vec": intent_vec,
    }