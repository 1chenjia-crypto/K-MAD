# tools/dewr_tools/bundle_loader.py
# -*- coding: utf-8 -*-

import os
import json
import numpy as np

from tools.shared.io_utils import load_pickle


def load_kagent_bundle(kagent_output_dir: str):
    kf_path = os.path.join(kagent_output_dir, "Knowledge_Frame.json")
    if not os.path.exists(kf_path):
        raise FileNotFoundError(f"Knowledge_Frame.json not found: {kf_path}")

    with open(kf_path, "r", encoding="utf-8") as f:
        knowledge_frame = json.load(f)

    files = knowledge_frame.get("files", {})

    def fpath(key, fallback=None):
        rel = files.get(key, fallback)
        if rel is None:
            return None
        return os.path.join(kagent_output_dir, rel)

    gene_embeddings = load_pickle(fpath("gene_embeddings", "gene_embeddings.pkl"))
    W_semantic = load_pickle(fpath("W_semantic", "W_semantic.pkl"))
    intent_vec = np.load(fpath("intent_vec", "intent_vec.npy"))

    S_cooccur = np.load(fpath("S_cooccur", "S_cooccur.npy"))
    S_embed = np.load(fpath("S_embed", "S_embed.npy"))
    S_shared_concept = np.load(fpath("S_shared_concept", "S_shared_concept.npy"))
    S_semantic_init = np.load(fpath("S_semantic_init", "S_semantic_init.npy"))

    kg_path = fpath("knowledge_graph", "knowledge_graph.pkl")
    KG = load_pickle(kg_path) if kg_path and os.path.exists(kg_path) else None

    genes_order_path = fpath("genes_order", "genes_order.txt")
    gene2idx_path = fpath("gene2idx", "gene2idx.json")

    with open(genes_order_path, "r", encoding="utf-8") as f:
        genes_order = [line.strip() for line in f if line.strip()]

    if os.path.exists(gene2idx_path):
        with open(gene2idx_path, "r", encoding="utf-8") as f:
            gene2idx = json.load(f)
        gene2idx = {k: int(v) for k, v in gene2idx.items()}
    else:
        gene2idx = {g: i for i, g in enumerate(genes_order)}

    gene_sentences_path = fpath("gene_sentences", "gene_sentences.pkl")
    all_sentences_path = fpath("all_sentences", "all_sentences.pkl")
    sentence_pmids_path = fpath("sentence_pmids", "sentence_pmids.pkl")

    gene_sentences = load_pickle(gene_sentences_path) if gene_sentences_path and os.path.exists(gene_sentences_path) else {}
    all_sentences = load_pickle(all_sentences_path) if all_sentences_path and os.path.exists(all_sentences_path) else []
    sentence_pmids = load_pickle(sentence_pmids_path) if sentence_pmids_path and os.path.exists(sentence_pmids_path) else []

    N = len(genes_order)
    for name, mat in {
        "S_cooccur": S_cooccur,
        "S_embed": S_embed,
        "S_shared_concept": S_shared_concept,
        "S_semantic_init": S_semantic_init
    }.items():
        if mat.shape != (N, N):
            raise ValueError(f"{name}.shape={mat.shape} does not match len(genes_order)={N}")

    return {
        "knowledge_frame": knowledge_frame,
        "gene_embeddings": gene_embeddings,
        "W_semantic": W_semantic,
        "intent_vec": intent_vec,
        "S_cooccur": S_cooccur,
        "S_embed": S_embed,
        "S_shared_concept": S_shared_concept,
        "S_semantic_init": S_semantic_init,
        "KG": KG,
        "genes_order": genes_order,
        "gene2idx": gene2idx,
        "gene_sentences": gene_sentences,
        "all_sentences": all_sentences,
        "sentence_pmids": sentence_pmids,
    }