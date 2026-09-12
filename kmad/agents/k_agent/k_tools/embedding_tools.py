# tools/k_tools/embedding_tools.py
import random
import numpy as np
from tools.shared.encoder_utils import encode_texts
from tools.shared.math_utils import cosine_safe, minmax_normalize


def encode_genes(valid_genes, gene_sents, all_sents, embed_batch_size=16):
    gene_embeddings = {}
    failed = []

    genes_final = sorted(valid_genes)
    for gene in genes_final:
        sent_idxs = gene_sents.get(gene, [])
        if len(sent_idxs) == 0:
            failed.append(gene)
            continue

        try:
            texts = [all_sents[idx] for idx in sent_idxs]
            emb = encode_texts(texts, batch_size=embed_batch_size)
            gene_embeddings[gene] = emb.mean(axis=0)
        except Exception:
            failed.append(gene)

    return gene_embeddings, failed


def build_intent_vector(keywords, abstracts, embed_batch_size=16, sample_size=2000, topk=50, rho=0.6, random_seed=42):
    random.seed(random_seed)

    keyword_vecs = encode_texts(keywords, batch_size=min(len(keywords), 8), max_length=64)
    q_keyword = keyword_vecs.mean(axis=0) if len(keyword_vecs) > 0 else np.zeros(768, dtype=np.float32)

    sample_indices = list(range(len(abstracts)))
    if len(sample_indices) > sample_size:
        sample_indices = random.sample(sample_indices, sample_size)

    sampled_abstracts = [abstracts[i] for i in sample_indices]
    abs_vecs = encode_texts(sampled_abstracts, batch_size=embed_batch_size, max_length=256)

    sims = np.array([cosine_safe(v, q_keyword) for v in abs_vecs])
    topk = min(topk, len(sampled_abstracts))
    top_idx = np.argsort(-sims)[:topk]
    q_abstract = abs_vecs[top_idx].mean(axis=0) if topk > 0 else q_keyword

    return rho * q_keyword + (1 - rho) * q_abstract


def compute_w_semantic(genes_order, gene_embeddings, std_gene_to_papers, intent_vec):
    raw_weights = []
    for g in genes_order:
        vec = gene_embeddings[g]
        freq = len(std_gene_to_papers.get(g, []))
        mag = np.linalg.norm(vec)
        rel = max(0.0, cosine_safe(vec, intent_vec))
        score = (1.0 + np.log1p(freq)) * (0.5 + rel) * (mag + 1e-6)
        raw_weights.append(score)

    scaled = minmax_normalize(raw_weights)
    return {g: float(scaled[i]) for i, g in enumerate(genes_order)}