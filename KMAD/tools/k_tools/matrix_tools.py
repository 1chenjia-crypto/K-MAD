# tools/k_tools/matrix_tools.py
import numpy as np
from sklearn.metrics.pairwise import cosine_similarity
from tools.shared.math_utils import jaccard_score


def build_s_cooccur(genes_order, gene_sents, std_gene_to_papers, cooccur_same_abs_weight=0.3):
    N = len(genes_order)
    S = np.zeros((N, N), dtype=np.float32)

    gene_to_papers_sets = {g: set(std_gene_to_papers.get(g, [])) for g in genes_order}

    for i in range(N):
        gi = genes_order[i]
        pi = gene_to_papers_sets[gi]
        for j in range(i + 1, N):
            gj = genes_order[j]
            pj = gene_to_papers_sets[gj]

            same_abs = len(pi & pj)
            same_sent = 0
            if gi in gene_sents and gj in gene_sents:
                same_sent = len(set(gene_sents[gi]) & set(gene_sents[gj]))

            score = float(same_sent + cooccur_same_abs_weight * same_abs)
            S[i, j] = score
            S[j, i] = score

    if np.max(S) > 0:
        S = S / np.max(S)
    return S


def build_s_embed(genes_order, gene_embeddings, similarity_threshold=0.5):
    gene_vecs = np.array([gene_embeddings[g] for g in genes_order], dtype=np.float32)
    S = cosine_similarity(gene_vecs)
    np.fill_diagonal(S, 0.0)
    S = np.where(S > similarity_threshold, S, 0.0).astype(np.float32)
    return S


def build_gene_shared_concept_matrix(genes_order, gene_to_concepts):
    N = len(genes_order)
    M = np.zeros((N, N), dtype=np.float32)

    for i in range(N):
        gi = genes_order[i]
        ci = gene_to_concepts.get(gi, set())
        for j in range(i + 1, N):
            gj = genes_order[j]
            cj = gene_to_concepts.get(gj, set())
            sim = jaccard_score(ci, cj)
            M[i, j] = sim
            M[j, i] = sim
    return M


def build_s_shared_concept(
    genes_order,
    gene_to_diseases,
    gene_to_pathways,
    gene_to_processes,
    shared_disease_weight=0.35,
    shared_pathway_weight=0.35,
    shared_process_weight=0.30
):
    S_gene_disease = build_gene_shared_concept_matrix(genes_order, gene_to_diseases)
    S_gene_pathway = build_gene_shared_concept_matrix(genes_order, gene_to_pathways)
    S_gene_process = build_gene_shared_concept_matrix(genes_order, gene_to_processes)

    S_shared = (
        shared_disease_weight * S_gene_disease +
        shared_pathway_weight * S_gene_pathway +
        shared_process_weight * S_gene_process
    ).astype(np.float32)

    return np.clip(S_shared, 0.0, 1.0)