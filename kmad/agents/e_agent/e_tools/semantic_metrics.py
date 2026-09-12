# tools/e_tools/semantic_metrics.py
# -*- coding: utf-8 -*-

import os
import numpy as np
import pandas as pd

from tools.shared.text_utils import normalize_gene
from tools.shared.math_utils import cosine_safe
from tools.dewr_tools.bundle_loader import load_kagent_bundle


def load_kagent_semantic_context(kagent_output_dir):
    bundle = load_kagent_bundle(kagent_output_dir)

    gene_embeddings = {
        normalize_gene(k): np.array(v, dtype=np.float32).reshape(-1)
        for k, v in bundle["gene_embeddings"].items()
    }

    W_semantic = {
        normalize_gene(k): float(v)
        for k, v in bundle["W_semantic"].items()
    }

    intent_vec = np.array(bundle["intent_vec"], dtype=np.float32).reshape(-1)

    gene_sentences = {
        normalize_gene(k): list(v)
        for k, v in bundle.get("gene_sentences", {}).items()
    }

    concept_count = {}

    concept_file = os.path.join(kagent_output_dir, "gene_concept_edges.csv")

    if os.path.exists(concept_file):
        try:
            df = pd.read_csv(concept_file)

            if "gene" in df.columns:
                for g, sub in df.groupby("gene"):
                    concept_count[normalize_gene(g)] = int(len(sub))

            elif "Gene" in df.columns:
                for g, sub in df.groupby("Gene"):
                    concept_count[normalize_gene(g)] = int(len(sub))

        except Exception:
            concept_count = {}

    return {
        "gene_embeddings": gene_embeddings,
        "W_semantic": W_semantic,
        "intent_vec": intent_vec,
        "gene_sentences": gene_sentences,
        "concept_count": concept_count,
    }


def compute_module_semantic_metrics(module_genes, semantic_context):
    genes = sorted(set([normalize_gene(g) for g in module_genes if normalize_gene(g)]))

    emb = semantic_context["gene_embeddings"]
    wsem = semantic_context["W_semantic"]
    intent_vec = semantic_context["intent_vec"]
    gene_sentences = semantic_context["gene_sentences"]
    concept_count = semantic_context["concept_count"]

    emb_list = [emb[g] for g in genes if g in emb]

    if emb_list:
        module_vec = np.mean(np.vstack(emb_list), axis=0)
        intent_alignment = max(0.0, cosine_safe(module_vec, intent_vec))
    else:
        intent_alignment = 0.0

    node_sem_vals = [float(wsem.get(g, 0.0)) for g in genes]
    mean_node_semantic = float(np.mean(node_sem_vals)) if node_sem_vals else 0.0

    evidence_genes = [
        g for g in genes
        if wsem.get(g, 0.0) > 0
        or len(gene_sentences.get(g, [])) > 0
        or concept_count.get(g, 0) > 0
    ]

    evidence_gene_ratio = len(evidence_genes) / len(genes) if genes else 0.0

    lit_counts = [len(set(gene_sentences.get(g, []))) for g in genes]
    mean_literature_support = float(np.mean(lit_counts)) if lit_counts else 0.0

    concept_counts = [concept_count.get(g, 0) for g in genes]
    mean_concept_support = float(np.mean(concept_counts)) if concept_counts else 0.0

    return {
        "IntentAlignment": float(intent_alignment),
        "Mean_NodeSemantic": float(mean_node_semantic),
        "EvidenceGeneRatio": float(evidence_gene_ratio),
        "Mean_LiteratureSupport": float(mean_literature_support),
        "Mean_ConceptSupport": float(mean_concept_support),
    }
