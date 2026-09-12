# -*- coding: utf-8 -*-
"""
B. Automatic functional theme generation.

A module is described by *themes*, not by "the term with the smallest FDR".
Significant terms from GO BP, KEGG and Hallmark are pooled, embedded with the
project's local BioBERT encoder, clustered by a hybrid semantic / shared-gene
similarity, and scored.  Labels are the medoid-style representative term of a
theme -- an existing, verbatim database term -- so no generative model is
involved and the output is reproducible bit-for-bit.

The score produced here is `theme_score`: it ranks *annotation themes inside a
module*.  It is deliberately not a module validity, confidence or correctness
measure, and it never gates whether a module is reported.
"""

import re

import numpy as np
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import squareform

import config
from tools.shared.encoder_utils import encode_texts, init_encoder

_GO_SUFFIX = re.compile(r"\s*\(GO:\d+\)\s*$")
_HSA_SUFFIX = re.compile(r"\s*R-HSA-\d+\s*$")
_NON_ALNUM = re.compile(r"[^a-z0-9\- ]")
_WS = re.compile(r"\s+")


def normalize_term_name(term):
    """Canonical text form of a term name, used only for embedding."""
    text = _GO_SUFFIX.sub("", str(term))
    text = _HSA_SUFFIX.sub("", text)
    text = text.replace("_", " ").lower()
    text = _NON_ALNUM.sub(" ", text)
    return _WS.sub(" ", text).strip()


def _zscore(values):
    arr = np.asarray(values, dtype=float)
    sd = arr.std()
    if sd < 1e-12:
        return np.zeros_like(arr)
    return (arr - arr.mean()) / sd


def _minmax(values):
    arr = np.asarray(values, dtype=float)
    if arr.size == 0:
        return arr
    lo, hi = float(arr.min()), float(arr.max())
    if hi - lo < 1e-12:
        return np.zeros_like(arr)
    return (arr - lo) / (hi - lo)


def _unit(matrix):
    norms = np.linalg.norm(matrix, axis=1, keepdims=True)
    norms[norms < 1e-12] = 1.0
    return matrix / norms


def embed_terms(normalized_names):
    """Deterministic BioBERT embeddings, L2-normalised."""
    if not normalized_names:
        return np.zeros((0, config.EMBEDDING_DIM), dtype=np.float32)
    vectors = encode_texts(
        normalized_names,
        batch_size=config.EMBEDDING_BATCH_SIZE,
        max_length=config.EMBEDDING_MAX_LENGTH,
    )
    return _unit(np.asarray(vectors, dtype=np.float64))


def build_similarity(embeddings, overlap_gene_sets):
    """alpha * centered-cosine(name) + (1-alpha) * Jaccard(overlap genes).

    Raw BioBERT CLS cosines sit in a narrow high band, so the embedding block
    is mean-centred first; the shared-gene block supplies the module-specific
    signal that pure text similarity cannot see.
    """
    n = len(overlap_gene_sets)
    if n == 0:
        return np.zeros((0, 0))

    centered = embeddings - embeddings.mean(axis=0, keepdims=True)
    semantic = _unit(centered) @ _unit(centered).T

    jaccard = np.eye(n)
    for i in range(n):
        for j in range(i + 1, n):
            a, b = overlap_gene_sets[i], overlap_gene_sets[j]
            union = len(a | b)
            value = (len(a & b) / union) if union else 0.0
            jaccard[i, j] = jaccard[j, i] = value

    alpha = config.THEME_SIMILARITY_ALPHA
    similarity = alpha * semantic + (1.0 - alpha) * jaccard
    np.fill_diagonal(similarity, 1.0)
    return similarity


def _silhouette(distance, labels):
    unique = sorted(set(labels))
    if len(unique) < 2 or len(unique) >= len(labels):
        return -1.0
    scores = []
    for i, own in enumerate(labels):
        same = [j for j in range(len(labels)) if labels[j] == own and j != i]
        if not same:
            scores.append(0.0)
            continue
        a = float(np.mean([distance[i, j] for j in same]))
        b = min(
            float(np.mean([distance[i, j] for j in range(len(labels)) if labels[j] == other]))
            for other in unique if other != own
        )
        denom = max(a, b)
        scores.append(0.0 if denom < 1e-12 else (b - a) / denom)
    return float(np.mean(scores))


def cluster_terms(similarity):
    """Average-linkage agglomerative clustering with a deterministic cut.

    The number of themes is the k in [2, THEME_K_MAX] with the largest mean
    silhouette width; ties keep the smaller k.  Modules with too few terms, or
    where no k beats a single group, are described as one theme.
    """
    n = similarity.shape[0]
    if n == 0:
        return np.array([], dtype=int), {"k": 0, "silhouette": None, "rule": "no_terms"}
    if n < config.THEME_MIN_TERMS_FOR_CLUSTERING:
        return (np.ones(n, dtype=int),
                {"k": 1, "silhouette": None, "rule": "too_few_terms_single_theme"})

    distance = np.clip(1.0 - similarity, 0.0, None)
    np.fill_diagonal(distance, 0.0)
    distance = (distance + distance.T) / 2.0

    tree = linkage(squareform(distance, checks=False), method=config.THEME_LINKAGE_METHOD)

    best_k, best_score, best_labels = None, -2.0, None
    for k in range(2, min(config.THEME_K_MAX, n - 1) + 1):
        labels = fcluster(tree, t=k, criterion="maxclust")
        if len(set(labels)) < 2:
            continue
        score = _silhouette(distance, labels)
        if score > best_score + 1e-9:
            best_k, best_score, best_labels = k, score, labels

    if best_labels is None:
        return (np.ones(n, dtype=int),
                {"k": 1, "silhouette": None, "rule": "no_valid_split_single_theme"})

    return best_labels, {
        "k": int(best_k),
        "silhouette": round(float(best_score), 6),
        "rule": "max_silhouette_over_k_2_to_%d" % min(config.THEME_K_MAX, n - 1),
    }


def _theme_label_index(members, similarity, terms):
    """Pick the representative term: central *and* well supported.

    Deterministic -- ties are broken lexicographically on the term name.
    """
    block = similarity[np.ix_(members, members)]
    centrality = block.sum(axis=1) / max(len(members), 1)
    strength = [-np.log10(max(terms[i]["fdr"], 1e-300)) for i in members]
    w = config.THEME_LABEL_CENTRALITY_WEIGHT
    combined = w * _zscore(centrality) + (1.0 - w) * _zscore(strength)
    ranked = sorted(
        range(len(members)),
        key=lambda pos: (-combined[pos], terms[members[pos]]["term_name"]),
    )
    return members[ranked[0]]


def _coherence(members, similarity):
    """Mean pairwise similarity inside a theme."""
    if len(members) < 2:
        return 1.0
    block = similarity[np.ix_(members, members)]
    total = block.sum() - np.trace(block)
    return float(total / (len(members) * (len(members) - 1)))


def _coherence_margin(members, similarity):
    """How much tighter a theme is than the rest of the module's term pool.

    Absolute mean similarity shrinks as a cluster grows, so an absolute floor
    would systematically reject exactly the large, well-supported themes.  The
    margin (mean intra-theme similarity minus mean similarity to the remaining
    terms) is scale-free and is what "internally coherent" means here.
    """
    n = similarity.shape[0]
    others = [i for i in range(n) if i not in set(members)]
    if not others or len(members) < 2:
        return 1.0
    intra = _coherence(members, similarity)
    inter = float(similarity[np.ix_(members, others)].mean())
    return intra - inter


def build_themes(module, significant_by_db, intent_vector):
    """Group a module's significant terms into scored biological themes."""
    terms = []
    for db_name in sorted(config.ENRICHMENT_DATABASES):
        terms.extend(significant_by_db.get(db_name, []))
    # stable global ordering before any embedding or clustering happens
    terms.sort(key=lambda r: (r["fdr"], r["p_value"], r["database"], r["term_name"]))

    if not terms:
        return [], {"k": 0, "silhouette": None, "rule": "no_significant_terms"}, terms

    normalized = [normalize_term_name(t["raw_term"]) for t in terms]
    embeddings = embed_terms(normalized)
    centered = _unit(embeddings - embeddings.mean(axis=0, keepdims=True))
    overlap_sets = [set(t["overlap_gene_set"]) for t in terms]
    similarity = build_similarity(embeddings, overlap_sets)
    labels, cluster_info = cluster_terms(similarity)

    intent = np.asarray(intent_vector, dtype=np.float64).reshape(-1)
    intent_norm = np.linalg.norm(intent)

    module_size = module["module_size"]
    raw_themes = []
    for cluster_id in sorted(set(labels)):
        members = [i for i in range(len(terms)) if labels[i] == cluster_id]
        label_idx = _theme_label_index(members, similarity, terms)

        union_genes = sorted(set().union(*[overlap_sets[i] for i in members]))
        databases = sorted({terms[i]["database"] for i in members})
        best_fdr = min(terms[i]["fdr"] for i in members)

        label_vec = embeddings[label_idx]
        alignment = 0.0
        if intent_norm > 1e-12:
            alignment = float(np.dot(label_vec, intent) /
                              (np.linalg.norm(label_vec) * intent_norm))

        raw_themes.append({
            "theme_label": terms[label_idx]["term_name"],
            "label_term_id": terms[label_idx]["term_id"],
            "label_database": terms[label_idx]["database"],
            "member_indices": members,
            "n_terms": len(members),
            "supporting_databases": databases,
            "supporting_terms": [
                {
                    "database": terms[i]["database"],
                    "term_id": terms[i]["term_id"],
                    "term_name": terms[i]["term_name"],
                    "fdr": terms[i]["fdr"],
                    "overlap_n": terms[i]["overlap_n"],
                }
                for i in sorted(members, key=lambda i: (terms[i]["fdr"], terms[i]["term_name"]))
            ],
            "supporting_genes": union_genes,
            "best_fdr": best_fdr,
            "neg_log10_best_fdr": float(-np.log10(max(best_fdr, 1e-300))),
            "overlap_gene_n": len(union_genes),
            "module_coverage": len(union_genes) / module_size if module_size else 0.0,
            "cross_db_support": len(databases) / float(len(config.ENRICHMENT_DATABASES)),
            "disease_alignment": alignment,
            "coherence": _coherence(members, similarity),
            "coherence_margin": _coherence_margin(members, similarity),
            "_label_vector": label_vec,
            "_label_vector_centered": centered[label_idx],
        })

    _score_themes(raw_themes)
    raw_themes.sort(key=lambda t: (-t["theme_score"], t["best_fdr"], t["theme_label"]))
    return raw_themes, cluster_info, terms


def _score_themes(themes):
    """theme_score = weighted blend of the five configured components."""
    weights = config.THEME_SCORE_WEIGHTS
    evidence = _minmax([t["neg_log10_best_fdr"] for t in themes])
    overlap = _minmax([np.log1p(t["overlap_gene_n"]) for t in themes])

    for i, theme in enumerate(themes):
        components = {
            "evidence_strength": float(evidence[i]),
            "overlap_size": float(overlap[i]),
            "module_coverage": float(min(theme["module_coverage"], 1.0)),
            "cross_db_support": float(theme["cross_db_support"]),
            "disease_alignment": float(max(theme["disease_alignment"], 0.0)),
        }
        theme["theme_score_components"] = {k: round(v, 6) for k, v in components.items()}
        theme["theme_score"] = round(
            sum(weights[k] * components[k] for k in weights), 6
        )


def _annotation_confidence(theme):
    rules = config.ANNOTATION_CONFIDENCE_RULES
    n_db = len(theme["supporting_databases"])
    for level in ("high", "medium"):
        rule = rules[level]
        if (n_db >= rule["min_databases"]
                and theme["coherence_margin"] >= rule["min_coherence_margin"]
                and theme["module_coverage"] >= rule["min_coverage"]):
            return level
    return "low"


def select_primary_and_secondary(themes):
    """Primary = highest scoring internally coherent theme.

    If no theme reaches THEME_COHERENCE_MARGIN_MIN the highest scoring theme is still
    reported -- nothing is suppressed -- but the fallback is recorded and the
    annotation confidence drops accordingly.
    """
    if not themes:
        return None, [], {"primary_rule": "no_significant_terms"}

    coherent = [t for t in themes
                if t["coherence_margin"] >= config.THEME_COHERENCE_MARGIN_MIN]
    if coherent:
        primary = coherent[0]
        rule = "highest_scoring_coherent_theme"
    else:
        primary = themes[0]
        rule = "highest_scoring_theme_no_theme_met_coherence_margin"

    selected = [primary]
    secondary = []
    for theme in themes:
        if theme is primary:
            continue
        if len(secondary) >= config.MAX_SECONDARY_THEMES:
            break
        redundant = False
        for chosen in selected:
            a, b = theme["_label_vector_centered"], chosen["_label_vector_centered"]
            denom = np.linalg.norm(a) * np.linalg.norm(b)
            if denom > 1e-12 and float(np.dot(a, b) / denom) > config.THEME_REDUNDANCY_MAX:
                redundant = True
                break
        if not redundant:
            secondary.append(theme)
            selected.append(theme)

    primary["annotation_confidence"] = _annotation_confidence(primary)
    if rule.endswith("no_theme_met_coherence_margin") and primary["annotation_confidence"] == "high":
        primary["annotation_confidence"] = "medium"
    for theme in secondary:
        theme["annotation_confidence"] = _annotation_confidence(theme)

    return primary, secondary, {
        "primary_rule": rule,
        "n_themes_total": len(themes),
        "n_secondary_selected": len(secondary),
    }


def init_embedding_model():
    init_encoder(config.BIOBERT_MODEL_DIR)
