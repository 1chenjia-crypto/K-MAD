"""Theme generation from significant terms, using the local BioBERT checkpoint.

Three implementation facts that are easy to get wrong and were established by
audit, so they are enforced here:

1. BioBERT CLS cosines occupy a narrow 0.88-0.93 band.  Similarity is therefore
   computed on MEAN-CENTRED embeddings; raw cosine cannot separate anything.
2. The redundancy test between the primary and secondary themes also runs in the
   centred space.  On raw cosine every secondary theme looks redundant and the
   list comes back empty.
3. Internal coherence is a MARGIN (in-cluster mean minus out-of-cluster mean),
   not an absolute similarity, because a large heterogeneous theme necessarily
   has a lower absolute mean than a tight 4-term cluster.
"""
import numpy as np

from . import config as C

_CACHE = {}


def _encoder():
    if "enc" in _CACHE:
        return _CACHE["enc"]
    import torch
    # The checkpoint ships only vocab.txt, so the slow BertTokenizer is the one
    # that can read it; AutoTokenizer would try to build a fast tokenizer and
    # fail without sentencepiece/tiktoken.
    from transformers import BertTokenizer, BertModel
    tok = BertTokenizer.from_pretrained(C.BIOBERT_MODEL_DIR, local_files_only=True)
    mod = BertModel.from_pretrained(C.BIOBERT_MODEL_DIR, local_files_only=True)
    mod.eval()
    _CACHE["enc"] = (tok, mod, torch)
    return _CACHE["enc"]


def embed(terms):
    tok, mod, torch = _encoder()
    out = []
    with torch.no_grad():
        for i in range(0, len(terms), 16):
            b = tok(terms[i:i + 16], padding=True, truncation=True,
                    max_length=64, return_tensors="pt")
            h = mod(**b).last_hidden_state[:, 0, :]
            out.append(h.cpu().numpy())
    return np.vstack(out)


def _centred_cosine(X):
    if C.CENTRE_EMBEDDINGS:
        X = X - X.mean(axis=0, keepdims=True)
    n = np.linalg.norm(X, axis=1, keepdims=True)
    n[n == 0] = 1.0
    Xn = X / n
    return Xn @ Xn.T


def _cluster(S, k):
    """Deterministic agglomerative clustering on a similarity matrix."""
    n = S.shape[0]
    groups = [[i] for i in range(n)]
    while len(groups) > k:
        best, bi, bj = -np.inf, 0, 1
        for a in range(len(groups)):
            for b in range(a + 1, len(groups)):
                v = np.mean([S[i, j] for i in groups[a] for j in groups[b]])
                if v > best:
                    best, bi, bj = v, a, b
        groups[bi] = groups[bi] + groups[bj]
        groups.pop(bj)
    return sorted((sorted(g) for g in groups), key=lambda g: (-len(g), g[0]))


def derive(sig_rows):
    """sig_rows: significant enrichment rows for ONE module, best p_bh first.

    Returns primary_theme, secondary_themes, theme_score, annotation_confidence,
    supporting databases and the coherence margin.
    """
    if not sig_rows:
        return dict(primary_theme="none (FDR<0.05)", secondary_themes=[],
                    theme_score=0.0, annotation_confidence="none",
                    theme_databases=[], coherence_margin=0.0,
                    n_terms_used=0, embedding="not run (no significant term)")
    rows = sig_rows[:C.MAX_TERMS_FOR_THEMES]
    terms = [r["term"] for r in rows]
    if len(terms) == 1:
        return dict(primary_theme=terms[0], secondary_themes=[],
                    theme_score=1.0, annotation_confidence="single-term",
                    theme_databases=[rows[0]["database"]], coherence_margin=0.0,
                    n_terms_used=1, embedding="not run (single term)")
    X = embed(terms)
    S = _centred_cosine(X)
    k = min(1 + C.N_SECONDARY_THEMES, len(terms))
    groups = _cluster(S, k)

    def label(g):
        # the term in the group with the best BH p, i.e. rows are pre-sorted
        return terms[min(g)]

    def margin(g):
        if len(g) < 2:
            return 0.0
        ins = [S[i, j] for i in g for j in g if i < j]
        out = [S[i, j] for i in g for j in range(len(terms)) if j not in g]
        return float(np.mean(ins) - (np.mean(out) if out else 0.0))

    primary = groups[0]
    pm = margin(primary)
    secondary = []
    for g in groups[1:]:
        # redundancy against the primary theme, in the centred space
        cross = float(np.mean([S[i, j] for i in g for j in primary]))
        within = float(np.mean([S[i, j] for i in primary for j in primary if i != j])) \
            if len(primary) > 1 else 1.0
        if within - cross >= C.THEME_REDUNDANCY_MARGIN:
            secondary.append(label(g))
    dbs = sorted({rows[i]["database"] for i in primary})
    score = round(len(primary) / len(terms), 4)
    if len(dbs) >= 2 and pm >= C.THEME_COHERENCE_MARGIN:
        conf = "high"
    elif len(dbs) >= 2 or pm >= C.THEME_COHERENCE_MARGIN:
        conf = "moderate"
    else:
        conf = "low (single database and weak internal coherence)"
    return dict(primary_theme=label(primary), secondary_themes=secondary,
                theme_score=score, annotation_confidence=conf,
                theme_databases=dbs, coherence_margin=round(pm, 4),
                n_terms_used=len(terms),
                embedding="BioBERT CLS, mean-centred cosine")
