#!/usr/bin/env python3
"""Corrected embedding-derived sparse semantic similarity for the K-MAD DEWR agent.

This module replaces the historical `build_semantic_from_gat()` (preserved verbatim under
legacy/historical_frozen_primary/dewr/gat_tools.py).

Historical implementation artifact
----------------------------------
The historical function computed `E @ E.T` on the raw, un-normalised K-Agent BioBERT
embeddings.  Because those embeddings have L2 norms around 12, every off-diagonal inner
product exceeded 1 and `np.clip(., 0, 1)` saturated the whole matrix to a single value.  The
0.60 threshold then removed nothing, and the top-k step selected 15 neighbours out of a fully
tied row via `numpy.argpartition` internals, producing a binary, asymmetric, gene-order
dependent indicator instead of a similarity.  See audit_ssparse/SSPARSE_AUDIT_REPORT.md.

Corrected implementation
------------------------
L2-normalise -> cosine -> clip to [0, 1] -> zero diagonal -> threshold -> deterministic
row-wise top-k -> symmetrise by union.

The row-wise top-k graph is symmetrized by union; the retained value is the symmetric
cosine similarity.  No parameter other than the implementation of this term was changed:
the threshold is still 0.60 and top-k is still 15.
"""
from __future__ import annotations

import numpy as np

__all__ = ["l2_normalize", "cosine_similarity_matrix", "build_sparse_semantic_similarity"]

ZERO_NORM_EPS = 1e-12


def l2_normalize(E: np.ndarray) -> np.ndarray:
    """Row-wise L2 normalisation.  Zero-norm rows are returned as zero vectors."""
    E = np.asarray(E, dtype=np.float64)
    n = np.linalg.norm(E, axis=1, keepdims=True)
    safe = np.where(n < ZERO_NORM_EPS, 1.0, n)
    out = E / safe
    out[np.squeeze(n, axis=1) < ZERO_NORM_EPS] = 0.0
    return out


def cosine_similarity_matrix(E: np.ndarray) -> np.ndarray:
    """Cosine similarity via normalised inner product (equivalent to sklearn's)."""
    En = l2_normalize(E)
    return En @ En.T


def build_sparse_semantic_similarity(embeddings: np.ndarray,
                                     gene_ids: list[str],
                                     topk: int = 15,
                                     threshold: float = 0.60,
                                     return_diagnostics: bool = False):
    """Corrected sparse semantic similarity.

    Parameters
    ----------
    embeddings : (n_genes, dim) matrix, in `gene_ids` order.  Not modified.
    gene_ids   : gene identifiers, used only for deterministic tie-breaking.
    topk       : maximum neighbours retained per directed row (frozen value 15).
    threshold  : minimum cosine similarity retained (frozen value 0.60).

    Returns
    -------
    S : (n, n) symmetric float64 matrix carrying cosine magnitudes, zero elsewhere.

    Determinism
    -----------
    Neighbour selection is ordered by (similarity descending, gene identifier ascending).
    The result is therefore invariant to the order in which genes are supplied, which the
    historical implementation was not.
    """
    E = np.asarray(embeddings, dtype=np.float64)
    n = E.shape[0]
    if len(gene_ids) != n:
        raise ValueError("gene_ids length %d != embeddings rows %d" % (len(gene_ids), n))

    # Step 1-2: L2 normalisation, then cosine similarity.
    S = cosine_similarity_matrix(E)
    raw_offdiag = S[~np.eye(n, dtype=bool)].copy()

    # Step 3: clip AFTER normalisation.  Negative cosines go to zero; positive magnitudes kept.
    S = np.clip(S, 0.0, 1.0)

    # Step 4: zero diagonal.
    np.fill_diagonal(S, 0.0)
    n_before = int((S > 0).sum())

    # Step 5: threshold.
    S[S < threshold] = 0.0
    n_after = int((S > 0).sum())

    # Step 6: deterministic row-wise top-k.
    # Primary key similarity descending, secondary key gene identifier ascending.
    order = np.argsort(np.asarray(gene_ids, dtype=object), kind="stable")
    rank_of = np.empty(n, dtype=np.int64)
    rank_of[order] = np.arange(n)                      # lexicographic rank of each gene id
    M = np.zeros((n, n), dtype=bool)                   # directed top-k mask
    for i in range(n):
        nz = np.flatnonzero(S[i] > 0)
        if nz.size == 0:
            continue
        # lexsort: last key is primary -> sort by (-similarity, gene rank)
        sel = nz[np.lexsort((rank_of[nz], -S[i, nz]))][:topk]
        M[i, sel] = True

    # Step 7: symmetrise by union, keeping the symmetric cosine magnitude.
    U = M | M.T
    out = np.where(U, S, 0.0)
    out = np.maximum(out, out.T)                       # exact symmetry (S is already symmetric)
    np.fill_diagonal(out, 0.0)

    if not return_diagnostics:
        return out
    deg_directed = M.sum(axis=1)
    diag = {
        "n_genes": n,
        "raw_cosine_offdiag_min": float(raw_offdiag.min()),
        "raw_cosine_offdiag_max": float(raw_offdiag.max()),
        "raw_cosine_offdiag_mean": float(raw_offdiag.mean()),
        "raw_cosine_offdiag_q": {q: float(np.percentile(raw_offdiag, q))
                                 for q in (1, 5, 25, 50, 75, 95, 99)},
        "n_negative_cosine_offdiag": int((raw_offdiag < 0).sum()),
        "nonzero_before_threshold": n_before,
        "nonzero_after_threshold": n_after,
        "removed_by_threshold": n_before - n_after,
        "removed_fraction": (n_before - n_after) / n_before if n_before else 0.0,
        "directed_topk_degree_min": int(deg_directed.min()),
        "directed_topk_degree_max": int(deg_directed.max()),
        "directed_topk_nnz": int(M.sum()),
        "symmetric_nnz": int((out > 0).sum()),
        "symmetric_undirected_pairs": int((out > 0).sum() // 2),
        "value_min_nonzero": float(out[out > 0].min()) if (out > 0).any() else 0.0,
        "value_max": float(out.max()),
        "n_distinct_values_rounded_6dp": int(np.unique(np.round(out[out > 0], 6)).size)
                                         if (out > 0).any() else 0,
        "is_symmetric": bool(np.allclose(out, out.T, atol=0.0)),
    }
    return out, diag
