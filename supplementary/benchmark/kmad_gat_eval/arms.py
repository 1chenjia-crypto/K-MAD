"""Ablation arms.

Each arm states exactly what it removes or replaces relative to the frozen pipeline.  All
arms share the same candidate node set, the same frozen non-semantic edge components, the
same fusion coefficients and the same Leiden settings; only the column named below changes.
"""
import csv
import sys
from pathlib import Path

import numpy as np

PKG_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PKG_ROOT))

from agents.dewr_agent import dewr_gat_core as core          # noqa: E402

DESCRIPTION = {
    "C0_candidate_ppi":
        "original candidate PPI clustered directly; STRING combined score as the edge "
        "weight. Removes node-priority filtering, DEWR reweighting and all semantics.",
    "C1_node_priority":
        "node-priority core network, STRING combined score as the edge weight. "
        "Removes DEWR reweighting and all semantics.",
    "C2_topology_only":
        "DEWR edge set, S_topo_norm alone as the edge weight. Removes every semantic term.",
    "C3_prior_only":
        "DEWR edge set, the literature semantic prior alone. Removes topology.",
    "C4_no_sparse":
        "full fusion with S_sem = S_prior. Removes the embedding-derived sparse term only.",
    "C5_raw":
        "full fusion, sparse term computed on the raw K-Agent embeddings. "
        "Removes GAT refinement only -- the GAT ablation.",
    "C5_gat":
        "the frozen pipeline: full fusion, sparse term on GAT-refined embeddings.",
    "C6_semantic_only_gat":
        "S_semantic_final alone as the edge weight. Removes topology from the frozen "
        "pipeline.",
    "H_asrun":
        "the implementation executed for the original submission: un-normalised inner "
        "product, no symmetrisation, no GAT in HCC.",
}


def build(scenario_name, gat_embeddings):
    """Return {arm: (pairs, weights)} for one scenario.

    ``gat_embeddings`` is the frozen GAT-refined embedding matrix for that scenario, as
    written by the DEWR entry point; it is not retrained here.
    """
    sc = core.Scenario(PKG_ROOT, scenario_name)
    d = sc.dir
    out = {}

    cand = list(csv.DictReader(open(d / "candidate_ppi.tsv"), delimiter="\t"))
    out["C0_candidate_ppi"] = (
        [(r["gene1"], r["gene2"]) for r in cand],
        np.array([float(r["combined_score"]) / 1000.0 for r in cand], dtype=np.float32))

    corev = list(csv.DictReader(open(d / "core_score700_edges.csv", encoding="utf-8-sig")))
    out["C1_node_priority"] = (
        [(r["gene1"], r["gene2"]) for r in corev],
        np.array([float(r["weight"]) for r in corev], dtype=np.float32))

    prior = sc.column("S_semantic_prior")
    out["C2_topology_only"] = (sc.pairs, sc.column("S_topo_norm"))
    out["C3_prior_only"] = (sc.pairs, core.percentile_clip_minmax(prior))
    out["C4_no_sparse"] = (sc.pairs, core.edge_weight(sc, None))

    S_raw, _ = core.sparse_semantic_term(sc.X, sc.genes)
    out["C5_raw"] = (sc.pairs, core.edge_weight(sc, core.edge_vector(sc, S_raw)))

    S_gat, _ = core.sparse_semantic_term(gat_embeddings, sc.genes)
    v_gat = core.edge_vector(sc, S_gat)
    out["C5_gat"] = (sc.pairs, core.edge_weight(sc, v_gat))
    _, sem_gat = core.semantic_fusion(sc, v_gat)
    out["C6_semantic_only_gat"] = (sc.pairs, sem_gat)

    out["H_asrun"] = (sc.pairs, sc.column("W_final"))
    return sc, out
