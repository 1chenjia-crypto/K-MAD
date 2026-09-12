"""Ablation arm definitions and the explicit configuration matrix.

Identifiers follow the A0-A6 scheme of the submitted Figure 3, extended by A7.  A0-A6 keep
the component configurations they had in the submitted version; their VALUES change because
the primary pipeline itself changed (the sparse semantic term is now computed on
graph-attention-refined embeddings with deterministic tie-breaking and union symmetrisation).
That is a disclosed change of the pipeline, not a silent redefinition of a label, and the
figure caption and Methods must say so.

A7 is new and answers the "GAT versus no GAT" item that Reviewer 2 asks for in Major
Concern 3: it is A6 with the refined embeddings replaced by the raw K-Agent embeddings, and
nothing else changed.

R_asrun is the implementation that produced the submitted numbers.  It is not a component
configuration, so it sits outside both comparison families and is reported separately.

Mapping to Reviewer 2, Major Concern 3
--------------------------------------
    original PPI network with Leiden ....... A0
    node-priority filtering alone .......... A1
    topology-only DEWR ..................... A2
    semantic DEWR .......................... A3 (prior alone) and A5 (fused semantic alone)
    GAT versus no GAT ...................... A6 versus A7
    the complete framework ................. A6
    feedback versus no feedback ............ MACP was not activated; addressed in the text,
                                             not as an arm
"""

FULL = "A6_full_kmad"
BASE = "A0_baseline"

ARMS = {
    BASE: dict(
        label="A0  Baseline",
        plot_label="A0  Baseline",
        network="candidate PPI network, STRING combined score >= 700",
        node_priority=False,
        edge_weight="STRING combined score (the PPI-Leiden baseline partition)",
        embeddings="none",
        sparse_term="none",
        lambdas="n/a",
        normalisation="none",
        changed=["input network", "node-priority filter", "S_topo", "S_prior", "S_sparse",
                 "intent", "node", "shared", "penalty", "percentile clip + min-max"],
        role="base configuration for family A; identical to the PPI-Leiden bar of Figure 2"),
    "A1_node_priority": dict(
        label="A1  Node-priority",
        plot_label="A1  Node-priority",
        network="node-priority core (score700)",
        node_priority=True,
        edge_weight="STRING combined score",
        embeddings="none",
        sparse_term="none",
        lambdas="n/a",
        normalisation="none",
        changed=["S_topo", "S_prior", "S_sparse", "intent", "node", "shared", "penalty",
                 "percentile clip + min-max"],
        role="node-priority filtering alone, no DEWR"),
    "A2_topology_only": dict(
        label="A2  Topology-only",
        plot_label="A2  Topology-only",
        network="DEWR edge set",
        node_priority=True,
        edge_weight="S_topo_norm",
        embeddings="none",
        sparse_term="none",
        lambdas="topology only",
        normalisation="as frozen",
        changed=["S_prior", "S_sparse", "intent", "node", "shared", "penalty"],
        role="all semantic information removed"),
    "A3_semantic_prior": dict(
        label="A3  Semantic-prior",
        plot_label="A3  Semantic-prior",
        network="DEWR edge set",
        node_priority=True,
        edge_weight="percentile clip + min-max of S_semantic_prior",
        embeddings="none (prior is literature-derived)",
        sparse_term="none",
        lambdas="prior only",
        normalisation="percentile clip (1,99) + min-max",
        changed=["S_topo", "S_sparse", "intent", "node", "shared", "penalty"],
        role="literature semantic prior alone"),
    "A4_topology_semantic": dict(
        label="A4  Topology-semantic",
        plot_label="A4  Full, no sparse",
        network="DEWR edge set",
        node_priority=True,
        edge_weight="W_final with S_sem = clip(S_prior)",
        embeddings="none used",
        sparse_term="none",
        lambdas="0.45/0.30/0.08/0.10/0.07, penalty 0.05",
        normalisation="percentile clip (1,99) + min-max",
        changed=["S_sparse"],
        role="SINGLE-COMPONENT: the embedding-derived sparse term removed"),
    "A5_semantic_final": dict(
        label="A5  Semantic-final",
        plot_label="A5  Semantic-only weighting",
        network="DEWR edge set",
        node_priority=True,
        edge_weight="S_semantic_final alone",
        embeddings="GAT-refined (seed 42)",
        sparse_term="corrected, as in A6",
        lambdas="semantic only",
        normalisation="percentile clip (1,99) + min-max",
        changed=["S_topo", "intent", "node", "shared", "penalty"],
        role="fused semantic term alone, topology removed"),
    FULL: dict(
        label="A6  Full K-MAD",
        plot_label="A6  Full K-MAD",
        network="DEWR edge set",
        node_priority=True,
        edge_weight="W_final, S_sem = 0.60 prior + 0.40 sparse(GAT)",
        embeddings="GAT-refined (seed 42), 64-d, L2-normalised by the trainer",
        sparse_term="L2 -> cosine -> clip -> diag0 -> thr 0.60 -> top15 -> union",
        lambdas="0.45/0.30/0.08/0.10/0.07, penalty 0.05",
        normalisation="percentile clip (1,99) + min-max",
        changed=[],
        role="complete framework; the main analysis"),
    "A7_full_no_gat": dict(
        label="A7  Full, no GAT",
        plot_label="A7  Full, no GAT",
        network="DEWR edge set",
        node_priority=True,
        edge_weight="W_final, S_sem = 0.60 prior + 0.40 sparse(raw)",
        embeddings="raw K-Agent BioBERT, 768-d",
        sparse_term="same rules as A6, raw embeddings",
        lambdas="0.45/0.30/0.08/0.10/0.07, penalty 0.05",
        normalisation="percentile clip (1,99) + min-max",
        changed=["embedding source for S_sparse (GAT-refined -> raw)"],
        role="SINGLE-COMPONENT: graph-attention refinement removed (Reviewer 2, MC3)"),
    "R_asrun": dict(
        label="R  Submitted implementation",
        plot_label="R  Submitted implementation",
        network="DEWR edge set",
        node_priority=True,
        edge_weight="frozen W_final column of the submitted analysis",
        embeddings="raw K-Agent, un-normalised (HCC); GAT (CRC, melanoma)",
        sparse_term="un-normalised inner product, no symmetrisation, argpartition ties",
        lambdas="0.45/0.30/0.08/0.10/0.07, penalty 0.05",
        normalisation="percentile clip (1,99) + min-max",
        changed=["S_sparse implementation (normalisation, ties, symmetrisation)",
                 "GAT present/absent, scenario-dependent"],
        role="IMPLEMENTATION CONTRAST, outside both families, reported separately"),
}

ORDER = [BASE, "A1_node_priority", "A2_topology_only", "A3_semantic_prior",
         "A4_topology_semantic", "A5_semantic_final", "A7_full_no_gat", FULL, "R_asrun"]

# Figure 3 plots A0-A7 with the two "full pipeline" variants adjacent at the bottom and the
# complete framework last, so the eye lands on it after the configurations it is compared
# with.  R is supplementary and is not plotted.
PLOT_ORDER = [a for a in ORDER if a != "R_asrun"]

# Planned comparisons.  Both families are reported in full; neither is chosen by result.
FAMILY_A = [a for a in ORDER if a not in (BASE, "R_asrun")]        # 7 arms vs A0
FAMILY_B = [a for a in ORDER if a not in (BASE, FULL, "R_asrun")]  # 6 arms vs A6
SUPPLEMENTARY = ["R_asrun"]                                        # vs A6, reported apart

OLD_ID_MAP = {
    BASE: "A0 - same configuration and the same partition as the submitted figure",
    "A1_node_priority": "A1 - same configuration",
    "A2_topology_only": "A2 - same configuration",
    "A3_semantic_prior": "A3 - same configuration",
    "A4_topology_semantic": "A4 - same configuration",
    "A5_semantic_final": "A5 - same configuration; value changes with the revised sparse term",
    FULL: "A6 - same configuration; value changes with the revised sparse term",
    "A7_full_no_gat": "new arm; no counterpart in the submitted figure",
    "R_asrun": "the implementation behind the submitted A5/A6 values",
}


def matrix_rows():
    for name in ORDER:
        c = ARMS[name]
        n = len(c["changed"])
        yield dict(arm=name, label=c["label"], role=c["role"],
                   input_network=c["network"], node_priority_applied=c["node_priority"],
                   edge_weight=c["edge_weight"], embedding_source=c["embeddings"],
                   sparse_term=c["sparse_term"], fusion_weights=c["lambdas"],
                   normalisation=c["normalisation"],
                   n_terms_changed_vs_full=n,
                   single_component_ablation=(n == 1),
                   terms_changed_vs_full="; ".join(c["changed"]) or "(none)",
                   in_family_A=(name in FAMILY_A), in_family_B=(name in FAMILY_B),
                   submitted_identifier=OLD_ID_MAP[name])
