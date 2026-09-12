"""DEWR agent core — frozen GAT configuration of K-MAD.

One rule set for every disease scenario.  Everything upstream of the sparse semantic term
is read from the frozen per-scenario inputs under ``resources/scenarios/<SCENARIO>/`` and is
never recomputed here; the DEWR agent recomputes only

    S_sparse -> S_sem -> W_final

so that any difference between configurations is attributable to the sparse semantic term
alone.  ``verify_components()`` reproduces the frozen ``W_final`` from those inputs and is
run by the entry point before anything else.

Frozen parameters live in ``configs/FROZEN_GAT_PARAMETERS.yaml``; the values below are the
authoritative copy and the YAML is generated from them.
"""
from __future__ import annotations

import csv
import pickle
from pathlib import Path

import numpy as np

from .sparse_semantic import build_sparse_semantic_similarity

# --------------------------------------------------------------- frozen parameters
TOPK = 15
THRESHOLD = 0.60
ETA_PRIOR, ETA_SPARSE = 0.60, 0.40
LAMBDA = dict(topo=0.45, sem=0.30, intent=0.08, node=0.10, shared=0.07)
PERCENTILE_CLIP = (1, 99)

GAT = dict(hidden_channels=128, out_channels=64, heads=2, epochs=10,
           lr=1e-3, neg_ratio=2, dropout=0.2)
GAT_WEIGHT_DECAY = 1e-5
GAT_PRIMARY_SEED = 42
GAT_SEEDS = [42, 43, 44, 45, 46, 47, 48, 49, 50, 51]
GAT_DEVICE = "cpu"          # see docs/REPRODUCIBILITY.md

LEIDEN = dict(objective="RBConfigurationVertexPartition", resolution=1.5,
              seed=42, min_module_size=3)
LEIDEN_SEEDS = [42, 43, 44, 45, 46]

COMPONENT_COLUMNS = ["S_topo_norm", "S_semantic_prior", "intent_bonus_norm",
                     "node_semantic_bonus_norm", "W_shared_neighbor",
                     "low_evidence_penalty"]

SCENARIOS = ("HCC", "CRC", "MEL")


def scenario_dir(package_root: Path, scenario: str) -> Path:
    d = Path(package_root) / "resources" / "scenarios" / scenario
    if not d.is_dir():
        raise FileNotFoundError("unknown scenario %r (expected one of %s)"
                                % (scenario, ", ".join(SCENARIOS)))
    return d


class Scenario:
    """Frozen inputs for one disease scenario.  Read-only."""

    def __init__(self, package_root, scenario):
        self.name = scenario
        d = scenario_dir(package_root, scenario)
        self.dir = d
        self.genes = [l.strip() for l in open(d / "genes_order.txt") if l.strip()]
        self.gene_index = {g: i for i, g in enumerate(self.genes)}
        self.embeddings = pickle.load(open(d / "gene_embeddings.pkl", "rb"))
        self.X = np.array([self.embeddings[g] for g in self.genes], dtype=np.float32)
        self.edges = list(csv.DictReader(open(d / "dewr_components.csv",
                                              encoding="utf-8-sig")))
        self.pairs = [(e["gene1"], e["gene2"]) for e in self.edges]
        core = list(csv.DictReader(open(d / "core_score700_edges.csv",
                                        encoding="utf-8-sig")))
        self.core_pairs = [(r["gene1"], r["gene2"]) for r in core
                           if r["gene1"] in self.gene_index and r["gene2"] in self.gene_index]

    def column(self, name):
        return np.array([float(e[name]) for e in self.edges], dtype=np.float32)

    def candidate_universe(self):
        U = set()
        for r in csv.DictReader(open(self.dir / "candidate_ppi.tsv"), delimiter="\t"):
            U.add(r["gene1"].strip().upper())
            U.add(r["gene2"].strip().upper())
        return U


def percentile_clip_minmax(a, ql=PERCENTILE_CLIP[0], qh=PERCENTILE_CLIP[1]):
    """Frozen normalisation: percentile clip, then min-max to [0, 1]."""
    a = np.asarray(a, dtype=np.float32)
    lo, hi = np.percentile(a, ql), np.percentile(a, qh)
    if hi <= lo:
        mn, mx = a.min(), a.max()
        return np.full_like(a, 0.5) if mx - mn < 1e-8 else (a - mn) / (mx - mn)
    a = np.clip(a, lo, hi)
    mn, mx = a.min(), a.max()
    return np.full_like(a, 0.5) if mx - mn < 1e-8 else (a - mn) / (mx - mn)


def semantic_fusion(scenario, sparse_edge_values):
    """S_sem = 0.60 * S_prior + 0.40 * S_sparse, then percentile clip + min-max.

    ``sparse_edge_values`` of None means the sparse term is absent (ablation arm C4).
    """
    prior = scenario.column("S_semantic_prior")
    raw = prior if sparse_edge_values is None else (ETA_PRIOR * prior
                                                    + ETA_SPARSE * sparse_edge_values)
    return raw, percentile_clip_minmax(raw)


def edge_weight(scenario, sparse_edge_values):
    """W_final for the frozen fusion."""
    _, sem = semantic_fusion(scenario, sparse_edge_values)
    raw = (LAMBDA["topo"] * scenario.column("S_topo_norm")
           + LAMBDA["sem"] * sem
           + LAMBDA["intent"] * scenario.column("intent_bonus_norm")
           + LAMBDA["node"] * scenario.column("node_semantic_bonus_norm")
           + LAMBDA["shared"] * scenario.column("W_shared_neighbor")
           - scenario.column("low_evidence_penalty"))
    return np.clip(percentile_clip_minmax(raw), 0, 1)


def edge_vector(scenario, S):
    """Read the symmetric similarity matrix onto the frozen edge list."""
    gi = scenario.gene_index
    return np.array([S[gi[a], gi[b]] for a, b in scenario.pairs], dtype=np.float32)


def verify_components(scenario):
    """Reproduce the frozen W_final from the frozen components.

    Back-solves the sparse term that the frozen table implies and re-runs the fusion.  A
    large residual means the component columns and W_final in ``dewr_components.csv`` are
    not consistent, and nothing downstream should be trusted.
    """
    back = ((scenario.column("S_semantic_final_raw")
             - ETA_PRIOR * scenario.column("S_semantic_prior")) / ETA_SPARSE)
    return float(np.abs(edge_weight(scenario, back)
                        - scenario.column("W_final")).max())


def refine_embeddings(scenario, seed=GAT_PRIMARY_SEED, device=GAT_DEVICE):
    """Graph-attention refinement of the K-Agent embeddings.

    Link prediction on the node-priority core edges; the returned embeddings are
    L2-normalised by the trainer.  Fixed epoch count, no early stopping, no checkpoint
    selection, and no benchmark label is visible to training.
    """
    import torch
    from .dewr_tools.gat_tools import train_semantic_gat, HAS_TORCH_GEOMETRIC

    torch.manual_seed(seed)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(seed)
    src, dst = [], []
    for a, b in scenario.core_pairs:
        i, j = scenario.gene_index[a], scenario.gene_index[b]
        src.extend([i, j])
        dst.extend([j, i])
    edge_index = torch.tensor([src, dst], dtype=torch.long)
    z = train_semantic_gat(gene_embeddings=scenario.embeddings,
                           genes_order=scenario.genes,
                           edge_index=edge_index,
                           device=torch.device(device),
                           **GAT)
    backend = "torch_geometric" if HAS_TORCH_GEOMETRIC else "torch_fallback"
    return np.asarray(z, dtype=np.float64), backend


def sparse_semantic_term(embeddings, genes):
    """The frozen sparse semantic term.  See sparse_semantic.build_sparse_semantic_similarity."""
    return build_sparse_semantic_similarity(embeddings, genes, TOPK, THRESHOLD,
                                            return_diagnostics=True)


def leiden_partition(scenario, weights, seed=None, resolution=None):
    """Weighted Leiden on the reweighted graph.  Returns modules sorted by size."""
    import igraph as ig
    import leidenalg

    seed = LEIDEN["seed"] if seed is None else seed
    resolution = LEIDEN["resolution"] if resolution is None else resolution
    best = {}
    for (a, b), w in zip(scenario.pairs, weights):
        key = (a, b) if a <= b else (b, a)
        best[key] = max(best.get(key, -1.0), float(w))
    g = ig.Graph.TupleList([(a, b, w) for (a, b), w in best.items()],
                           directed=False, weights=True)
    g.es["weight"] = [float(w) for w in g.es["weight"]]
    if g.is_multiple():
        g.simplify(combine_edges=max)
    part = leidenalg.find_partition(g, leidenalg.RBConfigurationVertexPartition,
                                    weights=g.es["weight"],
                                    resolution_parameter=resolution, seed=seed)
    modules = [sorted(g.vs[m]["name"] for m in part[i]) for i in range(len(part))]
    modules = [m for m in modules if len(m) >= LEIDEN["min_module_size"]]
    modules.sort(key=lambda m: (-len(m), m[0]))
    return modules, g.vcount(), g.ecount()
