"""Module topology on the DEWR-reweighted graph (W_final)."""
import csv
from collections import defaultdict

from . import config as C


def load_graph(path):
    """Returns adjacency {gene: {gene: W_final}} and the node set."""
    adj = defaultdict(dict)
    with open(path) as fh:
        for r in csv.DictReader(fh):
            a, b, w = r["gene1"], r["gene2"], float(r["W_final"])
            adj[a][b] = w
            adj[b][a] = w
    return adj, set(adj)


def module_metrics(genes, adj):
    """Weighted internal density, conductance and mean internal weight.

    density   = 2*sum(internal W) / (n*(n-1))  -- weighted, undirected
    conductance = boundary weight / (boundary + 2*internal), lower is better
    """
    g = [x for x in genes if x in adj]
    n = len(g)
    gs = set(g)
    internal = 0.0
    boundary = 0.0
    for a in g:
        for b, w in adj[a].items():
            if b in gs:
                internal += w
            else:
                boundary += w
    internal /= 2.0
    denom = n * (n - 1) / 2.0
    density = (internal / denom) if denom > 0 else 0.0
    vol = 2.0 * internal + boundary
    conductance = (boundary / vol) if vol > 0 else 1.0
    n_edges = sum(1 for a in g for b in adj[a] if b in gs) // 2
    return dict(
        n_genes=len(genes), n_genes_in_graph=n, n_internal_edges=n_edges,
        internal_weight=round(internal, 6),
        weighted_density=round(density, 6),
        conductance=round(conductance, 6),
        mean_internal_weight=round(internal / n_edges, 6) if n_edges else 0.0)
