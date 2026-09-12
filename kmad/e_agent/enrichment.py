"""Three-database over-representation analysis: hypergeometric + Benjamini-Hochberg.

Reactome is excluded by construction (config.DATABASES), because it is reserved
for the standardized benchmark and reusing it here would make the internal
characterization and the external evaluation share an annotation source.
"""
import os
from scipy.stats import hypergeom

from . import config as C


def load_gmt(path):
    sets = {}
    with open(path) as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3:
                continue
            genes = {g.strip().upper() for g in parts[2:] if g.strip()}
            if genes:
                sets[parts[0]] = genes
    return sets


def load_databases():
    out = {}
    for db in C.DATABASES:
        p = os.path.join(C.ENRICHMENT_DB_DIR, C.GMT_FILES[db])
        out[db] = load_gmt(p)
    return out


def build_backgrounds(gene_sets_by_db):
    """Per-database genome-scale background, or the frozen candidate set."""
    if C.ENRICHMENT_UNIVERSE_MODE == "candidate_set":
        with open(C.CANDIDATE_SET_FILE) as fh:
            u = {l.strip().upper() for l in fh if l.strip()}
        return {db: set(u) for db in gene_sets_by_db}
    bg = {}
    for db, sets in gene_sets_by_db.items():
        s = set()
        for g in sets.values():
            s |= g
        bg[db] = s
    return bg


def bh_adjust(pvals):
    """Benjamini-Hochberg, monotonicity enforced from the largest p downwards."""
    n = len(pvals)
    if n == 0:
        return []
    order = sorted(range(n), key=lambda i: pvals[i])
    adj = [0.0] * n
    prev = 1.0
    for rank, i in enumerate(reversed(order), start=1):
        k = n - rank + 1
        v = min(prev, pvals[i] * n / k)
        adj[i] = v
        prev = v
    return adj


def run_module(module_genes, gene_sets_by_db, backgrounds):
    """One module against all three databases.  BH is applied WITHIN a database,
    over the gene sets that are testable for that module."""
    rows = []
    for db, sets in gene_sets_by_db.items():
        bg = backgrounds[db]
        # the module restricted to what this database can see at all
        q = {g.upper() for g in module_genes} & bg
        if not q:
            continue
        tests, praw = [], []
        for name, gs in sets.items():
            gs_bg = gs & bg
            if C.MIN_GENE_SET_SIZE and len(gs_bg) < C.MIN_GENE_SET_SIZE:
                continue
            if C.MAX_GENE_SET_SIZE and len(gs_bg) > C.MAX_GENE_SET_SIZE:
                continue
            k = len(q & gs_bg)
            if k == 0:
                continue
            # P(X >= k), X ~ Hypergeom(M=|bg|, n=|set|, N=|module|)
            p = hypergeom.sf(k - 1, len(bg), len(gs_bg), len(q))
            tests.append((name, k, len(gs_bg)))
            praw.append(float(p))
        adj = bh_adjust(praw)
        for (name, k, nset), p, a in zip(tests, praw, adj):
            rows.append(dict(
                database=db, term=name, overlap=k, term_size=nset,
                module_size_in_background=len(q), background_size=len(bg),
                p_raw=p, p_bh=a, significant=bool(a < C.FDR_ALPHA),
                fold_enrichment=(k / len(q)) / (nset / len(bg))))
    rows.sort(key=lambda r: (r["p_bh"], r["p_raw"]))
    return rows
