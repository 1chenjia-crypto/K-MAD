#!/usr/bin/env python3
# --- K-MAD release: project-root resolution (added during packaging) -----------
import os as _os
PROJECT_ROOT = _os.environ.get(
    'KMAD_PROJECT_ROOT',
    _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')))
# -------------------------------------------------------------------------------
import hashlib
import importlib.util
import random
from pathlib import Path

import igraph as ig
import pandas as pd

ROOT = Path(PROJECT_ROOT)
P = ROOT / 'multi-disease/OSCC/ppi_fdr005/GSE30784_candidate_ppi_edges_score700.tsv'
OUT = ROOT / 'bib-kmad/benchmark-v2/scenarios/oral_dysplasia_oscc_fdr005'
OUT.mkdir(parents=True, exist_ok=True)


def load(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def main():
    base = load(ROOT / 'bib-kmad/new_baseline/scripts/run_hcc_new_baselines.py', 'baseline')
    ab = load(ROOT / 'bib-kmad/scripts/run_ablation_leiden.py', 'leiden_ablation')
    edges = base.read_ppi(str(P))
    g = base.graph_from_edges(edges)
    sha = hashlib.sha256(P.read_bytes()).hexdigest()
    ig.set_random_number_generator(random.Random(42))
    base.run_louvain(edges, g, 3, str(OUT), sha)
    base.run_mcl(edges, g, 3, str(OUT), sha)
    base.run_clusterone(edges, g, 3, str(OUT), sha, str(ROOT / 'bib-kmad/new_baseline/tools/cluster_one-1.0.jar'))
    ab.run_leiden_for_ablation(
        'ppi_leiden',
        'PPI-Leiden on the GSE30784 OSCC vs dysplasia FDR0.05 candidate PPI',
        edges,
        str(OUT),
        [1.5],
        [42],
        3,
    )
    pd.DataFrame([
        {'method':'PPI-Leiden','package':'leidenalg','partition':'RBConfigurationVertexPartition','resolution':1.5,'seed':42,'min_module_size':3},
        {'method':'Louvain','package':'python-igraph','rng_setup':'igraph.set_random_number_generator(random.Random(42))','seed':42,'min_module_size':3},
        {'method':'MCL','inflation':2.0,'expansion':2,'max_iter':100,'prune_threshold':1e-6,'convergence_tol':1e-6,'min_module_size':3},
        {'method':'ClusterONE','jar':'cluster_one-1.0.jar','min_module_size':3},
        {'method':'MCODE','source':'manual Cytoscape MCODE module CSV files','directory':PROJECT_ROOT + '/multi-disease/OSCC/mcode-module'},
        {'method':'K-MAD','source':'full Leiden resolution=1.5 partition from GSE30784 K-MAD run','seed':42},
    ]).to_csv(OUT / 'baseline_parameter_manifest.tsv', sep='\t', index=False)
    print('completed', g.vcount(), g.ecount(), OUT)


if __name__ == '__main__':
    main()
