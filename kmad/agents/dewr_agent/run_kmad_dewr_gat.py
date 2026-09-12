#!/usr/bin/env python3
"""Entry point — DEWR reweighting and module detection, frozen GAT configuration.

    python -m agents.dewr_agent.run_kmad_dewr_gat --scenario HCC --out runs/hcc

Reads the frozen inputs for one scenario, verifies that the frozen W_final is reproducible
from the frozen components, refines the embeddings with the GAT, rebuilds the sparse
semantic term, refuses the fused weights and runs weighted Leiden.  Writes the reweighted
edge table, the partition, and a manifest recording every parameter and input hash.

Nothing here selects a run.  --gat-seed defaults to the frozen primary seed; --all-seeds
writes every seed in the frozen list so the spread can be reported.
"""
import argparse
import hashlib
import json
import platform
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

PKG_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PKG_ROOT))

from agents.dewr_agent import dewr_gat_core as core   # noqa: E402


def sha256(path, n=16):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()[:n]


def write_partition(out, tag, modules, n_nodes, n_edges, extra=None):
    rec = {"tag": tag, "n_modules": len(modules),
           "n_genes_assigned": sum(len(m) for m in modules),
           "module_sizes": [len(m) for m in modules],
           "graph_nodes": n_nodes, "graph_edges": n_edges,
           "modules": {"M%02d" % (i + 1): m for i, m in enumerate(modules)}}
    if extra:
        rec.update(extra)
    (out / ("partition_%s.json" % tag)).write_text(json.dumps(rec, indent=1))
    with open(out / ("modules_%s.csv" % tag), "w") as f:
        f.write("module_id,module_size,gene_symbol\n")
        for i, m in enumerate(modules, 1):
            for g in m:
                f.write("M%02d,%d,%s\n" % (i, len(m), g))
    return rec


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--scenario", required=True, choices=list(core.SCENARIOS),
                    help="disease scenario to run")
    ap.add_argument("--out", required=True, help="output directory (created if absent)")
    ap.add_argument("--gat-seed", type=int, default=core.GAT_PRIMARY_SEED,
                    help="GAT seed (default: the frozen primary seed %d)" % core.GAT_PRIMARY_SEED)
    ap.add_argument("--all-seeds", action="store_true",
                    help="also write a partition for every seed in the frozen seed list")
    ap.add_argument("--device", default=core.GAT_DEVICE, help="torch device for the GAT")
    ap.add_argument("--tolerance", type=float, default=1e-6,
                    help="maximum acceptable residual in the frozen-component check")
    args = ap.parse_args()

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    sc = core.Scenario(PKG_ROOT, args.scenario)

    residual = core.verify_components(sc)
    print("[1/4] frozen-component check: max |W_final reproduced - frozen| = %.3e" % residual)
    if residual > args.tolerance:
        raise SystemExit("frozen components are inconsistent with W_final (%.3e > %.3e); "
                         "refusing to continue" % (residual, args.tolerance))

    seeds = core.GAT_SEEDS if args.all_seeds else [args.gat_seed]
    manifest = {
        "scenario": args.scenario,
        "generated_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "frozen_component_check_max_abs_diff": residual,
        "n_genes": len(sc.genes), "n_edges": len(sc.pairs),
        "n_core_edges": len(sc.core_pairs),
        "parameters": {"topk": core.TOPK, "threshold": core.THRESHOLD,
                       "eta_prior": core.ETA_PRIOR, "eta_sparse": core.ETA_SPARSE,
                       "lambda": core.LAMBDA,
                       "percentile_clip": list(core.PERCENTILE_CLIP),
                       "gat": core.GAT, "gat_weight_decay": core.GAT_WEIGHT_DECAY,
                       "gat_device": args.device, "leiden": core.LEIDEN},
        "input_sha256_16": {p.name: sha256(p) for p in sorted(sc.dir.iterdir())},
        "environment": {"python": sys.version.split()[0], "platform": platform.platform(),
                        "numpy": np.__version__},
        "runs": {},
    }
    try:
        import torch, igraph, leidenalg
        manifest["environment"].update(torch=torch.__version__,
                                       igraph=igraph.__version__,
                                       leidenalg=leidenalg.version)
    except Exception:                                   # reported, never fatal
        pass

    print("[2/4] GAT refinement + sparse semantic term (%d seed%s)"
          % (len(seeds), "" if len(seeds) == 1 else "s"))
    for seed in seeds:
        z, backend = core.refine_embeddings(sc, seed=seed, device=args.device)
        S, diag = core.sparse_semantic_term(z, sc.genes)
        v = core.edge_vector(sc, S)
        w = core.edge_weight(sc, v)
        tag = "gat_seed%d" % seed
        modules, nv, ne = core.leiden_partition(sc, w)
        rec = write_partition(out, tag, modules, nv, ne,
                              {"gat_seed": seed, "gat_backend": backend,
                               "sparse_diagnostics": diag})
        if seed == args.gat_seed:
            np.save(out / "gat_embeddings.npy", z)
            _, sem = core.semantic_fusion(sc, v)
            with open(out / "dewr_reweighted_edges.csv", "w") as f:
                f.write("gene1,gene2,S_topo_norm,S_semantic_prior,S_sparse,"
                        "S_semantic_final,W_final\n")
                for (a, b), st, sp, ss, sm, wf in zip(
                        sc.pairs, sc.column("S_topo_norm"),
                        sc.column("S_semantic_prior"), v, sem, w):
                    f.write("%s,%s,%.6f,%.6f,%.6f,%.6f,%.6f\n"
                            % (a, b, st, sp, ss, sm, wf))
        manifest["runs"][tag] = {k: rec[k] for k in
                                 ("n_modules", "n_genes_assigned", "module_sizes",
                                  "gat_seed", "gat_backend")}
        print("      seed %d: %d modules, %d genes assigned; threshold removed %d pairs"
              % (seed, rec["n_modules"], rec["n_genes_assigned"],
                 diag["removed_by_threshold"]))

    print("[3/4] Leiden-seed stability on the primary graph")
    z = np.load(out / "gat_embeddings.npy")
    S, _ = core.sparse_semantic_term(z, sc.genes)
    w = core.edge_weight(sc, core.edge_vector(sc, S))
    stability = {}
    for ls in core.LEIDEN_SEEDS:
        modules, _, _ = core.leiden_partition(sc, w, seed=ls)
        stability["leiden_seed_%d" % ls] = {"n_modules": len(modules),
                                            "module_sizes": [len(m) for m in modules]}
    (out / "leiden_seed_stability.json").write_text(json.dumps(stability, indent=1))
    manifest["leiden_seed_stability"] = stability

    (out / "run_manifest.json").write_text(json.dumps(manifest, indent=1))
    print("[4/4] written -> %s" % out)


if __name__ == "__main__":
    main()
