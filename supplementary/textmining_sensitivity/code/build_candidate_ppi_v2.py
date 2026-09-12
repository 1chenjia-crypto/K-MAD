#!/usr/bin/env python3
"""Per-scenario candidate PPI for the Full and no-text-mining branches.

The candidate PPI is the STRING subgraph induced on that scenario's DEG gene list, with no
confidence filter applied at this stage (the >= 700 filter happens downstream, exactly as in
the frozen pipeline).  Three tables are produced per scenario:

  full_published   rebuilt from the published combined_score -- must reproduce the frozen
                   K-Agent candidate_ppi.tsv byte for byte, and is the control for the whole
                   rebuild path;
  full_recombined  rebuilt from all seven channels recombined -- the control for the
                   reconstruction formula alone;
  notext           rebuilt from the six channels excluding text-mining.
"""
import csv
import hashlib
import json
from pathlib import Path

import pandas as pd

R = Path("${KMAD_PROJECT_ROOT}")
E = Path(__file__).resolve().parents[1]
RES = E / "v2_floor" / "resources"

SCEN = {
    "HCC": dict(genes=R / "gene_list/GSE63898.txt",
                frozen=R / "runs/GSE63898_HCC_vs_Cirrhosis/20260413_144755/KAgent_output/candidate_ppi.tsv"),
    "CRC": dict(genes=R / "multi-disease/colorectal-adenoma/GSE20916_kmad_gene_list.txt",
                frozen=R / "runs/colorectal_adenoma_colorectal_adenocarcinoma_adenoma_carcinoma_sequence_20260828_150607/KAgent_output/candidate_ppi.tsv"),
    "MEL": dict(genes=R / "multi-disease/melanoma/GSE3189_kmad_gene_list.txt",
                frozen=R / "runs/melanocytic_nevus_melanoma_nevus_to_melanoma_progression_20260829_133601/KAgent_output/candidate_ppi.tsv"),
}
SOURCES = {"full_published": R / "KMAP_multiagent/resources/string_db/human_string_all.tsv",
           "full_recombined": RES / "human_string_all_recombined.tsv",
           "notext": RES / "human_string_notext.tsv"}


def sha256(p, n=1 << 20):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for c in iter(lambda: f.read(n), b""):
            h.update(c)
    return h.hexdigest()


def induced(src, genesets):
    """One pass over a symbol-level STRING table; return {scenario: rows} for each gene set."""
    out = {k: [] for k in genesets}
    for ch in pd.read_csv(src, sep="\t", chunksize=2_000_000):
        ch["g1"] = ch["gene1"].astype(str).str.upper()
        ch["g2"] = ch["gene2"].astype(str).str.upper()
        for k, gs in genesets.items():
            m = ch.g1.isin(gs) & ch.g2.isin(gs)
            if m.any():
                out[k].append(ch.loc[m, ["gene1", "gene2", "combined_score"]])
    return {k: (pd.concat(v, ignore_index=True) if v else pd.DataFrame()) for k, v in out.items()}


def main():
    genesets = {k: {l.strip().upper() for l in open(v["genes"]) if l.strip()}
                for k, v in SCEN.items()}
    audit = {}
    for branch, src in SOURCES.items():
        print("== %s <- %s" % (branch, src.name), flush=True)
        res = induced(src, genesets)
        for scen, df in res.items():
            d = E / "v2_floor" / "runs" / scen / branch
            d.mkdir(parents=True, exist_ok=True)
            f = d / "candidate_ppi.tsv"
            df.to_csv(f, sep="\t", index=False)
            nodes = set(df.gene1.str.upper()) | set(df.gene2.str.upper())
            ge700 = int((df.combined_score >= 700).sum())
            rec = dict(rows=len(df), nodes=len(nodes), rows_ge700=ge700,
                       undirected_edges=len(df) // 2,
                       undirected_edges_ge700=ge700 // 2, sha256=sha256(f))
            if branch == "full_published":
                rec["matches_frozen_candidate_ppi"] = (sha256(f) == sha256(SCEN[scen]["frozen"]))
                rec["frozen_sha256"] = sha256(SCEN[scen]["frozen"])
            audit.setdefault(scen, {})[branch] = rec
            print("   %-4s %-16s rows %6d nodes %4d  >=700 rows %6d" %
                  (scen, branch, len(df), len(nodes), ge700), flush=True)
    (E / "v2_floor" / "candidate_ppi_audit.json").write_text(json.dumps(audit, indent=1))
    print(json.dumps(audit, indent=1))


if __name__ == "__main__":
    main()
