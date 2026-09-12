#!/usr/bin/env python3
"""Apply the frozen K-MAD pipeline to each STRING branch and evaluate it.

For every scenario x branch the component table produced by run_branch.py is carried through
exactly the steps the main analysis owns: corrected sparse semantic term on GAT-refined
embeddings (seed 42), frozen fusion, Leiden (seed 42, resolution 1.5, min size 3), then the
same Reactome / Open Targets evaluation.

Outputs: per-branch counts, the pathway-set decomposition (shared, full-only, notext-only,
each split into supported and unsupported), partition agreement under two explicitly stated
gene scopes, and the Full-vs-no-text Fisher tests as their own BH family of three.
"""
import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

R = Path("${KMAD_PROJECT_ROOT}")
E = Path(__file__).resolve().parents[1]
PKG = R / "bib-kmad/final-KMAD/final-kmad-gat/K-MAD_GAT"
sys.path.insert(0, str(PKG))
sys.path.insert(0, str(R / "bib-kmad/final-KMAD/revision_main_analysis/code"))

from agents.dewr_agent import dewr_gat_core as core          # noqa: E402
from benchmark.kmad_gat_eval import evaluate                 # noqa: E402
from stats_main import bh_with_na                            # noqa: E402

SCEN = ["HCC", "CRC", "MEL"]
LABEL = {"HCC": "HCC", "CRC": "colorectal adenocarcinoma", "MEL": "melanoma"}
BRANCHES = ["full_published", "full_recombined", "notext"]
KAGENT = {
    "HCC": R / "runs/GSE63898_HCC_vs_Cirrhosis/20260413_144755/KAgent_output",
    "CRC": R / "runs/colorectal_adenoma_colorectal_adenocarcinoma_adenoma_carcinoma_sequence_20260828_150607/KAgent_output",
    "MEL": R / "runs/melanocytic_nevus_melanoma_nevus_to_melanoma_progression_20260829_133601/KAgent_output",
}


class BranchScenario(core.Scenario):
    """Same object the frozen pipeline uses, pointed at one branch's rebuilt network."""

    def __init__(self, scen, branch):
        import csv
        import pickle
        base = E / "v2_floor" / "runs" / scen / branch
        self.name = "%s/%s" % (scen, branch)
        self.dir = base
        ka = KAGENT[scen]
        self.genes = [l.strip() for l in open(ka / "genes_order.txt") if l.strip()]
        self.gene_index = {g: i for i, g in enumerate(self.genes)}
        self.embeddings = pickle.load(open(ka / "gene_embeddings.pkl", "rb"))
        self.X = np.array([self.embeddings[g] for g in self.genes], dtype=np.float32)
        self.edges = list(csv.DictReader(
            open(base / "DEWR_output/dewr_main_reconstructed_edges.csv", encoding="utf-8-sig")))
        self.pairs = [(e["gene1"], e["gene2"]) for e in self.edges]
        cr = list(csv.DictReader(open(base / "NodePriority_output/core_score700_edges.csv",
                                      encoding="utf-8-sig")))
        self.core_pairs = [(r["gene1"], r["gene2"]) for r in cr
                           if r["gene1"] in self.gene_index and r["gene2"] in self.gene_index]


def ari_nmi(la, lb):
    """Adjusted Rand index and normalised mutual information on a shared label vector."""
    n = len(la)
    cm = Counter(zip(la, lb))
    ra, rb = Counter(la), Counter(lb)
    c2 = lambda x: x * (x - 1) / 2
    idx = sum(c2(v) for v in cm.values())
    ea, eb = sum(c2(v) for v in ra.values()), sum(c2(v) for v in rb.values())
    exp = ea * eb / c2(n) if n > 1 else 0.0
    mx = (ea + eb) / 2
    ari = (idx - exp) / (mx - exp) if mx != exp else 1.0
    hi = lambda c: -sum((v / n) * np.log(v / n) for v in c.values() if v)
    ha, hb = hi(ra), hi(rb)
    mi = sum((v / n) * np.log((v / n) / ((ra[a] / n) * (rb[b] / n)))
             for (a, b), v in cm.items() if v)
    nmi = mi / np.sqrt(ha * hb) if ha > 0 and hb > 0 else 1.0
    return float(ari), float(nmi)


def main():
    pathways, universe = evaluate.load_pathways()
    rows, flags, parts = [], {}, {}

    for scen in SCEN:
        for br in BRANCHES:
            sc = BranchScenario(scen, br)
            resid = core.verify_components(sc)
            z, backend = core.refine_embeddings(sc, seed=42, device="cpu")
            S, diag = core.sparse_semantic_term(z, sc.genes)
            w = core.edge_weight(sc, core.edge_vector(sc, S))
            mods, nv, ne = core.leiden_partition(sc, w, seed=42, resolution=1.5)
            mm = [("M%02d" % (i + 1), set(m)) for i, m in enumerate(mods)]
            s, det = evaluate.evaluate(mm, scen, pathways, universe)
            genes = set().union(*[g for _, g in mm]) if mm else set()
            rows.append(dict(
                scenario=LABEL[scen], branch=br,
                component_check_max_abs_diff=resid, gat_backend=backend,
                dewr_nodes=nv, dewr_edges=ne,
                modules=len(mm), genes_assigned=len(genes),
                genes_unassigned=nv - len(genes),
                threshold_removed_unique_pairs=diag["removed_by_threshold"] // 2,
                significant_pathways=s["unique_significant_pathways"],
                supported_pathways=s["unique_supported_pathways"],
                supported_fraction=round(s["supported_fraction"], 4),
                wilson_low=round(s["wilson_low"], 4), wilson_high=round(s["wilson_high"], 4)))
            flags[(scen, br)] = {d["reactome_term"]: int(d["disease_supported"]) for d in det}
            parts[(scen, br)] = {g: m for m, gs in mm for g in gs}
            print("  %-4s %-16s %3d mods %4d genes  %4d/%-5d = %.4f"
                  % (scen, br, len(mm), len(genes), s["unique_supported_pathways"],
                     s["unique_significant_pathways"], s["supported_fraction"]), flush=True)

    pd.DataFrame(rows).to_csv(E / "v2_floor" / "tables" / "T1_branch_results.tsv", sep="\t", index=False)

    # ---- pathway-set decomposition -----------------------------------------
    dec = []
    for scen in SCEN:
        A, B = flags[(scen, "full_published")], flags[(scen, "notext")]
        sh, oa, ob = set(A) & set(B), set(A) - set(B), set(B) - set(A)
        for name, st in (("shared", sh), ("full_only", oa), ("notext_only", ob)):
            src = A if name != "notext_only" else B
            sup = sum(src[t] for t in st)
            dec.append(dict(scenario=LABEL[scen], pathway_set=name, n=len(st),
                            supported=sup, unsupported=len(st) - sup,
                            supported_fraction=round(sup / len(st), 4) if st else np.nan))
    pd.DataFrame(dec).to_csv(E / "v2_floor" / "tables" / "T2_pathway_set_decomposition.tsv",
                             sep="\t", index=False)

    # ---- Full vs no-text, own BH family of three ---------------------------
    sig = []
    for scen in SCEN:
        a = [r for r in rows if r["scenario"] == LABEL[scen] and r["branch"] == "full_published"][0]
        b = [r for r in rows if r["scenario"] == LABEL[scen] and r["branch"] == "notext"][0]
        t = np.array([[a["supported_pathways"], a["significant_pathways"] - a["supported_pathways"]],
                      [b["supported_pathways"], b["significant_pathways"] - b["supported_pathways"]]])
        orr, p = fisher_exact(t, alternative="two-sided")
        sig.append(dict(scenario=LABEL[scen],
                        full_supported=a["supported_pathways"], full_total=a["significant_pathways"],
                        notext_supported=b["supported_pathways"], notext_total=b["significant_pathways"],
                        full_fraction=a["supported_fraction"], notext_fraction=b["supported_fraction"],
                        odds_ratio=float(orr), p_raw=float(p)))
    q, n = bh_with_na([r["p_raw"] for r in sig])
    for r, qq in zip(sig, q):
        r["p_bh"] = float(qq)
        r["bh_family"] = "3 text-mining sensitivity comparisons, separate from the benchmark and ablation families"
        r["bh_family_size"] = n
    pd.DataFrame(sig).to_csv(E / "v2_floor" / "tables" / "T3_full_vs_notext_significance.tsv",
                             sep="\t", index=False)

    # ---- partition agreement, two explicit scopes --------------------------
    ag = []
    for scen in SCEN:
        pa, pb = parts[(scen, "full_published")], parts[(scen, "notext")]
        na = {g for g in pa}
        nb = {g for g in pb}
        a_net = {e["gene1"] for e in BranchScenario(scen, "full_published").edges} | \
                {e["gene2"] for e in BranchScenario(scen, "full_published").edges}
        b_net = {e["gene1"] for e in BranchScenario(scen, "notext").edges} | \
                {e["gene2"] for e in BranchScenario(scen, "notext").edges}
        common_net = a_net & b_net
        both_assigned = sorted(na & nb)
        # scope 1: genes present in both networks; genes unassigned in either get their own
        # singleton label, which is recorded rather than merged into one pseudo-module
        s1 = sorted(common_net)
        la = [pa.get(g, "UNASSIGNED_%s" % g) for g in s1]
        lb = [pb.get(g, "UNASSIGNED_%s" % g) for g in s1]
        a1, n1 = ari_nmi(la, lb)
        # scope 2: genes assigned to a module in both branches
        a2, n2 = ari_nmi([pa[g] for g in both_assigned], [pb[g] for g in both_assigned])
        ag.append(dict(scenario=LABEL[scen],
                       full_network_genes=len(a_net), notext_network_genes=len(b_net),
                       common_network_genes=len(common_net),
                       full_only_network_genes=len(a_net - b_net),
                       notext_only_network_genes=len(b_net - a_net),
                       full_assigned=len(na), notext_assigned=len(nb),
                       assigned_in_both=len(both_assigned),
                       assigned_in_both_pct_of_common=round(100 * len(both_assigned) / len(common_net), 1)
                       if common_net else np.nan,
                       scope1_common_network_ARI=round(a1, 4), scope1_common_network_NMI=round(n1, 4),
                       scope1_unassigned_handling="singleton label per gene, not merged",
                       scope2_assigned_both_ARI=round(a2, 4), scope2_assigned_both_NMI=round(n2, 4)))
    pd.DataFrame(ag).to_csv(E / "v2_floor" / "tables" / "T4_partition_agreement.tsv", sep="\t", index=False)

    # ---- module-level best-match mapping ------------------------------------
    mp = []
    for scen in SCEN:
        pa, pb = parts[(scen, "full_published")], parts[(scen, "notext")]
        A, B = {}, {}
        for g, m in pa.items():
            A.setdefault(m, set()).add(g)
        for g, m in pb.items():
            B.setdefault(m, set()).add(g)
        for m, gs in sorted(A.items(), key=lambda x: -len(x[1])):
            best, j = "-", 0.0
            for m2, gs2 in B.items():
                jj = len(gs & gs2) / len(gs | gs2)
                if jj > j:
                    best, j = m2, jj
            mp.append(dict(scenario=LABEL[scen], direction="full -> notext", module=m,
                           size=len(gs), best_match=best,
                           best_match_size=len(B[best]) if best in B else 0,
                           jaccard=round(j, 4)))
        for m, gs in sorted(B.items(), key=lambda x: -len(x[1])):
            best, j = "-", 0.0
            for m2, gs2 in A.items():
                jj = len(gs & gs2) / len(gs | gs2)
                if jj > j:
                    best, j = m2, jj
            mp.append(dict(scenario=LABEL[scen], direction="notext -> full", module=m,
                           size=len(gs), best_match=best,
                           best_match_size=len(A[best]) if best in A else 0,
                           jaccard=round(j, 4)))
    pd.DataFrame(mp).to_csv(E / "v2_floor" / "tables" / "T5_module_mapping.tsv", sep="\t", index=False)
    print("\nwritten -> tables/T1..T5")


if __name__ == "__main__":
    main()
