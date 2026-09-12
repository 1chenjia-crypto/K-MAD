#!/usr/bin/env python3
"""Pathway-set decomposition and partition agreement, under both Full comparators.

PRIMARY comparator is Full (recombined): it passes through the same score reconstruction as
the no-text branch, so the contrast isolates the removal of the text-mining channel.
Full (published) is retained as the CONTROL that ties the experiment to the frozen main
analysis.  Both are reported in full; neither is chosen by outcome.
"""
import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd

R = Path("${KMAD_PROJECT_ROOT}")
E = Path(__file__).resolve().parents[1]
PKG = R / "bib-kmad/final-KMAD/final-kmad-gat/K-MAD_GAT"
sys.path.insert(0, str(PKG))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from agents.dewr_agent import dewr_gat_core as core                # noqa: E402
from benchmark.kmad_gat_eval import evaluate                       # noqa: E402
from finish_and_evaluate_v2 import BranchScenario, ari_nmi         # noqa: E402

SCEN = ["HCC", "CRC", "MEL"]
LABEL = {"HCC": "HCC", "CRC": "colorectal adenocarcinoma", "MEL": "melanoma"}
COMPARATORS = [("full_recombined", "PRIMARY"), ("full_published", "CONTROL")]


def partition_of(scen, branch, pathways, universe):
    sc = BranchScenario(scen, branch)
    z, _ = core.refine_embeddings(sc, seed=42, device="cpu")
    S, _ = core.sparse_semantic_term(z, sc.genes)
    w = core.edge_weight(sc, core.edge_vector(sc, S))
    mods, nv, ne = core.leiden_partition(sc, w, seed=42, resolution=1.5)
    mm = [("M%02d" % (i + 1), set(m)) for i, m in enumerate(mods)]
    _, det = evaluate.evaluate(mm, scen, pathways, universe)
    net = {e["gene1"].upper() for e in sc.edges} | {e["gene2"].upper() for e in sc.edges}
    return ({d["reactome_term"]: int(d["disease_supported"]) for d in det},
            {g: m for m, gs in mm for g in gs}, net)


def main():
    pathways, universe = evaluate.load_pathways()
    dec, ag, mp = [], [], []
    for scen in SCEN:
        nt_f, nt_p, nt_net = partition_of(scen, "notext", pathways, universe)
        for comp, role in COMPARATORS:
            cf, cp, cnet = partition_of(scen, comp, pathways, universe)
            sh, oa, ob = set(cf) & set(nt_f), set(cf) - set(nt_f), set(nt_f) - set(cf)
            for name, st, src in (("shared", sh, cf), ("full_only", oa, cf),
                                  ("notext_only", ob, nt_f)):
                sup = sum(src[t] for t in st)
                dec.append(dict(scenario=LABEL[scen], comparator=comp, comparator_role=role,
                                pathway_set=name, n=len(st), supported=sup,
                                unsupported=len(st) - sup,
                                supported_fraction=round(sup / len(st), 4) if st else np.nan))
            common = cnet & nt_net
            both = sorted(set(cp) & set(nt_p))
            s1 = sorted(common)
            a1, n1 = ari_nmi([cp.get(g, "UNASSIGNED_%s" % g) for g in s1],
                             [nt_p.get(g, "UNASSIGNED_%s" % g) for g in s1])
            a2, n2 = ari_nmi([cp[g] for g in both], [nt_p[g] for g in both])
            ag.append(dict(scenario=LABEL[scen], comparator=comp, comparator_role=role,
                           full_network_genes=len(cnet), notext_network_genes=len(nt_net),
                           common_network_genes=len(common),
                           full_only_network_genes=len(cnet - nt_net),
                           notext_only_network_genes=len(nt_net - cnet),
                           full_assigned=len(cp), notext_assigned=len(nt_p),
                           assigned_in_both=len(both),
                           assigned_in_both_pct_of_common=round(100 * len(both) / len(common), 1)
                           if common else np.nan,
                           scope1_common_network_ARI=round(a1, 4),
                           scope1_common_network_NMI=round(n1, 4),
                           scope1_unassigned_handling="singleton label per gene, not merged",
                           scope2_assigned_both_ARI=round(a2, 4),
                           scope2_assigned_both_NMI=round(n2, 4)))
            A, B = {}, {}
            for g, m in cp.items():
                A.setdefault(m, set()).add(g)
            for g, m in nt_p.items():
                B.setdefault(m, set()).add(g)
            for src, dst, lab in ((A, B, "full -> notext"), (B, A, "notext -> full")):
                for m, gs in sorted(src.items(), key=lambda x: -len(x[1])):
                    best, j = "-", 0.0
                    for m2, gs2 in dst.items():
                        jj = len(gs & gs2) / len(gs | gs2)
                        if jj > j:
                            best, j = m2, jj
                    mp.append(dict(scenario=LABEL[scen], comparator=comp, direction=lab,
                                   module=m, size=len(gs), best_match=best,
                                   best_match_size=len(dst[best]) if best in dst else 0,
                                   jaccard=round(j, 4)))
        print("%s done" % LABEL[scen], flush=True)

    T = E / "v2_floor" / "tables"
    pd.DataFrame(dec).to_csv(T / "T2_pathway_set_decomposition.tsv", sep="\t", index=False)
    pd.DataFrame(ag).to_csv(T / "T4_partition_agreement.tsv", sep="\t", index=False)
    pd.DataFrame(mp).to_csv(T / "T5_module_mapping.tsv", sep="\t", index=False)
    pd.set_option("display.width", 240)
    print(pd.DataFrame(dec)[pd.DataFrame(dec).comparator == "full_recombined"].to_string(index=False))
    print()
    print(pd.DataFrame(ag)[["scenario", "comparator", "common_network_genes", "assigned_in_both",
                            "scope1_common_network_ARI", "scope1_common_network_NMI",
                            "scope2_assigned_both_ARI", "scope2_assigned_both_NMI"]].to_string(index=False))


if __name__ == "__main__":
    main()
