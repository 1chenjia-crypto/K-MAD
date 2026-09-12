#!/usr/bin/env python3
"""Figure-ready source data for the revised benchmark and ablation figures.

One row per plotted bar/point, with the exact numbers to draw, the confidence interval,
and the significance annotation.  Main test only: two-sided Fisher exact on the 2 x 2 table
of supported / unsupported de-duplicated pathways, BH within each scenario's family --
the test that matches the supported-proportion metric the manuscript defines.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import arms_config as AC
T = HERE.parent / "tables"
OUT = HERE.parent / "figure_source_data"
OUT.mkdir(exist_ok=True)

SCEN = ["HCC", "colorectal adenocarcinoma", "melanoma"]
ARM_ORDER = AC.PLOT_ORDER                       # A0-A7; R is supplementary, not plotted
ARM_PLOT_LABEL = {a: AC.ARMS[a]["plot_label"] for a in AC.ORDER}


def star(q):
    if q != q:
        return "n.t."            # not testable
    if q < 0.001:
        return "***"
    if q < 0.01:
        return "**"
    if q < 0.05:
        return "*"
    return "n.s."


def main():
    # ---------------- Figure 2: benchmark ------------------------------------
    b = pd.read_csv(T / "T2_benchmark_main_seed42.tsv", sep="\t")
    s = pd.read_csv(T / "T4_benchmark_significance.tsv", sep="\t")
    sig = {(r.scenario, r.method_b): (r.p_raw, r.p_bh) for _, r in s.iterrows()}

    rows = []
    for sc in SCEN:
        g = b[b.scenario == sc].sort_values("supported_fraction", ascending=False)
        for _, r in g.iterrows():
            p, q = sig.get((sc, r.method), (np.nan, np.nan))
            rows.append(dict(
                panel=sc, method=r.method,
                is_kmad=(r.method == "K-MAD"),
                bar_value_supported_fraction=r.supported_fraction,
                errorbar_low_wilson95=r.wilson_low, errorbar_high_wilson95=r.wilson_high,
                supported_pathways=r.supported_pathways,
                significant_pathways=r.significant_pathways,
                modules=r.modules, genes_assigned=r.genes_assigned,
                p_raw_vs_kmad=p, p_bh_vs_kmad=q,
                annotation=("reference" if r.method == "K-MAD" else star(q))))
    f2 = pd.DataFrame(rows)
    f2.to_csv(OUT / "Fig2_benchmark_source.tsv", sep="\t", index=False)

    # ---------------- Figure 3: ablation --------------------------------------
    a = pd.read_csv(T / "T3_ablation_main_seed42.tsv", sep="\t")
    fa = pd.read_csv(T / "T5_ablation_familyA_vs_base.tsv", sep="\t")
    fb = pd.read_csv(T / "T6_ablation_familyB_vs_full.tsv", sep="\t")
    qa = {(r.scenario, r.method_a): (r.p_raw, r.p_bh) for _, r in fa.iterrows()}
    qb = {(r.scenario, r.method_b): (r.p_raw, r.p_bh) for _, r in fb.iterrows()}

    rows = []
    for sc in SCEN:
        g = a[a.scenario == sc].set_index("arm")
        for arm in ARM_ORDER:
            r = g.loc[arm]
            pa, qav = qa.get((sc, arm), (np.nan, np.nan))
            pb, qbv = qb.get((sc, arm), (np.nan, np.nan))
            rows.append(dict(
                panel=sc, arm=arm, plot_label=ARM_PLOT_LABEL[arm],
                is_full_pipeline=(arm == AC.FULL),
                is_base=(arm == AC.BASE),
                n_terms_changed_vs_full=r.n_terms_changed_vs_full,
                single_component_ablation=r.single_component_ablation,
                bar_value_supported_fraction=r.supported_fraction,
                errorbar_low_wilson95=r.wilson_low, errorbar_high_wilson95=r.wilson_high,
                supported_pathways=r.supported_pathways,
                significant_pathways=r.significant_pathways,
                modules=r.modules, genes_assigned=r.genes_assigned,
                familyA_p_raw_vs_base=pa, familyA_p_bh_vs_base=qav,
                familyA_annotation=("base" if arm == AC.BASE else star(qav)),
                familyB_p_raw_vs_full=pb, familyB_p_bh_vs_full=qbv,
                familyB_annotation=("full pipeline" if arm == AC.FULL else
                                    "not in family B" if arm == AC.BASE
                                    else star(qbv))))
    f3 = pd.DataFrame(rows)
    f3.to_csv(OUT / "Fig3_ablation_source.tsv", sep="\t", index=False)

    pd.set_option("display.width", 250)
    print("=== Fig2 source: benchmark ===")
    print(f2[["panel", "method", "bar_value_supported_fraction", "errorbar_low_wilson95",
              "errorbar_high_wilson95", "p_bh_vs_kmad", "annotation"]].round(4).to_string(index=False))
    print("\n=== Fig3 source: ablation ===")
    print(f3[["panel", "plot_label", "bar_value_supported_fraction", "errorbar_low_wilson95",
              "errorbar_high_wilson95", "familyA_annotation",
              "familyB_annotation"]].round(4).to_string(index=False))


if __name__ == "__main__":
    main()
