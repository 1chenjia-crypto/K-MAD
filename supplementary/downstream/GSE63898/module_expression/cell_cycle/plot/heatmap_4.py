#!/usr/bin/env python
# -*- coding: utf-8 -*-

# --- K-MAD release: project-root resolution (added during packaging) -----------
import os as _os
PROJECT_ROOT = _os.environ.get(
    'KMAD_PROJECT_ROOT',
    _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')))
# -------------------------------------------------------------------------------
from pathlib import Path
import math
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

# =========================================================
# 输出目录
# =========================================================
OUT_DIR = Path(PROJECT_ROOT + "/runs/GSE63898_verify/cell_cycle/module/top10_union_heatmaps")
OUT_DIR.mkdir(parents=True, exist_ok=True)


# =========================================================
# 原始数据：直接根据你当前结果整理
# 每个数据库里，每个方法给 top terms + adjP
# =========================================================
DATA = {
    "GO": {
        "K-MAD": {
            "Mitotic Cell Cycle Phase Transition": 4.974242e-10,
            "Spindle Assembly Checkpoint Signaling": 1.497263e-08,
            "Mitotic Spindle Assembly Checkpoint Signaling": 1.497263e-08,
            "Mitotic Spindle Checkpoint Signaling": 1.497263e-08,
            "Negative Regulation Of Mitotic Metaphase/Anaphase Transition": 1.786199e-08,
            "Mitotic Nuclear Division": 1.820565e-07,
            "Regulation Of Cyclin-Dependent Protein Kinase Activity": 3.637310e-07,
            "Microtubule Cytoskeleton Organization Involved In Mitosis": 5.520541e-07,
            "Regulation Of Cyclin-Dependent Protein Serine/Threonine Kinase Activity": 2.167121e-06,
            "Mitotic Spindle Organization": 2.822371e-06,
        },
        "topology-Leiden": {
            "Mitotic Cell Cycle Phase Transition": 4.241299e-09,
            "Mitotic Nuclear Division": 2.076764e-08,
            "Regulation Of Cyclin-Dependent Protein Kinase Activity": 3.265884e-08,
            "Microtubule Cytoskeleton Organization Involved In Mitosis": 3.265884e-08,
            "Spindle Assembly Checkpoint Signaling": 3.265884e-08,
            "Mitotic Spindle Assembly Checkpoint Signaling": 3.265884e-08,
            "Mitotic Spindle Checkpoint Signaling": 3.265884e-08,
            "Negative Regulation Of Mitotic Metaphase/Anaphase Transition": 4.258893e-08,
            "Sister Chromatid Segregation": 1.063828e-07,
            "Mitotic Spindle Organization": 2.122053e-07,
        },
        "MCODE": {
            "Mitotic Cell Cycle Phase Transition": 2.151972e-09,
            "Spindle Assembly Checkpoint Signaling": 2.151972e-09,
            "Mitotic Spindle Assembly Checkpoint Signaling": 2.151972e-09,
            "Mitotic Spindle Checkpoint Signaling": 2.151972e-09,
            "Negative Regulation Of Mitotic Metaphase/Anaphase Transition": 2.568966e-09,
            "Microtubule Cytoskeleton Organization Involved In Mitosis": 1.069656e-07,
            "Mitotic Spindle Organization": 5.910284e-07,
            "Sister Chromatid Segregation": 9.424259e-07,
            "G2/M Transition Of Mitotic Cell Cycle": 1.329953e-06,
            "Cell Cycle G2/M Phase Transition": 1.445840e-06,
        },
    },

    "KEGG": {
        "K-MAD": {
            "Cell cycle": 1.072189e-08,
            "Progesterone-mediated oocyte maturation": 7.863643e-08,
            "Oocyte meiosis": 1.021030e-05,
            "p53 signaling pathway": 2.659761e-05,
            "Cellular senescence": 4.285205e-04,
            "Pyrimidine metabolism": 1.536726e-02,
            "Human immunodeficiency virus 1 infection": 1.536726e-02,
            "Drug metabolism": 4.235239e-02,
            "AMPK signaling pathway": 4.450363e-02,
            "Purine metabolism": 4.450363e-02,
        },
        "topology-Leiden": {
            "Cell cycle": 3.168744e-11,
            "Progesterone-mediated oocyte maturation": 4.940634e-07,
            "p53 signaling pathway": 2.856021e-06,
            "Oocyte meiosis": 3.659455e-05,
            "Cellular senescence": 7.420897e-05,
            "FoxO signaling pathway": 1.310742e-02,
            "DNA replication": 1.315487e-02,
            "Pyrimidine metabolism": 2.752697e-02,
            "Human immunodeficiency virus 1 infection": 3.392526e-02,
        },
        "MCODE": {
            "Progesterone-mediated oocyte maturation": 1.130434e-08,
            "Cell cycle": 2.086990e-08,
            "Oocyte meiosis": 1.135589e-06,
            "p53 signaling pathway": 4.352553e-06,
            "Cellular senescence": 7.200910e-05,
            "Human immunodeficiency virus 1 infection": 4.491720e-03,
            "Pyrimidine metabolism": 4.653975e-03,
            "Drug metabolism": 1.481078e-02,
            "FoxO signaling pathway": 1.913660e-02,
            "Viral carcinogenesis": 3.972770e-02,
        },
    },

    "Reactome": {
        "K-MAD": {
            "Cell Cycle, Mitotic": 6.507996e-24,
            "Cell Cycle": 2.911242e-22,
            "G2/M Transition": 1.317136e-12,
            "Mitotic G2-G2/M Phases": 1.317136e-12,
            "Cell Cycle Checkpoints": 1.317136e-12,
            "Mitotic Anaphase": 9.649329e-12,
            "Mitotic Metaphase And Anaphase": 9.649329e-12,
            "M Phase": 3.303489e-11,
            "Mitotic G1 Phase And G1/S Transition": 3.493202e-10,
            "Resolution Of Sister Chromatid Cohesion": 1.691943e-09,
        },
        "topology-Leiden": {
            "Cell Cycle, Mitotic": 3.835800e-28,
            "Cell Cycle": 6.089559e-28,
            "Mitotic G1 Phase And G1/S Transition": 5.363409e-14,
            "G2/M Transition": 3.948911e-13,
            "Mitotic G2-G2/M Phases": 3.948911e-13,
            "Cell Cycle Checkpoints": 2.334086e-11,
            "M Phase": 2.904783e-11,
            "Mitotic Anaphase": 1.163648e-10,
            "Mitotic Metaphase And Anaphase": 1.163648e-10,
            "G1/S Transition": 9.486721e-10,
        },
        "MCODE": {
            "Cell Cycle, Mitotic": 2.564426e-20,
            "Cell Cycle": 4.683372e-19,
            "Cell Cycle Checkpoints": 1.013661e-10,
            "G2/M Transition": 1.544626e-10,
            "Mitotic G2-G2/M Phases": 1.544626e-10,
            "Resolution Of Sister Chromatid Cohesion": 1.794067e-10,
            "Mitotic Anaphase": 6.424344e-10,
            "Mitotic Metaphase And Anaphase": 6.424344e-10,
            "M Phase": 6.969980e-10,
            "Mitotic Prometaphase": 5.752377e-09,
        },
    },

    "Hallmark": {
        "K-MAD": {
            "G2-M Checkpoint": 2.229768e-24,
            "E2F Targets": 1.052180e-14,
            "Mitotic Spindle": 4.253552e-13,
            "Spermatogenesis": 1.057523e-07,
            "Glycolysis": 4.938272e-04,
            "Estrogen Response Late": 5.751529e-03,
            "mTORC1 Signaling": 5.751529e-03,
            "DNA Repair": 3.485709e-02,
            "IL-2/STAT5 Signaling": 4.757715e-02,
            "Myc Targets V1": 4.757715e-02,
        },
        "topology-Leiden": {
            "G2-M Checkpoint": 3.547314e-22,
            "E2F Targets": 7.796372e-17,
            "Mitotic Spindle": 7.095844e-12,
            "Spermatogenesis": 5.552056e-07,
            "Glycolysis": 1.081801e-03,
            "Estrogen Response Late": 1.081801e-03,
            "mTORC1 Signaling": 1.081801e-03,
            "IL-2/STAT5 Signaling": 1.193235e-02,
        },
        "MCODE": {
            "G2-M Checkpoint": 2.779637e-23,
            "Mitotic Spindle": 7.698746e-15,
            "E2F Targets": 3.949669e-11,
            "Spermatogenesis": 9.098032e-09,
            "Glycolysis": 9.952317e-05,
            "mTORC1 Signaling": 1.981060e-03,
            "Estrogen Response Late": 2.879124e-02,
        },
    },
}


# =========================================================
# 从并集中取前N个term
# 规则：按跨方法最小adjP排序，越小越靠前
# =========================================================
def build_top_union_df(db_name, methods_dict, top_n=10):
    all_terms = {}
    for method, term_dict in methods_dict.items():
        for term, p in term_dict.items():
            if term not in all_terms:
                all_terms[term] = []
            all_terms[term].append(p)

    # 排序依据：该term在任一方法中的最小adjP
    ranked_terms = sorted(all_terms.keys(), key=lambda t: min(all_terms[t]))

    # Hallmark不足10个就全放
    if len(ranked_terms) < top_n:
        selected_terms = ranked_terms
    else:
        selected_terms = ranked_terms[:top_n]

    methods = ["K-MAD", "topology-Leiden", "MCODE"]
    df = pd.DataFrame(index=selected_terms, columns=methods, dtype=float)

    for method in methods:
        term_dict = methods_dict.get(method, {})
        for term in selected_terms:
            df.loc[term, method] = term_dict.get(term, np.nan)

    return df


# =========================================================
# 画单张热图
# =========================================================
def plot_heatmap(df_p, title, out_prefix, figsize=(7.5, 5.5), cmap="viridis"):
    df_plot = -np.log10(df_p)

    fig, ax = plt.subplots(figsize=figsize)
    im = ax.imshow(df_plot.values, aspect="auto", cmap=cmap)

    ax.set_xticks(np.arange(len(df_plot.columns)))
    ax.set_xticklabels(df_plot.columns, fontsize=11)

    ax.set_yticks(np.arange(len(df_plot.index)))
    ax.set_yticklabels(df_plot.index, fontsize=9)

    ax.set_title(title, fontsize=12, pad=10)

    for i in range(df_plot.shape[0]):
        for j in range(df_plot.shape[1]):
            value = df_plot.iloc[i, j]
            label = "NA" if np.isnan(value) else f"{value:.2f}"
            ax.text(j, i, label, ha="center", va="center", fontsize=8, color="black")

    ax.set_xticks(np.arange(-0.5, df_plot.shape[1], 1), minor=True)
    ax.set_yticks(np.arange(-0.5, df_plot.shape[0], 1), minor=True)
    ax.grid(which="minor", color="white", linestyle="-", linewidth=1.2)
    ax.tick_params(which="minor", bottom=False, left=False)

    cbar = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    cbar.set_label("-log10(adjP)", fontsize=10)

    plt.tight_layout()
    plt.savefig(OUT_DIR / f"{out_prefix}.png", dpi=400, bbox_inches="tight")
    plt.savefig(OUT_DIR / f"{out_prefix}.pdf", bbox_inches="tight")
    plt.close()

    df_p.to_csv(OUT_DIR / f"{out_prefix}_raw_pvalues.csv", encoding="utf-8")
    df_plot.to_csv(OUT_DIR / f"{out_prefix}_neglog10p.csv", encoding="utf-8")


# =========================================================
# 画四图拼接
# =========================================================
def plot_combined_figure(dfs_plot, titles, out_prefix="combined_top10_heatmaps"):
    fig, axes = plt.subplots(2, 2, figsize=(16, 12))
    axes = axes.flatten()

    for ax, df_p, title in zip(axes, dfs_plot, titles):
        df_plot = -np.log10(df_p)
        im = ax.imshow(df_plot.values, aspect="auto", cmap="viridis")

        ax.set_xticks(np.arange(len(df_plot.columns)))
        ax.set_xticklabels(df_plot.columns, fontsize=10)

        ax.set_yticks(np.arange(len(df_plot.index)))
        ax.set_yticklabels(df_plot.index, fontsize=8)

        ax.set_title(title, fontsize=11, pad=8)

        for i in range(df_plot.shape[0]):
            for j in range(df_plot.shape[1]):
                value = df_plot.iloc[i, j]
                label = "NA" if np.isnan(value) else f"{value:.1f}"
                ax.text(j, i, label, ha="center", va="center", fontsize=7, color="black")

        ax.set_xticks(np.arange(-0.5, df_plot.shape[1], 1), minor=True)
        ax.set_yticks(np.arange(-0.5, df_plot.shape[0], 1), minor=True)
        ax.grid(which="minor", color="white", linestyle="-", linewidth=1.0)
        ax.tick_params(which="minor", bottom=False, left=False)

    # 共用 colorbar
    cbar = fig.colorbar(im, ax=axes, fraction=0.02, pad=0.02)
    cbar.set_label("-log10(adjP)", fontsize=11)

    fig.suptitle(
        "Top enriched terms across K-MAD, topology-Leiden, and MCODE\nfor cell-cycle modules in four annotation databases",
        fontsize=14,
        y=0.98
    )

    plt.tight_layout(rect=[0, 0, 1, 0.96])
    plt.savefig(OUT_DIR / f"{out_prefix}.png", dpi=400, bbox_inches="tight")
    plt.savefig(OUT_DIR / f"{out_prefix}.pdf", bbox_inches="tight")
    plt.close()


# =========================================================
# 主程序
# =========================================================
def main():
    top_n_map = {
        "GO": 10,
        "KEGG": 10,
        "Reactome": 10,
        "Hallmark": 10,   # 不足10个时函数会自动全放
    }

    dfs = {}
    for db_name, methods_dict in DATA.items():
        df = build_top_union_df(db_name, methods_dict, top_n=top_n_map[db_name])
        dfs[db_name] = df

    # 单图输出
    plot_heatmap(dfs["GO"], "GO BP top enriched terms", "GO_top10_union_heatmap", figsize=(8, 5.8))
    plot_heatmap(dfs["KEGG"], "KEGG top enriched terms", "KEGG_top10_union_heatmap", figsize=(8, 5.4))
    plot_heatmap(dfs["Reactome"], "Reactome top enriched terms", "Reactome_top10_union_heatmap", figsize=(8, 5.8))
    plot_heatmap(dfs["Hallmark"], "Hallmark top enriched terms", "Hallmark_top10_union_heatmap", figsize=(8, 5.0))

    # 四图拼接
    plot_combined_figure(
        [dfs["GO"], dfs["KEGG"], dfs["Reactome"], dfs["Hallmark"]],
        ["GO BP", "KEGG", "Reactome", "Hallmark"],
        out_prefix="combined_top10_union_heatmaps"
    )

    print("=" * 80)
    print(f"Done. All outputs saved to:\n{OUT_DIR}")
    print("=" * 80)


if __name__ == "__main__":
    main()