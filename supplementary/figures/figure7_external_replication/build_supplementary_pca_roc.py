#!/usr/bin/env python3
"""PHASE 3: Supplementary PCA and ROC, restyled from the historical Figure 9 sources.

All statistics are frozen. PCA variance fractions come from `gse25097_pca_summary.tsv`;
AUCs and bootstrap CIs from `gse25097_roc_full.tsv`; the five-module apparent and
stratified 5-fold out-of-fold AUCs from `gse25097_five_module_logistic_cv.tsv`. ROC curves
are redrawn from the audited score matrix and each curve's AUC is asserted against the
frozen value. No model is refitted here.
"""

import os
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

ROOT = Path(os.environ.get("KMAD_PROJECT_ROOT", "."))
G25 = ROOT / "runs/GSE25097"
C4 = ROOT / "bib-kmad/benchmark/revision_c4"
OUT = Path(__file__).resolve().parent
LABELS = ROOT / "bib-kmad/revision_figures/figure5_cellcycle/module_id_to_final_label.tsv"
HIST_SCORES = G25 / "result/module_score_validation_final/GSE25097_module_scores.csv"
PCA_COORDS = G25 / "result/module_score_validation_final/GSE25097_module_score_PCA_coordinates.csv"

GROUPS = [("healthy", "Healthy", "#9A93A6"), ("cirrhosis", "Cirrhosis", "#6D9EC6"),
          ("non_tumor", "Adjacent non-tumor", "#67A9A0"), ("tumor", "HCC", "#E08163")]
HIST_COL = {"seed42_r1_5_module_03": "Cell_cycle_execution",
            "seed42_r1_5_module_11": "checkpoint_brake",
            "seed42_r1_5_module_01": "CYP_detoxification",
            "seed42_r1_5_module_05": "ECM_fibrosis_invasion",
            "seed42_r1_5_module_04": "stress_responsive_transcription"}
FIVE = ["seed42_r1_5_module_03", "seed42_r1_5_module_11", "seed42_r1_5_module_01",
        "seed42_r1_5_module_05", "seed42_r1_5_module_04"]
CURVE = ["#B22222", "#78629A", "#2E7D8F", "#C4761E", "#4E7A3A"]
INK, MUTED = "#1A1A1A", "#6E6E6E"

plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "DejaVu Sans"],
    "font.size": 9, "axes.labelsize": 9, "axes.labelweight": "bold",
    "xtick.labelsize": 8, "ytick.labelsize": 8,
    "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
    "mathtext.default": "regular",
})


def roc_curve(y, s):
    o = np.argsort(-s, kind="mergesort")
    y = y[o]
    tp = np.cumsum(y)
    fp = np.cumsum(1 - y)
    tpr = np.concatenate([[0], tp / tp[-1]])
    fpr = np.concatenate([[0], fp / fp[-1]])
    auc = np.trapz(tpr, fpr)
    return fpr, tpr, auc


def main():
    lab = pd.read_csv(LABELS, sep="\t", float_precision="round_trip")
    labmap = dict(zip(lab.module_id, lab.authoritative_label))
    scores = pd.read_csv(HIST_SCORES, float_precision="round_trip")
    pca_sum = pd.read_csv(C4 / "gse25097_pca_summary.tsv", sep="\t", float_precision="round_trip")
    roc = pd.read_csv(C4 / "gse25097_roc_full.tsv", sep="\t", float_precision="round_trip")
    cv = pd.read_csv(C4 / "gse25097_five_module_logistic_cv.tsv", sep="\t",
                     float_precision="round_trip").iloc[0]
    roc["module_id"] = roc["module"].map(
        lambda s: "seed42_r1_5_module_%02d" % int(s.rsplit("_", 1)[1]))

    # ------------------------------------------------------------------ PCA
    pcs = pd.read_csv(PCA_COORDS, float_precision="round_trip")
    p1 = float(pca_sum.loc[pca_sum.PC == "PC1", "explained_variance_percent"].iloc[0])
    p2 = float(pca_sum.loc[pca_sum.PC == "PC2", "explained_variance_percent"].iloc[0])
    assert abs(p1 - 57.47) < .01 and abs(p2 - 18.83) < .01, (p1, p2)

    fig, ax = plt.subplots(figsize=(6.4, 5.4))
    for key, disp, c in GROUPS:
        sel = pcs[pcs.group == key]
        ax.scatter(sel.PC1, sel.PC2, s=13, alpha=.65, c=c, edgecolors="none", label=disp)
    ax.axhline(0, color="#E4E4E4", lw=.7, zorder=0)
    ax.axvline(0, color="#E4E4E4", lw=.7, zorder=0)
    ax.set_xlabel("PC1 (%.2f%%)" % p1)
    ax.set_ylabel("PC2 (%.2f%%)" % p2)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color("#B0B0B0")
    ax.tick_params(color="#B0B0B0", labelcolor=INK)
    ax.legend(frameon=False, fontsize=7.6, loc="best", markerscale=1.4)
    fig.text(.005, .985, "Exploratory PCA", fontsize=11, fontweight="bold", va="top")
    fig.text(.005, .945, "Five prespecified frozen module-expression scores, GSE25097 "
                         "(n = 557). Descriptive ordination only:\nnot a classifier and not "
                         "a validation analysis.", fontsize=7.4, color=MUTED, va="top")
    for ext, kw in (("pdf", {}), ("png", {"dpi": 600})):
        fig.savefig(OUT / ("Supplementary_PCA." + ext), bbox_inches="tight",
                    facecolor="white", **kw)
    plt.close(fig)
    pca_sum.to_csv(OUT / "supplementary_pca_source.tsv", sep="\t", index=False,
                   float_format="%.17g")

    # ------------------------------------------------------------------ ROC
    y = (scores.group == "tumor").values.astype(int)
    fig, axes = plt.subplots(1, 2, figsize=(11.6, 5.2),
                             gridspec_kw={"width_ratios": [1.0, .82], "wspace": .30})
    ax = axes[0]
    ax.plot([0, 1], [0, 1], ls="--", lw=.8, color="#B5B5B5", zorder=1)
    rows = []
    for mid, c in zip(FIVE, CURVE):
        d = roc[roc.module_id == mid].iloc[0]
        orient = d.predictor_orientation
        s = scores[HIST_COL[mid]].values.astype(float)
        s_used = s if orient == "higher_in_tumor" else -s
        fpr, tpr, auc = roc_curve(y, s_used)
        assert abs(auc - d.auc) < 5e-3, (mid, auc, d.auc)
        ax.plot(fpr, tpr, lw=1.5, color=c, zorder=3,
                label="%s\nAUC %.3f [%.3f, %.3f]" % (labmap[mid].replace(" module", ""),
                                                     d.auc, d.auc_boot_ci_low, d.auc_boot_ci_high))
        rows.append({"module_id": mid, "module_label": labmap[mid],
                     "predictor_orientation": orient, "auc_frozen": d.auc,
                     "auc_redrawn": auc, "auc_boot_ci_low": d.auc_boot_ci_low,
                     "auc_boot_ci_high": d.auc_boot_ci_high,
                     "n_positive": d.n_positive, "n_negative": d.n_negative})
    ax.set_xlim(-.02, 1.02); ax.set_ylim(-.02, 1.02)
    ax.set_xlabel("False positive rate"); ax.set_ylabel("True positive rate")
    ax.set_aspect("equal")
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color("#B0B0B0")
    ax.tick_params(color="#B0B0B0", labelcolor=INK)
    ax.legend(frameon=False, fontsize=6.9, loc="lower right", handlelength=1.4,
              labelspacing=.75)
    ax.set_title("Single-module ROC, HCC versus all non-tumour states", loc="left",
                 fontsize=9.4, fontweight="bold", pad=10)

    ax2 = axes[1]
    ax2.axis("off")
    ax2.set_xlim(0, 1); ax2.set_ylim(0, 1)
    ax2.text(0, 1.0, "Five-module logistic model", fontsize=9.4, fontweight="bold", va="top")
    txt = [
        "Modules: the five prespecified frozen modules above.",
        "Positive class: HCC (n = %d). Negative class: healthy +" % cv.n_positive,
        "cirrhosis + adjacent non-tumour (n = %d)." % cv.n_negative,
        "",
        "Apparent AUC (model fitted and evaluated on the same",
        "samples; NOT a validation estimate):",
        "    %.3f  [%.3f, %.3f]" % (cv.apparent_auc, cv.apparent_auc_boot_ci_low,
                                    cv.apparent_auc_boot_ci_high),
        "",
        "5-fold out-of-fold AUC (principal validation estimate;",
        "%s):" % cv.cv_strategy,
        "    %.3f  [%.3f, %.3f]" % (cv.oof_auc, cv.oof_auc_boot_ci_low, cv.oof_auc_boot_ci_high),
        "",
        "Predictor orientation: each single-module score is oriented",
        "so that higher values indicate HCC, which is why every AUC",
        "exceeds 0.5. Orientation is a display convention only; the",
        "biological effect direction is reported separately in",
        "Figure 7f (Hedges' g, HCC minus cirrhosis).",
    ]
    for i, line in enumerate(txt):
        ax2.text(0, .90 - i * .052, line, fontsize=7.4,
                 color=INK if not line.startswith("    ") else INK,
                 fontweight="bold" if line.startswith("    ") else "normal", va="top")
    for ext, kw in (("pdf", {}), ("png", {"dpi": 600})):
        fig.savefig(OUT / ("Supplementary_ROC." + ext), bbox_inches="tight",
                    facecolor="white", **kw)
    plt.close(fig)

    src = pd.DataFrame(rows)
    src.to_csv(OUT / "supplementary_roc_source.tsv", sep="\t", index=False, float_format="%.17g")
    pd.DataFrame([cv]).to_csv(OUT / "supplementary_five_module_logistic_cv.tsv", sep="\t",
                              index=False, float_format="%.17g")
    print("PCA: PC1 = %.4f%%, PC2 = %.4f%% (reproduced from the frozen summary)" % (p1, p2))
    print("ROC: 5 single-module curves redrawn; max |redrawn - frozen AUC| = %.2e"
          % (src.auc_redrawn - src.auc_frozen).abs().max())
    print("five-module logistic: apparent %.3f, 5-fold out-of-fold %.3f" % (cv.apparent_auc, cv.oof_auc))
    print("wrote Supplementary_PCA.{pdf,png}, Supplementary_ROC.{pdf,png} and source tables")


if __name__ == "__main__":
    main()
