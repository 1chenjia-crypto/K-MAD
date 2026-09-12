#!/usr/bin/env python3
"""Draw revised standalone Figure 2c heatmap from frozen Fisher/BH output."""
# --- K-MAD release: project-root resolution (added during packaging) -----------
import os as _os
PROJECT_ROOT = _os.environ.get(
    'KMAD_PROJECT_ROOT',
    _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')))
# -------------------------------------------------------------------------------

import json
import os

import matplotlib

matplotlib.use("Agg")
matplotlib.rcParams["svg.fonttype"] = "none"
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.patches import Rectangle
import numpy as np
import pandas as pd


ROOT = PROJECT_ROOT + "/bib-kmad"
FISHER_PATH = os.path.join(
    ROOT,
    "benchmark",
    "louvain_resolution_1_5_correction",
    "kmad_vs_baselines_fisher_reference_C.tsv",
)
MANIFEST_PATH = os.path.join(
    ROOT,
    "benchmark",
    "louvain_resolution_1_5_correction",
    "run_manifest.json",
)
OUT_DIR = os.path.join(ROOT, "results", "figure2_benchmark_final")

BASELINES = ["PPI-Leiden", "Louvain", "MCL", "ClusterONE", "MCODE"]
DISEASES = ["HCC", "colorectal_adenocarcinoma", "melanoma"]
DISEASE_LABELS = ["HCC", "Colorectal adenocarcinoma", "Melanoma"]
PCOL = "bh_adjusted_p_within_5_kmad_vs_baseline_comparisons"

EXPECTED = {
    ("PPI-Leiden", "HCC"): 0.13706262619147186,
    ("PPI-Leiden", "colorectal_adenocarcinoma"): 0.5601775918822735,
    ("PPI-Leiden", "melanoma"): 0.038994601812478824,
    ("Louvain", "HCC"): 0.13706262619147186,
    ("Louvain", "colorectal_adenocarcinoma"): 0.5601775918822735,
    ("Louvain", "melanoma"): 0.038994601812478824,
    ("MCL", "HCC"): 0.043881167528584085,
    ("MCL", "colorectal_adenocarcinoma"): 0.5601775918822735,
    ("MCL", "melanoma"): 0.005490239731101226,
    ("ClusterONE", "HCC"): 0.04206107083562505,
    ("ClusterONE", "colorectal_adenocarcinoma"): 0.5601775918822735,
    ("ClusterONE", "melanoma"): 0.0036529767792009603,
    ("MCODE", "HCC"): 0.16151189597567528,
    ("MCODE", "colorectal_adenocarcinoma"): 0.5601775918822735,
    ("MCODE", "melanoma"): 0.029016712970299872,
}

TEXT = "#444444"
BLUE_RED = LinearSegmentedColormap.from_list(
    "soft_blue_white_red",
    ["#496F90", "#AFC8DD", "#F8F7F4", "#E5B8B2", "#A85D62"],
)


def fmt_p(value):
    value = float(value)
    if value < 0.001:
        return "{:.1e}".format(value)
    return "{:.3g}".format(value)


def load_and_validate():
    fisher = pd.read_csv(FISHER_PATH, sep="\t")
    with open(MANIFEST_PATH, "r") as handle:
        manifest = json.load(handle)
    if float(manifest.get("resolution")) != 1.5 or int(manifest.get("seed")) != 42:
        raise SystemExit("Corrected Louvain provenance mismatch")

    rows = []
    for baseline in BASELINES:
        for disease in DISEASES:
            match = fisher[(fisher["baseline"] == baseline) & (fisher["reference"] == disease)]
            if len(match) != 1:
                raise SystemExit("Expected one row for {} {}, found {}".format(baseline, disease, len(match)))
            value = float(match.iloc[0][PCOL])
            expected = EXPECTED[(baseline, disease)]
            if abs(value - expected) > 5e-10:
                raise SystemExit("Unexpected P value for {} {}: {}".format(baseline, disease, value))
            rows.append(
                {
                    "baseline": baseline,
                    "disease": disease,
                    "disease_label": DISEASE_LABELS[DISEASES.index(disease)],
                    "bh_adjusted_p": value,
                    "significant_fdr_0_05": value < 0.05,
                }
            )
    return pd.DataFrame(rows)


def draw(plot_data):
    matrix = np.zeros((len(BASELINES), len(DISEASES)), dtype=float)
    for i, baseline in enumerate(BASELINES):
        for j, disease in enumerate(DISEASES):
            matrix[i, j] = float(
                plot_data[(plot_data["baseline"] == baseline) & (plot_data["disease"] == disease)].iloc[0]["bh_adjusted_p"]
            )

    fig, ax = plt.subplots(figsize=(6.1, 4.6), facecolor="white")
    im = ax.imshow(matrix, cmap=BLUE_RED, norm=Normalize(vmin=0.0, vmax=0.56), aspect="auto")

    ax.set_xticks(np.arange(len(DISEASES)))
    ax.set_xticklabels(DISEASE_LABELS, fontsize=9.2, color=TEXT)
    ax.xaxis.tick_top()
    ax.tick_params(axis="x", top=True, bottom=False, labeltop=True, labelbottom=False, pad=8, length=0)

    ax.set_yticks(np.arange(len(BASELINES)))
    ax.set_yticklabels(BASELINES, fontsize=9.2, color=TEXT)
    ax.tick_params(axis="y", length=0, colors=TEXT, pad=7)

    ax.set_xticks(np.arange(-0.5, len(DISEASES), 1), minor=True)
    ax.set_yticks(np.arange(-0.5, len(BASELINES), 1), minor=True)
    ax.grid(which="minor", color="white", linewidth=1.8)
    ax.tick_params(which="minor", bottom=False, left=False)

    for spine in ax.spines.values():
        spine.set_visible(False)

    for i in range(len(BASELINES)):
        for j in range(len(DISEASES)):
            value = matrix[i, j]
            label = fmt_p(value)
            sig = value < 0.05
            ax.text(
                j,
                i,
                label + ("*" if sig else ""),
                ha="center",
                va="center",
                fontsize=9.0,
                color=TEXT,
                fontweight="bold" if sig else "normal",
            )
            if sig:
                ax.add_patch(
                    Rectangle(
                        (j - 0.47, i - 0.47),
                        0.94,
                        0.94,
                        fill=False,
                        edgecolor="#555555",
                        linewidth=1.3,
                    )
                )

    ax.set_title("K-MAD vs baseline", loc="left", fontsize=10.5, fontweight="bold", color=TEXT, pad=28)
    ax.text(-0.17, 1.20, "c", transform=ax.transAxes, fontsize=13, fontweight="bold", color=TEXT, va="center", ha="left")

    cbar = fig.colorbar(im, ax=ax, fraction=0.052, pad=0.045)
    cbar.set_label("BH-adjusted Fisher P", fontsize=8.8, color=TEXT)
    cbar.ax.tick_params(labelsize=8.0, colors=TEXT)
    cbar.outline.set_edgecolor("#D0D0D0")

    fig.text(0.18, 0.055, "* BH-adjusted P < 0.05", fontsize=8.6, color=TEXT)
    fig.subplots_adjust(left=0.24, right=0.88, top=0.77, bottom=0.15)
    return fig


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    plot_data = load_and_validate()
    data_path = os.path.join(OUT_DIR, "figure2c_kmad_vs_baseline_heatmap_plot_data.tsv")
    plot_data.to_csv(data_path, sep="\t", index=False)

    fig = draw(plot_data)
    for ext in ("png", "svg", "pdf"):
        path = os.path.join(OUT_DIR, "figure2c_kmad_vs_baseline_heatmap_final." + ext)
        if ext == "png":
            fig.savefig(path, dpi=600)
        else:
            fig.savefig(path)
    plt.close(fig)

    prov_path = os.path.join(OUT_DIR, "figure2c_kmad_vs_baseline_heatmap_provenance.txt")
    with open(prov_path, "w") as handle:
        handle.write("Figure 2c standalone heatmap provenance\n")
        handle.write("Input Fisher/BH table: {}\n".format(FISHER_PATH))
        handle.write("Corrected Louvain manifest: {}\n".format(MANIFEST_PATH))
        handle.write("Script: {}\n".format(os.path.abspath(__file__)))
        handle.write("Validation: all expected BH-adjusted P values matched; corrected Louvain resolution=1.5 seed=42.\n")
        handle.write("Colormap: deep blue -> light blue -> white -> light red -> deep red, mapped to BH-adjusted P values from 0 to 0.56.\n")
        handle.write("SVG fonttype: none; text should remain editable.\n")
        handle.write("Outputs: figure2c_kmad_vs_baseline_heatmap_final.png/.svg/.pdf and figure2c_kmad_vs_baseline_heatmap_plot_data.tsv\n")
    print("Wrote Figure 2c heatmap to {}".format(OUT_DIR))


if __name__ == "__main__":
    main()
