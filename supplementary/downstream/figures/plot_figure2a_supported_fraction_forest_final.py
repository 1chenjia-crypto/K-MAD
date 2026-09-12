#!/usr/bin/env python3
"""Draw revised manuscript Figure 2a as separate forest-style fraction panels."""
# --- K-MAD release: project-root resolution (added during packaging) -----------
import os as _os
PROJECT_ROOT = _os.environ.get(
    'KMAD_PROJECT_ROOT',
    _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')))
# -------------------------------------------------------------------------------

import math
import os

import matplotlib

matplotlib.use("Agg")
matplotlib.rcParams["svg.fonttype"] = "none"
import matplotlib.pyplot as plt
import pandas as pd


ROOT = PROJECT_ROOT + "/bib-kmad"
BENCHMARK_PATH = os.path.join(
    ROOT,
    "benchmark",
    "louvain_resolution_1_5_correction",
    "benchmark_C_direct_louvain_r1_5_corrected.tsv",
)
OUT_DIR = os.path.join(ROOT, "results", "figure2_benchmark_final")

DISEASE_ORDER = ["HCC", "colorectal_adenocarcinoma", "melanoma"]
DISEASE_LABEL = {
    "HCC": "HCC",
    "colorectal_adenocarcinoma": "Colorectal adenocarcinoma",
    "melanoma": "Melanoma",
}
XLIMS = {
    "HCC": (0.26, 0.50),
    "colorectal_adenocarcinoma": (0.25, 0.37),
    "melanoma": (0.13, 0.23),
}
COLORS = {
    "K-MAD": "#6E8FA3",
    "PPI-Leiden": "#8FB9A8",
    "Louvain": "#D7A27C",
    "MCODE": "#B8B08D",
    "MCL": "#B79AC8",
    "ClusterONE": "#C98DA7",
}
TEXT = "#444444"
GRID = "#E9E9E9"

EXPECTED = {
    ("HCC", "K-MAD"): (102, 237),
    ("HCC", "PPI-Leiden"): (108, 300),
    ("HCC", "Louvain"): (109, 303),
    ("HCC", "MCODE"): (39, 112),
    ("HCC", "MCL"): (135, 405),
    ("HCC", "ClusterONE"): (159, 483),
    ("colorectal_adenocarcinoma", "K-MAD"): (55, 158),
    ("colorectal_adenocarcinoma", "ClusterONE"): (161, 501),
    ("colorectal_adenocarcinoma", "Louvain"): (115, 359),
    ("colorectal_adenocarcinoma", "PPI-Leiden"): (110, 345),
    ("colorectal_adenocarcinoma", "MCL"): (121, 398),
    ("colorectal_adenocarcinoma", "MCODE"): (72, 263),
    ("melanoma", "K-MAD"): (94, 440),
    ("melanoma", "Louvain"): (136, 820),
    ("melanoma", "PPI-Leiden"): (134, 821),
    ("melanoma", "MCODE"): (54, 367),
    ("melanoma", "MCL"): (152, 1037),
    ("melanoma", "ClusterONE"): (157, 1114),
}


def wilson_ci(successes, total, z=1.959963984540054):
    p = successes / float(total)
    denom = 1.0 + z * z / total
    center = (p + z * z / (2.0 * total)) / denom
    half = z * math.sqrt((p * (1.0 - p) + z * z / (4.0 * total)) / total) / denom
    return center - half, center + half


def load_and_validate():
    bench = pd.read_csv(BENCHMARK_PATH, sep="\t")
    rows = []
    for (reference, method), (supported, total) in EXPECTED.items():
        match = bench[(bench["reference"] == reference) & (bench["method"] == method)]
        if len(match) != 1:
            raise SystemExit("Expected one row for {} {}, found {}".format(reference, method, len(match)))
        row = match.iloc[0]
        if int(row["unique_supported_pathways"]) != supported or int(row["unique_significant_pathways"]) != total:
            raise SystemExit(
                "Frozen values do not match expected counts for {} {}: {}/{}".format(
                    reference,
                    method,
                    row["unique_supported_pathways"],
                    row["unique_significant_pathways"],
                )
            )
        fraction = supported / float(total)
        low, high = wilson_ci(supported, total)
        rows.append(
            {
                "reference": reference,
                "disease_label": DISEASE_LABEL[reference],
                "method": method,
                "supported": supported,
                "total": total,
                "fraction": fraction,
                "wilson_low_recomputed": low,
                "wilson_high_recomputed": high,
                "frozen_fraction": float(row["supported_fraction"]),
                "frozen_wilson_low": float(row["wilson_low"]),
                "frozen_wilson_high": float(row["wilson_high"]),
            }
        )
    out = pd.DataFrame(rows)
    for reference in DISEASE_ORDER:
        top = out[out["reference"] == reference].sort_values("fraction", ascending=False).iloc[0]["method"]
        if top != "K-MAD":
            raise SystemExit("K-MAD is not top by fraction in {}".format(reference))
    return out


def plot(data):
    fig, axes = plt.subplots(3, 1, figsize=(7.4, 7.8), facecolor="white")
    for ax, reference in zip(axes, DISEASE_ORDER):
        sub = data[data["reference"] == reference].copy()
        sub["priority"] = sub["method"].map({"K-MAD": 0}).fillna(1)
        sub = sub.sort_values(["fraction", "priority"], ascending=[False, True]).reset_index(drop=True)

        for y, row in sub.iterrows():
            color = COLORS[row["method"]]
            marker_size = 9.0 if row["method"] == "K-MAD" else 7.6
            line_width = 2.2 if row["method"] == "K-MAD" else 1.9
            ax.errorbar(
                row["fraction"],
                y,
                xerr=[
                    [row["fraction"] - row["wilson_low_recomputed"]],
                    [row["wilson_high_recomputed"] - row["fraction"]],
                ],
                fmt="o",
                color=color,
                ecolor=color,
                elinewidth=line_width,
                capsize=3.8,
                capthick=line_width,
                markersize=marker_size,
                markeredgecolor=color,
                zorder=3,
            )
            ax.text(
                1.02,
                y,
                "{:.3f} ({}/{})".format(row["fraction"], int(row["supported"]), int(row["total"])),
                transform=ax.get_yaxis_transform(),
                va="center",
                ha="left",
                fontsize=9.3,
                color=TEXT,
                fontweight="bold" if row["method"] == "K-MAD" else "normal",
                clip_on=False,
            )

        ax.set_yticks(range(len(sub)))
        ax.set_yticklabels(sub["method"].tolist(), fontsize=9.5, color=TEXT)
        ax.set_ylim(len(sub) - 0.35, -0.65)
        ax.set_xlim(*XLIMS[reference])
        ax.set_title(DISEASE_LABEL[reference], loc="left", fontsize=11.5, fontweight="bold", color=TEXT, pad=5)
        ax.grid(axis="x", color=GRID, linewidth=0.8)
        ax.grid(axis="y", visible=False)
        ax.tick_params(axis="x", labelsize=9, colors=TEXT)
        ax.tick_params(axis="y", length=0, colors=TEXT)
        ax.set_facecolor("white")
        for spine in ("top", "right"):
            ax.spines[spine].set_visible(False)
        for spine in ("left", "bottom"):
            ax.spines[spine].set_color("#D8D8D8")
    axes[-1].set_xlabel("Supported-pathway fraction", fontsize=10.5, color=TEXT)
    fig.subplots_adjust(left=0.20, right=0.75, top=0.96, bottom=0.08, hspace=0.36)
    return fig


def write_provenance(data):
    path = os.path.join(OUT_DIR, "figure2a_supported_fraction_forest_provenance.txt")
    lines = [
        "Figure 2a supported-fraction forest plot provenance",
        "Input benchmark: {}".format(BENCHMARK_PATH),
        "Script: {}".format(os.path.abspath(__file__)),
        "Wilson CI: recomputed from supported/total counts with z=1.959963984540054",
        "Palette: {}".format(COLORS),
        "Disease-specific x-axis limits: {}".format(XLIMS),
        "Validation: all expected counts matched frozen benchmark; K-MAD rank #1 by fraction in all three diseases.",
        "Generated outputs:",
        "- figure2a_supported_fraction_forest_final.png",
        "- figure2a_supported_fraction_forest_final.svg",
        "- figure2a_supported_fraction_forest_plot_data.tsv",
        "",
        "Plot data rows: {}".format(len(data)),
    ]
    with open(path, "w") as handle:
        handle.write("\n".join(lines) + "\n")


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    data = load_and_validate()
    data.to_csv(os.path.join(OUT_DIR, "figure2a_supported_fraction_forest_plot_data.tsv"), sep="\t", index=False)
    fig = plot(data)
    fig.savefig(os.path.join(OUT_DIR, "figure2a_supported_fraction_forest_final.png"), dpi=600)
    fig.savefig(os.path.join(OUT_DIR, "figure2a_supported_fraction_forest_final.svg"))
    plt.close(fig)
    write_provenance(data)
    print("Wrote revised Figure 2a forest plot to {}".format(OUT_DIR))


if __name__ == "__main__":
    main()
