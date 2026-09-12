#!/usr/bin/env python3
"""Generate manuscript-facing Figure 2 from frozen Reference-C benchmark outputs."""
# --- K-MAD release: project-root resolution (added during packaging) -----------
import os as _os
PROJECT_ROOT = _os.environ.get(
    'KMAD_PROJECT_ROOT',
    _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')))
# -------------------------------------------------------------------------------

import datetime as _dt
import json
import math
import os
import platform

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.patches import Patch
import numpy as np
import pandas as pd


ROOT = PROJECT_ROOT + "/bib-kmad"
BENCHMARK_PATH = os.path.join(
    ROOT,
    "benchmark",
    "louvain_resolution_1_5_correction",
    "benchmark_C_direct_louvain_r1_5_corrected.tsv",
)
FISHER_PATH = os.path.join(
    ROOT,
    "benchmark",
    "louvain_resolution_1_5_correction",
    "kmad_vs_baselines_fisher_reference_C.tsv",
)
LOUVAIN_MANIFEST_PATH = os.path.join(
    ROOT,
    "benchmark",
    "louvain_resolution_1_5_correction",
    "run_manifest.json",
)
OUT_DIR = os.path.join(ROOT, "results", "figure2_benchmark_final")
SCRIPT_PATH = os.path.abspath(__file__)

DISEASE_ORDER = ["HCC", "colorectal_adenocarcinoma", "melanoma"]
DISEASE_LABEL = {
    "HCC": "HCC",
    "colorectal_adenocarcinoma": "Colorectal adenocarcinoma",
    "melanoma": "Melanoma",
}
METHOD_ORDER_BY_DISEASE = {
    "HCC": ["K-MAD", "PPI-Leiden", "Louvain", "MCODE", "MCL", "ClusterONE"],
    "colorectal_adenocarcinoma": [
        "K-MAD",
        "ClusterONE",
        "Louvain",
        "PPI-Leiden",
        "MCL",
        "MCODE",
    ],
    "melanoma": ["K-MAD", "Louvain", "PPI-Leiden", "MCODE", "MCL", "ClusterONE"],
}
BASELINE_ORDER = ["PPI-Leiden", "Louvain", "MCL", "ClusterONE", "MCODE"]

COLORS = {
    "K-MAD": "#000000",
    "PPI-Leiden": "#0072B2",
    "Louvain": "#009E73",
    "MCL": "#D55E00",
    "ClusterONE": "#CC79A7",
    "MCODE": "#999999",
}
MARKERS = {
    "K-MAD": "D",
    "PPI-Leiden": "o",
    "Louvain": "s",
    "MCL": "^",
    "ClusterONE": "v",
    "MCODE": "P",
}

EXPECTED = {
    ("HCC", "K-MAD"): (102, 237, 0.4303797468),
    ("HCC", "PPI-Leiden"): (108, 300, 0.3600000000),
    ("HCC", "Louvain"): (109, 303, 0.3597359736),
    ("HCC", "MCODE"): (39, 112, 0.3482142857),
    ("HCC", "MCL"): (135, 405, 0.3333333333),
    ("HCC", "ClusterONE"): (159, 483, 0.3291925466),
    ("colorectal_adenocarcinoma", "K-MAD"): (55, 158, 0.3481012658),
    ("colorectal_adenocarcinoma", "ClusterONE"): (161, 501, 0.3213572854),
    ("colorectal_adenocarcinoma", "Louvain"): (115, 359, 0.3203342618),
    ("colorectal_adenocarcinoma", "PPI-Leiden"): (110, 345, 0.3188405797),
    ("colorectal_adenocarcinoma", "MCL"): (121, 398, 0.3040201005),
    ("colorectal_adenocarcinoma", "MCODE"): (72, 263, 0.2737642586),
    ("melanoma", "K-MAD"): (94, 440, 0.2136363636),
    ("melanoma", "Louvain"): (136, 820, 0.1658536585),
    ("melanoma", "PPI-Leiden"): (134, 821, 0.1632155907),
    ("melanoma", "MCODE"): (54, 367, 0.1471389646),
    ("melanoma", "MCL"): (152, 1037, 0.1465766635),
    ("melanoma", "ClusterONE"): (157, 1114, 0.1409335727),
}


def fmt_p(p):
    if p < 0.001:
        return "{:.1e}".format(p)
    return "{:.3g}".format(p)


def load_inputs():
    bench = pd.read_csv(BENCHMARK_PATH, sep="\t")
    fisher = pd.read_csv(FISHER_PATH, sep="\t")
    with open(LOUVAIN_MANIFEST_PATH, "r") as handle:
        manifest = json.load(handle)
    return bench, fisher, manifest


def validate(bench, fisher, manifest):
    checks = []

    def add(name, ok, detail):
        checks.append((name, bool(ok), detail))
        if not ok:
            raise SystemExit("Validation failed: {} ({})".format(name, detail))

    add(
        "corrected Louvain resolution=1.5",
        float(manifest.get("resolution")) == 1.5,
        "manifest resolution={}".format(manifest.get("resolution")),
    )
    add(
        "corrected Louvain seed=42",
        int(manifest.get("seed")) == 42,
        "manifest seed={}".format(manifest.get("seed")),
    )

    for (reference, method), (supported, total, frac) in EXPECTED.items():
        rows = bench[(bench["reference"] == reference) & (bench["method"] == method)]
        add(
            "expected row {} {}".format(reference, method),
            len(rows) == 1,
            "{} rows".format(len(rows)),
        )
        row = rows.iloc[0]
        ok = (
            int(row["unique_supported_pathways"]) == supported
            and int(row["unique_significant_pathways"]) == total
            and abs(float(row["supported_fraction"]) - frac) < 5e-10
        )
        add(
            "expected values {} {}".format(reference, method),
            ok,
            "{}/{} {:.12f}".format(
                int(row["unique_supported_pathways"]),
                int(row["unique_significant_pathways"]),
                float(row["supported_fraction"]),
            ),
        )

    for reference in DISEASE_ORDER:
        sub = bench[bench["reference"] == reference].copy()
        sub["supported_fraction"] = sub["supported_fraction"].astype(float)
        top = sub.sort_values("supported_fraction", ascending=False).iloc[0]["method"]
        add(
            "K-MAD rank #1 by supported fraction in {}".format(reference),
            top == "K-MAD",
            "top={}".format(top),
        )

    hcc = bench[(bench["reference"] == "HCC") & (bench["method"] == "K-MAD")].iloc[0]
    add(
        "HCC K-MAD = 102/237",
        int(hcc["unique_supported_pathways"]) == 102
        and int(hcc["unique_significant_pathways"]) == 237,
        "{}/{}".format(hcc["unique_supported_pathways"], hcc["unique_significant_pathways"]),
    )
    crc = bench[
        (bench["reference"] == "colorectal_adenocarcinoma") & (bench["method"] == "K-MAD")
    ].iloc[0]
    add(
        "CRC K-MAD = 55/158",
        int(crc["unique_supported_pathways"]) == 55
        and int(crc["unique_significant_pathways"]) == 158,
        "{}/{}".format(crc["unique_supported_pathways"], crc["unique_significant_pathways"]),
    )
    mel = bench[(bench["reference"] == "melanoma") & (bench["method"] == "K-MAD")].iloc[0]
    add(
        "melanoma K-MAD = 94/440",
        int(mel["unique_supported_pathways"]) == 94
        and int(mel["unique_significant_pathways"]) == 440,
        "{}/{}".format(mel["unique_supported_pathways"], mel["unique_significant_pathways"]),
    )

    pcol = "bh_adjusted_p_within_5_kmad_vs_baseline_comparisons"
    mel_louvain = fisher[
        (fisher["reference"] == "melanoma") & (fisher["baseline"] == "Louvain")
    ].iloc[0]
    add(
        "melanoma K-MAD vs Louvain BH P = 0.0389946018",
        abs(float(mel_louvain[pcol]) - 0.0389946018) < 5e-10,
        "{:.12f}".format(float(mel_louvain[pcol])),
    )

    old_rows_absent = not (
        ((bench["reference"] == "HCC") & (bench["method"] == "Louvain")
         & (bench["unique_supported_pathways"] == 95) & (bench["unique_significant_pathways"] == 259)).any()
        or ((bench["reference"] == "colorectal_adenocarcinoma") & (bench["method"] == "Louvain")
            & (bench["unique_supported_pathways"] == 100) & (bench["unique_significant_pathways"] == 334)).any()
        or ((bench["reference"] == "melanoma") & (bench["method"] == "Louvain")
            & (bench["unique_supported_pathways"] == 109) & (bench["unique_significant_pathways"] == 686)).any()
    )
    old_p_absent = not any(
        abs(float(x) - y) < 5e-7
        for x in fisher[pcol].values
        for y in (0.168, 0.524, 0.027)
    )
    add("old Louvain rows absent from plotting dataframe", old_rows_absent, "")
    add("old Louvain BH values absent from plotting dataframe", old_p_absent, "")
    return checks


def make_plot_data(bench, fisher):
    bench_rows = []
    for reference in DISEASE_ORDER:
        sub = bench[bench["reference"] == reference].copy()
        order = METHOD_ORDER_BY_DISEASE[reference]
        sub["method_order"] = sub["method"].map({m: i for i, m in enumerate(order)})
        sub = sub.sort_values("method_order")
        for _, row in sub.iterrows():
            bench_rows.append(
                {
                    "panel": "a_b",
                    "reference": reference,
                    "disease_label": DISEASE_LABEL[reference],
                    "method": row["method"],
                    "supported_fraction": row["supported_fraction"],
                    "wilson_low": row["wilson_low"],
                    "wilson_high": row["wilson_high"],
                    "unique_supported_pathways": row["unique_supported_pathways"],
                    "unique_significant_pathways": row["unique_significant_pathways"],
                    "rank_frac": row["rank_frac"],
                    "rank_abs": row["rank_abs"],
                    "baseline": "",
                    "bh_adjusted_p": "",
                }
            )
    pcol = "bh_adjusted_p_within_5_kmad_vs_baseline_comparisons"
    for reference in DISEASE_ORDER:
        for baseline in BASELINE_ORDER:
            row = fisher[(fisher["reference"] == reference) & (fisher["baseline"] == baseline)].iloc[0]
            bench_rows.append(
                {
                    "panel": "c",
                    "reference": reference,
                    "disease_label": DISEASE_LABEL[reference],
                    "method": "K-MAD",
                    "supported_fraction": "",
                    "wilson_low": "",
                    "wilson_high": "",
                    "unique_supported_pathways": "",
                    "unique_significant_pathways": "",
                    "rank_frac": "",
                    "rank_abs": "",
                    "baseline": baseline,
                    "bh_adjusted_p": row[pcol],
                }
            )
    out = pd.DataFrame(bench_rows)
    return out


def plot_figure(bench, fisher):
    rows = []
    y = 0
    for reference in DISEASE_ORDER:
        for method in METHOD_ORDER_BY_DISEASE[reference]:
            row = bench[(bench["reference"] == reference) & (bench["method"] == method)].iloc[0]
            rows.append((reference, method, y, row))
            y += 1
        y += 1.0

    fig = plt.figure(figsize=(14.5, 7.6), facecolor="white")
    gs = fig.add_gridspec(1, 3, width_ratios=[1.45, 1.05, 1.15], wspace=0.35)
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1], sharey=ax_a)
    ax_c = fig.add_subplot(gs[0, 2])

    y_positions = [r[2] for r in rows]
    y_labels = [r[1] for r in rows]
    for ax in (ax_a, ax_b):
        ax.set_ylim(max(y_positions) + 0.8, -0.8)
        ax.set_yticks(y_positions)
        ax.set_yticklabels(y_labels, fontsize=8)
        ax.grid(axis="x", color="#d9d9d9", linewidth=0.6)
        ax.set_axisbelow(True)
        for spine in ("top", "right"):
            ax.spines[spine].set_visible(False)

    disease_centers = {}
    for reference in DISEASE_ORDER:
        ys = [yy for ref, _, yy, _ in rows if ref == reference]
        disease_centers[reference] = sum(ys) / float(len(ys))
        if reference != DISEASE_ORDER[0]:
            ax_a.axhline(min(ys) - 0.5, color="#bdbdbd", linewidth=0.7)
            ax_b.axhline(min(ys) - 0.5, color="#bdbdbd", linewidth=0.7)

    for reference, method, yy, row in rows:
        frac = float(row["supported_fraction"])
        lo = float(row["wilson_low"])
        hi = float(row["wilson_high"])
        supported = int(row["unique_supported_pathways"])
        total = int(row["unique_significant_pathways"])
        color = COLORS[method]
        marker = MARKERS[method]
        ax_a.errorbar(
            frac,
            yy,
            xerr=[[frac - lo], [hi - frac]],
            fmt=marker,
            color=color,
            ecolor=color,
            markersize=6.0 if method != "K-MAD" else 7.5,
            markeredgecolor="black" if method == "K-MAD" else color,
            elinewidth=1.2,
            capsize=2.5,
            zorder=3 if method == "K-MAD" else 2,
        )
        if method == "K-MAD":
            ax_a.text(
                hi + 0.008,
                yy,
                "{}/{}".format(supported, total),
                va="center",
                ha="left",
                fontsize=8,
                fontweight="bold",
            )

        ax_b.barh(
            yy,
            supported,
            height=0.58,
            color=color,
            alpha=0.88 if method == "K-MAD" else 0.66,
            edgecolor="black" if method == "K-MAD" else "none",
            linewidth=0.7,
        )
        ax_b.text(
            supported + 4,
            yy,
            str(supported),
            va="center",
            ha="left",
            fontsize=7.5,
            color="#222222",
        )

    ax_a.set_xlim(0, 0.55)
    ax_a.set_xlabel("Supported-pathway fraction", fontsize=10)
    ax_a.set_title("a  Supported-pathway fraction", loc="left", fontsize=12, fontweight="bold")
    ax_a.text(
        0.01,
        0.985,
        "Dots show fractions; whiskers show Wilson 95% CI.",
        transform=ax_a.transAxes,
        va="top",
        fontsize=8,
        color="#444444",
    )

    ax_b.set_xlim(0, 175)
    ax_b.set_xlabel("Supported unique pathways", fontsize=10)
    ax_b.set_title("b  Absolute supported-pathway count", loc="left", fontsize=12, fontweight="bold")
    ax_b.tick_params(labelleft=False)
    ax_b.text(
        0.02,
        0.985,
        "Count ranking differs from fraction ranking.",
        transform=ax_b.transAxes,
        va="top",
        fontsize=8,
        color="#444444",
    )

    for reference, center in disease_centers.items():
        ax_a.text(
            -0.13,
            center,
            DISEASE_LABEL[reference],
            transform=ax_a.get_yaxis_transform(),
            va="center",
            ha="right",
            fontsize=9,
            fontweight="bold",
        )

    pcol = "bh_adjusted_p_within_5_kmad_vs_baseline_comparisons"
    p_matrix = np.zeros((len(BASELINE_ORDER), len(DISEASE_ORDER)), dtype=float)
    for i, baseline in enumerate(BASELINE_ORDER):
        for j, reference in enumerate(DISEASE_ORDER):
            row = fisher[(fisher["reference"] == reference) & (fisher["baseline"] == baseline)].iloc[0]
            p_matrix[i, j] = float(row[pcol])
    score = -np.log10(np.maximum(p_matrix, 1e-12))
    im = ax_c.imshow(score, cmap="Greys", norm=Normalize(vmin=0, vmax=max(2.5, score.max())))
    ax_c.set_xticks(range(len(DISEASE_ORDER)))
    ax_c.set_xticklabels([DISEASE_LABEL[d] for d in DISEASE_ORDER], rotation=35, ha="right", fontsize=8)
    ax_c.set_yticks(range(len(BASELINE_ORDER)))
    ax_c.set_yticklabels(BASELINE_ORDER, fontsize=8)
    ax_c.set_title("c  K-MAD vs baseline", loc="left", fontsize=12, fontweight="bold")
    ax_c.set_xlabel("BH-adjusted Fisher P", fontsize=10)
    for spine in ax_c.spines.values():
        spine.set_visible(False)
    ax_c.set_xticks(np.arange(-0.5, len(DISEASE_ORDER), 1), minor=True)
    ax_c.set_yticks(np.arange(-0.5, len(BASELINE_ORDER), 1), minor=True)
    ax_c.grid(which="minor", color="white", linestyle="-", linewidth=1.5)
    ax_c.tick_params(which="minor", bottom=False, left=False)
    for i in range(len(BASELINE_ORDER)):
        for j in range(len(DISEASE_ORDER)):
            p = p_matrix[i, j]
            label = fmt_p(p)
            if p < 0.05:
                label += "*"
            text_color = "white" if score[i, j] > 1.4 else "black"
            ax_c.text(j, i, label, ha="center", va="center", fontsize=8, color=text_color)
    cbar = fig.colorbar(im, ax=ax_c, fraction=0.046, pad=0.04)
    cbar.set_label("-log10(BH-adjusted P)", fontsize=8)
    cbar.ax.tick_params(labelsize=7)

    legend_handles = [
        Patch(facecolor=COLORS[m], edgecolor="black" if m == "K-MAD" else "none", label=m)
        for m in ["K-MAD", "PPI-Leiden", "Louvain", "MCL", "ClusterONE", "MCODE"]
    ]
    fig.legend(
        handles=legend_handles,
        loc="lower center",
        ncol=6,
        frameon=False,
        bbox_to_anchor=(0.5, -0.005),
        fontsize=8.5,
    )
    fig.subplots_adjust(left=0.19, right=0.985, bottom=0.14, top=0.94)
    return fig


def write_provenance(checks, figure_size):
    lines = [
        "Figure 2 benchmark final provenance",
        "Created: {}".format(_dt.datetime.now().isoformat(timespec="seconds")),
        "",
        "Input files:",
        "- Primary benchmark table: {}".format(BENCHMARK_PATH),
        "- Pairwise Fisher/BH table: {}".format(FISHER_PATH),
        "- Corrected Louvain manifest: {}".format(LOUVAIN_MANIFEST_PATH),
        "",
        "Script path:",
        "- {}".format(SCRIPT_PATH),
        "",
        "Plotting package versions:",
        "- python: {}".format(platform.python_version()),
        "- matplotlib: {}".format(matplotlib.__version__),
        "- pandas: {}".format(pd.__version__),
        "- numpy: {}".format(np.__version__),
        "",
        "Evaluator/reference scope:",
        "- disease-specific direct Reference C",
        "- corrected Louvain resolution=1.5, seed=42",
        "- final standardized Reactome unique-pathway-level evaluator",
        "",
        "Validation checks:",
    ]
    for name, ok, detail in checks:
        suffix = "YES" if ok else "NO"
        if detail:
            lines.append("- {}: {} ({})".format(name, suffix, detail))
        else:
            lines.append("- {}: {}".format(name, suffix))
    lines.extend(
        [
            "",
            "Exported figure dimensions:",
            "- {:.2f} x {:.2f} inches".format(figure_size[0], figure_size[1]),
            "- PNG dpi: 600",
            "",
            "Generated outputs:",
            "- figure2_benchmark_final.png",
            "- figure2_benchmark_final.pdf",
            "- figure2_benchmark_final.svg",
            "- figure2_plot_data.tsv",
            "- figure2_provenance.txt",
        ]
    )
    with open(os.path.join(OUT_DIR, "figure2_provenance.txt"), "w") as handle:
        handle.write("\n".join(lines) + "\n")


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    bench, fisher, manifest = load_inputs()
    checks = validate(bench, fisher, manifest)
    plot_data = make_plot_data(bench, fisher)
    plot_data.to_csv(os.path.join(OUT_DIR, "figure2_plot_data.tsv"), sep="\t", index=False)

    fig = plot_figure(bench, fisher)
    fig.savefig(os.path.join(OUT_DIR, "figure2_benchmark_final.png"), dpi=600)
    fig.savefig(os.path.join(OUT_DIR, "figure2_benchmark_final.pdf"))
    fig.savefig(os.path.join(OUT_DIR, "figure2_benchmark_final.svg"))
    write_provenance(checks, fig.get_size_inches())
    plt.close(fig)
    print("Wrote Figure 2 outputs to {}".format(OUT_DIR))


if __name__ == "__main__":
    main()
