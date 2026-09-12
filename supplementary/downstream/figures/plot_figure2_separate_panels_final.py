#!/usr/bin/env python3
"""Generate separate manuscript-facing Figure 2 panels from frozen benchmark outputs."""
# --- K-MAD release: project-root resolution (added during packaging) -----------
import os as _os
PROJECT_ROOT = _os.environ.get(
    'KMAD_PROJECT_ROOT',
    _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')))
# -------------------------------------------------------------------------------

import datetime as _dt
import json
import os
import platform

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.patches import Rectangle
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
BASELINE_ORDER = ["PPI-Leiden", "Louvain", "MCL", "ClusterONE", "MCODE"]
METHODS = ["K-MAD", "PPI-Leiden", "Louvain", "MCL", "ClusterONE", "MCODE"]

COLORS = {
    "K-MAD": "#6E8FA3",
    "PPI-Leiden": "#8FB9A8",
    "Louvain": "#D7A27C",
    "MCL": "#B79AC8",
    "ClusterONE": "#C98DA7",
    "MCODE": "#B8B08D",
}
TEXT = "#444444"
GRID = "#E9E9E9"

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


def load_inputs():
    bench = pd.read_csv(BENCHMARK_PATH, sep="\t")
    fisher = pd.read_csv(FISHER_PATH, sep="\t")
    with open(LOUVAIN_MANIFEST_PATH, "r") as handle:
        manifest = json.load(handle)
    return bench, fisher, manifest


def add_check(checks, name, ok, detail=""):
    checks.append((name, bool(ok), detail))
    if not ok:
        raise SystemExit("Validation failed: {} ({})".format(name, detail))


def validate(bench, fisher, manifest):
    checks = []
    add_check(checks, "corrected Louvain resolution=1.5", float(manifest.get("resolution")) == 1.5, str(manifest.get("resolution")))
    add_check(checks, "corrected Louvain seed=42", int(manifest.get("seed")) == 42, str(manifest.get("seed")))

    for key, (supported, total, frac) in EXPECTED.items():
        reference, method = key
        rows = bench[(bench["reference"] == reference) & (bench["method"] == method)]
        add_check(checks, "expected row {} {}".format(reference, method), len(rows) == 1, "{} rows".format(len(rows)))
        row = rows.iloc[0]
        ok = (
            int(row["unique_supported_pathways"]) == supported
            and int(row["unique_significant_pathways"]) == total
            and abs(float(row["supported_fraction"]) - frac) < 5e-10
        )
        add_check(
            checks,
            "expected values {} {}".format(reference, method),
            ok,
            "{}/{} {:.12f}".format(int(row["unique_supported_pathways"]), int(row["unique_significant_pathways"]), float(row["supported_fraction"])),
        )

    for reference in DISEASE_ORDER:
        sub = bench[bench["reference"] == reference].copy()
        top = sub.sort_values(["supported_fraction", "method"], ascending=[False, True]).iloc[0]["method"]
        add_check(checks, "K-MAD rank #1 by supported fraction in {}".format(reference), top == "K-MAD", "top={}".format(top))

    pcol = "bh_adjusted_p_within_5_kmad_vs_baseline_comparisons"
    expected_louvain = {
        "HCC": 0.1370626262,
        "colorectal_adenocarcinoma": 0.5601775919,
        "melanoma": 0.0389946018,
    }
    for reference, expected in expected_louvain.items():
        row = fisher[(fisher["reference"] == reference) & (fisher["baseline"] == "Louvain")].iloc[0]
        add_check(
            checks,
            "K-MAD vs corrected Louvain BH P {}".format(reference),
            abs(float(row[pcol]) - expected) < 5e-10,
            "{:.12f}".format(float(row[pcol])),
        )

    old_rows_absent = not (
        ((bench["reference"] == "HCC") & (bench["method"] == "Louvain") & (bench["unique_supported_pathways"] == 95) & (bench["unique_significant_pathways"] == 259)).any()
        or ((bench["reference"] == "colorectal_adenocarcinoma") & (bench["method"] == "Louvain") & (bench["unique_supported_pathways"] == 100) & (bench["unique_significant_pathways"] == 334)).any()
        or ((bench["reference"] == "melanoma") & (bench["method"] == "Louvain") & (bench["unique_supported_pathways"] == 109) & (bench["unique_significant_pathways"] == 686)).any()
    )
    old_p_absent = not any(abs(float(x) - y) < 5e-7 for x in fisher[pcol].values for y in (0.168, 0.524, 0.027))
    add_check(checks, "old Louvain rows absent", old_rows_absent)
    add_check(checks, "old Louvain BH values absent", old_p_absent)
    return checks


def ordered_bench(bench, reference):
    sub = bench[bench["reference"] == reference].copy()
    sub["method_priority"] = sub["method"].map({m: i for i, m in enumerate(METHODS)}).fillna(99)
    sub = sub.sort_values(["supported_fraction", "method_priority"], ascending=[False, True])
    return sub


def make_plot_data(bench, fisher):
    rows = []
    for reference in DISEASE_ORDER:
        sub = ordered_bench(bench, reference)
        for _, row in sub.iterrows():
            rows.append(
                {
                    "panel": "2a_2b",
                    "reference": reference,
                    "disease_label": DISEASE_LABEL[reference],
                    "method": row["method"],
                    "supported_fraction": float(row["supported_fraction"]),
                    "wilson_low": float(row["wilson_low"]),
                    "wilson_high": float(row["wilson_high"]),
                    "unique_supported_pathways": int(row["unique_supported_pathways"]),
                    "unique_significant_pathways": int(row["unique_significant_pathways"]),
                    "rank_frac": int(row["rank_frac"]),
                    "rank_abs": int(row["rank_abs"]),
                    "baseline": "",
                    "bh_adjusted_p": "",
                }
            )
    pcol = "bh_adjusted_p_within_5_kmad_vs_baseline_comparisons"
    for baseline in BASELINE_ORDER:
        for reference in DISEASE_ORDER:
            row = fisher[(fisher["reference"] == reference) & (fisher["baseline"] == baseline)].iloc[0]
            rows.append(
                {
                    "panel": "2c",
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
                    "bh_adjusted_p": float(row[pcol]),
                }
            )
    return pd.DataFrame(rows)


def style_axis(ax):
    ax.set_facecolor("white")
    ax.grid(axis="x", color=GRID, linewidth=0.7)
    ax.set_axisbelow(True)
    ax.tick_params(colors=TEXT, labelsize=8.5)
    ax.xaxis.label.set_color(TEXT)
    ax.yaxis.label.set_color(TEXT)
    ax.title.set_color(TEXT)
    for spine in ("top", "right"):
        ax.spines[spine].set_visible(False)
    for spine in ("left", "bottom"):
        ax.spines[spine].set_color("#CFCFCF")


def save_all(fig, stem):
    fig.savefig(os.path.join(OUT_DIR, stem + ".png"), dpi=600)
    fig.savefig(os.path.join(OUT_DIR, stem + ".pdf"))
    fig.savefig(os.path.join(OUT_DIR, stem + ".svg"))
    plt.close(fig)


def plot_2a(bench):
    fig, axes = plt.subplots(3, 1, figsize=(7.2, 7.6), sharex=True, facecolor="white")
    for ax, reference in zip(axes, DISEASE_ORDER):
        sub = ordered_bench(bench, reference)
        ypos = np.arange(len(sub))
        for i, (_, row) in enumerate(sub.iterrows()):
            method = row["method"]
            frac = float(row["supported_fraction"])
            low = float(row["wilson_low"])
            high = float(row["wilson_high"])
            ax.errorbar(
                frac,
                i,
                xerr=[[frac - low], [high - frac]],
                fmt="o",
                color=COLORS[method],
                ecolor=COLORS[method],
                markersize=7.5 if method == "K-MAD" else 6.0,
                markeredgecolor="#555555" if method == "K-MAD" else COLORS[method],
                markeredgewidth=0.8,
                elinewidth=1.3,
                capsize=2.5,
                zorder=3,
            )
            ax.text(
                high + 0.008,
                i,
                "{}/{}".format(int(row["unique_supported_pathways"]), int(row["unique_significant_pathways"])),
                va="center",
                ha="left",
                fontsize=8.2,
                color=TEXT,
                fontweight="bold" if method == "K-MAD" else "normal",
            )
        ax.set_yticks(ypos)
        ax.set_yticklabels(sub["method"].tolist(), fontsize=8.7, color=TEXT)
        ax.set_ylim(len(sub) - 0.35, -0.65)
        ax.set_title(DISEASE_LABEL[reference], loc="left", fontsize=10.5, fontweight="bold", color=TEXT, pad=4)
        style_axis(ax)
    axes[-1].set_xlabel("Supported-pathway fraction", fontsize=9.5, color=TEXT)
    axes[-1].set_xlim(0, 0.54)
    fig.subplots_adjust(left=0.22, right=0.94, top=0.96, bottom=0.09, hspace=0.32)
    save_all(fig, "figure2a_supported_fraction_final")


def plot_2b(bench):
    fig, axes = plt.subplots(3, 1, figsize=(7.2, 7.6), sharex=True, facecolor="white")
    for ax, reference in zip(axes, DISEASE_ORDER):
        sub = ordered_bench(bench, reference)
        ypos = np.arange(len(sub))
        for i, (_, row) in enumerate(sub.iterrows()):
            method = row["method"]
            count = int(row["unique_supported_pathways"])
            ax.barh(i, count, height=0.58, color=COLORS[method], edgecolor="#FFFFFF", linewidth=0.8)
            ax.text(count + 3, i, str(count), va="center", ha="left", fontsize=8.2, color=TEXT, fontweight="bold" if method == "K-MAD" else "normal")
        ax.set_yticks(ypos)
        ax.set_yticklabels(sub["method"].tolist(), fontsize=8.7, color=TEXT)
        ax.set_ylim(len(sub) - 0.35, -0.65)
        ax.set_title(DISEASE_LABEL[reference], loc="left", fontsize=10.5, fontweight="bold", color=TEXT, pad=4)
        style_axis(ax)
    axes[0].text(0.0, 1.14, "Count ranking may differ from fraction ranking", transform=axes[0].transAxes, fontsize=8.3, color=TEXT, ha="left")
    axes[-1].set_xlabel("Supported unique pathways", fontsize=9.5, color=TEXT)
    axes[-1].set_xlim(0, 180)
    fig.subplots_adjust(left=0.22, right=0.94, top=0.94, bottom=0.09, hspace=0.32)
    save_all(fig, "figure2b_absolute_supported_count_final")


def fmt_p(value):
    value = float(value)
    if value < 0.001:
        return "{:.1e}".format(value)
    return "{:.3g}".format(value)


def plot_2c(fisher):
    pcol = "bh_adjusted_p_within_5_kmad_vs_baseline_comparisons"
    mat = np.zeros((len(BASELINE_ORDER), len(DISEASE_ORDER)), dtype=float)
    for i, baseline in enumerate(BASELINE_ORDER):
        for j, reference in enumerate(DISEASE_ORDER):
            row = fisher[(fisher["baseline"] == baseline) & (fisher["reference"] == reference)].iloc[0]
            mat[i, j] = float(row[pcol])

    score = -np.log10(np.maximum(mat, 1e-12))
    cmap = LinearSegmentedColormap.from_list(
        "soft_bh",
        ["#FBF4E8", "#E6B8AC", "#B895A3", "#7F8FA3"],
    )
    fig, ax = plt.subplots(figsize=(5.8, 4.5), facecolor="white")
    im = ax.imshow(score, cmap=cmap, norm=Normalize(vmin=0, vmax=max(2.5, float(score.max()))))
    ax.set_xticks(np.arange(len(DISEASE_ORDER)))
    ax.set_xticklabels([DISEASE_LABEL[d] for d in DISEASE_ORDER], fontsize=9, color=TEXT)
    ax.xaxis.tick_top()
    ax.xaxis.set_label_position("top")
    ax.set_yticks(np.arange(len(BASELINE_ORDER)))
    ax.set_yticklabels(BASELINE_ORDER, fontsize=9, color=TEXT)
    ax.tick_params(length=0, colors=TEXT)
    ax.set_title("K-MAD vs baseline BH-adjusted Fisher P", loc="left", fontsize=11, fontweight="bold", color=TEXT, pad=26)
    ax.set_xticks(np.arange(-0.5, len(DISEASE_ORDER), 1), minor=True)
    ax.set_yticks(np.arange(-0.5, len(BASELINE_ORDER), 1), minor=True)
    ax.grid(which="minor", color="white", linewidth=1.6)
    ax.tick_params(which="minor", bottom=False, left=False)
    for spine in ax.spines.values():
        spine.set_visible(False)
    for i in range(len(BASELINE_ORDER)):
        for j in range(len(DISEASE_ORDER)):
            p = mat[i, j]
            ax.text(j, i, fmt_p(p), ha="center", va="center", fontsize=8.5, color=TEXT, fontweight="bold" if p < 0.05 else "normal")
            if p < 0.05:
                ax.add_patch(Rectangle((j - 0.47, i - 0.47), 0.94, 0.94, fill=False, edgecolor="#6E8FA3", linewidth=1.6))
                ax.text(j + 0.36, i - 0.34, "*", ha="center", va="center", fontsize=10, color=TEXT, fontweight="bold")
    cbar = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    cbar.set_label("-log10(BH-adjusted P)", fontsize=8.5, color=TEXT)
    cbar.ax.tick_params(labelsize=8, colors=TEXT)
    fig.text(0.16, 0.055, "* BH-adjusted P < 0.05", fontsize=8, color=TEXT)
    fig.subplots_adjust(left=0.23, right=0.90, top=0.80, bottom=0.14)
    save_all(fig, "figure2c_kmad_vs_baseline_heatmap_final")


def write_provenance(checks):
    lines = [
        "Figure 2 separate-panel final provenance",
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
        "Style:",
        "- white background",
        "- text: {}".format(TEXT),
        "- gridlines: {}".format(GRID),
        "- fixed method palette: {}".format(COLORS),
        "",
        "Validation checks:",
    ]
    for name, ok, detail in checks:
        suffix = "YES" if ok else "NO"
        lines.append("- {}: {}{}".format(name, suffix, " ({})".format(detail) if detail else ""))
    lines.extend(
        [
            "",
            "Generated outputs:",
            "- figure2a_supported_fraction_final.png / .svg / .pdf",
            "- figure2b_absolute_supported_count_final.png / .svg / .pdf",
            "- figure2c_kmad_vs_baseline_heatmap_final.png / .svg / .pdf",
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
    plot_2a(bench)
    plot_2b(bench)
    plot_2c(fisher)
    write_provenance(checks)
    print("Wrote separate Figure 2 panels to {}".format(OUT_DIR))


if __name__ == "__main__":
    main()
