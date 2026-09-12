#!/usr/bin/env python3
"""Generate Figure 3 as four standalone manuscript panels from frozen outputs."""
# --- K-MAD release: project-root resolution (added during packaging) -----------
import os as _os
PROJECT_ROOT = _os.environ.get(
    'KMAD_PROJECT_ROOT',
    _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')))
# -------------------------------------------------------------------------------

import datetime as dt
import json
import math
import os
import platform

import matplotlib

matplotlib.use("Agg")
matplotlib.rcParams["svg.fonttype"] = "none"
matplotlib.rcParams["text.color"] = "#444444"
matplotlib.rcParams["axes.labelcolor"] = "#444444"
matplotlib.rcParams["xtick.color"] = "#444444"
matplotlib.rcParams["ytick.color"] = "#444444"
matplotlib.rcParams["axes.edgecolor"] = "#D8D8D8"

import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import pandas as pd


ROOT = PROJECT_ROOT + "/bib-kmad"
OUT_DIR = os.path.join(ROOT, "results", "figure3_component_sensitivity_final")

ABLATION_PATH = os.path.join(
    ROOT, "benchmark", "cirrhosis-hcc", "ablation", "ablation_A0_A6_C_reference_HCC.tsv"
)
ABLATION_SIG_PATH = os.path.join(
    ROOT, "benchmark", "cirrhosis-hcc", "ablation", "corepeel_ablation_significance_C.tsv"
)
ABLATION_MANIFEST_PATH = os.path.join(ROOT, "results", "ablation", "ablation_manifest.json")
RESOLUTION_PATH = os.path.join(
    ROOT,
    "benchmark",
    "cirrhosis-hcc",
    "resolution_sensitivity",
    "corepeel_resolution_sensitivity_r1_0_1_5_2_0.tsv",
)
NOTEXT_PATH = os.path.join(
    ROOT,
    "benchmark",
    "direct_reference",
    "string_notext_reference_C_evaluator_only",
    "notext_reference_C_pathway_recovery_summary.tsv",
)
NOTEXT_MANIFEST_PATH = os.path.join(
    ROOT, "benchmark", "direct_reference", "string_notext_reference_C_evaluator_only", "manifest.json"
)
PARTITION_METRICS_PATH = os.path.join(
    ROOT, "benchmark-dataset", "string_notext_sensitivity", "full_vs_notext_partition_metrics.tsv"
)
JACCARD_PATH = os.path.join(
    ROOT, "benchmark-dataset", "string_notext_sensitivity", "full_vs_notext_module_jaccard_summary.tsv"
)

TEXT = "#444444"
GRID = "#E9E9E9"
PALETTE = {
    "blue": "#6E8FA3",
    "sage": "#8FB9A8",
    "apricot": "#D7A27C",
    "lavender": "#B79AC8",
    "rose": "#C98DA7",
    "olive": "#B8B08D",
    "softblue": "#DCE8EF",
    "softapricot": "#EAD8C9",
    "softsage": "#E0EBE4",
}

VARIANTS = [
    ("A0_original_ppi_leiden", "A0 PPI-Leiden"),
    ("A1_node_priority_only", "A1 Node priority"),
    ("A2_topology_only_dewr", "A2 Topology-only"),
    ("A3_semantic_prior_only", "A3 Semantic-prior-only"),
    ("A4_topology_semantic_no_propagation", "A4 Topology + semantic"),
    ("A5_semantic_propagation_only", "A5 Semantic-final-only"),
    ("A6_full_kmad", "A6 Complete frozen workflow"),
]
VARIANT_COLORS = {
    "A0_original_ppi_leiden": PALETTE["sage"],
    "A1_node_priority_only": PALETTE["olive"],
    "A2_topology_only_dewr": PALETTE["apricot"],
    "A3_semantic_prior_only": "#A7BFA5",
    "A4_topology_semantic_no_propagation": PALETTE["rose"],
    "A5_semantic_propagation_only": PALETTE["lavender"],
    "A6_full_kmad": PALETTE["blue"],
}

EXPECTED_ABLATION = {
    "A0_original_ppi_leiden": (108, 300, 0.3600, 0.3078, 0.4158),
    "A1_node_priority_only": (98, 248, 0.3952, 0.3364, 0.4572),
    "A2_topology_only_dewr": (110, 260, 0.4231, 0.3646, 0.4838),
    "A3_semantic_prior_only": (98, 237, 0.4135, 0.3527, 0.4771),
    "A4_topology_semantic_no_propagation": (105, 241, 0.4357, 0.3746, 0.4988),
    "A5_semantic_propagation_only": (108, 252, 0.4286, 0.3690, 0.4903),
    "A6_full_kmad": (102, 237, 0.4304, 0.3689, 0.4940),
}
EXPECTED_BH = {
    "A1_node_priority_only": 0.4256,
    "A2_topology_only_dewr": 0.2097,
    "A3_semantic_prior_only": 0.2545,
    "A4_topology_semantic_no_propagation": 0.2097,
    "A5_semantic_propagation_only": 0.2097,
    "A6_full_kmad": 0.2097,
}
EXPECTED_RES = {
    1.0: (90, 207, 0.4348, 0.3690, 0.5029),
    1.5: (102, 237, 0.4304, 0.3689, 0.4940),
    2.0: (98, 234, 0.4188, 0.3574, 0.4828),
}


def load_inputs():
    ablation = pd.read_csv(ABLATION_PATH, sep="\t")
    sig = pd.read_csv(ABLATION_SIG_PATH, sep="\t")
    resolution = pd.read_csv(RESOLUTION_PATH, sep="\t")
    notext = pd.read_csv(NOTEXT_PATH, sep="\t")
    partition = pd.read_csv(PARTITION_METRICS_PATH, sep="\t")
    jaccard = pd.read_csv(JACCARD_PATH, sep="\t")
    with open(ABLATION_MANIFEST_PATH) as f:
        ablation_manifest = json.load(f)
    with open(NOTEXT_MANIFEST_PATH) as f:
        notext_manifest = json.load(f)
    return ablation, sig, resolution, notext, partition, jaccard, ablation_manifest, notext_manifest


def check(checks, name, ok, detail=""):
    checks.append((name, bool(ok), detail))
    if not ok:
        raise SystemExit("Validation failed: {} ({})".format(name, detail))


def validate(ablation, sig, resolution, notext, partition, jaccard, ablation_manifest, notext_manifest):
    checks = []
    for variant, expected in EXPECTED_ABLATION.items():
        row = ablation[ablation["variant"] == variant]
        check(checks, "ablation row {}".format(variant), len(row) == 1, "{} rows".format(len(row)))
        row = row.iloc[0]
        got = (
            int(row["unique_supported_pathways"]),
            int(row["unique_significant_pathways"]),
            float(row["supported_fraction"]),
            float(row["wilson_low"]),
            float(row["wilson_high"]),
        )
        check(checks, "ablation values {}".format(variant), all(abs(a - b) < 5e-5 for a, b in zip(got, expected)), str(got))

    for variant, expected_fdr in EXPECTED_BH.items():
        short = variant.split("_")[0]
        row = sig[sig["comparison"].str.contains(short + " ", regex=False)]
        check(checks, "BH row {}".format(short), len(row) == 1, "{} rows".format(len(row)))
        check(checks, "BH value {}".format(short), abs(float(row.iloc[0]["FDR"]) - expected_fdr) < 5e-5, str(row.iloc[0]["FDR"]))
    check(checks, "no A1-A6 BH P < 0.05", not (sig["FDR"].astype(float) < 0.05).any(), str(sig["FDR"].min()))

    for res, expected in EXPECTED_RES.items():
        row = resolution[resolution["resolution"].astype(float) == res]
        check(checks, "resolution row {}".format(res), len(row) == 1, "{} rows".format(len(row)))
        row = row.iloc[0]
        got = (
            int(row["disease_supported_pathways"]),
            int(row["total_significant_pathways"]),
            float(row["supported_fraction"]),
            float(row["wilson_ci_low"]),
            float(row["wilson_ci_high"]),
        )
        check(checks, "resolution values {}".format(res), all(abs(a - b) < 5e-5 for a, b in zip(got, expected)), str(got))
    r15 = resolution[resolution["resolution"].astype(float) == 1.5].iloc[0]
    check(checks, "resolution 1.5 is not highest", float(r15["supported_fraction"]) < float(resolution["supported_fraction"].max()))

    a5 = ablation[ablation["variant"] == "A5_semantic_propagation_only"].iloc[0]
    check(checks, "A5 uses 9-module Semantic-final-only partition", int(a5["modules"]) == 9, str(a5["modules"]))
    dewr_path = ablation_manifest["input_files"]["dewr_edges"]
    check(checks, "A5 source is frozen main DEWR, not GAT_ON", "GAT" not in dewr_path, dewr_path)

    nt = notext.iloc[0]
    check(
        checks,
        "no-text = 124/306 = 0.4052287582",
        int(nt["unique_supported_pathways"]) == 124
        and int(nt["unique_significant_pathways"]) == 306
        and abs(float(nt["supported_fraction"]) - 0.4052287582) < 5e-10,
        "{}/{} {}".format(nt["unique_supported_pathways"], nt["unique_significant_pathways"], nt["supported_fraction"]),
    )
    check(checks, "no-text evaluator-only final Reference C", notext_manifest.get("no_upstream_rerun") is True)

    metrics = dict(zip(partition["metric"], partition["value"].astype(float)))
    check(checks, "fixed ARI 0.2614", abs(metrics["ARI_all_195"] - 0.2614339374) < 5e-10, str(metrics["ARI_all_195"]))
    check(checks, "shared ARI 0.6355", abs(metrics["ARI_common_assigned"] - 0.6355123998) < 5e-10, str(metrics["ARI_common_assigned"]))
    check(checks, "fixed NMI 0.5848", abs(metrics["NMI_all_195"] - 0.5848032090) < 5e-10, str(metrics["NMI_all_195"]))
    check(checks, "shared NMI 0.7839", abs(metrics["NMI_common_assigned"] - 0.7838886025) < 5e-10, str(metrics["NMI_common_assigned"]))
    check(checks, "Jaccard 0.3960", abs(float(jaccard.iloc[0]["mean_bestmatch_jaccard"]) - 0.3960060216) < 5e-10, str(jaccard.iloc[0]["mean_bestmatch_jaccard"]))
    return checks


def style(ax):
    ax.set_facecolor("white")
    ax.grid(axis="x", color=GRID, linewidth=0.8)
    ax.grid(axis="y", visible=False)
    ax.tick_params(colors=TEXT, labelsize=10)
    for spine in ("top", "right"):
        ax.spines[spine].set_visible(False)
    for spine in ("left", "bottom"):
        ax.spines[spine].set_color("#D8D8D8")


def save(fig, stem):
    for ext in ("png", "svg", "pdf"):
        path = os.path.join(OUT_DIR, stem + "." + ext)
        fig.savefig(path, dpi=600 if ext == "png" else None)
    plt.close(fig)


def panel_a(ablation, sig):
    fdr = {"A0_original_ppi_leiden": "baseline"}
    for variant in EXPECTED_BH:
        short = variant.split("_")[0]
        fdr[variant] = "BH P = {:.3f}".format(float(sig[sig["comparison"].str.contains(short + " ", regex=False)].iloc[0]["FDR"]))

    fig, ax = plt.subplots(figsize=(10.4, 5.7), facecolor="white")
    for y, (variant, label) in enumerate(VARIANTS):
        row = ablation[ablation["variant"] == variant].iloc[0]
        frac = float(row["supported_fraction"])
        low = float(row["wilson_low"])
        high = float(row["wilson_high"])
        color = VARIANT_COLORS[variant]
        emph = variant in ("A0_original_ppi_leiden", "A6_full_kmad")
        ax.errorbar(
            frac,
            y,
            xerr=[[frac - low], [high - frac]],
            fmt="o",
            color=color,
            ecolor=color,
            elinewidth=2.4 if emph else 2.1,
            capsize=4.0,
            capthick=2.2,
            markersize=9.5 if emph else 8.5,
            markeredgecolor="#FFFFFF",
            markeredgewidth=1.0,
            zorder=3,
        )
        ax.text(
            1.04,
            y,
            "{:.3f} ({}/{})".format(frac, int(row["unique_supported_pathways"]), int(row["unique_significant_pathways"])),
            transform=ax.get_yaxis_transform(),
            va="center",
            ha="left",
            fontsize=10,
            color=TEXT,
            fontweight="bold" if variant == "A6_full_kmad" else "normal",
            clip_on=False,
        )
        ax.text(1.47, y, fdr[variant], transform=ax.get_yaxis_transform(), va="center", ha="left", fontsize=9.2, color=TEXT, clip_on=False)
    ax.text(1.04, -0.55, "Fraction (supported/total)", transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=9.2, fontweight="bold", color=TEXT, clip_on=False)
    ax.text(1.47, -0.55, "vs A0", transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=9.2, fontweight="bold", color=TEXT, clip_on=False)
    ax.set_yticks(range(len(VARIANTS)))
    ax.set_yticklabels([x[1] for x in VARIANTS], fontsize=10, color=TEXT)
    ax.set_ylim(len(VARIANTS) - 0.35, -0.65)
    ax.set_xlim(0.28, 0.52)
    ax.set_xlabel("Supported-pathway fraction", fontsize=10.5)
    ax.set_title("Component configurations (A0-A6)", loc="left", fontsize=12, fontweight="bold")
    style(ax)
    fig.subplots_adjust(left=0.20, right=0.55, top=0.91, bottom=0.13)
    save(fig, "Figure3a_component_configurations")


def panel_b(resolution):
    fig, ax = plt.subplots(figsize=(5.4, 4.4), facecolor="white")
    resolution = resolution.sort_values("resolution")
    for x, (_, row) in enumerate(resolution.iterrows()):
        frac = float(row["supported_fraction"])
        low = float(row["wilson_ci_low"])
        high = float(row["wilson_ci_high"])
        primary = abs(float(row["resolution"]) - 1.5) < 1e-9
        color = PALETTE["blue"] if primary else PALETTE["olive"]
        ax.errorbar(
            x,
            frac,
            yerr=[[frac - low], [high - frac]],
            fmt="o",
            color=color,
            ecolor=color,
            elinewidth=2.2,
            capsize=4.0,
            capthick=2.0,
            markersize=9 if primary else 8,
            markeredgecolor="#FFFFFF",
            markeredgewidth=1.0,
            zorder=3,
        )
        ax.text(x, high + 0.012, "{:.3f} ({}/{})".format(frac, int(row["disease_supported_pathways"]), int(row["total_significant_pathways"])), ha="center", fontsize=9.2, color=TEXT)
        if primary:
            ax.annotate("Primary setting", xy=(x, frac), xytext=(x + 0.22, frac + 0.045), arrowprops=dict(arrowstyle="-", color="#777777", linewidth=1.0), fontsize=9, color=TEXT)
    ax.set_xticks(range(len(resolution)))
    ax.set_xticklabels(["r = {:.1f}".format(float(x)) for x in resolution["resolution"]], fontsize=10)
    ax.set_ylim(0.34, 0.51)
    ax.set_ylabel("Supported-pathway fraction", fontsize=10.5)
    ax.set_title("Resolution sensitivity", loc="left", fontsize=12, fontweight="bold")
    style(ax)
    fig.subplots_adjust(left=0.18, right=0.96, top=0.88, bottom=0.16)
    save(fig, "Figure3b_resolution_sensitivity")


def panel_c(ablation, notext):
    a6 = ablation[ablation["variant"] == "A6_full_kmad"].iloc[0]
    nt = notext.iloc[0]
    rows = [
        ("Full STRING evidence", int(a6["unique_supported_pathways"]), int(a6["unique_significant_pathways"]), float(a6["supported_fraction"]), float(a6["wilson_low"]), float(a6["wilson_high"]), PALETTE["blue"]),
        ("No text-mining channel", int(nt["unique_supported_pathways"]), int(nt["unique_significant_pathways"]), float(nt["supported_fraction"]), float(nt["wilson_low"]), float(nt["wilson_high"]), PALETTE["apricot"]),
    ]
    fig, ax = plt.subplots(figsize=(7.3, 3.8), facecolor="white")
    for y, (label, supported, total, frac, low, high, color) in enumerate(rows):
        ax.errorbar(frac, y, xerr=[[frac - low], [high - frac]], fmt="o", color=color, ecolor=color, elinewidth=2.4, capsize=4, capthick=2.2, markersize=9, markeredgecolor="#FFFFFF", markeredgewidth=1.0)
        ax.text(0.503, y, "{:.3f} ({}/{})".format(frac, supported, total), va="center", ha="left", fontsize=10, color=TEXT, clip_on=False)
    delta = rows[1][3] - rows[0][3]
    ax.text(0.345, -0.52, "Delta fraction = {:.3f}".format(delta), fontsize=9.5, color=TEXT, ha="left")
    ax.text(0.34, 1.72, "Higher absolute supported count in the no-text setting reflects a larger total number of significant pathways (306 vs 237).", fontsize=8.4, color=TEXT, ha="left", va="center")
    ax.set_yticks([0, 1])
    ax.set_yticklabels([r[0] for r in rows], fontsize=10)
    ax.set_ylim(1.85, -0.75)
    ax.set_xlim(0.34, 0.50)
    ax.set_xlabel("Supported-pathway fraction", fontsize=10.5)
    ax.set_title("STRING text-mining channel sensitivity", loc="left", fontsize=12, fontweight="bold")
    style(ax)
    fig.subplots_adjust(left=0.25, right=0.80, top=0.85, bottom=0.22)
    save(fig, "Figure3c_string_textmining_sensitivity")


def panel_d(partition, jaccard):
    metrics = dict(zip(partition["metric"], partition["value"].astype(float)))
    values = [
        [metrics["ARI_all_195"], metrics["NMI_all_195"]],
        [metrics["ARI_common_assigned"], metrics["NMI_common_assigned"]],
    ]
    fig, ax = plt.subplots(figsize=(5.8, 4.2), facecolor="white")
    ax.set_title("Partition agreement", loc="left", fontsize=12, fontweight="bold", color=TEXT)
    fills = [["#DCE8EF", "#E7DED1"], ["#C7D9E4", "#D7C8E1"]]
    for i in range(2):
        for j in range(2):
            ax.add_patch(Rectangle((j, i), 1, 1, facecolor=fills[i][j], edgecolor="#FFFFFF", linewidth=2.0))
            ax.text(j + 0.5, i + 0.52, "{:.3f}".format(values[i][j]), ha="center", va="center", fontsize=17, fontweight="bold", color=TEXT)
    ax.set_xlim(-0.08, 2.08)
    ax.set_ylim(3.10, -0.34)
    ax.set_xticks([0.5, 1.5])
    ax.set_xticklabels(["ARI", "NMI"], fontsize=11, fontweight="bold", color=TEXT)
    ax.xaxis.tick_top()
    ax.tick_params(axis="x", length=0, pad=6)
    ax.set_yticks([0.5, 1.5])
    ax.set_yticklabels(["Fixed 195-gene universe", "Assigned in both"], fontsize=10, color=TEXT)
    ax.tick_params(axis="y", length=0)
    ax.add_patch(Rectangle((0, 2.32), 2, 0.52, facecolor="#F7F7F5", edgecolor="#D8D8D8", linewidth=1.0))
    ax.text(1.0, 2.58, "Mean best-match module Jaccard = {:.3f}".format(float(jaccard.iloc[0]["mean_bestmatch_jaccard"])), ha="center", va="center", fontsize=10.5, fontweight="bold", color=TEXT)
    for spine in ax.spines.values():
        spine.set_visible(False)
    fig.subplots_adjust(left=0.35, right=0.95, top=0.82, bottom=0.12)
    save(fig, "Figure3d_partition_agreement")


def write_outputs(data, checks):
    rows = []
    ablation, sig, resolution, notext, partition, jaccard = data[:6]
    for variant, label in VARIANTS:
        row = ablation[ablation["variant"] == variant].iloc[0]
        rows.append({"panel": "Figure3a", "label": label, "source_id": variant, "fraction": row["supported_fraction"], "ci_low": row["wilson_low"], "ci_high": row["wilson_high"], "supported": row["unique_supported_pathways"], "total": row["unique_significant_pathways"], "bh_p_vs_A0": EXPECTED_BH.get(variant, "baseline")})
    for _, row in resolution.sort_values("resolution").iterrows():
        rows.append({"panel": "Figure3b", "label": "r = {:.1f}".format(float(row["resolution"])), "source_id": "resolution_{}".format(row["resolution"]), "fraction": row["supported_fraction"], "ci_low": row["wilson_ci_low"], "ci_high": row["wilson_ci_high"], "supported": row["disease_supported_pathways"], "total": row["total_significant_pathways"], "bh_p_vs_A0": ""})
    a6 = ablation[ablation["variant"] == "A6_full_kmad"].iloc[0]
    nt = notext.iloc[0]
    rows.append({"panel": "Figure3c", "label": "Full STRING evidence", "source_id": "primary_full_text", "fraction": a6["supported_fraction"], "ci_low": a6["wilson_low"], "ci_high": a6["wilson_high"], "supported": a6["unique_supported_pathways"], "total": a6["unique_significant_pathways"], "bh_p_vs_A0": ""})
    rows.append({"panel": "Figure3c", "label": "No text-mining channel", "source_id": "string_no_text", "fraction": nt["supported_fraction"], "ci_low": nt["wilson_low"], "ci_high": nt["wilson_high"], "supported": nt["unique_supported_pathways"], "total": nt["unique_significant_pathways"], "bh_p_vs_A0": ""})
    metrics = dict(zip(partition["metric"], partition["value"].astype(float)))
    for label, value in [("Fixed 195-gene universe ARI", metrics["ARI_all_195"]), ("Fixed 195-gene universe NMI", metrics["NMI_all_195"]), ("Assigned in both ARI", metrics["ARI_common_assigned"]), ("Assigned in both NMI", metrics["NMI_common_assigned"]), ("Mean best-match module Jaccard", float(jaccard.iloc[0]["mean_bestmatch_jaccard"]))]:
        rows.append({"panel": "Figure3d", "label": label, "source_id": label, "fraction": value, "ci_low": "", "ci_high": "", "supported": "", "total": "", "bh_p_vs_A0": ""})
    plot_data = pd.DataFrame(rows)
    text = plot_data.to_csv(sep="\t", index=False)
    for banned in ("GAT_ON", "GAT_OFF", "0.747", "0.748", "0.752", "semantic propagation only"):
        if banned in text:
            raise SystemExit("Banned value/text in plot data: {}".format(banned))
    plot_data.to_csv(os.path.join(OUT_DIR, "figure3_separate_panels_plot_data.tsv"), sep="\t", index=False)

    with open(os.path.join(OUT_DIR, "figure3_separate_panels_provenance.txt"), "w") as f:
        f.write("Figure 3 separate panels provenance\n")
        f.write("Created: {}\\n\\n".format(dt.datetime.now().isoformat(timespec="seconds")))
        for path in [ABLATION_PATH, ABLATION_SIG_PATH, ABLATION_MANIFEST_PATH, RESOLUTION_PATH, NOTEXT_PATH, NOTEXT_MANIFEST_PATH, PARTITION_METRICS_PATH, JACCARD_PATH]:
            f.write("Input: {}\\n".format(path))
        f.write("Script: {}\\n".format(os.path.abspath(__file__)))
        f.write("Python: {}\\nmatplotlib: {}\\npandas: {}\\n\\n".format(platform.python_version(), matplotlib.__version__, pd.__version__))
        f.write("Validation checks:\\n")
        for name, ok, detail in checks:
            f.write("- {}: {}{}\\n".format(name, "YES" if ok else "NO", " ({})".format(detail) if detail else ""))
        f.write("\\nOutputs: Figure3a_component_configurations, Figure3b_resolution_sensitivity, Figure3c_string_textmining_sensitivity, Figure3d_partition_agreement PNG/SVG/PDF.\\n")


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    data = load_inputs()
    checks = validate(*data)
    ablation, sig, resolution, notext, partition, jaccard = data[:6]
    panel_a(ablation, sig)
    panel_b(resolution)
    panel_c(ablation, notext)
    panel_d(partition, jaccard)
    write_outputs(data, checks)
    print("Wrote separate Figure 3 panels to {}".format(OUT_DIR))


if __name__ == "__main__":
    main()
