#!/usr/bin/env python3
"""Generate manuscript-facing Figure 3 from frozen HCC component/sensitivity outputs."""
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
matplotlib.rcParams["svg.fonttype"] = "none"
matplotlib.rcParams["text.color"] = "#444444"
matplotlib.rcParams["axes.labelcolor"] = "#444444"
matplotlib.rcParams["xtick.color"] = "#444444"
matplotlib.rcParams["ytick.color"] = "#444444"
matplotlib.rcParams["axes.edgecolor"] = "#D8D8D8"
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.patches import Patch, Rectangle
import numpy as np
import pandas as pd


ROOT = PROJECT_ROOT + "/bib-kmad"
ABLATION_PATH = os.path.join(
    ROOT,
    "benchmark",
    "cirrhosis-hcc",
    "ablation",
    "ablation_A0_A6_C_reference_HCC.tsv",
)
ABLATION_SIG_PATH = os.path.join(
    ROOT,
    "benchmark",
    "cirrhosis-hcc",
    "ablation",
    "corepeel_ablation_significance_C.tsv",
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
    ROOT,
    "benchmark",
    "direct_reference",
    "string_notext_reference_C_evaluator_only",
    "manifest.json",
)
PARTITION_METRICS_PATH = os.path.join(
    ROOT,
    "benchmark-dataset",
    "string_notext_sensitivity",
    "full_vs_notext_partition_metrics.tsv",
)
JACCARD_PATH = os.path.join(
    ROOT,
    "benchmark-dataset",
    "string_notext_sensitivity",
    "full_vs_notext_module_jaccard_summary.tsv",
)
OUT_DIR = os.path.join(ROOT, "results", "figure3_component_sensitivity_final")
SCRIPT_PATH = os.path.abspath(__file__)

VARIANT_ORDER = [
    "A0_original_ppi_leiden",
    "A1_node_priority_only",
    "A2_topology_only_dewr",
    "A3_semantic_prior_only",
    "A4_topology_semantic_no_propagation",
    "A5_semantic_propagation_only",
    "A6_full_kmad",
]
VARIANT_LABELS = {
    "A0_original_ppi_leiden": "A0 PPI-Leiden",
    "A1_node_priority_only": "A1 Node priority",
    "A2_topology_only_dewr": "A2 Topology-only",
    "A3_semantic_prior_only": "A3 Semantic-prior-only",
    "A4_topology_semantic_no_propagation": "A4 Topology + semantic",
    "A5_semantic_propagation_only": "A5 Semantic-final-only",
    "A6_full_kmad": "A6 Complete frozen workflow",
}
VARIANT_COLORS = {
    "A0_original_ppi_leiden": "#8FB9A8",
    "A1_node_priority_only": "#B8B08D",
    "A2_topology_only_dewr": "#D7A27C",
    "A3_semantic_prior_only": "#A7BFA5",
    "A4_topology_semantic_no_propagation": "#C98DA7",
    "A5_semantic_propagation_only": "#B79AC8",
    "A6_full_kmad": "#6E8FA3",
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
EXPECTED_SIG = {
    "A1": (0.4256, 0.4256),
    "A2": (0.1398, 0.2097),
    "A3": (0.2121, 0.2545),
    "A4": (0.0772, 0.2097),
    "A5": (0.1150, 0.2097),
    "A6": (0.1090, 0.2097),
}
EXPECTED_RESOLUTION = {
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
    with open(ABLATION_MANIFEST_PATH, "r") as handle:
        ablation_manifest = json.load(handle)
    with open(NOTEXT_MANIFEST_PATH, "r") as handle:
        notext_manifest = json.load(handle)
    return ablation, sig, resolution, notext, partition, jaccard, ablation_manifest, notext_manifest


def add_check(checks, name, ok, detail=""):
    checks.append((name, bool(ok), detail))
    if not ok:
        raise SystemExit("Validation failed: {} ({})".format(name, detail))


def validate(ablation, sig, resolution, notext, partition, jaccard, ablation_manifest, notext_manifest):
    checks = []
    for variant, expected in EXPECTED_ABLATION.items():
        rows = ablation[ablation["variant"] == variant]
        add_check(checks, "ablation row {}".format(variant), len(rows) == 1, "{} rows".format(len(rows)))
        row = rows.iloc[0]
        observed = (
            int(row["unique_supported_pathways"]),
            int(row["unique_significant_pathways"]),
            float(row["supported_fraction"]),
            float(row["wilson_low"]),
            float(row["wilson_high"]),
        )
        add_check(
            checks,
            "ablation values {}".format(variant),
            all(abs(a - b) < 5e-5 for a, b in zip(observed, expected)),
            "{}".format(observed),
        )

    a4 = ablation[ablation["variant"] == "A4_topology_semantic_no_propagation"].iloc[0]
    add_check(
        checks,
        "A4 has highest point estimate = 0.4357",
        float(a4["supported_fraction"]) == float(ablation["supported_fraction"].max())
        and abs(float(a4["supported_fraction"]) - 0.4357) < 5e-5,
        "max={}".format(ablation["supported_fraction"].max()),
    )
    a6 = ablation[ablation["variant"] == "A6_full_kmad"].iloc[0]
    add_check(
        checks,
        "A6 = 102/237 = 0.4304",
        int(a6["unique_supported_pathways"]) == 102
        and int(a6["unique_significant_pathways"]) == 237
        and abs(float(a6["supported_fraction"]) - 0.4304) < 5e-5,
        "{}/{} {}".format(
            a6["unique_supported_pathways"],
            a6["unique_significant_pathways"],
            a6["supported_fraction"],
        ),
    )
    add_check(
        checks,
        "no A1-A6 vs A0 BH-adjusted comparison <0.05",
        not (sig["FDR"].astype(float) < 0.05).any(),
        "min FDR={}".format(sig["FDR"].astype(float).min()),
    )
    for key, expected in EXPECTED_SIG.items():
        rows = sig[sig["comparison"].str.contains(key + " ", regex=False)]
        add_check(checks, "significance row {}".format(key), len(rows) == 1, "{} rows".format(len(rows)))
        row = rows.iloc[0]
        add_check(
            checks,
            "significance values {}".format(key),
            abs(float(row["p_fisher"]) - expected[0]) < 5e-5
            and abs(float(row["FDR"]) - expected[1]) < 5e-5,
            "p={} FDR={}".format(row["p_fisher"], row["FDR"]),
        )

    for res, expected in EXPECTED_RESOLUTION.items():
        rows = resolution[resolution["resolution"].astype(float) == res]
        add_check(checks, "resolution row {}".format(res), len(rows) == 1, "{} rows".format(len(rows)))
        row = rows.iloc[0]
        observed = (
            int(row["disease_supported_pathways"]),
            int(row["total_significant_pathways"]),
            float(row["supported_fraction"]),
            float(row["wilson_ci_low"]),
            float(row["wilson_ci_high"]),
        )
        add_check(
            checks,
            "resolution values {}".format(res),
            all(abs(a - b) < 5e-5 for a, b in zip(observed, expected)),
            "{}".format(observed),
        )
    r15 = resolution[resolution["resolution"].astype(float) == 1.5].iloc[0]
    add_check(
        checks,
        "resolution 1.5 is not the highest point estimate",
        float(r15["supported_fraction"]) < float(resolution["supported_fraction"].max()),
        "r1.5={} max={}".format(r15["supported_fraction"], resolution["supported_fraction"].max()),
    )

    a5 = ablation[ablation["variant"] == "A5_semantic_propagation_only"].iloc[0]
    add_check(
        checks,
        "A5 uses 9-module Semantic-final-only partition",
        int(a5["modules"]) == 9,
        "modules={}".format(a5["modules"]),
    )
    dewr_path = ablation_manifest["input_files"]["dewr_edges"]
    add_check(
        checks,
        "A5 ablation source is frozen main DEWR, not GAT_ON",
        "GAT_ON" not in dewr_path and "GAT" not in dewr_path,
        dewr_path,
    )

    ntx = notext.iloc[0]
    add_check(
        checks,
        "no-text = 124/306 = 0.4052287582",
        int(ntx["unique_supported_pathways"]) == 124
        and int(ntx["unique_significant_pathways"]) == 306
        and abs(float(ntx["supported_fraction"]) - 0.4052287582) < 5e-10,
        "{}/{} {}".format(
            ntx["unique_supported_pathways"],
            ntx["unique_significant_pathways"],
            ntx["supported_fraction"],
        ),
    )
    add_check(
        checks,
        "no-text final Reference C evaluator-only output",
        notext_manifest.get("no_upstream_rerun") is True
        and notext_manifest.get("historical_opentarget_notext_values_excluded") is True,
        "no_upstream_rerun={} historical_excluded={}".format(
            notext_manifest.get("no_upstream_rerun"),
            notext_manifest.get("historical_opentarget_notext_values_excluded"),
        ),
    )

    metric_map = dict(zip(partition["metric"], partition["value"].astype(float)))
    add_check(
        checks,
        "fixed-universe ARI = 0.2614, not 0.636",
        abs(metric_map["ARI_all_195"] - 0.2614339374) < 5e-10,
        "{}".format(metric_map["ARI_all_195"]),
    )
    add_check(
        checks,
        "shared-assigned ARI = 0.6355",
        abs(metric_map["ARI_common_assigned"] - 0.6355123998) < 5e-10,
        "{}".format(metric_map["ARI_common_assigned"]),
    )
    add_check(
        checks,
        "fixed-universe NMI = 0.5848",
        abs(metric_map["NMI_all_195"] - 0.5848032090) < 5e-10,
        "{}".format(metric_map["NMI_all_195"]),
    )
    add_check(
        checks,
        "shared-assigned NMI = 0.7839",
        abs(metric_map["NMI_common_assigned"] - 0.7838886025) < 5e-10,
        "{}".format(metric_map["NMI_common_assigned"]),
    )
    add_check(
        checks,
        "mean best-match module Jaccard = 0.3960",
        abs(float(jaccard.iloc[0]["mean_bestmatch_jaccard"]) - 0.3960060216) < 5e-10,
        "{}".format(jaccard.iloc[0]["mean_bestmatch_jaccard"]),
    )
    return checks


def make_plot_data(ablation, sig, resolution, notext, partition, jaccard):
    rows = []
    fdr_by_variant = {"A0_original_ppi_leiden": ""}
    p_by_variant = {"A0_original_ppi_leiden": ""}
    for _, row in sig.iterrows():
        for variant in VARIANT_ORDER[1:]:
            short = variant.split("_")[0]
            if short + " " in row["comparison"]:
                p_by_variant[variant] = row["p_fisher"]
                fdr_by_variant[variant] = row["FDR"]
    for variant in VARIANT_ORDER:
        row = ablation[ablation["variant"] == variant].iloc[0]
        rows.append(
            {
                "panel": "a",
                "source_id": variant,
                "display_label": VARIANT_LABELS[variant],
                "supported": int(row["unique_supported_pathways"]),
                "total": int(row["unique_significant_pathways"]),
                "fraction": float(row["supported_fraction"]),
                "ci_low": float(row["wilson_low"]),
                "ci_high": float(row["wilson_high"]),
                "fisher_p_vs_A0": p_by_variant.get(variant, ""),
                "bh_p_vs_A0": fdr_by_variant.get(variant, ""),
                "group": "component",
            }
        )
    for _, row in resolution.sort_values("resolution").iterrows():
        rows.append(
            {
                "panel": "b",
                "source_id": "resolution_{}".format(row["resolution"]),
                "display_label": "r={:.1f}".format(float(row["resolution"])),
                "supported": int(row["disease_supported_pathways"]),
                "total": int(row["total_significant_pathways"]),
                "fraction": float(row["supported_fraction"]),
                "ci_low": float(row["wilson_ci_low"]),
                "ci_high": float(row["wilson_ci_high"]),
                "fisher_p_vs_A0": "",
                "bh_p_vs_A0": "",
                "group": "resolution",
            }
        )
    a6 = ablation[ablation["variant"] == "A6_full_kmad"].iloc[0]
    rows.append(
        {
            "panel": "c",
            "source_id": "primary_full_text",
            "display_label": "Primary full-text",
            "supported": int(a6["unique_supported_pathways"]),
            "total": int(a6["unique_significant_pathways"]),
            "fraction": float(a6["supported_fraction"]),
            "ci_low": float(a6["wilson_low"]),
            "ci_high": float(a6["wilson_high"]),
            "fisher_p_vs_A0": "",
            "bh_p_vs_A0": "",
            "group": "text_mining",
        }
    )
    ntx = notext.iloc[0]
    rows.append(
        {
            "panel": "c",
            "source_id": "string_no_text",
            "display_label": "STRING no-text",
            "supported": int(ntx["unique_supported_pathways"]),
            "total": int(ntx["unique_significant_pathways"]),
            "fraction": float(ntx["supported_fraction"]),
            "ci_low": float(ntx["wilson_low"]),
            "ci_high": float(ntx["wilson_high"]),
            "fisher_p_vs_A0": "",
            "bh_p_vs_A0": "",
            "group": "text_mining",
        }
    )
    metric_map = dict(zip(partition["metric"], partition["value"].astype(float)))
    similarity = [
        ("Fixed universe", "ARI", metric_map["ARI_all_195"]),
        ("Fixed universe", "NMI", metric_map["NMI_all_195"]),
        ("Shared assigned genes", "ARI", metric_map["ARI_common_assigned"]),
        ("Shared assigned genes", "NMI", metric_map["NMI_common_assigned"]),
        ("Module matching", "Mean best-match Jaccard", float(jaccard.iloc[0]["mean_bestmatch_jaccard"])),
    ]
    for group, label, value in similarity:
        rows.append(
            {
                "panel": "d",
                "source_id": label,
                "display_label": label,
                "supported": "",
                "total": "",
                "fraction": value,
                "ci_low": "",
                "ci_high": "",
                "fisher_p_vs_A0": "",
                "bh_p_vs_A0": "",
                "group": group,
            }
        )
    out = pd.DataFrame(rows)
    text = out.to_csv(sep="\t", index=False)
    for banned in ("GAT", "0.748", "0.752", "0.747"):
        if banned in text:
            raise SystemExit("Banned term/value appears in plot data: {}".format(banned))
    return out


def plot_figure(plot_data):
    fig = plt.figure(figsize=(14.5, 9.0), facecolor="white")
    gs = fig.add_gridspec(2, 2, height_ratios=[1.22, 1.0], width_ratios=[1.15, 1.0], hspace=0.36, wspace=0.28)
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, 0])
    ax_d = fig.add_subplot(gs[1, 1])

    for ax in (ax_a, ax_b, ax_c, ax_d):
        ax.set_facecolor("white")
        ax.grid(axis="x", color="#d9d9d9", linewidth=0.6)
        ax.set_axisbelow(True)
        for spine in ("top", "right"):
            ax.spines[spine].set_visible(False)

    # Panel a
    a = plot_data[plot_data["panel"] == "a"].copy()
    y = np.arange(len(a))
    for idx, (_, row) in enumerate(a.iterrows()):
        color = VARIANT_COLORS[row["source_id"]]
        lw = 1.6 if row["source_id"] in ("A0_original_ppi_leiden", "A6_full_kmad") else 1.1
        marker = "D" if row["source_id"] == "A6_full_kmad" else "o"
        ax_a.errorbar(
            row["fraction"],
            idx,
            xerr=[[row["fraction"] - row["ci_low"]], [row["ci_high"] - row["fraction"]]],
            fmt=marker,
            color=color,
            ecolor=color,
            markersize=7.5 if row["source_id"] in ("A0_original_ppi_leiden", "A6_full_kmad") else 6,
            markeredgecolor="#FFFFFF",
            elinewidth=lw,
            capsize=3.2,
            capthick=lw,
            zorder=3,
        )
        ax_a.text(
            row["ci_high"] + 0.008,
            idx,
            "{:.3f} ({}/{})".format(row["fraction"], int(row["supported"]), int(row["total"])),
            va="center",
            ha="left",
            fontsize=8.2,
            color="#444444",
            fontweight="bold" if row["source_id"] in ("A0_original_ppi_leiden", "A6_full_kmad") else "normal",
        )
        bh = row["bh_p_vs_A0"]
        bh_text = "BH P={:.3g}".format(float(bh)) if bh != "" else "baseline"
        ax_a.text(0.555, idx, bh_text, va="center", ha="left", fontsize=7.6, color="#444444")
    ax_a.set_yticks(y)
    ax_a.set_yticklabels(a["display_label"].tolist(), fontsize=9)
    ax_a.set_ylim(len(a) - 0.35, -0.65)
    ax_a.set_xlim(0, 0.64)
    ax_a.set_xlabel("Supported-pathway fraction", fontsize=10)
    ax_a.set_title("a  Component configurations (A0-A6)", loc="left", fontsize=12, fontweight="bold")
    ax_a.text(0.555, -0.45, "vs A0", fontsize=8, fontweight="bold", ha="left", va="center")

    # Panel b
    b = plot_data[plot_data["panel"] == "b"].copy()
    x = np.arange(len(b))
    for idx, (_, row) in enumerate(b.iterrows()):
        color = "#6E8FA3" if row["display_label"] == "r=1.5" else "#B8B08D"
        ax_b.errorbar(
            idx,
            row["fraction"],
            yerr=[[row["fraction"] - row["ci_low"]], [row["ci_high"] - row["fraction"]]],
            fmt="o",
            color=color,
            ecolor=color,
            capsize=3.2,
            capthick=1.7,
            elinewidth=1.7,
            markersize=7.8 if row["display_label"] == "r=1.5" else 6.8,
            markeredgecolor="#FFFFFF",
            zorder=3,
        )
        ax_b.text(idx, row["ci_high"] + 0.012, "{:.3f} ({}/{})".format(row["fraction"], int(row["supported"]), int(row["total"])), ha="center", fontsize=8, color="#444444")
        if row["display_label"] == "r=1.5":
            ax_b.annotate(
                "Primary setting",
                xy=(idx, row["fraction"]),
                xytext=(idx + 0.18, row["fraction"] + 0.045),
                arrowprops=dict(arrowstyle="-", color="#555555", linewidth=0.8),
                fontsize=8,
                ha="left",
            )
    ax_b.set_xticks(x)
    ax_b.set_xticklabels(b["display_label"].tolist(), fontsize=9)
    ax_b.set_ylim(0.30, 0.54)
    ax_b.set_ylabel("Supported-pathway fraction", fontsize=10)
    ax_b.set_title("b  Resolution sensitivity", loc="left", fontsize=12, fontweight="bold")

    # Panel c
    c = plot_data[plot_data["panel"] == "c"].copy()
    y2 = np.arange(len(c))
    colors = ["#6E8FA3", "#D7A27C"]
    for idx, (_, row) in enumerate(c.iterrows()):
        ax_c.errorbar(
            row["fraction"],
            idx,
            xerr=[[row["fraction"] - row["ci_low"]], [row["ci_high"] - row["fraction"]]],
            fmt="D" if row["source_id"] == "primary_full_text" else "o",
            color=colors[idx],
            ecolor=colors[idx],
            capsize=3,
            markersize=7,
            elinewidth=1.2,
            markeredgecolor="#FFFFFF",
        )
        ax_c.text(row["ci_high"] + 0.008, idx, "{:.3f} ({}/{})".format(row["fraction"], int(row["supported"]), int(row["total"])), va="center", fontsize=8.2, color="#444444")
    delta = c[c["source_id"] == "string_no_text"].iloc[0]["fraction"] - c[c["source_id"] == "primary_full_text"].iloc[0]["fraction"]
    ax_c.set_yticks(y2)
    ax_c.set_yticklabels(["Full STRING evidence", "No text-mining channel"], fontsize=9)
    ax_c.set_ylim(len(c) - 0.35, -0.65)
    ax_c.set_xlim(0, 0.52)
    ax_c.set_xlabel("Supported-pathway fraction", fontsize=10)
    ax_c.set_title("c  STRING text-mining channel sensitivity", loc="left", fontsize=12, fontweight="bold")
    ax_c.text(0.02, 0.93, "Delta fraction = {:.3f}".format(delta), transform=ax_c.transAxes, fontsize=9)

    # Panel d
    d = plot_data[plot_data["panel"] == "d"].copy()
    ax_d.grid(False)
    ax_d.set_title("d  Partition agreement", loc="left", fontsize=12, fontweight="bold")
    tile_rows = ["Fixed 195-gene universe", "Assigned in both"]
    tile_cols = ["ARI", "NMI"]
    value_lookup = {
        ("Fixed 195-gene universe", "ARI"): float(d[(d["group"] == "Fixed universe") & (d["display_label"] == "ARI")].iloc[0]["fraction"]),
        ("Fixed 195-gene universe", "NMI"): float(d[(d["group"] == "Fixed universe") & (d["display_label"] == "NMI")].iloc[0]["fraction"]),
        ("Assigned in both", "ARI"): float(d[(d["group"] == "Shared assigned genes") & (d["display_label"] == "ARI")].iloc[0]["fraction"]),
        ("Assigned in both", "NMI"): float(d[(d["group"] == "Shared assigned genes") & (d["display_label"] == "NMI")].iloc[0]["fraction"]),
    }
    jaccard_value = float(d[d["display_label"] == "Mean best-match Jaccard"].iloc[0]["fraction"])
    fills = {"ARI": "#DCE8EF", "NMI": "#E7DED1"}
    for i, row_label in enumerate(tile_rows):
        for j, col_label in enumerate(tile_cols):
            value = value_lookup[(row_label, col_label)]
            rect = Rectangle((j, i), 1, 1, facecolor=fills[col_label], edgecolor="#FFFFFF", linewidth=2.0)
            ax_d.add_patch(rect)
            ax_d.text(j + 0.5, i + 0.50, "{:.3f}".format(value), ha="center", va="center", fontsize=16, fontweight="bold", color="#444444")
    ax_d.set_xlim(-0.08, 2.08)
    ax_d.set_ylim(3.15, -0.38)
    ax_d.set_xticks([0.5, 1.5])
    ax_d.set_xticklabels(tile_cols, fontsize=9.5, color="#444444", fontweight="bold")
    ax_d.xaxis.tick_top()
    ax_d.tick_params(axis="x", length=0, pad=5)
    ax_d.set_yticks([0.5, 1.5])
    ax_d.set_yticklabels(tile_rows, fontsize=9, color="#444444")
    ax_d.tick_params(axis="y", length=0)
    ax_d.add_patch(Rectangle((0.0, 2.33), 2.0, 0.52, facecolor="#F7F7F5", edgecolor="#D8D8D8", linewidth=1.0))
    ax_d.text(1.0, 2.59, "Mean best-match module Jaccard = {:.3f}".format(jaccard_value), ha="center", va="center", fontsize=10, color="#444444", fontweight="bold")
    for spine in ax_d.spines.values():
        spine.set_visible(False)

    fig.suptitle("Figure 3. Component analyses and robustness sensitivity in HCC", x=0.02, y=0.985, ha="left", fontsize=13, fontweight="bold", color="#444444")
    fig.subplots_adjust(left=0.16, right=0.98, top=0.91, bottom=0.09)
    return fig


def write_provenance(checks, figure_size):
    lines = [
        "Figure 3 component/sensitivity final provenance",
        "Created: {}".format(_dt.datetime.now().isoformat(timespec="seconds")),
        "",
        "Input files:",
        "- A0-A6: {}".format(ABLATION_PATH),
        "- A0-A6 significance: {}".format(ABLATION_SIG_PATH),
        "- A0-A6 provenance/config: {}".format(ABLATION_MANIFEST_PATH),
        "- Resolution sensitivity: {}".format(RESOLUTION_PATH),
        "- No-text pathway recovery: {}".format(NOTEXT_PATH),
        "- No-text provenance: {}".format(NOTEXT_MANIFEST_PATH),
        "- Partition metrics: {}".format(PARTITION_METRICS_PATH),
        "- Module Jaccard: {}".format(JACCARD_PATH),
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
        "Figure exclusions:",
        "- trained-GAT sensitivity is not included",
        "- A5 is labeled Semantic-final-only",
        "- no GAT_ON/GAT_OFF panel is present",
        "",
        "Validation checks:",
    ]
    for name, ok, detail in checks:
        suffix = "YES" if ok else "NO"
        lines.append("- {}: {}{}".format(name, suffix, " ({})".format(detail) if detail else ""))
    lines.extend(
        [
            "",
            "Exported figure dimensions:",
            "- {:.2f} x {:.2f} inches".format(figure_size[0], figure_size[1]),
            "- PNG dpi: 600",
            "",
            "Generated outputs:",
            "- figure3_component_sensitivity_final.png",
            "- figure3_component_sensitivity_final.pdf",
            "- figure3_component_sensitivity_final.svg",
            "- figure3_plot_data.tsv",
            "- figure3_provenance.txt",
        ]
    )
    with open(os.path.join(OUT_DIR, "figure3_provenance.txt"), "w") as handle:
        handle.write("\n".join(lines) + "\n")


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    ablation, sig, resolution, notext, partition, jaccard, ablation_manifest, notext_manifest = load_inputs()
    checks = validate(ablation, sig, resolution, notext, partition, jaccard, ablation_manifest, notext_manifest)
    plot_data = make_plot_data(ablation, sig, resolution, notext, partition, jaccard)
    plot_data.to_csv(os.path.join(OUT_DIR, "figure3_plot_data.tsv"), sep="\t", index=False)

    fig = plot_figure(plot_data)
    fig.savefig(os.path.join(OUT_DIR, "figure3_component_sensitivity_final.png"), dpi=600)
    fig.savefig(os.path.join(OUT_DIR, "figure3_component_sensitivity_final.pdf"))
    fig.savefig(os.path.join(OUT_DIR, "figure3_component_sensitivity_final.svg"))
    write_provenance(checks, fig.get_size_inches())
    plt.close(fig)
    print("Wrote Figure 3 outputs to {}".format(OUT_DIR))


if __name__ == "__main__":
    main()
