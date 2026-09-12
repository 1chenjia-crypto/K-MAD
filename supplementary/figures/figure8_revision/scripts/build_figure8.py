#!/usr/bin/env python3
"""PHASE 4/5/7: Figure 8a (adjusted Cox forest, all 12 modules), Figure 8b (Cell-cycle
execution KM) and the combined main figure. Plotting only — every value is read from the
tables written by scripts/phase2_cox.R, which reproduce the frozen analysis to ~1e-15.
"""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.transforms as mtransforms
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parent.parent
T, F = OUT / "tables", OUT / "figures"
F.mkdir(exist_ok=True)

LABEL = {"Cell_cycle_execution_module": "Cell-cycle execution",
         "checkpoint_brake_module": "Checkpoint regulation",
         "Chemokine_recruitment_module": "Chemokine recruitment",
         "Stress_responsive_transcription_module": "Stress-responsive transcription",
         "ECM_fibrosis_invasion_module": "ECM/fibrosis/invasion",
         "Oncofetal_MET_module": "Epithelial/ductular marker",
         "GH_IGF_JAK_STAT_signaling_module": "GH-IGF/JAK-STAT signaling",
         "CYP_detoxification_module": "CYP/xenobiotic detoxification",
         "Amino_acid_metabolism_module": "Amino acid/one-carbon metab.",
         "Lipoprotein_cholesterol_module": "Lipoprotein/cholesterol remodeling",
         "Bile_acid_sterol_transport_module": "Bile acid/sterol transport",
         "Glycerolipid_module": "Glycerolipid/monoacylglycerol metab."}
# biological grouping, identical scheme to Figures 6 and 7; never ordered by P
BIO = ["Cell_cycle_execution_module", "checkpoint_brake_module",
       "Chemokine_recruitment_module", "Stress_responsive_transcription_module",
       "ECM_fibrosis_invasion_module", "Oncofetal_MET_module",
       "GH_IGF_JAK_STAT_signaling_module",
       "CYP_detoxification_module", "Amino_acid_metabolism_module",
       "Lipoprotein_cholesterol_module", "Bile_acid_sterol_transport_module",
       "Glycerolipid_module"]

INK, MUTED = "#1A1A1A", "#6E6E6E"
NEUTRAL = "#4A4A4A"          # all module estimates
ACCENT = "#78629A"           # BH-adjusted P < 0.05 only; carries no risk/protective meaning
LOW, HIGH = "#6D9EC6", "#E08163"

plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "DejaVu Sans"],
    "font.size": 9, "axes.labelsize": 9, "axes.labelweight": "bold",
    "xtick.labelsize": 8, "ytick.labelsize": 8,
    "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
    "mathtext.default": "regular",
})


def p_fmt(p):
    if p >= 0.01:
        return "%.3f" % p
    e = int(np.floor(np.log10(p)))
    return r"%.1f $\times$ 10$^{%d}$" % (p / 10.0 ** e, e)


def panel_a(ax):
    d = pd.read_csv(T / "figure8_multivariable_cox_all12.tsv", sep="\t",
                    float_precision="round_trip").set_index("module")
    n, ev = int(d.n.iloc[0]), int(d.events.iloc[0])
    y = np.arange(12)[::-1]
    ax.axvline(1.0, color="#8A8A8A", lw=1.0, zorder=1)
    for yi, m in zip(y, BIO):
        r = d.loc[m]
        sig = r.p_BH < 0.05
        c = ACCENT if sig else NEUTRAL
        ax.plot([r.CI_low, r.CI_high], [yi, yi], color=c, lw=2.0,
                solid_capstyle="butt", zorder=2)
        for cap in (r.CI_low, r.CI_high):
            ax.plot([cap, cap], [yi - .17, yi + .17], color=c, lw=1.4, zorder=2)
        ax.scatter([r.HR_per_1SD], [yi], s=52 if sig else 40, color=c,
                   edgecolor="white", linewidth=.7, zorder=3)
    ax.set_xscale("log")
    ax.set_xlim(0.58, 2.05)
    ax.set_ylim(-.8, 11.7)
    ticks = [0.6, 0.8, 1.0, 1.25, 1.6, 2.0]
    ax.set_xticks(ticks)
    ax.set_xticklabels(["%g" % t for t in ticks])
    ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    ax.set_yticks(y)
    ax.set_yticklabels([LABEL[m] for m in BIO], fontsize=7.8)
    for lb, m in zip(ax.get_yticklabels(), BIO):
        if d.loc[m, "p_BH"] < 0.05:
            lb.set_fontweight("bold")
    ax.set_xlabel("Hazard ratio per 1-SD increase in module-expression score", fontsize=8.4)
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.spines["bottom"].set_color("#B0B0B0")
    ax.tick_params(axis="y", length=0)
    ax.tick_params(axis="x", color="#B0B0B0", labelcolor=INK)

    tr = mtransforms.blended_transform_factory(ax.transAxes, ax.transData)
    XH, XP = 1.035, 1.265
    ax.text(XH, 11.35, "HR (95% CI)", transform=tr, fontsize=7.6, fontweight="bold",
            ha="left", va="center", color=INK)
    ax.text(XP, 11.35, "BH-adjusted $\\mathit{P}$", transform=tr, fontsize=7.6,
            fontweight="bold", ha="left", va="center", color=INK)
    for yi, m in zip(y, BIO):
        r = d.loc[m]
        ax.text(XH, yi, "%.2f (%.2f-%.2f)" % (r.HR_per_1SD, r.CI_low, r.CI_high),
                transform=tr, fontsize=7.4, ha="left", va="center", color=INK)
        ax.text(XP, yi, p_fmt(r.p_BH), transform=tr, fontsize=7.4, ha="left",
                va="center", color=ACCENT if r.p_BH < 0.05 else MUTED)
    ax.text(0, -.155, "Separate Cox models were fitted for each module and adjusted for age, "
                      "sex, tumour stage and histological grade.\nHRs represent a 1-SD increase "
                      "in module-expression score.   n = %d patients; %d events." % (n, ev),
            transform=ax.transAxes, fontsize=7.0, color=MUTED, va="top", linespacing=1.5)
    return n, ev


def panel_b(ax, ax_risk):
    km = pd.read_csv(T / "figure8_km_curve_points.tsv", sep="\t", float_precision="round_trip")
    ar = pd.read_csv(T / "figure8_km_at_risk.tsv", sep="\t", float_precision="round_trip")
    s = pd.read_csv(T / "figure8_km_summary.tsv", sep="\t", float_precision="round_trip").iloc[0]
    XMAX = 10.0
    for g, c in (("Low", LOW), ("High", HIGH)):
        k = km[km.strata == g].sort_values("time")
        t = np.concatenate([[0], k.time.values]) / 365.25
        sv = np.concatenate([[1.0], k.surv.values])
        lo = np.concatenate([[1.0], k.lower.values])
        hi = np.concatenate([[1.0], k.upper.values])
        ax.step(t, sv, where="post", color=c, lw=1.6, zorder=3,
                label="%s (n = %d)" % (g, s["n_low"] if g == "Low" else s["n_high"]))
        ax.fill_between(t, lo, hi, step="post", color=c, alpha=.13, lw=0, zorder=1)
        cen = k[k["n.censor"] > 0]
        ax.scatter(cen.time.values / 365.25, cen.surv.values, marker="|", s=16, color=c,
                   lw=.8, zorder=4, label="_nolegend_")
    ax.set_xlim(0, XMAX)
    ax.set_ylim(0, 1.02)
    ax.set_xlabel("Time since diagnosis (years)", fontsize=8.4)
    ax.set_ylabel("Overall survival probability", fontsize=8.4)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    for sp in ("left", "bottom"):
        ax.spines[sp].set_color("#B0B0B0")
    ax.tick_params(color="#B0B0B0", labelcolor=INK)
    ax.grid(axis="y", color="#EFEFEF", lw=.5)
    ax.set_axisbelow(True)
    ax.legend(frameon=False, fontsize=7.6, loc="upper right", title="Cell-cycle execution\nscore",
              title_fontsize=7.6, handlelength=1.5)
    ax.text(.02, .06, "Log-rank $\\mathit{P}$ = %s" % p_fmt(float(s.logrank_p)),
            transform=ax.transAxes, fontsize=8.0, color=INK)
    ax.text(.02, .005, "unadjusted, fixed median split", transform=ax.transAxes,
            fontsize=6.9, color=MUTED)

    ax_risk.set_xlim(0, XMAX)
    ax_risk.set_ylim(-.6, 1.6)
    ax_risk.axis("off")
    ax_risk.text(-.005, 1.55, "Number at risk", transform=ax_risk.transAxes,
                 fontsize=7.2, fontweight="bold", color=INK, ha="left", va="top")
    for i, (g, c) in enumerate((("Low", LOW), ("High", HIGH))):
        yy = .75 - i * .75
        ax_risk.text(-.13, yy, g, transform=mtransforms.blended_transform_factory(
            ax_risk.transAxes, ax_risk.transData), fontsize=7.2, color=c,
            ha="left", va="center", fontweight="bold")
        sub = ar[ar.strata == g]
        for _, r in sub.iterrows():
            if r.time / 365.25 <= XMAX + 1e-9:
                ax_risk.text(r.time / 365.25, yy, "%d" % r["n.risk"], fontsize=7.0,
                             ha="center", va="center", color=INK)
    return s


def main():
    # ---- standalone panel a
    fig, ax = plt.subplots(figsize=(8.4, 5.0))
    n, ev = panel_a(ax)
    fig.text(.005, .995, "a", fontsize=14, fontweight="bold", va="top")
    for ext, kw in (("pdf", {}), ("svg", {}), ("png", {"dpi": 600})):
        fig.savefig(F / ("Figure8a_multivariable_Cox_forest." + ext), bbox_inches="tight",
                    facecolor="white", **kw)
    plt.close(fig)

    # ---- standalone panel b
    fig = plt.figure(figsize=(6.0, 5.4))
    gs = fig.add_gridspec(2, 1, height_ratios=[4.2, 1.0], hspace=.34,
                          left=.13, right=.97, top=.94, bottom=.10)
    s = panel_b(fig.add_subplot(gs[0]), fig.add_subplot(gs[1]))
    fig.text(.005, .995, "b", fontsize=14, fontweight="bold", va="top")
    for ext, kw in (("pdf", {}), ("svg", {}), ("png", {"dpi": 600})):
        fig.savefig(F / ("Figure8b_cellcycle_KM." + ext), bbox_inches="tight",
                    facecolor="white", **kw)
    plt.close(fig)

    # ---- combined main figure
    fig = plt.figure(figsize=(15.6, 5.6), facecolor="white")
    gs = fig.add_gridspec(2, 2, width_ratios=[1.30, 1.0], height_ratios=[4.2, 1.0],
                          wspace=.98, hspace=.34, left=.055, right=.985, top=.92, bottom=.145)
    axa = fig.add_subplot(gs[:, 0])
    panel_a(axa)
    panel_b(fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[1, 1]))
    fig.text(.005, .985, "a", fontsize=14, fontweight="bold", va="top")
    fig.text(.612, .985, "b", fontsize=14, fontweight="bold", va="top")
    for ext, kw in (("pdf", {}), ("png", {"dpi": 600})):
        fig.savefig(F / ("Figure8_main." + ext), bbox_inches="tight", facecolor="white", **kw)
    plt.close(fig)

    print("cohort n = %d, events = %d" % (n, ev))
    print("KM: Low n = %d, High n = %d, log-rank P = %.4g"
          % (s.n_low, s.n_high, s.logrank_p))
    print("wrote Figure8a_*, Figure8b_* and Figure8_main.*")


if __name__ == "__main__":
    main()
