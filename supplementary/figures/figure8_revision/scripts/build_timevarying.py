#!/usr/bin/env python3
"""PHASE 3 figure: Cell-cycle execution time-dependent characterization (supplementary)."""
from pathlib import Path
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np, pandas as pd

OUT = Path(__file__).resolve().parent.parent
T, F = OUT / "tables", OUT / "figures"
INK, MUTED, ACCENT, NEUT = "#1A1A1A", "#6E6E6E", "#78629A", "#4A4A4A"
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "DejaVu Sans"],
                     "font.size": 9, "axes.labelsize": 9, "axes.labelweight": "bold",
                     "xtick.labelsize": 8, "ytick.labelsize": 8, "pdf.fonttype": 42,
                     "ps.fonttype": 42, "svg.fonttype": "none", "mathtext.default": "regular"})

def p_fmt(p):
    if p >= .01: return "%.3f" % p
    e = int(np.floor(np.log10(p))); return r"%.1f $\times$ 10$^{%d}$" % (p / 10.0**e, e)

hrt = pd.read_csv(T / "figure8_cellcycle_HRt_curve.tsv", sep="\t", float_precision="round_trip")
tv = pd.read_csv(T / "figure8_cellcycle_timevarying.tsv", sep="\t", float_precision="round_trip")
ph = pd.read_csv(T / "figure8_ph_diagnostics.tsv", sep="\t", float_precision="round_trip")
cox = pd.read_csv(T / "figure8_multivariable_cox_all12.tsv", sep="\t", float_precision="round_trip")
cc = cox[cox.module == "Cell_cycle_execution_module"].iloc[0]
sph = float(ph.loc[ph.module == "Cell_cycle_execution_module", "module_PH_p"].iloc[0])
early = tv[tv.period == "0-3y"].iloc[0]; late = tv[tv.period == ">3y"].iloc[0]
inter = tv[tv.period == "interaction late vs early"].iloc[0]
logt = tv[tv.period == "log(time) interaction"].iloc[0]

fig, axes = plt.subplots(1, 2, figsize=(11.4, 4.9),
                         gridspec_kw={"width_ratios": [1.25, 1.0], "wspace": .30})
fig.subplots_adjust(top=.80)
ax = axes[0]
ax.axhline(1.0, color="#8A8A8A", lw=1.0, zorder=1)
ax.fill_between(hrt.time_years, hrt.CI_low, hrt.CI_high, color=ACCENT, alpha=.16, lw=0, zorder=2)
ax.plot(hrt.time_years, hrt.HR, color=ACCENT, lw=1.8, zorder=3)
ax.axhline(cc.HR_per_1SD, color=NEUT, ls="--", lw=1.0, zorder=2)
ax.text(hrt.time_years.max(), cc.HR_per_1SD, "  average Cox HR %.2f" % cc.HR_per_1SD,
        fontsize=7.2, color=NEUT, va="center")
ax.set_yscale("log"); ax.set_ylim(.45, 4.2)
ax.set_yticks([.5, .75, 1, 1.5, 2, 3, 4]); ax.set_yticklabels(["0.5","0.75","1","1.5","2","3","4"])
ax.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
ax.yaxis.set_minor_locator(matplotlib.ticker.NullLocator())
ax.set_xlabel("Time since diagnosis (years)"); ax.set_ylabel("HR per 1-SD (time-varying)")
for s in ("top","right"): ax.spines[s].set_visible(False)
for s in ("left","bottom"): ax.spines[s].set_color("#B0B0B0")
ax.tick_params(color="#B0B0B0", labelcolor=INK)
ax.set_title("Time-varying coefficient model (log-time interaction)", loc="left",
             fontsize=9.2, fontweight="bold", pad=8)

ax2 = axes[1]
rows = [("0-3 years", early), (">3 years", late)]
y = np.arange(2)[::-1]
ax2.axvline(1.0, color="#8A8A8A", lw=1.0, zorder=1)
for yi, (lbl, r) in zip(y, rows):
    ax2.plot([r.CI_low, r.CI_high], [yi, yi], color=ACCENT, lw=2.2, zorder=2)
    for cap in (r.CI_low, r.CI_high):
        ax2.plot([cap, cap], [yi-.12, yi+.12], color=ACCENT, lw=1.4, zorder=2)
    ax2.scatter([r.HR], [yi], s=52, color=ACCENT, edgecolor="white", lw=.7, zorder=3)
    ax2.text(2.55, yi, "%.2f (%.2f-%.2f)\n$\\mathit{P}$ = %s" % (r.HR, r.CI_low, r.CI_high, p_fmt(r.p_raw)),
             fontsize=7.4, va="center", color=INK, linespacing=1.4)
ax2.set_xscale("log"); ax2.set_xlim(.45, 2.5); ax2.set_ylim(-.75, 1.65)
ax2.set_xticks([.5,.75,1,1.5,2]); ax2.set_xticklabels(["0.5","0.75","1","1.5","2"])
ax2.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
ax2.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
ax2.set_yticks(y); ax2.set_yticklabels([r[0] for r in rows], fontsize=8.4)
ax2.set_xlabel("HR per 1-SD increase")
for s in ("top","right","left"): ax2.spines[s].set_visible(False)
ax2.spines["bottom"].set_color("#B0B0B0")
ax2.tick_params(axis="y", length=0); ax2.tick_params(axis="x", color="#B0B0B0", labelcolor=INK)
ax2.set_title("Piecewise Cox, prespecified 3-year split", loc="left", fontsize=9.2,
              fontweight="bold", pad=8)
ax2.text(0, -.30, "Late vs early interaction HR %.2f (%.2f-%.2f), $\\mathit{P}$ = %s\n"
                  "Schoenfeld PH test for the module score: $\\mathit{P}$ = %s\n"
                  "log(time) interaction test: $\\mathit{P}$ = %s"
         % (inter.HR, inter.CI_low, inter.CI_high, p_fmt(inter.p_raw), p_fmt(sph), p_fmt(logt.p_raw)),
         transform=ax2.transAxes, fontsize=7.2, color=MUTED, va="top", linespacing=1.6)
fig.text(.005, .99, "Cell-cycle execution: time dependence of the adjusted association",
         fontsize=10.5, fontweight="bold", va="top")
fig.text(.005, .935, "Same complete-case cohort as Figure 8a (n = %d, %d events); all models "
                     "adjusted for age, sex, stage and grade." % (cc.n, cc.events),
         fontsize=7.4, color=MUTED, va="top")
for ext, kw in (("pdf", {}), ("png", {"dpi": 600})):
    fig.savefig(F / ("figure8_cellcycle_timevarying." + ext), bbox_inches="tight",
                facecolor="white", **kw)
plt.close(fig)
print("Schoenfeld P=%.4g | log-time interaction P=%.4g | piecewise 0-3y HR=%.3f, >3y HR=%.3f, "
      "interaction P=%.4g" % (sph, logt.p_raw, early.HR, late.HR, inter.p_raw))
print("wrote figures/figure8_cellcycle_timevarying.{pdf,png}")
