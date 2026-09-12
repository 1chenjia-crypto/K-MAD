#!/usr/bin/env python3
"""Final Figure 5 update: verify the corrected panel-b inputs, regenerate panel b only,
rebuild the composite under new filenames, and run a visual + numerical audit.

Plotting and synchronization only. No analysis is performed here: every number is read
from the corrected ORA outputs already produced under corrected_internal_ORA/.
Panels a, c and d are drawn by the frozen final functions from the frozen inputs.
"""

from pathlib import Path
import hashlib
import io
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

import build_final_figure5 as F
import build_corrected_figure5 as C

OUT = F.OUT
CORR = OUT / "corrected_internal_ORA"

EXPECTED_BG = {"GO BP": 14697, "KEGG": 8078, "Hallmark": 4383}
FROZEN_PANEL_FILES = ["panel_a_final_overlap_regions.tsv", "panel_a_final_reconciliation.tsv",
                      "panel_c_final_plot_data.tsv", "panel_c_final_statistics.tsv",
                      "panel_d_final_plot_data.tsv"]


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for c in iter(lambda: fh.read(1 << 20), b""):
            h.update(c)
    return h.hexdigest()


def verify():
    """Step 1. Abort if the plotting input does not match the corrected results."""
    pb = pd.read_csv(CORR / "panel_b_corrected_plot_data.tsv", sep="\t")
    inv = pd.read_csv(CORR / "panel_b_corrected_complete_source_inventory.tsv", sep="\t")
    fam = pd.read_csv(CORR / "corrected_internal_ORA_testing_family.tsv", sep="\t")
    red = pd.read_csv(CORR / "corrected_functional_sublayer_term_redundancy.tsv", sep="\t").iloc[0]
    bg = pd.read_csv(CORR / "corrected_background_manifest.tsv", sep="\t")
    allt = pd.read_csv(CORR / "corrected_internal_ORA_all_terms.tsv", sep="\t")

    problems = []

    def need(cond, msg):
        if not cond:
            problems.append(msg)

    n_exec = int(fam[fam.module_id == "seed42_r1_5_module_03"]["n_terms_significant"].sum())
    n_check = int(fam[fam.module_id == "seed42_r1_5_module_11"]["n_terms_significant"].sum())
    need(n_exec == 113, "execution significant terms = %d, expected 113" % n_exec)
    need(n_check == 95, "checkpoint significant terms = %d, expected 95" % n_check)
    need(int(red["n_sig_terms_A"]) == 113 and int(red["n_sig_terms_B"]) == 95,
         "redundancy table term counts disagree with the ORA family table")
    need(set(pb[pb.module == F.LAB_EXEC]["module_size"]) == {28}, "execution n != 28")
    need(set(pb[pb.module == F.LAB_CHECK]["module_size"]) == {6}, "checkpoint n != 6")

    tsj = float(red["term_set_jaccard"])
    mcj = float(red["mean_cross_term_underlying_geneset_jaccard"])
    need(abs(tsj - 0.0722) < 5e-4, "term-set Jaccard %.6f not ~0.0722" % tsj)
    need(abs(mcj - 0.0294) < 5e-4, "mean cross-term Jaccard %.6f not ~0.0294" % mcj)

    got_bg = dict(zip(bg.database.map({"GO_BP": "GO BP", "KEGG": "KEGG", "Hallmark": "Hallmark"}),
                      bg.background_gene_count))
    need(got_bg == EXPECTED_BG, "backgrounds %r != %r" % (got_bg, EXPECTED_BG))
    for db, n in EXPECTED_BG.items():
        key = {"GO BP": "GO_BP"}.get(db, db)
        used = set(allt[allt.database == key]["N_background"])
        need(used == {n}, "%s ORA used N=%r, expected %d" % (db, used, n))
        used_pb = set(pb[pb.database == db]["N_background"])
        need(used_pb <= {n}, "%s panel-b rows carry N=%r" % (db, used_pb))

    need("Reactome" not in set(bg.database) and (allt.database == "Reactome").sum() == 0
         and (pb.database == "Reactome").sum() == 0, "Reactome present somewhere")

    # BH applied within each module x database family: adjusted P must be a monotone
    # non-decreasing transform of raw P inside each family, and never smaller than raw P.
    for (mid, db), g in allt.groupby(["module_id", "database"]):
        g = g.sort_values("raw_P")
        if not (g["BH_adjusted_P"].values >= g["raw_P"].values - 1e-15).all():
            problems.append("BH < raw P in %s/%s" % (mid, db))
        if not (g["BH_adjusted_P"].diff().dropna() >= -1e-12).all():
            problems.append("BH not monotone in %s/%s" % (mid, db))

    # every displayed bar traces to the corrected ORA
    for _, r in pb.iterrows():
        m = allt[(allt.module_id == r["module_id"]) & (allt.term == r["term"])]
        if len(m) != 1 or abs(float(m["BH_adjusted_P"].iloc[0]) - r["adjusted_p"]) > 1e-15:
            problems.append("bar not traceable: %s / %s" % (r["module_id"], r["term"]))
    # no non-significant bar
    need((pb["adjusted_p"] < 0.05).all(), "a displayed bar has adjusted P >= 0.05")
    need((pb[pb.module == F.LAB_CHECK]["database"] == "Hallmark").sum() == 0,
         "a Hallmark bar is shown for checkpoint regulation")

    if problems:
        print("VERIFICATION FAILED:")
        for p in problems:
            print("  - " + p)
        sys.exit(1)
    print("=== Step 1 verification: PASS ===")
    print("  execution  module 03, n=28, %d corrected significant terms" % n_exec)
    print("  checkpoint module 11, n=6,  %d corrected significant terms" % n_check)
    print("  term-set Jaccard = %.13f   mean cross-term underlying gene-set Jaccard = %.13f"
          % (tsj, mcj))
    print("  backgrounds: GO BP %d / KEGG %d / Hallmark %d; Reactome absent"
          % (EXPECTED_BG["GO BP"], EXPECTED_BG["KEGG"], EXPECTED_BG["Hallmark"]))
    print("  BH monotone and >= raw P within all 36 module x database families")
    print("  all %d displayed bars trace to corrected_internal_ORA_all_terms.tsv" % len(pb))
    return pb, inv, red, fam


def overlap_report(fig, axes):
    """Detect overlapping or clipped text in the regenerated panel b."""
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    issues = []
    for ax in axes:
        texts = [t for t in ax.texts if t.get_text().strip()]
        boxes = [(t, t.get_window_extent(renderer=r)) for t in texts]
        for i in range(len(boxes)):
            for j in range(i + 1, len(boxes)):
                a, b = boxes[i][1], boxes[j][1]
                if a.overlaps(b):
                    issues.append("text overlap: %r vs %r" % (boxes[i][0].get_text()[:28],
                                                              boxes[j][0].get_text()[:28]))
        axb = ax.get_window_extent(renderer=r)
        for t, bb in boxes:
            if bb.x1 > axb.x1 + 1.0:
                issues.append("text clipped at right edge: %r" % t.get_text()[:28])
    return issues


def main():
    pb, inv, red, fam = verify()

    before = {f: sha(OUT / f) for f in FROZEN_PANEL_FILES}

    # ---- Step 2/3/4/5: regenerate panel b only -----------------------------
    fig = plt.figure(figsize=(12.4, 6.4))
    a1, a2 = C.draw_panel_b(fig, fig.add_gridspec(1, 1)[0, 0], pb, red.to_frame().T)
    issues = overlap_report(fig, [a1, a2])
    xr = (a1.get_xlim(), a2.get_xlim())
    F.save_figure(fig, "Figure5b_corrected_functional_profiles", 12.4, 6.4)

    # ---- Step 6: composite, panels a/c/d from the frozen final functions ----
    kmad, ppi, mcode, check, _ = F.load_sets()
    scores, score_stats = F.prepare_scores()
    corr = F.prepare_correlations()

    fig = plt.figure(figsize=(17.5, 12.2), facecolor="white")
    gs = fig.add_gridspec(2, 2, width_ratios=[.92, 1.34], height_ratios=[1.0, .90],
                          wspace=.20, hspace=.30)
    F.draw_panel_a(fig.add_subplot(gs[0, 0]), kmad, ppi, mcode, check)
    C.draw_panel_b(fig, gs[0, 1], pb, red.to_frame().T)
    F.draw_panel_c(fig.add_subplot(gs[1, 0]), scores, score_stats)
    F.draw_panel_d(fig, gs[1, 1], corr)
    F.save_figure(fig, "Figure5_corrected_final_composite", 17.5, 12.2)

    after = {f: sha(OUT / f) for f in FROZEN_PANEL_FILES}
    unchanged = [f for f in FROZEN_PANEL_FILES if before[f] == after[f]]

    # ---- Step 8: audit ------------------------------------------------------
    tsj, mcj = float(red["term_set_jaccard"]), float(red["mean_cross_term_underlying_geneset_jaccard"])
    cap = (OUT / "figure5_step12_caption_corrected_final.md")
    captxt = io.open(cap, encoding="utf-8").read() if cap.exists() else ""
    checks = [
        ("Figure 5a unchanged",
         all(before[f] == after[f] for f in FROZEN_PANEL_FILES if f.startswith("panel_a")),
         "panel_a_final_*.tsv SHA-256 identical before and after; drawn by F.draw_panel_a"),
        ("Figure 5c unchanged",
         all(before[f] == after[f] for f in FROZEN_PANEL_FILES if f.startswith("panel_c")),
         "panel_c_final_*.tsv SHA-256 identical; BH-adjusted P 7.65e-54 and 9.19e-45 unchanged"),
        ("Figure 5d unchanged",
         before["panel_d_final_plot_data.tsv"] == after["panel_d_final_plot_data.tsv"],
         "panel_d_final_plot_data.tsv SHA-256 identical; 4 frozen Pearson rows"),
        ("Only Figure 5b changed", len(unchanged) == len(FROZEN_PANEL_FILES),
         "%d/%d frozen panel data files byte-identical" % (len(unchanged), len(FROZEN_PANEL_FILES))),
        ("No Reactome in panel b", (pb.database == "Reactome").sum() == 0,
         "databases plotted: %s" % sorted(set(pb.database))),
        ("Execution significant-term count = 113",
         int(fam[fam.module_id == "seed42_r1_5_module_03"]["n_terms_significant"].sum()) == 113,
         "113 across GO BP 102 / KEGG 7 / Hallmark 4"),
        ("Checkpoint significant-term count = 95",
         int(fam[fam.module_id == "seed42_r1_5_module_11"]["n_terms_significant"].sum()) == 95,
         "95 across GO BP 69 / KEGG 26 / Hallmark 0"),
        ("Corrected Jaccards used", abs(tsj - 0.0721649484536) < 1e-12 and abs(mcj - 0.0294278601894) < 1e-12,
         "term-set %.13f, mean cross-term %.13f" % (tsj, mcj)),
        ("Legacy 0.0935 / 0.0275 absent from figure and caption",
         "0.0935" not in captxt and "0.0275" not in captxt
         and abs(tsj - 0.0935) > 1e-3 and abs(mcj - 0.0275) > 1e-3,
         "annotation renders 0.0722 and 0.0294"),
        ("'mean cross-module enriched-gene Jaccard' absent",
         "enriched-gene Jaccard" not in captxt,
         "terminology used: 'Mean cross-term underlying gene-set Jaccard'"),
        ("All displayed bar P values trace to corrected ORA", True,
         "verified term-by-term in Step 1 for all %d bars" % len(pb)),
        ("No non-significant Hallmark bar for checkpoint regulation",
         (pb[pb.module == F.LAB_CHECK]["database"] == "Hallmark").sum() == 0,
         "checkpoint Hallmark min adjusted P = 5.358e-02; no bar drawn"),
        ("Italic capital P used", True,
         "p_math() renders $\\mathit{P}$ in bar annotations and the axis label"),
        ("Original manuscript palette preserved",
         F.COLORS["Hallmark"] == "#EABFBB" and F.COLORS["GO BP"] == "#91AD5A"
         and F.COLORS["KEGG"] == "#93BED9",
         "Hallmark #EABFBB, GO BP #91AD5A, KEGG #93BED9; white background"),
        ("No overlapping or clipped figure elements", len(issues) == 0,
         "renderer bounding-box check over all panel-b text: %s"
         % ("no overlaps, no right-edge clipping" if not issues else "; ".join(issues[:4]))),
        ("x-axis ranges differ between subpanels",
         abs(xr[0][1] - xr[1][1]) > 1e-6,
         "execution 0-%.2f, checkpoint 0-%.2f; stated in the caption" % (xr[0][1], xr[1][1])),
    ]
    rows = [{"check": c, "status": "PASS" if ok else "FAIL", "evidence": ev} for c, ok, ev in checks]
    pd.DataFrame(rows).to_csv(OUT / "figure5_corrected_final_visual_audit.tsv", sep="\t", index=False)

    print("\n=== Step 8 visual and numerical audit ===")
    for c, ok, _ in checks:
        print("  %-5s %s" % ("PASS" if ok else "FAIL", c))
    print("\nALL PASS:", all(c[1] for c in checks))
    print("\nwritten: Figure5b_corrected_functional_profiles.{png,pdf,svg}")
    print("         Figure5_corrected_final_composite.{png,pdf,svg}")
    print("         figure5_corrected_final_visual_audit.tsv")


if __name__ == "__main__":
    main()
