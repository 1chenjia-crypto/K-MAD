#!/usr/bin/env python3
"""Render-time overlap/clipping audit for the heatmap panel, at manuscript scale."""
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import build_final_figure5 as F
import build_figure5b_heatmap_ruleB as H

def audit(tag, figsize, composite):
    fig = plt.figure(figsize=figsize, facecolor="white")
    if composite:
        kmad, ppi, mcode, check, _ = F.load_sets()
        scores, st = F.prepare_scores(); corr = F.prepare_correlations()
        gs = fig.add_gridspec(2, 2, width_ratios=[.86, 1.42], height_ratios=[1.0, .88],
                              wspace=.20, hspace=.30)
        F.draw_panel_a(fig.add_subplot(gs[0, 0]), kmad, ppi, mcode, check)
        d, axes = H.draw_heatmap_panel_b(fig, gs[0, 1])
        F.draw_panel_c(fig.add_subplot(gs[1, 0]), scores, st)
        F.draw_panel_d(fig, gs[1, 1], corr)
    else:
        d, axes = H.draw_heatmap_panel_b(fig, fig.add_gridspec(1, 1)[0, 0])
    fig.canvas.draw(); r = fig.canvas.get_renderer()
    issues = []
    boxes = []
    for ax in axes:
        for t in ax.texts:
            if t.get_text().strip():
                boxes.append((ax, t, t.get_window_extent(renderer=r)))
    for i in range(len(boxes)):
        for j in range(i + 1, len(boxes)):
            if boxes[i][2].overlaps(boxes[j][2]):
                issues.append("OVERLAP %r / %r" % (boxes[i][1].get_text()[:34],
                                                   boxes[j][1].get_text()[:34]))
    figbb = fig.bbox
    for ax, t, bb in boxes:
        if bb.x0 < figbb.x0 - 1 or bb.x1 > figbb.x1 + 1 or bb.y0 < figbb.y0 - 1 or bb.y1 > figbb.y1 + 1:
            issues.append("CLIPPED %r" % t.get_text()[:34])
    print("%-34s texts=%3d  issues=%d" % (tag, len(boxes), len(issues)))
    for m in issues[:8]:
        print("    " + m)
    plt.close(fig)
    return issues

a = audit("standalone panel b 12.4x6.9in", (12.4, 6.9), False)
b = audit("composite 18.2x12.6in", (18.2, 12.6), True)
print("\nALL CLEAR:", not (a or b))
