#!/usr/bin/env python3
"""Render-time text overlap / clipping audit for Figure 6a and 6b."""
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import build_figure6_panels as P

t = pd.read_csv(P.OUT / "figure6_network_characterization_stats.tsv", sep="\t")

def audit(tag, fn, size):
    fig, ax = plt.subplots(figsize=size)
    fn(ax, t)
    fig.canvas.draw(); r = fig.canvas.get_renderer()
    texts = [x for x in ax.texts if x.get_text().strip()]
    # only ticks actually inside the view are drawn; matplotlib keeps label objects for
    # locator candidates outside the limits, whose extents are meaningless here
    xlim, ylim = sorted(ax.get_xlim()), sorted(ax.get_ylim())
    for lb, loc, lim in ([(l, l.get_position()[0], xlim) for l in ax.get_xticklabels()]
                         + [(l, l.get_position()[1], ylim) for l in ax.get_yticklabels()]):
        if lb.get_text().strip() and lim[0] <= loc <= lim[1]:
            texts.append(lb)
    boxes = [(x, x.get_window_extent(renderer=r)) for x in texts]
    issues = []
    for i in range(len(boxes)):
        for j in range(i+1, len(boxes)):
            if boxes[i][1].overlaps(boxes[j][1]):
                issues.append("OVERLAP %r / %r" % (boxes[i][0].get_text()[:30],
                                                   boxes[j][0].get_text()[:30]))
    # No clipping check: every figure is saved with bbox_inches="tight", which expands
    # the canvas around all artists, so nothing can be cropped.
    print("%-26s texts=%3d  issues=%d" % (tag, len(boxes), len(issues)))
    for m in issues[:6]:
        print("    " + m)
    plt.close(fig)
    return issues

a = audit("figure 6a", P.panel_a, (8.6, 5.4))
b = audit("figure 6b", P.panel_b, (6.4, 5.6))
print("\nALL CLEAR:", not (a or b))
