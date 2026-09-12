#!/usr/bin/env python3
"""Figure 4 v4 - QC.

Confirms that panels 4a / 4b / 4d are drawn by the frozen v3 panel functions and remain
analytically unchanged, that panel 4c uses only corrected audited themes (no Reactome, no
Epithelial/ductular marker), and that the assembled figure is legible and collision-free.
Writes ../figure4_v4_qc_report.md.
"""

import re
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import build_figure4_v4 as B                                     # noqa: E402
V3 = B.V3

ROWS = []


def chk(name, cond, detail=""):
    ROWS.append((bool(cond), name, detail))
    print("%-4s %s%s" % ("PASS" if cond else "FAIL", name,
                         ("  -- " + detail) if detail else ""))


CAP = {}
_save = B.save
B.save = lambda fig, stem: CAP.__setitem__(stem, fig)
BUILD_T0 = max(p.stat().st_mtime for p in B.FIG.glob("Figure4*"))
B.main()
B.save = _save

L, sizes, themes, expr, sc = V3.load()
cells = B.c_cells(themes)
tok = lambda s: set(re.sub(r"[^a-z0-9/\- ]", " ", s.lower().replace("\n", " ")).split())

# ---- A. panels 4a / 4b / 4d analytically unchanged --------------------------------
chk("4a/4b/4d are drawn by the frozen v3 panel functions",
    B.V3.panel_a.__module__ == "build_figure4_v3"
    and B.V3.panel_b.__module__ == "build_figure4_v3"
    and B.V3.panel_d.__module__ == "build_figure4_v3",
    "imported from %s" % Path(V3.__file__).relative_to(V3.ROOT))
chk("4a flow counts unchanged from v3",
    [s[0] for s in V3.STEPS] == ["605", "543", "352", "213", "195", "12"]
    and "19,557 candidate-gene associations" in [s[2] for s in V3.STEPS]
    and "191 assigned genes  ·  4 unassigned genes" in [s[2] for s in V3.STEPS])
chk("4b sizes identical to the frozen table",
    sizes.equals(pd.read_csv(V3.V1 / "tables/figure4b_module_sizes.tsv", **V3.rt))
    and int(sizes["size"].sum()) == 191 and len(sizes) == 12)
allp = pd.read_csv(V3.REV / "tables/figure4_module_expression_all12.tsv",
                   **V3.rt).set_index("module_id")
e = expr.set_index("module_id")
chk("4d BH P values bit-exact vs the frozen all-12 table",
    all(float(e.loc[m, "p_BH"]) == float(allp.loc[m, "p_BH"])
        for m in V3.D_TOP + V3.D_BOT))
chk("4d BH family is still the complete all-12 family",
    set(allp["BH_family"]) == {"all 12 frozen K-MAD modules"} and len(allp) == 12)
chk("4d cohort sizes recomputed: 168 / 228",
    (int((sc.group == "cirrhosis").sum()), int((sc.group == "HCC").sum())) == (168, 228))
chk("4d facet set unchanged (4 metabolic + 3 tissue-context)",
    V3.D_TOP + V3.D_BOT == ["seed42_r1_5_module_01", "seed42_r1_5_module_07",
                            "seed42_r1_5_module_10", "seed42_r1_5_module_09",
                            "seed42_r1_5_module_02", "seed42_r1_5_module_04",
                            "seed42_r1_5_module_05"])
chk("point sizes scale uniformly with the canvas (printed sizes = v3)",
    abs(B.S - B.FW / 10.6) < 1e-9, "scale = %.4f" % B.S)

# ---- B. panel 4c content ----------------------------------------------------------
chk("4c is an 8 x 3 matrix over the 8 representative modules", len(B.C_MODS) == 8)
chk("4c omits the Epithelial/ductular marker module",
    "seed42_r1_5_module_08" not in B.C_MODS)
chk("4c contains no Reactome term",
    set(db for _, _, db in cells.values()) <= {"GO_BP", "KEGG", "Hallmark"},
    ", ".join(sorted(set(db for _, _, db in cells.values()))))
frozen = {(r.module_id, int(r.slot)): (r.display_theme, float(r.p_BH), r.source_database)
          for r in themes.itertuples(index=False)}
bad = []
for key, (short, p, db) in cells.items():
    if key not in frozen:
        bad.append("%s slot %d not in frozen table" % key); continue
    fth, fp, fdb = frozen[key]
    if p != fp or db != fdb:
        bad.append("%s slot %d stats/db differ" % key)
    if not tok(short) <= tok(fth):
        bad.append("%s slot %d label adds words" % key)
chk("every 4c cell is a corrected audited theme, shortened only", not bad, "; ".join(bad))
chk("every 4c BH P is bit-exact vs figure4c_displayed_themes.tsv",
    all(cells[k][1] == frozen[k][1] for k in cells))
ecm = [cells[("seed42_r1_5_module_05", s)][0].replace("\n", " ") for s in (1, 2, 3)]
chk("ECM shows only TGF-beta / fibrinolysis / coagulation-angiogenesis",
    ecm == ["TGF-beta signalling", "Fibrinolysis regulation", "Coagulation / angiogenesis"],
    " | ".join(ecm))
chk("'Extracellular structure organization' (slot 4) is not drawn",
    ("seed42_r1_5_module_05", 4) not in cells and B.MAX_SLOT == 3)
chk("no 4c theme names invasion",
    not any("invasion" in t.lower() for t, _, _ in cells.values()))
bile = [cells[("seed42_r1_5_module_10", s)][0].replace("\n", " ") for s in (1, 2, 3)]
chk("bile-acid module leads with metabolism themes, transport last",
    "metabolism" in bile[0].lower() and "biosynthesis" in bile[1].lower()
    and "transport" in bile[2].lower(), " | ".join(bile))
blanks = [(m, s) for m in B.C_MODS for s in (1, 2, 3) if (m, s) not in cells]
chk("exactly one intentionally blank cell (Lipoprotein theme 3)",
    blanks == [("seed42_r1_5_module_09", 3)], str(blanks))
chk("fill encodes -log10(BH P) over the observed range",
    B.VMIN == 0.0 and B.VMAX >= max(-np.log10(p) for _, p, _ in cells.values()),
    "range 0-%.0f, observed max %.2f"
    % (B.VMAX, max(-np.log10(p) for _, p, _ in cells.values())))

# ---- C. rendered SVG --------------------------------------------------------------
svg = ET.parse(str(B.FIG / "Figure4_main_v4_withP.svg")).getroot()
NS = "{http://www.w3.org/2000/svg}"
texts = [t for t in ("".join(x.itertext()).strip() for x in svg.iter(NS + "text")) if t]
blob = " ".join(texts)
chk("no Reactome anywhere in the rendered figure", "Reactome" not in blob)
chk("'Epithelial/ductular marker' appears only in 4b",
    blob.count("Epithelial/ductular marker") == 1)
chk("source-database key and colorbar are rendered",
    all(k in blob for k in ("GO BP", "KEGG", "Hallmark", "Source:"))
    and "log" in blob)
chk("all 12 'n = X' bar labels rendered", all(("n = %d" % s) in blob for s in sizes["size"]))
chk("every 4a flow count rendered",
    all(v in blob for v in ("605", "543", "19,557", "352", "1,070", "213", "864",
                            "195", "752", "368", "12", "191")))
mant = [re.search(r"([\d.]+)", V3.p_sci(float(e.loc[m, "p_BH"]))).group(1)
        for m in V3.D_TOP + V3.D_BOT]
chk("all 7 4d BH mantissas rendered", all(any(m in t for t in texts) for m in mant))
chk("4c BH P labels rendered in every occupied cell",
    sum(1 for t in texts if t.startswith("BH")) == len(cells) + 7,
    "%d 'BH' labels (expected %d = 23 tiles + 7 facets)"
    % (sum(1 for t in texts if t.startswith("BH")), len(cells) + 7))

# ---- D. geometry ------------------------------------------------------------------
fig = CAP["Figure4_main_v4_withP"]
fig.canvas.draw()
rend = fig.canvas.get_renderer()
cand = list(fig.texts)
for ax in fig.axes:
    cand.append(ax.title); cand.extend(ax.texts)
    if ax.axison:
        lo, hi = sorted(ax.get_xlim())
        cand.extend([t for v, t in zip(ax.get_xticks(), ax.get_xticklabels())
                     if lo - 1e-9 <= v <= hi + 1e-9])
        lo, hi = sorted(ax.get_ylim())
        cand.extend([t for v, t in zip(ax.get_yticks(), ax.get_yticklabels())
                     if lo - 1e-9 <= v <= hi + 1e-9])
        cand.extend([ax.xaxis.label, ax.yaxis.label])
    if ax.get_legend() is not None:
        cand.extend(ax.get_legend().get_texts())
items = []
for t in cand:
    if not t.get_text().strip() or not t.get_visible():
        continue
    bb = t.get_window_extent(rend)
    if bb.width > 0 and bb.height > 0:
        items.append((t.get_text().strip().split("\n")[0], bb))
W, H = fig.canvas.get_width_height()
off = ["%s [%.0f,%.0f]" % (n, bb.x0, bb.y1) for n, bb in items
       if bb.x0 < -1 or bb.y0 < -1 or bb.x1 > W + 1 or bb.y1 > H + 1]
chk("no rendered text leaves the %d x %d canvas" % (W, H), not off, "; ".join(off[:4]))
coll = []
for i in range(len(items)):
    ni, bi = items[i]
    for j in range(i + 1, len(items)):
        nj, bj = items[j]
        ox = min(bi.x1, bj.x1) - max(bi.x0, bj.x0)
        oy = min(bi.y1, bj.y1) - max(bi.y0, bj.y0)
        if ox > 1 and oy > 1 and (ox * oy) / min(bi.width * bi.height,
                                                 bj.width * bj.height) > .12:
            coll.append("%r/%r" % (ni[:24], nj[:24]))
chk("no text-text collision at render size", not coll, "; ".join(coll[:5]))
chk("4c tile text >= 6 pt at a 180 mm page width",
    B.T_TILE * 7.087 / B.FW >= 5.95,
    "tile label %.1f pt, BH P %.1f pt, module label %.1f pt"
    % (B.T_TILE * 7.087 / B.FW, B.T_TILEP * 7.087 / B.FW, V3.T_MOD * 7.087 / B.FW))

# ---- E. nothing frozen was overwritten --------------------------------------------
prot = [V3.V1, V3.REV, V3.LAB, V3.ROOT / "bib-kmad/revision_figures/figure4_final_v2",
        V3.ROOT / "bib-kmad/revision_figures/figure4_final_v3"]
stale = {}
for d in prot:
    if d.exists():
        m = max((p.stat().st_mtime for p in d.rglob("*")
                 if p.is_file() and "__pycache__" not in str(p)), default=0)
        if m > BUILD_T0:
            stale[d.name] = m
chk("no frozen v1 / v2 / v3 / source-table file was overwritten", not stale, str(stale))

n_ok = sum(1 for ok, _, _ in ROWS if ok)
print("\n%d / %d checks passed" % (n_ok, len(ROWS)))

rep = ["# Figure 4 v4 — QC report", "",
       "`scripts/qc_figure4_v4.py` · **%d / %d checks passed**" % (n_ok, len(ROWS)), "",
       "| # | Check | Result | Detail |", "|---|---|---|---|"]
for i, (ok, name, det) in enumerate(ROWS, 1):
    rep.append("| %d | %s | %s | %s |" % (i, name, "PASS" if ok else "**FAIL**",
                                          det.replace("|", "\\|") if det else ""))
rep += ["", "Rendered checks read the published `figures/Figure4_main_v4_withP.svg`;",
        "geometry checks re-render the combined figure in memory and test the window",
        "extents of all %d drawn text objects." % len(items), ""]
(HERE.parent / "figure4_v4_qc_report.md").write_text("\n".join(rep))
print("wrote ../figure4_v4_qc_report.md")
sys.exit(0 if n_ok == len(ROWS) else 1)
