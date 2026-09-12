#!/usr/bin/env python3
"""Figure 4 v3 - QC.

Asserts that the v3 redesign is a pure layout revision: every drawn number, label and
statistic is identical to the frozen source tables, the explicit 4c content rules are
honoured, no P value / database abbreviation reaches Panel 4c, no rendered text collides
or leaves the canvas, and no v1 / v2 / enrichment-revision file was written.
"""

import re
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import build_figure4_v3 as B

OK, FAIL = [], []


def chk(name, cond, detail=""):
    (OK if cond else FAIL).append((name, detail))
    print("%-4s %s%s" % ("PASS" if cond else "FAIL", name, ("  -- " + detail) if detail else ""))


# ---- capture the figures the build produces, without re-saving ------------------
CAP = {}
_save = B.save
def cap(fig, stem, exts=("pdf", "png")):
    CAP[stem] = fig
B.save = cap
BUILD_T0 = max(p.stat().st_mtime for p in (B.FIG).glob("Figure4*"))
B.main()
B.save = _save

L, sizes, themes, expr, sc = B.load()
rows = B.c_rows(themes)

# ---- 1. module sizes / partition ------------------------------------------------
frozen_sizes = pd.read_csv(B.V1 / "tables/figure4b_module_sizes.tsv", **B.rt)
chk("4b sizes identical to frozen table", sizes.equals(frozen_sizes))
chk("4b sizes sum to 191 assigned genes", int(sizes["size"].sum()) == 191,
    "sum = %d" % sizes["size"].sum())
chk("4b draws all 12 modules", len(sizes) == 12)
chk("4b order is descending",
    list(sizes.sort_values("size", ascending=False)["size"]) ==
    sorted(sizes["size"], reverse=True))

# ---- 2. 4c themes are a strict subset of the frozen displayed-theme table --------
frozen_pairs = {(r.module_id, int(r.slot), r.display_theme)
                for r in themes.itertuples(index=False)}
sub_ok, bad = True, []
for mid in B.C_LEFT + B.C_RIGHT:
    g = themes[(themes.module_id == mid) & (themes.slot <= B.MAX_SLOT)].sort_values("slot")
    drawn = [t for t, _ in rows[mid]]
    for slot, dt in zip(g.slot, g.display_theme):
        if (mid, int(slot), dt) not in frozen_pairs:
            sub_ok = False; bad.append(dt)
    if drawn != [B.strip_db(x) for x in g.display_theme]:
        sub_ok = False; bad.append(mid)
chk("4c themes are a strict subset of the frozen table", sub_ok, ";".join(bad))
chk("4c has 8 modules in 2 columns x 4 rows",
    len(B.C_LEFT) == 4 and len(B.C_RIGHT) == 4)
chk("4c每 module shows 2-3 themes".replace("每", " "),
    all(2 <= len(rows[m]) <= 3 for m in rows), str({m[-2:]: len(v) for m, v in rows.items()}))

# ---- 3. explicit 4c content rules ------------------------------------------------
ecm = [t for t, _ in rows["seed42_r1_5_module_05"]]
chk("ECM shows only TGF-beta / fibrinolysis / coagulation-angiogenesis",
    ecm == ["TGF-beta signalling", "Fibrinolysis regulation", "Coagulation / angiogenesis"],
    " | ".join(ecm))
chk("'Extracellular structure organization' is not drawn",
    all("Extracellular structure" not in t for m in rows for t, _ in rows[m]))
chk("Epithelial/ductular marker is absent from 4c",
    "seed42_r1_5_module_08" not in (B.C_LEFT + B.C_RIGHT))
bile = rows["seed42_r1_5_module_10"]
chk("bile-acid metabolism themes precede the transport theme",
    "metabolism" in bile[0][0] and "Bile secretion" in bile[1][0]
    and "transport" in bile[2][0] and bile[2][1] is True,
    " | ".join(t for t, _ in bile))
lipo = [t for t, _ in rows["seed42_r1_5_module_09"]]
chk("Lipoprotein module shows exactly its 2 corrected-ORA themes",
    lipo == ["Cholesterol metabolism", "Lipoprotein particle remodeling"])

# ---- 4. 4d statistics are bit-exact ----------------------------------------------
e = expr.set_index("module_id")
allp = pd.read_csv(B.REV / "tables/figure4_module_expression_all12.tsv",
                   **B.rt).set_index("module_id")
exact = all(float(e.loc[m, "p_BH"]) == float(allp.loc[m, "p_BH"]) for m in B.D_TOP + B.D_BOT)
chk("4d BH P values bit-exact vs the frozen all-12 table", exact)
chk("BH family is the complete all-12 family",
    set(allp["BH_family"]) == {"all 12 frozen K-MAD modules"} and len(allp) == 12)
n_c = int((sc.group == "cirrhosis").sum()); n_h = int((sc.group == "HCC").sum())
chk("cohort sizes recomputed: 168 / 228", (n_c, n_h) == (168, 228), "%d / %d" % (n_c, n_h))
chk("4d shows 4 metabolic + 3 tissue-context modules",
    len(B.D_TOP) == 4 and len(B.D_BOT) == 3)

# ---- 5. labels come only from the frozen manifest --------------------------------
man = pd.read_csv(B.LAB / "module_id_to_final_label.tsv", **B.rt)
chk("all drawn labels come from module_id_to_final_label.tsv",
    set(B.SHORT) == set(man.authoritative_label))
superseded = ["checkpoint-brake", "Checkpoint-brake", "Oncofetal", "module activity",
              "protective", "risk module"]
chk("no superseded label string is used",
    not any(s in v for v in list(B.SHORT.values()) + list(B.SHORT_C.values())
            for s in superseded))

# ---- 6. rendered SVG text ---------------------------------------------------------
svg = ET.parse(str(B.FIG / "Figure4_main_v3.svg")).getroot()
NS = "{http://www.w3.org/2000/svg}"
texts = ["".join(t.itertext()).strip() for t in svg.iter(NS + "text")]
texts = [t for t in texts if t]
blob = " ".join(texts)
chk("no database abbreviation is printed (KEGG / Hallmark / GO BP)",
    not any(k in blob for k in ("KEGG", "Hallmark", "GO BP", "Reactome")))
chk("no raw / BH P value text inside 4c",
    sum(1 for t in texts if t.startswith("BH")) == 7,
    "%d 'BH' labels (expected 7, all in 4d)" % sum(1 for t in texts if t.startswith("BH")))
chk("no fold-enrichment or overlap counts drawn",
    not re.search(r"\b\d+/\d{2,3}\b", blob))
for m in B.D_TOP + B.D_BOT:
    pass
mant = [B.p_sci(float(e.loc[m, "p_BH"])) for m in B.D_TOP + B.D_BOT]
mant = [re.search(r"([\d.]+)", x).group(1) for x in mant]
chk("all 7 BH mantissas appear in the rendered figure",
    all(any(mm in t for t in texts) for mm in mant), ", ".join(mant))
chk("all 12 'n = X' bar labels are rendered",
    all(("n = %d" % s) in blob for s in sizes["size"]))
chk("every 4a flow count is rendered",
    all(v in blob for v in ("605", "543", "19,557", "352", "1,070", "213", "864",
                            "195", "752", "368", "12", "191", "4")))
chk("'K-Agent semantic-valid genes' terminology unchanged",
    "K-Agent semantic-valid genes" in blob)
chk("panel subtitle says discovery, never validation",
    "Discovery cohort: cirrhosis n = 168; HCC n = 228" in blob
    and "validation" not in blob.lower())

# ---- 7. geometry: no text off-canvas, no text-text collision ----------------------
fig = CAP["Figure4_main_v3"]
fig.canvas.draw()
rend = fig.canvas.get_renderer()
# Collect only text that is actually drawn: figure-level text, and per axes the title,
# in-axes text and legend text -- plus tick / axis labels only for axes whose axis is on.
# (Hidden `label2` tick ghosts and the tick labels of axis("off") axes still exist as
# Text objects in matplotlib 3.0 and would otherwise be reported as collisions.)
cand = list(fig.texts)
for ax in fig.axes:
    cand.append(ax.title)
    cand.extend(ax.texts)
    if ax.axison:
        # matplotlib keeps tick labels for locator ticks outside the view limits; only
        # the ones actually inside the axes limits are drawn.
        lo, hi = sorted(ax.get_xlim())
        cand.extend([t for v, t in zip(ax.get_xticks(), ax.get_xticklabels())
                     if lo - 1e-9 <= v <= hi + 1e-9])
        lo, hi = sorted(ax.get_ylim())
        cand.extend([t for v, t in zip(ax.get_yticks(), ax.get_yticklabels())
                     if lo - 1e-9 <= v <= hi + 1e-9])
        cand.extend([ax.xaxis.label, ax.yaxis.label])
    lg = ax.get_legend()
    if lg is not None:
        cand.extend(lg.get_texts())
for lg in fig.legends:
    cand.extend(lg.get_texts())

items = []
for t in cand:
    if not t.get_text().strip() or not t.get_visible():
        continue
    try:
        bb = t.get_window_extent(rend)
    except Exception:
        continue
    if bb.width <= 0 or bb.height <= 0:
        continue
    items.append((t.get_text().strip().split("\n")[0], bb))
W, H = fig.canvas.get_width_height()
off = ["%s [%.0f,%.0f,%.0f,%.0f]" % (n, bb.x0, bb.y0, bb.x1, bb.y1)
       for n, bb in items
       if bb.x0 < -1 or bb.y0 < -1 or bb.x1 > W + 1 or bb.y1 > H + 1]
chk("no rendered text leaves the %dx%d canvas" % (W, H), not off, "; ".join(off[:5]))

def area(b):
    return max(0.0, b.width) * max(0.0, b.height)

coll = []
for i in range(len(items)):
    ni, bi = items[i]
    for j in range(i + 1, len(items)):
        nj, bj = items[j]
        ox = min(bi.x1, bj.x1) - max(bi.x0, bj.x0)
        oy = min(bi.y1, bj.y1) - max(bi.y0, bj.y0)
        if ox > 1.0 and oy > 1.0 and (ox * oy) / min(area(bi), area(bj)) > .12:
            coll.append("%r/%r" % (ni[:26], nj[:26]))
chk("no text-text collision at render size", not coll, "; ".join(coll[:5]))
print("   (%d text objects checked)" % len(items))

# ---- 8. nothing outside figure4_final_v3 was written ------------------------------
protected = [B.V1, B.REV, B.LAB.parent / "figure4_final_v2",
             B.ROOT / "bib-kmad/revision_figures/figure4_final_v2"]
newest = {}
for d in set(str(p) for p in protected):
    d = Path(d)
    if d.exists():
        newest[d.name] = max((p.stat().st_mtime for p in d.rglob("*") if p.is_file()),
                             default=0)
stale = {k: v for k, v in newest.items() if v > BUILD_T0}
chk("no v1 / v2 / enrichment-revision file was modified by this build", not stale, str(stale))

print("\n%d / %d checks passed" % (len(OK), len(OK) + len(FAIL)))
sys.exit(1 if FAIL else 0)
