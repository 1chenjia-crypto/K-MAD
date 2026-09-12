# Figure 4 — v3 layout revision: build summary

Builder: `scripts/build_figure4_v3.py` · QC: `scripts/qc_figure4_v3.py` (**29 / 29 PASS**)
Environment: Python 3.6.8, pandas 0.24.1, numpy 1.16.6, matplotlib 3.0.3.

This round was a **visual / layout revision only**. No enrichment, no module-expression
statistics, no BH adjustment, no membership, no size, no frozen label and no manuscript
text was touched, and the Figure 4 v2 outputs were not overwritten.

---

## 1. Exact source files reused

Every number, label and statistic drawn in v3 is read at run time from an existing frozen
table — the same set Figure 4 v2 read. This build writes **no** table.

| Purpose | Source file |
|---|---|
| module_id → authoritative label | `revision_figures/figure5_cellcycle/module_id_to_final_label.tsv` |
| 4b module sizes / order | `revision_figures/figure4_final/tables/figure4b_module_sizes.tsv` |
| 4c representative themes (theme text, slot, database) | `revision_figures/figure4_final/tables/figure4c_displayed_themes.tsv` |
| 4d BH-adjusted *P* values (complete all-12 family) | `revision_figures/figure4_enrichment_revision/tables/figure4_module_expression_all12.tsv` |
| 4d score distributions | `benchmark/revision_minor09/module_scores_gse63898.tsv` |
| 4a flow counts | identical literals to v1/v2 (`605 / 543 / 19,557 / 352 / 1,070 / 213 / 864 / 195 / 752 / 368 / 12 modules / 191 assigned / 4 unassigned`) |

Reference build (untouched, still the analytical source of truth):
`revision_figures/figure4_final_v2/` — QC check 29 asserts that no file under
`figure4_final/`, `figure4_final_v2/` or `figure4_enrichment_revision/` has an mtime later
than the start of this build.

## 2. Confirmation that no analysis changed

The script performs no ORA, no STRING filtering, no node-priority filtering, no DEWR, no
Leiden, no scoring and no hypothesis test. It reads and draws. The QC asserts this directly:

* **4b** size table is `.equals()`-identical to the frozen table; the 12 sizes sum to 191;
  all 12 modules drawn; descending order preserved.
* **4c** every drawn theme is a row of the frozen `figure4c_displayed_themes.tsv`
  (same `module_id`, `slot`, `display_theme`); no term outside that file is drawn.
* **4d** BH-adjusted *P* values compared with `==` (bit-exact,
  `float_precision="round_trip"`) against `figure4_module_expression_all12.tsv` — all 7
  match. `BH_family` is still `all 12 frozen K-MAD modules` across 12 rows, i.e. the
  correction was **not** recomputed on the seven displayed modules.
* **4d** cohort sizes recomputed from the score matrix: cirrhosis n = 168, HCC n = 228.
* Labels come only from `module_id_to_final_label.tsv`; no superseded string
  (`Checkpoint-brake`, `Oncofetal…`, `module activity`, protective/risk wording) appears.
* Rendered SVG text carries no Reactome term, no fold enrichment, no overlap count.

The seven displayed BH values, as rendered:

| Module | BH *P* rendered | frozen value |
|---|---|---|
| CYP/xenobiotic detoxification | 2.9 × 10⁻⁴³ | 2.8701208702250589e-43 |
| Amino acid/one-carbon/tryptophan | 7.6 × 10⁻⁵⁶ | 7.6411818589173981e-56 |
| Bile acid/sterol transport | 7.6 × 10⁻²⁵ | 7.6383968187729478e-25 |
| Lipoprotein/cholesterol remodeling | 8.2 × 10⁻⁴⁵ | 8.1666712329293298e-45 |
| Chemokine recruitment | 4.7 × 10⁻⁵³ | 4.6757574693272777e-53 |
| Stress-responsive transcription | 3.4 × 10⁻⁵⁰ | 3.39882721155602e-50 |
| ECM/fibrosis/invasion | 1.2 × 10⁻⁴⁶ | 1.2187629327351703e-46 |

## 3. Themes displayed for each of the 8 modules in 4c

Two columns × four rows, column-major. No *P* value, no fold enrichment, no overlap count,
no significance shading and no G/K/H database chip appears anywhere in the panel.

**Left column**

| Module | Themes |
|---|---|
| Cell-cycle execution | Mitotic cell-cycle progression · Cell cycle · Spindle assembly checkpoint |
| CYP/xenobiotic detoxification | Cytochrome P450 xenobiotic metabolism · Epoxygenase / arachidonic acid pathway · Xenobiotic metabolism |
| Amino acid/one-carbon/tryptophan metabolism | Glutamate / dicarboxylic acid metabolism · Cysteine, methionine and glycine/serine metabolism · Kynurenine / tryptophan catabolism |
| Bile acid/sterol transport | Cholesterol and sterol metabolism · Bile secretion and primary bile-acid biosynthesis · *Bile acid and bile salt transport* (secondary, muted) |

**Right column**

| Module | Themes |
|---|---|
| Lipoprotein/cholesterol remodeling | Cholesterol metabolism · Lipoprotein particle remodeling (**two** themes — only two corrected-ORA themes exist; no third was invented, and the historical specificity *P* = 0.201 is not shown) |
| Chemokine recruitment | Chemokine-mediated signalling · Chemokine / cytokine receptor signalling · Inflammatory response |
| Stress-responsive transcription | TNF-alpha / NF-kB signalling · Positive regulation of transcription · Stress-response signalling |
| ECM/fibrosis/invasion | TGF-beta signalling · Fibrinolysis regulation · Coagulation / angiogenesis |

Content rules honoured (each asserted by QC):

* **ECM/fibrosis/invasion** shows exactly TGF-beta / fibrinolysis / coagulation-angiogenesis.
  `Extracellular structure organization` (slot 4, BH *P* = 0.0431) is **not** drawn in the
  main panel, and no theme names invasion.
* **Bile acid/sterol transport** keeps the frozen slot order, in which the two metabolism
  themes (sterol/cholesterol; bile secretion and primary bile-acid biosynthesis) come first;
  the transport theme is drawn third in muted grey with a faded marker, so metabolism is
  visually prioritised over transport.
* **Epithelial/ductular marker** is absent from 4c (it remains in 4b, where the complete
  partition must be shown).
* **Stress-responsive transcription** uses only the three audited supported themes; the
  panel leads with the TNF-alpha/NF-kB stress theme and carries a single transcription
  theme, so the transcription component is not overstated.

**One text-rendering decision:** three frozen display themes carry a trailing database
qualifier — `Cell cycle (KEGG)`, `Xenobiotic metabolism (Hallmark)`, `Inflammatory response
(Hallmark)`, `Coagulation / angiogenesis (Hallmark)`. The instruction "do not print database
abbreviations in each cell" (and the ECM theme list given in the brief, which drops
"(Hallmark)") means these suffixes are stripped at draw time by `strip_db()`. The theme
itself is unchanged, nothing is added, and the source table is not rewritten.

## 4. Where the detailed statistics still live

Nothing was deleted. All term-level detail remains in the supplementary / source tables:

* `revision_figures/figure4_final/tables/figure4c_displayed_themes.tsv` — per theme:
  `exact_source_term`, `source_database`, `fold_enrichment`, `overlap`, `p_BH`, `slot`,
  including the ECM slot-4 term not shown in the main panel.
* `revision_figures/figure4_enrichment_revision/tables/` — the corrected all-terms ORA
  tables and `figure4_module_expression_all12.tsv` (all 12 modules, effect sizes,
  bootstrap CIs, statistic, raw and BH *P*, BH family definition).
* `revision_figures/figure4_final/tables/figure4b_module_sizes.tsv` — sizes and categories.

The figure caption should continue to point at these.

## 5. Layout differences versus Figure 4 v2

| | v2 | v3 |
|---|---|---|
| Canvas | 15.2 × 17.0 in (386 × 432 mm) | **10.6 × 15.3 in (269 × 389 mm)** — built near print size |
| 4c theme text at a 180 mm page | ≈ 3.7 pt | **≈ 6.7 pt** |
| Top-row split | gridspec, 4b's long tick labels ate the gutter | explicit rectangles: 4a **3.70 in (≈ 38 %)**, 4b label band + bars **5.90 in (≈ 62 %)** |
| 4a | six bordered boxes of equal weight, reading like a document workflow | compact vertical flow: light rounded pills, thin arrows, method labels beside the arrows, **605 → 352 → 213 → 195 → 12** set at 18 pt in high-contrast ink, the `543` STRING-mapping step demoted to a grey waypoint, and the **12 retained modules / 191 assigned / 4 unassigned** box given the only solid dark fill |
| 4a K-Agent input | 5.9 pt callout hanging off the left edge | inline pill on the alignment step, `368` + "K-Agent semantic-valid genes" at 11.5 / 8.2 pt, dashed feeder arrow into that arrow |
| 4b title/subtitle | floating corner text ("12 retained modules · 191 …") | title **"Complete 12-module K-MAD partition"** + subtitle **"191 assigned genes · 4 unassigned"** at the panel's visual left edge |
| 4b bars | height 0.74, `30` at bar end, x-limit 33.5 | height 0.80, closer vertically, **`n = 30`** at bar end, x-limit 34 — less right-side whitespace |
| 4b legend | 4-across strip spanning the panel | compact 2 × 2 key in the title band, right-aligned |
| 4c | 8 × 3 card wall with a coloured DB chip in every cell | **two columns × four rows**; module name with a category accent bar, then 2–3 bulleted themes; theme text is the visual focus |
| 4c ink | database chips + category rule + row banding | one category colour per module (accent bar + bullet dots), hairline row rules only |
| 4d | 4 + 3 facets, ~41 % of the canvas but with a ~1 in dead band above | 4 + 3 facets, **36 % of the page height**, facet titles at 10.8 pt wrapped to two lines, thicker median rules, one shared y-title, one shared legend |
| Vertical rhythm | gridspec `hspace`, producing a large dead band between 4c and 4d | explicit row rectangles: 0.72 in between 4b's axis and 4c's title, 0.30 in between 4c and 4d's heading — no dead band |
| Panel letters | anchored to axes boxes, so `b` floated inside the y-label block | anchored to each panel's **visual** left edge (tick labels included) |

Statistics, palette semantics and terminology are otherwise carried over from v2 unchanged:
group colours Cirrhosis `#66C2E0` / HCC `#F26B5B`; four-category module palette
Proliferative/checkpoint `#C4756C`, Hepatic metabolic `#5B8FB4`, Immune/stress `#7FA368`,
Stromal/signalling/other `#9585B5`, used identically in 4b and 4c. Colour never encodes a
statistic anywhere in the figure.

## 6. Remaining text-size / readability issues

1. **Print scale.** At the declared 269 mm canvas the nominal sizes are: panel letters
   17.5 pt, panel titles 12.5 pt, subtitles 9.2 pt, module labels 10.8 pt, 4c theme text
   10.0 pt, statistics 8.8 pt. Reduced to a **180 mm** page width (factor 0.669) these become
   ≈ 11.7 / 8.4 / 6.2 / **7.2** / **6.7** / 5.9 pt. 4c theme text and 4d module labels are
   therefore ≈ 6.7–7.2 pt at final width — legible, and ~1.8 × larger than v2 — but the
   smallest items (4a's secondary counts "1,070 edges" etc. at 8.4 pt → 5.6 pt, and the
   BH *P* line at 8.8 pt → 5.9 pt) sit just below 6 pt. If the journal enforces a 6 pt
   minimum, run the figure at **200 mm** (all of the above scale to ≥ 6.2 pt) or raise
   `T_STAT` from 8.8 to 9.6 in the script.
2. **Page height.** 10.6 × 15.3 in has an aspect of 0.69, so at 180 mm width the figure is
   246 mm tall — a full page. If the journal's type area is shorter than ~240 mm, the
   cheapest 10 mm comes from `H_C` (4c currently 3.60 in with 0.176 in line pitch) or from
   `GAP1`.
3. **"Cell cycle" in 4c.** Once the database qualifier is stripped, the Cell-cycle execution
   module reads "Mitotic cell-cycle progression / Cell cycle / Spindle assembly checkpoint",
   where the second theme is close to the first. It is an audited theme and was kept rather
   than silently dropped; if you prefer two themes there, remove slot 2 for module_03 — a
   one-line change — but that is a content decision, not a layout one.
4. **Lipoprotein/cholesterol remodeling shows two themes**, so its 4c block is one line
   shorter than its neighbours. This is a real property of the corrected ORA, not a layout
   defect, and no filler theme was added.

Visual QC performed on the combined PNG at full resolution (5386 × 7666 px) and at
approximate journal-page display size (1000 px wide). Automated geometry QC additionally
confirms **no rendered text leaves the canvas** and **no text–text collision** among the 139
drawn text objects.

### Checklist

| Check | Result |
|---|---|
| 4a no longer looks like a large grey workflow document | PASS |
| key reduction sequence immediately visible (605 → 352 → 213 → 195 → 12) | PASS |
| 4b compact, not visually dominant | PASS |
| 4c contains no *P* values | PASS (QC: only 7 "BH" labels, all in 4d) |
| 4c contains no significance heatmap/shading | PASS |
| 4c contains no per-theme G/K/H clutter | PASS (QC: no "KEGG"/"Hallmark"/"GO BP" text) |
| 4c is two columns × four rows | PASS |
| each module has only 2–3 themes | PASS (3,3,3,3,2,3,3,3) |
| ECM has only TGF-beta / fibrinolysis / coagulation-angiogenesis | PASS |
| Epithelial/ductular absent from 4c | PASS |
| bile-acid themes prioritise metabolism over transport | PASS |
| 4d is truly 4 + 3 | PASS |
| 4d larger/more important than in v2 | PASS (36 % of page height, no dead band, 10.8 pt titles) |
| all 4d *P* values match the frozen all-12 table exactly | PASS (bit-exact) |
| no statistical analysis changed | PASS |
| no frozen label changed | PASS |
| no text collision at journal display size | PASS |
| reads as one coherent biological story | PASS |

## 7. Output paths

All under `revision_figures/figure4_final_v3/`:

```
figures/Figure4a_network_reduction_v3.pdf   .png     4.30 x 5.13 in
figures/Figure4b_complete_partition_v3.pdf  .png     6.67 x 5.01 in
figures/Figure4c_functional_summary_v3.pdf  .png    10.77 x 4.93 in
figures/Figure4d_module_expression_v3.pdf   .png    10.53 x 6.53 in
figures/Figure4_main_v3.pdf  .png  .svg             10.77 x 15.33 in, 500 dpi PNG
scripts/build_figure4_v3.py
scripts/qc_figure4_v3.py
figure4_v3_build_summary.md
```

Fonts are embedded (`pdf.fonttype = 42`, `svg.fonttype = "none"`, so SVG text stays live
text). Figure 4 v1 (`figure4_final/`) and v2 (`figure4_final_v2/`) are untouched.

## 8. Recommendation

**PASS WITH MINOR EDITS.**

The figure is analytically identical to v2 (29/29 QC, bit-exact *P* values, frozen sizes and
labels), each panel now performs a single visual task, the input → partition → biology →
expression narrative reads top-to-bottom, and there is no dead band or text collision at
journal display size. The only outstanding items are the two typographic points in
section 6: statistics/secondary counts land just under 6 pt if the figure is reduced to
180 mm (fixed by running at 200 mm or raising `T_STAT`), and the page is a full 246 mm tall
at that width. Neither affects any reported value.

Section 3.3 has **not** been modified.
