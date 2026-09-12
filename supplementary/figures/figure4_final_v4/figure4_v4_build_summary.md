# Figure 4 — v4 build summary (panel 4c as an annotation matrix)

Builder: `scripts/build_figure4_v4.py` · QC: `scripts/qc_figure4_v4.py` → **30 / 30 PASS**
(report in `figure4_v4_qc_report.md`). Python 3.6.8, pandas 0.24.1, numpy 1.16.6,
matplotlib 3.0.3.

Panel 4c is rebuilt as an 8 × 3 functional annotation matrix. Panels 4a, 4b and 4d are
drawn by **importing the frozen v3 builder and calling its own panel functions**
(`build_figure4_v3.panel_a / panel_b / panel_d`), so their construction is unchanged; only
the point sizes are scaled by the canvas ratio (1.0943), which leaves the *printed* sizes
at a 180 mm page width identical to Figure 4 v3.

---

## 1. Source files read

| Purpose | File |
|---|---|
| corrected / audited representative themes: `display_theme`, `slot`, `source_database`, `p_BH`, `exact_source_term`, `fold_enrichment`, `overlap` | `revision_figures/figure4_final/tables/figure4c_displayed_themes.tsv` |
| module_id → authoritative label | `revision_figures/figure5_cellcycle/module_id_to_final_label.tsv` |
| 4b module sizes / order | `revision_figures/figure4_final/tables/figure4b_module_sizes.tsv` |
| 4d BH-adjusted *P* (complete all-12 family) | `revision_figures/figure4_enrichment_revision/tables/figure4_module_expression_all12.tsv` |
| 4d score distributions | `benchmark/revision_minor09/module_scores_gse63898.tsv` |
| 4a flow counts, panel geometry, palette, type hierarchy | `revision_figures/figure4_final_v3/scripts/build_figure4_v3.py` (imported, not copied) |

## 2. No analyses were rerun

No enrichment / ORA, no differential expression, no STRING mapping or filtering, no
node-priority filtering, no DEWR, no Leiden, no module scoring and no hypothesis test is
executed anywhere in this build. The script reads the tables above and draws. QC asserts:

* 4b sizes `.equals()` the frozen table, 12 modules, sum = 191.
* 4d BH *P* values compared with `==` (bit-exact, `float_precision="round_trip"`) against
  the all-12 table; `BH_family` is still `all 12 frozen K-MAD modules` over 12 rows — the
  correction was **not** recomputed on the seven displayed modules.
* 4d cohort sizes recomputed from the score matrix: cirrhosis n = 168, HCC n = 228.
* Each 4c tile's BH *P* and `source_database` are bit-exact against
  `figure4c_displayed_themes.tsv`.
* 4a flow literals unchanged: 605 / 543 / 19,557 / 352 / 1,070 / 213 / 864 / 195 / 752 /
  368 / 12 modules / 191 assigned / 4 unassigned.

## 3. No frozen output was overwritten

Everything written by this build is under `revision_figures/figure4_final_v4/`. QC check 30
compares the newest mtime under `figure4_final/`, `figure4_final_v2/`, `figure4_final_v3/`,
`figure4_enrichment_revision/` and `figure5_cellcycle/` against the build start time —
none changed. Figure 4 v2 and v3 remain intact and citable.

## 4. The 8 modules shown in 4c (rows, top to bottom)

1. Cell-cycle execution
2. CYP/xenobiotic detoxification
3. Amino acid/one-carbon/tryptophan metabolism
4. Bile acid/sterol transport
5. Lipoprotein/cholesterol remodeling
6. Chemokine recruitment
7. Stress-responsive transcription
8. ECM/fibrosis/invasion

The **Epithelial/ductular marker** module is not among them (it remains in 4b, where the
complete 12-module partition must be shown). No Reactome term is used: the 23 drawn cells
are 10 GO BP, 7 KEGG and 6 Hallmark.

## 5. Displayed theme labels per module

Each label is a **shortening** of the frozen `display_theme` — words dropped or a trailing
database qualifier removed, never words added (QC enforces token containment against the
source table). "↵" marks the line break used in the tile.

| Module | Theme 1 | Theme 2 | Theme 3 |
|---|---|---|---|
| Cell-cycle execution | Mitotic cell-cycle ↵ progression *(H)* | Cell cycle *(K)* | Spindle assembly ↵ checkpoint *(G)* |
| CYP/xenobiotic detoxification | Cytochrome P450 ↵ xenobiotic metabolism *(K)* | Epoxygenase / ↵ arachidonic acid pathway *(G)* | Xenobiotic metabolism *(H)* |
| Amino acid/one-carbon/tryptophan metabolism | Glutamate / dicarboxylic ↵ acid metabolism *(G)* | Cysteine, methionine, ↵ glycine/serine metabolism *(K)* | Kynurenine / tryptophan ↵ catabolism *(G)* |
| Bile acid/sterol transport | Cholesterol and sterol ↵ metabolism *(G)* | Bile secretion, primary ↵ bile-acid biosynthesis *(K)* | Bile acid and bile salt ↵ transport *(G)* |
| Lipoprotein/cholesterol remodeling | Cholesterol metabolism *(K)* | Lipoprotein particle ↵ remodeling *(G)* | — **blank** |
| Chemokine recruitment | Chemokine-mediated ↵ signalling *(G)* | Chemokine / cytokine ↵ receptor signalling *(K)* | Inflammatory response *(H)* |
| Stress-responsive transcription | TNF-alpha / NF-kB ↵ signalling *(H)* | Positive regulation ↵ of transcription *(G)* | Stress-response ↵ signalling *(H)* |
| ECM/fibrosis/invasion | TGF-beta signalling *(K)* | Fibrinolysis regulation *(G)* | Coagulation / ↵ angiogenesis *(H)* |

Content rules honoured:

* **ECM/fibrosis/invasion** shows only TGF-beta signalling, fibrinolysis regulation and
  coagulation / angiogenesis. The slot-4 term `Extracellular structure organization`
  (BH *P* = 0.0431) is not drawn, and no theme names "invasion".
* **Bile acid/sterol transport** leads with the two metabolism themes (sterol/cholesterol
  metabolism; bile secretion and primary bile-acid biosynthesis); the transport theme is the
  third, lowest-priority tile.
* Exact source terms, fold enrichments, overlap counts and unrounded BH values remain in the
  supplementary / source tables (`figure4c_displayed_themes.tsv` and the corrected all-terms
  ORA tables) and are not spelled out in the figure.

## 6. Intentionally blank cells

**One:** *Lipoprotein/cholesterol remodeling*, Theme 3. The corrected ORA yields only two
representative themes for that module, so the cell is left empty rather than padded. All
other 23 cells are occupied. (QC check 18 asserts this is the only blank.)

## 7. Panel 4c design

* **Rows** = 8 modules (labels wrapped to ≤ 2 lines, right-aligned, semibold, 11.8 pt).
* **Columns** = Theme 1 / 2 / 3, headed inside the panel.
* **Tile fill** = −log₁₀(BH-adjusted *P*) on a neutral light→dark ramp, 0–22 (observed max
  21.59, CYP/xenobiotic Theme 1). Tile text flips to white above −log₁₀ *P* = 9.
  A vertical colorbar labelled `−log₁₀(BH-adjusted P)` sits at the panel's right edge.
* **Source database** = a thin coloured strip on each tile's leading edge (GO BP green,
  KEGG blue, Hallmark red — the same three hues used elsewhere in Figure 4), with a
  "Source:" key right-aligned on the panel's subtitle line. Hue therefore encodes database
  only; the greyscale ramp encodes significance only.
* **Tile content** = short theme label (1–2 lines, centred) above a smaller
  `BH P = …` line. Values ≥ 0.01 are printed as decimals, below that in scientific notation.
* Title **"Representative biological annotation"**, subtitle **"Representative corrected
  over-representation themes per module"**.

## 8. Combined layout

Top row 4a (network reduction flow, 4.05 in ≈ 37 % of content width) + 4b (complete
12-module partition); middle row 4c full width; bottom row 4d full width keeping the v3
4 + 3 facet layout, shared y-axis title, shared legend and the frozen all-12 BH labels.

Canvas **11.60 × 17.06 in (295 × 433 mm)**, aspect 1.470.

## 9. Readability at journal scale

Reduced to a 180 mm page width (factor 0.611) the printed sizes are: panel letters 11.7 pt,
panel titles 8.3 pt, module labels 7.2 pt, 4c tile theme labels **6.0 pt**, 4c tile BH *P*
**5.2 pt**, 4d statistics 5.9 pt. Verified at full resolution and at approximate
journal-page display size; automated QC confirms no text leaves the canvas and no
text–text collision among the 320 drawn text objects.

**Caveat worth deciding on:** at 180 mm width the figure is ~265 mm tall, i.e. taller than a
standard portrait type area. Three ways to land it, in order of preference:

1. Submit as a full-page figure at ~165 mm width (243 mm tall); tile labels then print at
   5.5 pt, so raise `T_TILE` from `9.0 * S` to `9.8 * S` first.
2. Keep 180 mm and drop the per-tile *P* values (they duplicate the fill encoding and the
   supplementary table), which removes ~0.9 in of panel height — this is the
   `Figure4_main_v3` behaviour and the reason v3 omitted them.
3. Split 4c into a main-text matrix without *P* values plus a supplementary version with
   them.

## 10. Outputs

```
figures/Figure4_main_v4_withP.pdf  .png  .svg     11.60 x 17.06 in, 450 dpi PNG
figures/Figure4c_heatmap_withP.pdf .png  .svg     standalone panel 4c
scripts/build_figure4_v4.py
scripts/qc_figure4_v4.py
figure4_v4_build_summary.md
figure4_v4_qc_report.md
```

Fonts embedded (`pdf.fonttype = 42`); SVG keeps live text (`svg.fonttype = "none"`).
Section 3.3 and the manuscript text were not modified.
