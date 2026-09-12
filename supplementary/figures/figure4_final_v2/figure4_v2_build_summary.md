# Figure 4 — v2 publication redesign: build summary

Builder: `scripts/build_figure4_v2.py`  ·  QC: `scripts/qc_figure4_v2.py` (**19 / 19 PASS**)
Environment: Python 3.6.8, pandas 0.24.1, numpy 1.16.6, matplotlib 3.0.3.

---

## 1. Files reused from Figure 4 v1 / the corrected enrichment revision

Every number drawn in v2 is read at run time from an existing frozen table. No table is
written by this build, and no v1 file is modified (newest mtime under
`revision_figures/figure4_final/` remains 2026-09-08 21:30, i.e. before this build).

| Purpose | Source file |
|---|---|
| module_id → authoritative label | `revision_figures/figure5_cellcycle/module_id_to_final_label.tsv` |
| 4b module sizes | `revision_figures/figure4_final/tables/figure4b_module_sizes.tsv` |
| 4c representative themes (theme text, database, slot) | `revision_figures/figure4_final/tables/figure4c_displayed_themes.tsv` |
| 4d BH-adjusted *P* values (all-12 family) | `revision_figures/figure4_enrichment_revision/tables/figure4_module_expression_all12.tsv` |
| 4d score distributions | `benchmark/revision_minor09/module_scores_gse63898.tsv` |
| 4a flow counts | identical literals to v1 `build_figure4.py` `FLOW` (605 / 543 / 19,557 / 352 / 1,070 / 213 / 864 / 195 / 752 / 368 / 12 modules / 191 assigned / 4 unassigned) |

## 2. Confirmation that no statistical analysis changed

**Nothing was re-analysed.** This build performs no enrichment, no differential expression,
no STRING filtering, no node-priority filtering, no DEWR, no Leiden, no scoring and no
hypothesis test. It only reads and draws.

QC checks that assert this directly:

* 4b sizes object is `.equals()`-identical to the frozen v1 size table; the 12 sizes sum to 191.
* 4c themes are a strict subset of the frozen v1 `figure4c_displayed_themes.tsv` rows
  (same `display_theme`, `source_database` and `slot`); no term outside that file is drawn.
* 4d *P* values are compared with `==` (bit-exact, `float_precision="round_trip"`) against
  `figure4_module_expression_all12.tsv`; all 7 match exactly.
* 4d cohort sizes recomputed from the score matrix: cirrhosis n = 168, HCC n = 228 — unchanged.
* No Reactome term appears anywhere (databases drawn: GO_BP, KEGG, Hallmark).
* Module labels are taken only from `module_id_to_final_label.tsv`; no superseded string
  (`checkpoint-brake`, `Oncofetal/MET module`, `module activity`, protective/risk wording)
  reaches the rendered figure.

Module memberships, module sizes, module-expression scores, BH families, representative
module selection and labels are all unchanged from the frozen analysis.

## 3. Exact themes retained in 4c

Eight modules × up to three themes, in the frozen `slot` order (database tag: G = GO BP,
K = KEGG, H = Hallmark). No *P* value, fold enrichment or overlap count is printed.

| Module | Theme 1 | Theme 2 | Theme 3 |
|---|---|---|---|
| Cell-cycle execution | H Mitotic cell-cycle progression | K Cell cycle (KEGG) | G Spindle assembly checkpoint |
| CYP/xenobiotic detoxification | K Cytochrome P450 xenobiotic metabolism | G Epoxygenase / arachidonic acid pathway | H Xenobiotic metabolism (Hallmark) |
| Amino acid/one-carbon/tryptophan | G Glutamate / dicarboxylic acid metabolism | K Cysteine, methionine and glycine/serine metabolism | G Kynurenine / tryptophan catabolism |
| Bile acid/sterol transport | G Cholesterol and sterol metabolism | K Bile secretion and primary bile-acid biosynthesis | G Bile acid and bile salt transport |
| Lipoprotein/cholesterol remodeling | K Cholesterol metabolism | G Lipoprotein particle remodeling | — (only two corrected-ORA themes exist) |
| Chemokine recruitment | G Chemokine-mediated signalling | K Chemokine / cytokine receptor signalling | H Inflammatory response (Hallmark) |
| Stress-responsive transcription | H TNF-alpha / NF-kB signalling | G Positive regulation of transcription | H Stress-response signalling |
| ECM/fibrosis/invasion | K TGF-beta signalling | G Fibrinolysis regulation | H Coagulation / angiogenesis (Hallmark) |

## 4. What was removed from the crowded v1 panel

* **All *P*-value text.** v1 printed `"<DB tag>   BH <P>"` inside all 24 cells
  (`build_figure4.py:208`). v2 prints the database tag as a small coloured chip and the
  theme text only. The *P* values remain available in
  `figure4_final/tables/figure4c_displayed_themes.tsv` and in the corrected all-terms table.
* **The colour-graded significance heat encoding** of the v1 cards (cell fill scaled by
  −log10 *P*). Colour in v2 encodes only the source database (chip) and the module's
  biological category (left rule) — never a statistic.
* **One theme row:** `Extracellular structure organization` (ECM/fibrosis/invasion, slot 4,
  BH *P* = 0.0431) — the only slot-4 entry in the frozen table. Dropping it caps every
  module at three themes and gives a rectangular 8 × 3 reading grid.
* **The "Theme 1 / Theme 2 / Theme 3" column headers**, which duplicated information already
  carried by left-to-right order and collided with the panel subtitle.
* No module was removed: 4c still shows the same eight modules as v1 (the
  Epithelial/ductular marker, Checkpoint regulation, GH-IGF/JAK-STAT and
  Glycerolipid/monoacylglycerol modules were already absent in v1 and remain absent —
  Epithelial/ductular in particular has only 2-gene Wnt support after the background
  correction and is deliberately not given a representative-annotation row).

## 5. 4d layout change

v1 stacked the seven module facets in a single dense strip. v2 uses a **4 + 3 facet grid**
(row 1: CYP/xenobiotic detoxification, Amino acid/one-carbon/tryptophan, Bile acid/sterol
transport, Lipoprotein/cholesterol remodeling; row 2, centre-indented: Chemokine
recruitment, Stress-responsive transcription, ECM/fibrosis/invasion). All seven facets share
one y range (−2.36 to 1.65), y tick labels are drawn once per row, and a single rotated
"Module-expression score" label serves the whole panel. Each facet keeps its own
BH-adjusted *P* under the module name, and the Cirrhosis/HCC key appears once in a dedicated
heading strip above the grid rather than inside a facet.

## 6. Colour and typography decisions

**Colour.** Group identities are unchanged from the manuscript (Cirrhosis `#66C2E0`,
HCC `#F26B5B`). A four-category module palette replaces v1's per-module colours and is used
consistently in 4b (bar fill) and 4c (left rule): Proliferative / checkpoint `#C4756C`,
Hepatic metabolic `#5B8FB4`, Immune / stress `#7FA368`, Stromal / signalling / other
`#9585B5`. Database chips reuse three of those hues (G green, K blue, H red) so the reader
learns one palette, not two. Panel 4a encodes pipeline depth with a light→dark blue
progression ending on the frozen 12-module box. Colour never encodes a statistic anywhere in
the figure; a category key sits above the 4b bars and a G/K/H key above 4c.

**Typography.** One hierarchy across all four panels: panel letters 15 pt bold; panel titles
10 pt bold with a 7.6 pt muted subtitle placed above the axes; module names 8.4 pt semibold;
annotation text 8.0 pt; statistics and axis labels 7.4–7.8 pt in muted grey. Ink colours are
`#1B1B1B` (primary), `#3E3E3E` (secondary), `#7A7A7A` (muted), `#DCDCDC` (hairline). Spines
are reduced to a hairline bottom (4b) or hairline left+bottom (4d); grids are `#F4F4F4`.
Fonts are embedded (`pdf.fonttype = 42`, `svg.fonttype = "none"`).

## 7. Remaining readability issues

1. **Vertical whitespace between 4c and 4d** in the combined figure is generous (~1 in at
   15.2 × 17.0 in). It reads as intentional section separation, but a typesetter could
   reclaim it by lowering the `outer` gridspec `hspace` from 0.26.
2. **4a's "368 K-Agent semantic-valid" callout** is set at 5.9 pt — the smallest type in the
   figure. It is legible at 100 % but is the first thing to suffer if the figure is reduced
   below ~85 % of page width.
3. **4b's category key** spans most of the panel width; at very narrow column widths it would
   need to wrap to two rows.
4. **Lipoprotein/cholesterol remodeling shows two themes, not three**, so its 4c row has an
   empty third column. This is a genuine property of the corrected ORA (only two representative
   themes exist), not a layout defect, and it is stated in the caption rather than padded.

No text-text collisions and no out-of-canvas text remain (QC checks 16–19).

## 8. Output paths

All under `revision_figures/figure4_final_v2/`:

```
figures/Figure4_main_v2.{pdf,png,svg}          combined main-text figure (15.2 x 17.0 in, 600 dpi PNG)
figures/Figure4a_network_reduction_v2.{pdf,png}
figures/Figure4b_complete_partition_v2.{pdf,png}
figures/Figure4c_functional_annotation_v2.{pdf,png}
figures/Figure4d_module_expression_v2.{pdf,png}
scripts/build_figure4_v2.py
scripts/qc_figure4_v2.py
figure4_v2_build_summary.md
```

Figure 4 v1 (`revision_figures/figure4_final/`) is untouched and remains the analytical
reference.

## 9. Final recommendation

**PASS WITH MINOR VISUAL EDITS.**

The redesign is analytically identical to v1 (19/19 QC), reads as one coherent figure with a
single palette and type hierarchy, and is legible at manuscript page width. The only edits
worth considering before submission are cosmetic and listed in section 7 — chiefly tightening
the 4c→4d gap and, if the journal reduces the figure below ~85 % width, enlarging the 4a
side-callout type. Neither affects any reported value.
