# Figure 4 v4 — QC report

`scripts/qc_figure4_v4.py` · **30 / 30 checks passed**

| # | Check | Result | Detail |
|---|---|---|---|
| 1 | 4a/4b/4d are drawn by the frozen v3 panel functions | PASS | imported from bib-kmad/revision_figures/figure4_final_v3/scripts/build_figure4_v3.py |
| 2 | 4a flow counts unchanged from v3 | PASS |  |
| 3 | 4b sizes identical to the frozen table | PASS |  |
| 4 | 4d BH P values bit-exact vs the frozen all-12 table | PASS |  |
| 5 | 4d BH family is still the complete all-12 family | PASS |  |
| 6 | 4d cohort sizes recomputed: 168 / 228 | PASS |  |
| 7 | 4d facet set unchanged (4 metabolic + 3 tissue-context) | PASS |  |
| 8 | point sizes scale uniformly with the canvas (printed sizes = v3) | PASS | scale = 1.0943 |
| 9 | 4c is an 8 x 3 matrix over the 8 representative modules | PASS |  |
| 10 | 4c omits the Epithelial/ductular marker module | PASS |  |
| 11 | 4c contains no Reactome term | PASS | GO_BP, Hallmark, KEGG |
| 12 | every 4c cell is a corrected audited theme, shortened only | PASS |  |
| 13 | every 4c BH P is bit-exact vs figure4c_displayed_themes.tsv | PASS |  |
| 14 | ECM shows only TGF-beta / fibrinolysis / coagulation-angiogenesis | PASS | TGF-beta signalling \| Fibrinolysis regulation \| Coagulation / angiogenesis |
| 15 | 'Extracellular structure organization' (slot 4) is not drawn | PASS |  |
| 16 | no 4c theme names invasion | PASS |  |
| 17 | bile-acid module leads with metabolism themes, transport last | PASS | Cholesterol and sterol metabolism \| Bile secretion, primary bile-acid biosynthesis \| Bile acid and bile salt transport |
| 18 | exactly one intentionally blank cell (Lipoprotein theme 3) | PASS | [('seed42_r1_5_module_09', 3)] |
| 19 | fill encodes -log10(BH P) over the observed range | PASS | range 0-22, observed max 21.59 |
| 20 | no Reactome anywhere in the rendered figure | PASS |  |
| 21 | 'Epithelial/ductular marker' appears only in 4b | PASS |  |
| 22 | source-database key and colorbar are rendered | PASS |  |
| 23 | all 12 'n = X' bar labels rendered | PASS |  |
| 24 | every 4a flow count rendered | PASS |  |
| 25 | all 7 4d BH mantissas rendered | PASS |  |
| 26 | 4c BH P labels rendered in every occupied cell | PASS | 30 'BH' labels (expected 30 = 23 tiles + 7 facets) |
| 27 | no rendered text leaves the 1160 x 1705 canvas | PASS |  |
| 28 | no text-text collision at render size | PASS |  |
| 29 | 4c tile text >= 6 pt at a 180 mm page width | PASS | tile label 6.0 pt, BH P 5.2 pt, module label 7.2 pt |
| 30 | no frozen v1 / v2 / v3 / source-table file was overwritten | PASS | {} |

Rendered checks read the published `figures/Figure4_main_v4_withP.svg`;
geometry checks re-render the combined figure in memory and test the window
extents of all 175 drawn text objects.
