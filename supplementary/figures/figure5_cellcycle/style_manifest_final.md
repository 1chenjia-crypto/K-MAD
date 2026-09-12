# Figure 5 final style manifest

Extracted from the original manuscript plotting scripts
(`runs/GSE63898_verify/cell_cycle/other_gene/barplot_kong.R`, `module_score_boxplot.R`,
`correlation.R`, `cell_cycle/plot/veen_plot.py`). No new palette or journal style was introduced.

| Element | Value | Origin |
|---|---|---|
| Font family | Arial with DejaVu Sans fallback | original ggplot2/matplotlib sans-serif |
| Panel letters | bold lowercase, 16 pt, upper-left | manuscript convention |
| Panel titles | bold, 12 pt, left-aligned | manuscript convention |
| Cirrhosis | `#66C2E0` | original light blue |
| HCC | `#F26B5B` | original salmon/red |
| Hallmark | `#EABFBB` | original pink |
| GO BP | `#91AD5A` | original green |
| KEGG | `#93BED9` | original blue |
| Reactome | `#F5D18B` — reference only, **absent from Figure 5** | original yellow |
| Disease-status-adjusted point (panel d) | `#78629A` | neutral fourth tone, forest plot only |
| P-value annotation | italic firebrick `#B22222`, italic capital P | `barplot_kong.R` |
| Enrichment bars | horizontal, width 0.72, alpha 0.82, ordered by database then adjusted P | `barplot_kong.R` |
| Enrichment term labels | italic black, inside the bar when they fit, else just past the bar end | `barplot_kong.R` (inside-bar placement at 0.43x bar length) |
| Enrichment x-axis | `-log10(adjusted P value)`, upper limit 1.42x max, light-grey x-grid only | `barplot_kong.R` (1.28x) |
| Boxplots | black 0.65-pt outline, width 0.30 grouped, fill alpha 0.86, outliers hidden | `module_score_boxplot.R` |
| Jittered points | marker size 9, alpha 0.45, jitter +/-0.075, seed 42 | original size 1.8 / alpha 0.45 |
| Background/grid | white, classic; grid only on enrichment x-axis | `theme_classic` |
| Forest plot | white ground, grey `#555555` interval lines with end caps, dashed grey reference at r = 0, numeric columns on a separate axis | new plot type, manuscript tones |
| Exports | PNG (300 dpi), PDF, SVG; `pdf.fonttype`/`ps.fonttype` 42, `svg.fonttype` none | text stays editable |
| Dimensions | a 7.6x5.8 in, b 12.4x6.4 in, c 7.6x5.8 in, d 9.2x5.0 in, composite 17.5x12.2 in | |
