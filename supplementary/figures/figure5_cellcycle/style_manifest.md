# Figure 5 style manifest

- Font: original scripts use ggplot2/matplotlib default sans-serif; revised figure uses Arial with DejaVu Sans fallback.
- Base sizes: original enrichment base 13, title 22, subtitle 16; original boxplot base 16, title 18, axis title 16. Composite sizes are proportionally reduced while preserving hierarchy.
- Panel letters: bold lowercase, 16 pt, upper-left.
- Cirrhosis: `#66C2E0` (original light blue).
- HCC: `#F26B5B` (original salmon/red).
- Hallmark: `#EABFBB` (original pink).
- GO BP: `#91AD5A` (original green).
- KEGG: `#93BED9` (original blue).
- Reactome reference only: `#F5D18B`; omitted from revised Panel b.
- Boxplots: black 0.65-pt outline, width analogous to 0.58 grouped boxes, fill alpha 0.86; outliers suppressed because all samples are shown as jittered points.
- Points: original size 1.8 and alpha 0.45; revised raster-equivalent marker size 9 points squared and alpha 0.45.
- Enrichment bars: horizontal, width 0.72, alpha 0.82, ordered by database and adjusted P; white background.
- Background/grid: white/classic; only light-gray x-grid in enrichment panels.
- P-value annotation: enrichment adjusted P in italic firebrick `#B22222`; boxplot P is bold black, matching the original boxplot script.
- Exports: panel PNG/PDF/SVG; PNG at 300 DPI. Standalone a/c/d 7.6 x 5.8 in, b 12.0 x 6.2 in; composite 17.5 x 12.5 in.
