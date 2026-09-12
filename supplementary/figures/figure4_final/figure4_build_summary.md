# Figure 4 — build summary

Plotting and assembly only. Enrichment was **not** re-run; frozen module memberships were read-only; no historical figure or frozen table was overwritten; the manuscript was not modified. QC: **19/19 PASS** (`scripts/qc_figure4.py`).

## 1-2. Source tables

| Role | Path |
|---|---|
| Corrected ORA, all 12 modules x 3 databases | `agent_protein/revision_figures/figure4_enrichment_revision/tables/figure4_enrichment_all12_corrected.tsv` |
| Panel 4c candidate annotations (audited) | `agent_protein/revision_figures/figure4_enrichment_revision/tables/figure4c_candidate_annotations.tsv` |
| All-12 module-expression statistics | `agent_protein/revision_figures/figure4_enrichment_revision/tables/figure4_module_expression_all12.tsv` |
| Enrichment revision summary | `agent_protein/revision_figures/figure4_enrichment_revision/figure4_enrichment_revision_summary.md` |
| Frozen 12-module partition | `agent_protein/bib-kmad/revision_frozen_benchmark_r1_5_20260901/03_ablation_A0_A6/source_partitions/A6_full_kmad/all_modules.csv` |
| Authoritative module labels | `agent_protein/revision_figures/figure5_cellcycle/module_id_to_final_label.tsv` |
| Frozen GSE63898 module scores | `agent_protein/bib-kmad/benchmark/revision_minor09/module_scores_gse63898.tsv` |
| Panel 4a network-size chain | `agent_protein/bib-kmad/benchmark/revision_minor03_06/string_resource_audit.md (rows S3-S5)` |
| Panel 4a network / partition endpoint | `agent_protein/bib-kmad/benchmark/revision_minor10/density_null_manifest.json` |

Corrected ORA framework, unchanged from the audit: GO BP universe 14,697; KEGG 8,078; Hallmark 4,383; database-specific local GMT-union backgrounds; BH within each module x database family; Reactome excluded; all 12 modules analysed; no historical ~20,000-gene background statistic reused.

## 3. Final module names and sizes (panel 4b)

| Module | n | Category |
|---|---|---|
| CYP/xenobiotic detoxification module | 30 | Hepatic metabolism |
| Chemokine recruitment module | 28 | Immune / stress |
| Cell-cycle execution module | 28 | Proliferation / checkpoint |
| Stress-responsive transcription module | 24 | Immune / stress |
| ECM/fibrosis/invasion module | 21 | Stromal / epithelial |
| GH-IGF/JAK-STAT signaling module | 16 | Signaling / other |
| Amino acid/one-carbon/tryptophan metabolism module | 12 | Hepatic metabolism |
| Epithelial/ductular marker module | 8 | Stromal / epithelial |
| Lipoprotein/cholesterol remodeling module | 8 | Hepatic metabolism |
| Bile acid/sterol transport module | 7 | Hepatic metabolism |
| Checkpoint regulation module | 6 | Proliferation / checkpoint |
| Glycerolipid/monoacylglycerol metabolism module | 3 | Hepatic metabolism |

Total 191 assigned genes; 4 of the 195 network genes are unassigned. Verified against the frozen manifest before plotting.

## 4. Themes displayed in panel 4c

8 modules, 24 cells. **Every cell is one exact corrected enrichment term**; the display theme is a descriptive label and no merged theme carries a synthetic P value. Epithelial/ductular marker is deliberately omitted.

| Module | Slot | Display theme | DB | Exact source term | Overlap | BH-adjusted P |
|---|---|---|---|---|---|---|
| Cell-cycle execution | 1 | Mitotic cell-cycle progression | Hallmark | G2-M Checkpoint | 16/200 | 5.43e-16 |
| Cell-cycle execution | 2 | Cell cycle (KEGG) | KEGG | Cell cycle | 7/124 | 3.35e-08 |
| Cell-cycle execution | 3 | Spindle assembly checkpoint | GO BP | Mitotic Spindle Assembly Checkpoint Signaling (GO:0007094) | 5/26 | 3.75e-08 |
| CYP/xenobiotic detoxification | 1 | Cytochrome P450 xenobiotic metabolism | KEGG | Metabolism of xenobiotics by cytochrome P450 | 15/76 | 2.6e-22 |
| CYP/xenobiotic detoxification | 2 | Epoxygenase / arachidonic acid pathway | GO BP | Epoxygenase P450 Pathway (GO:0019373) | 9/17 | 3.98e-20 |
| CYP/xenobiotic detoxification | 3 | Xenobiotic metabolism (Hallmark) | Hallmark | Xenobiotic Metabolism | 11/200 | 3.9e-11 |
| Amino acid/one-carbon/tryptophan metabolism | 1 | Glutamate / dicarboxylic acid metabolism | GO BP | Glutamate Metabolic Process (GO:0006536) | 4/20 | 1.09e-07 |
| Amino acid/one-carbon/tryptophan metabolism | 2 | Cysteine, methionine and glycine/serine metabolism | KEGG | Cysteine and methionine metabolism | 4/50 | 1.36e-05 |
| Amino acid/one-carbon/tryptophan metabolism | 3 | Kynurenine / tryptophan catabolism | GO BP | Kynurenine Metabolic Process (GO:0070189) | 2/8 | 0.00038 |
| Bile acid/sterol transport | 1 | Cholesterol and sterol metabolism | GO BP | Sterol Metabolic Process (GO:0016125) | 4/60 | 6.22e-07 |
| Bile acid/sterol transport | 2 | Bile secretion and primary bile-acid biosynthesis | KEGG | Bile secretion | 4/90 | 3.93e-06 |
| Bile acid/sterol transport | 3 | Bile acid and bile salt transport | GO BP | Bile Acid And Bile Salt Transport (GO:0015721) | 2/23 | 0.000743 |
| Lipoprotein/cholesterol remodeling | 1 | Cholesterol metabolism | KEGG | Cholesterol metabolism | 2/50 | 0.000561 |
| Lipoprotein/cholesterol remodeling | 2 | Lipoprotein particle remodeling | GO BP | High-Density Lipoprotein Particle Remodeling (GO:0034375) | 1/15 | 0.0275 |
| Chemokine recruitment | 1 | Chemokine-mediated signalling | GO BP | Cellular Response To Chemokine (GO:1990869) | 9/59 | 1.85e-13 |
| Chemokine recruitment | 2 | Chemokine / cytokine receptor signalling | KEGG | Chemokine signaling pathway | 13/192 | 2.19e-13 |
| Chemokine recruitment | 3 | Inflammatory response (Hallmark) | Hallmark | TNF-alpha Signaling via NF-kB | 8/200 | 7.53e-05 |
| Stress-responsive transcription | 1 | TNF-alpha / NF-kB signalling | Hallmark | TNF-alpha Signaling via NF-kB | 16/200 | 3.21e-16 |
| Stress-responsive transcription | 2 | Positive regulation of transcription | GO BP | Positive Regulation Of Transcription By RNA Polymerase II (GO:0045944) | 13/938 | 1.55e-07 |
| Stress-responsive transcription | 3 | Stress-response signalling | Hallmark | UV Response Up | 5/158 | 0.0128 |
| ECM/fibrosis/invasion | 1 | TGF-beta signalling | KEGG | TGF-beta signaling pathway | 6/94 | 2.21e-06 |
| ECM/fibrosis/invasion | 2 | Fibrinolysis regulation | GO BP | Negative Regulation Of Fibrinolysis (GO:0051918) | 3/11 | 0.000188 |
| ECM/fibrosis/invasion | 3 | Coagulation / angiogenesis (Hallmark) | Hallmark | Coagulation | 5/138 | 0.00116 |
| ECM/fibrosis/invasion | 4 | Extracellular structure organization | GO BP | Extracellular Structure Organization (GO:0043062) | 2/109 | 0.0431 |

Full term-level statistics remain in `figure4_enrichment_all12_corrected.tsv`.

## 5. All-12 BH-adjusted P values used in panel 4d

Cirrhosis n = 168, HCC n = 228; two-sided Mann-Whitney on the frozen module-expression scores; BH across **all 12** modules, not the seven displayed.

| Displayed module | median cirrhosis | median HCC | mean difference | BH-adjusted P |
|---|---|---|---|---|
| CYP/xenobiotic detoxification | +0.488 | -0.193 | -0.734 | 2.87e-43 |
| Chemokine recruitment | +0.692 | -0.496 | -1.078 | 4.68e-53 |
| Stress-responsive transcription | +0.522 | -0.449 | -0.914 | 3.4e-50 |
| ECM/fibrosis/invasion | +0.449 | -0.367 | -0.758 | 1.22e-46 |
| Amino acid/one-carbon/tryptophan metabolism | +0.492 | -0.345 | -0.830 | 7.64e-56 |
| Lipoprotein/cholesterol remodeling | +0.640 | -0.405 | -1.006 | 8.17e-45 |
| Bile acid/sterol transport | +0.249 | -0.124 | -0.426 | 7.64e-25 |

Effect sizes and bootstrap CIs are retained in the source table and are deliberately not drawn in the panel.

## 6. Labels that remain biologically ambiguous

Carried forward from the enrichment audit; **none was renamed here**, and panel 4b shows the
frozen names as instructed.

- **ECM/fibrosis/invasion** — the corrected evidence is TGF-β signalling, fibrinolysis regulation
  and coagulation/angiogenesis. "Extracellular structure organization" survives only at
  BH = 0.043, and **no corrected term supports "invasion"**. Panel 4c therefore never displays
  "invasion", but panel 4b still carries the frozen label. This is the largest remaining
  label/evidence mismatch in the figure.
- **Bile acid/sterol transport** — metabolism outranks transport by roughly three orders of
  magnitude (BH 6.2 × 10⁻⁷ vs 7.4 × 10⁻⁴). Panel 4c orders the themes accordingly, but the frozen
  label still leads with "transport".
- **Epithelial/ductular marker** — "ductular" is not supported by any corrected term; the module
  has 0 significant KEGG and 0 significant Hallmark terms. Omitted from 4c for that reason, but
  present in 4b.

## 7. Visual compromises

- Panel 4c was transposed (modules as columns, theme slots as rows). Modules-as-rows gave cells
  with roughly an 8:1 aspect at journal width and unreadably small text.
- Panel 4c shows at most four themes per module; ECM/fibrosis/invasion is the only module with
  four. Remaining significant terms stay in the source tables.
- Panel 4d omits effect sizes and confidence intervals to keep seven facets legible; they are in
  `figure4d_displayed_modules.tsv`.
- Panel 4d facets share one y axis, so only the leftmost facet carries tick labels.
- Panel 4b uses five category colours rather than twelve module colours.

## 8. Generated files

```
figures/Figure4a_network_reduction.{pdf,png}
figures/Figure4b_complete_partition.{pdf,png}
figures/Figure4c_functional_annotation.{pdf,png}
figures/Figure4d_module_expression.{pdf,png}
figures/Figure4_main.{pdf,png,svg}
tables/figure4b_module_sizes.tsv
tables/figure4c_displayed_themes.tsv
tables/figure4d_displayed_modules.tsv
scripts/build_figure4.py
scripts/qc_figure4.py
```

## 9. Recommendation

**PASS for review**, with one decision outstanding.

The figure is internally consistent and every displayed number traces to a corrected, audited
source. The blocker is editorial rather than statistical: **panel 4b displays "ECM/fibrosis/
invasion" while panel 4c, in the same figure, shows that module's corrected enrichment as TGF-β,
fibrinolysis and coagulation.** A reader comparing the two panels will notice that "invasion"
has no supporting theme. The same, milder tension applies to "Bile acid/sterol transport".

I did not rename anything. If you decide to revise those labels, panel 4b and the label manifest
are the only places that change; panels 4c and 4d are unaffected.
