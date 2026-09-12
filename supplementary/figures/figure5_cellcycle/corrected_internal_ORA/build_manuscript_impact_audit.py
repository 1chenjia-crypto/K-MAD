#!/usr/bin/env python3
"""Step 9: which manuscript-facing revision outputs carry values or labels made stale
by the corrected ORA. Read-only; nothing is redrawn or rewritten automatically."""

import os
from pathlib import Path
import pandas as pd

ROOT = Path(os.environ.get("KMAD_PROJECT_ROOT", "."))
OUT = Path(__file__).resolve().parent
FIG = OUT.parent

corr = pd.read_csv(OUT / "corrected_internal_ORA_testing_family.tsv", sep="\t")
piv = corr.pivot(index="module_id", columns="database", values="n_terms_significant")
char = pd.read_csv(ROOT / "bib-kmad/benchmark/revision_c5/kmad_complete_module_characterization.tsv", sep="\t")
lab = pd.read_csv(FIG / "module_id_to_final_label.tsv", sep="\t")
labmap = dict(zip(lab.module_id, lab.authoritative_label))

rows = []


def add(f, sec, mid, legacy, corrected, req, action):
    rows.append({"file": f, "section_or_panel": sec, "module_id": mid,
                 "legacy_term_or_value": legacy, "corrected_term_or_value": corrected,
                 "requires_update": req, "recommended_action": action})


# 1. Complete characterization table: legacy E1 significant-term counts, all 12 modules.
for _, r in char.iterrows():
    m = r["module_id"]
    p = piv.loc[m]
    legacy = "GO_BP %d / KEGG %d / Hallmark %d" % (r["GO_BP_sig_term_count"],
                                                   r["KEGG_sig_term_count"],
                                                   r["Hallmark_sig_term_count"])
    new = "GO_BP %d / KEGG %d / Hallmark %d" % (p["GO_BP"], p["KEGG"], p["Hallmark"])
    add("bib-kmad/benchmark/revision_c5/kmad_complete_module_characterization.tsv",
        "Supplementary module characterization table", m, legacy, new,
        "yes" if legacy != new else "no",
        "regenerate the *_sig_term_count and *_top_terms columns from "
        "corrected_internal_ORA_all_terms.tsv; frozen file must not be edited in place")

# 2. Module 08 / 11 label carriers.
add("bib-kmad/benchmark/revision_c5/kmad_complete_module_characterization.tsv",
    "functional_label column", "seed42_r1_5_module_08",
    "Oncofetal/progenitor-MET/Wnt module", labmap["seed42_r1_5_module_08"], "yes",
    "use module_id_to_final_label.tsv as the join key; MET has 0 corrected significant terms")
add("bib-kmad/benchmark/revision_c5/kmad_complete_module_characterization.tsv",
    "functional_label column", "seed42_r1_5_module_11",
    "Checkpoint-brake module", labmap["seed42_r1_5_module_11"], "yes",
    "replace legacy terminology in manuscript-facing text")
add("bib-kmad/benchmark/revision_c5/semantic_coherence_size_matched.tsv",
    "module_label column", "seed42_r1_5_module_06/07/08",
    "cyclically shifted labels", "join by module_id", "yes",
    "cite semantic_coherence_size_matched_RELABELLED.tsv; frozen file left unchanged")

# 3. Figure 5b and its derived statistics.
add("revision_figures/figure5_cellcycle/panel_b_final_plot_data.tsv",
    "Figure 5b bars", "seed42_r1_5_module_03/11",
    "6 + 6 bars, legacy B=20000 adjusted P", "6 + 4 bars, corrected adjusted P", "yes",
    "superseded by panel_b_corrected_plot_data.tsv")
add("revision_figures/figure5_cellcycle/panel_b_final_complete_source_inventory.tsv",
    "Figure 5b term counts", "seed42_r1_5_module_03/11",
    "143 and 126 significant terms", "113 and 95 significant terms", "yes",
    "superseded by panel_b_corrected_complete_source_inventory.tsv")
add("revision_figures/figure5_cellcycle/panel_b_final_term_redundancy.tsv",
    "Figure 5b annotation", "seed42_r1_5_module_03/11",
    "term-set Jaccard 0.0935; mean cross-term 0.0275",
    "term-set Jaccard 0.0722; mean cross-term 0.0294", "yes",
    "superseded by corrected_functional_sublayer_term_redundancy.tsv")
add("bib-kmad/benchmark/revision_c5/functional_sublayer_term_redundancy.tsv",
    "frozen redundancy table (all 4 comparisons)", "all",
    "computed from legacy E1 significant-term sets",
    "primary comparison recomputed; 3 secondary metabolic comparisons NOT recomputed", "yes",
    "recompute the three secondary comparisons if they are cited, or drop them from the text")
add("revision_figures/figure5_cellcycle/Figure5_final_composite.*",
    "Figure 5 composite", "panel b", "legacy panel b", "corrected panel b", "yes",
    "use Figure5_corrected_composite.*; panels a/c/d are unchanged")

# 4. Text carriers.
for f, sec in (("revision_figures/figure5_cellcycle/figure5_step7_section_3_4_final.md", "Section 3.4 paragraph 2"),
               ("revision_figures/figure5_cellcycle/figure5_step8_caption_final.md", "Figure 5 caption panel b"),
               ("revision_figures/figure5_cellcycle/FIGURE5_FINAL_REPORT.md", "sections 2, 5, 10, 11")):
    add(f, sec, "seed42_r1_5_module_03/11",
        "143/126 terms; Jaccard 0.0935 and 0.0275; tied Apoptosis/E2F Targets note",
        "113/95 terms; Jaccard 0.0722 and 0.0294; tie note no longer applicable", "yes",
        "replaced by figure5_step10_section_3_4_corrected.md / "
        "figure5_step11_caption_corrected.md")
add("revision_figures/figure5_cellcycle/figure5_step2_jaccard_provenance.md",
    "Jaccard provenance", "seed42_r1_5_module_03/11",
    "0.0935 and 0.0275 from legacy E1 term sets",
    "definitions unchanged; values recomputed on corrected term sets", "partial",
    "keep as the provenance record for the legacy values; cite "
    "corrected_jaccard_reproduction.md for the corrected ones")

# 5. Reactome-based internal characterization: incompatible with the revised design.
add("bib-kmad/benchmark/revision_c5/kmad_complete_module_characterization.tsv",
    "Reactome_note column", "all", "Reactome reported alongside internal characterization",
    "Reactome reserved for the standardized external benchmark", "flag",
    "INCOMPATIBLE with revised design if read as internal characterization; keep the note "
    "explicit that Reactome is benchmark-only")
add("runs/GSE63898/DEWR_result_main/.../module_functional_labels.csv",
    "Reactome_Top10_Terms column, auto functional labels", "all",
    "labels derived partly from Reactome, on the legacy Enrichr background",
    "not usable for revised internal characterization", "flag",
    "INCOMPATIBLE with revised design; do not cite as revised characterization. Auto labels "
    "are also unreliable (module 08 auto-labelled 'drug metabolism / cytochrome p450')")
add("runs/GSE63898_verify/cell_cycle/other_gene/enrichment_bubble_final/*",
    "original Figure 4b bubble inputs", "seed42_r1_5_module_03",
    "legacy E1 + Reactome bubble data", "not regenerated in this pass", "flag",
    "historical artefact; excluded from the revised figure set")

# 6. Statistics deliberately NOT affected.
for f, sec, why in (
        ("bib-kmad/benchmark/revision_c5/enrichment_specificity_size_matched.tsv",
         "E2 size-matched specificity", "different question, 605-gene background + size-matched nulls"),
        ("bib-kmad/benchmark/revision_c5/semantic_coherence_size_matched.tsv",
         "E2 semantic coherence", "semantic matrix analysis, independent of ORA background"),
        ("bib-kmad/benchmark/revision_minor09/*", "Figure 5c/5d inputs", "module-expression scores and correlations"),
        ("revision_figures/figure5_cellcycle/panel_a_final_*.tsv", "Figure 5a", "set overlaps only"),
        ("revision_figures/figure5_cellcycle/panel_c_final_*.tsv", "Figure 5c", "frozen scores + Wilcoxon/BH"),
        ("revision_figures/figure5_cellcycle/panel_d_final_plot_data.tsv", "Figure 5d", "frozen Pearson results")):
    add(f, sec, "all", "unchanged", "unchanged", "no", "NOT affected by the ORA background: " + why)

df = pd.DataFrame(rows)[["file", "section_or_panel", "module_id", "legacy_term_or_value",
                         "corrected_term_or_value", "requires_update", "recommended_action"]]
df.to_csv(OUT / "corrected_ORA_manuscript_impact_audit.tsv", sep="\t", index=False)
print("rows: %d" % len(df))
print(df.requires_update.value_counts().to_string())
print("\nfiles requiring update:")
for f in sorted(set(df[df.requires_update == "yes"]["file"])):
    print("  " + f)
print("\nflagged as incompatible with the revised design:")
for f in sorted(set(df[df.requires_update == "flag"]["file"])):
    print("  " + f)
