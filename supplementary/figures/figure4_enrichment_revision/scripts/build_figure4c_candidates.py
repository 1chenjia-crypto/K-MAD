#!/usr/bin/env python3
"""Item 6: candidate Figure 4c annotations. Themes are proposed only where a corrected
significant term directly supports them; every theme carries its exact source term(s) and
term-level BH-adjusted P. No P value is assigned to a merged theme."""
import os
from pathlib import Path
import pandas as pd
ROOT = Path(os.environ.get("KMAD_PROJECT_ROOT", "."))
CORR = ROOT / "bib-kmad/revision_figures/figure5_cellcycle/corrected_internal_ORA"
OUT = Path(__file__).resolve().parent.parent
d = pd.read_csv(CORR / "corrected_internal_ORA_all_terms.tsv", sep="\t", float_precision="round_trip")
s = d[d.BH_adjusted_P < 0.05]
# (module_id, display theme, database, exact term substrings)
SPEC = [
 ("seed42_r1_5_module_03","Mitotic cell-cycle progression","Hallmark",["G2-M Checkpoint","E2F Targets"]),
 ("seed42_r1_5_module_03","Spindle assembly checkpoint","GO_BP",["Mitotic Spindle Assembly Checkpoint Signaling"]),
 ("seed42_r1_5_module_03","Cell cycle (KEGG)","KEGG",["Cell cycle"]),
 ("seed42_r1_5_module_01","Cytochrome P450 xenobiotic metabolism","KEGG",["Metabolism of xenobiotics by cytochrome P450","Drug metabolism"]),
 ("seed42_r1_5_module_01","Epoxygenase / arachidonic acid pathway","GO_BP",["Epoxygenase P450 Pathway","Arachidonic Acid Metabolic Process"]),
 ("seed42_r1_5_module_01","Xenobiotic metabolism (Hallmark)","Hallmark",["Xenobiotic Metabolism"]),
 ("seed42_r1_5_module_07","Glutamate / dicarboxylic acid metabolism","GO_BP",["Glutamate Metabolic Process","Dicarboxylic Acid Metabolic Process"]),
 ("seed42_r1_5_module_07","Cysteine, methionine and glycine/serine metabolism","KEGG",["Cysteine and methionine metabolism","Glycine, serine and threonine metabolism"]),
 ("seed42_r1_5_module_07","Kynurenine / tryptophan catabolism","GO_BP",["Kynurenine Metabolic Process"]),
 ("seed42_r1_5_module_10","Cholesterol and sterol metabolism","GO_BP",["Cholesterol Metabolic Process","Sterol Metabolic Process"]),
 ("seed42_r1_5_module_10","Bile secretion and primary bile-acid biosynthesis","KEGG",["Bile secretion","Primary bile acid biosynthesis"]),
 ("seed42_r1_5_module_10","Bile acid and bile salt transport","GO_BP",["Bile Acid And Bile Salt Transport"]),
 ("seed42_r1_5_module_09","Cholesterol metabolism","KEGG",["Cholesterol metabolism"]),
 ("seed42_r1_5_module_09","Lipoprotein particle remodeling","GO_BP",["Very-Low-Density Lipoprotein Particle Remodeling","High-Density Lipoprotein Particle Remodeling"]),
 ("seed42_r1_5_module_02","Chemokine-mediated signalling","GO_BP",["Chemokine-Mediated Signaling Pathway","Cellular Response To Chemokine"]),
 ("seed42_r1_5_module_02","Chemokine / cytokine receptor signalling","KEGG",["Chemokine signaling pathway","Cytokine-cytokine receptor interaction"]),
 ("seed42_r1_5_module_02","Inflammatory response (Hallmark)","Hallmark",["TNF-alpha Signaling via NF-kB","Inflammatory Response"]),
 ("seed42_r1_5_module_04","TNF-alpha / NF-kB signalling","Hallmark",["TNF-alpha Signaling via NF-kB"]),
 ("seed42_r1_5_module_04","Stress-response signalling","Hallmark",["UV Response Up","Hypoxia"]),
 ("seed42_r1_5_module_04","Positive regulation of transcription","GO_BP",["Positive Regulation Of Transcription By RNA Polymerase II"]),
 ("seed42_r1_5_module_05","TGF-beta signalling","KEGG",["TGF-beta signaling pathway"]),
 ("seed42_r1_5_module_05","Fibrinolysis regulation","GO_BP",["Negative Regulation Of Fibrinolysis","Regulation Of Fibrinolysis"]),
 ("seed42_r1_5_module_05","Coagulation / angiogenesis (Hallmark)","Hallmark",["Coagulation","Angiogenesis"]),
 ("seed42_r1_5_module_05","Extracellular structure organization","GO_BP",["Extracellular Structure Organization"]),
]
lab = pd.read_csv(ROOT/"bib-kmad/revision_figures/figure5_cellcycle/module_id_to_final_label.tsv",
                  sep="\t", float_precision="round_trip")
L = dict(zip(lab.module_id, lab.authoritative_label))
rows = []
for mid, theme, db, terms in SPEC:
    for t in terms:
        g = s[(s.module_id == mid) & (s.database == db) & (s.term.str.startswith(t))]
        if g.empty:
            rows.append({"module_id": mid, "module": L[mid], "display_theme": theme,
                         "source_database": db, "exact_source_term": t + "  [NOT SIGNIFICANT]",
                         "overlap": "", "fold_enrichment": "", "p_BH": ""}); continue
        r = g.nsmallest(1, "BH_adjusted_P").iloc[0]
        rows.append({"module_id": mid, "module": L[mid], "display_theme": theme,
                     "source_database": db, "exact_source_term": r.term,
                     "overlap": "%d/%d" % (r.k_overlap, r.K_term_size_in_background),
                     "fold_enrichment": round(float(r.fold_enrichment), 2),
                     "p_BH": r.BH_adjusted_P})
out = pd.DataFrame(rows)
out["note"] = ("display_theme is a descriptive annotation; the statistics belong to the exact "
               "source term on this row. No P value is computed for a merged theme.")
out.to_csv(OUT/"tables/figure4c_candidate_annotations.tsv", sep="\t", index=False,
           float_format="%.17g")
miss = out[out.exact_source_term.str.contains("NOT SIGNIFICANT")]
print("candidate rows: %d across %d modules; unsupported: %d" % (len(out), out.module_id.nunique(), len(miss)))
if len(miss): print(miss[["module","display_theme","exact_source_term"]].to_string(index=False))
for m in out.module_id.unique():
    g = out[out.module_id == m]
    print("\n%s" % L[m])
    for th in g.display_theme.unique():
        gg = g[g.display_theme == th]
        print("  %-52s %s" % (th, "; ".join("%s BH=%.1e" % (str(r.exact_source_term)[:40], r.p_BH)
                                            for _, r in gg.iterrows() if r.p_BH != "")))
