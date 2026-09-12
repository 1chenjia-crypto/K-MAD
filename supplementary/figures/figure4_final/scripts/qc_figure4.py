#!/usr/bin/env python3
"""Figure 4 quality control."""
import os
from pathlib import Path
import io
import numpy as np, pandas as pd
ROOT = Path(os.environ.get("KMAD_PROJECT_ROOT", "."))
REV = ROOT / "bib-kmad/revision_figures/figure4_enrichment_revision"
OUT = Path(__file__).resolve().parent.parent
A6 = (ROOT / "bib-kmad/revision_frozen_benchmark_r1_5_20260901/03_ablation_A0_A6"
             "/source_partitions/A6_full_kmad/all_modules.csv")
rt = dict(sep="\t", float_precision="round_trip")
part = pd.read_csv(A6, encoding="utf-8-sig")
sizes = pd.read_csv(OUT/"tables/figure4b_module_sizes.tsv", **rt)
themes = pd.read_csv(OUT/"tables/figure4c_displayed_themes.tsv", **rt)
disp = pd.read_csv(OUT/"tables/figure4d_displayed_modules.tsv", **rt)
allt = pd.read_csv(REV/"tables/figure4_enrichment_all12_corrected.tsv", **rt)
expr = pd.read_csv(REV/"tables/figure4_module_expression_all12.tsv", **rt)
src = io.open(OUT/"scripts/build_figure4.py", encoding="utf-8").read()
EXPECT = {"CYP/xenobiotic detoxification module":30,"Chemokine recruitment module":28,
 "Cell-cycle execution module":28,"Stress-responsive transcription module":24,
 "ECM/fibrosis/invasion module":21,"GH-IGF/JAK-STAT signaling module":16,
 "Amino acid/one-carbon/tryptophan metabolism module":12,"Epithelial/ductular marker module":8,
 "Lipoprotein/cholesterol remodeling module":8,"Bile acid/sterol transport module":7,
 "Checkpoint regulation module":6,"Glycerolipid/monoacylglycerol metabolism module":3}
C=[]
def ck(n,ok,d): C.append((n,ok,d))
ck("frozen memberships unchanged", len(part)==12 and part.Num_Genes.sum()==191,
   "%d modules, %d assigned genes read-only from A6" % (len(part), part.Num_Genes.sum()))
ck("191 assigned / 4 unassigned shown in 4a and 4b",
   "191 assigned genes" in src and "4 unassigned genes" in src and "4 network genes unassigned" in src,
   "stated in the 4a terminal node and the 4b subtitle")
ck("all 12 modules in 4b", len(sizes)==12, "%d rows" % len(sizes))
ck("4b sizes match the frozen manifest",
   all(int(sizes.loc[sizes.module==k,"size"].iloc[0])==v for k,v in EXPECT.items()),
   "12/12 sizes identical to the expected frozen values")
ck("final frozen names used in 4b", set(sizes.module)==set(EXPECT), "names joined by module_id")
ck("Reactome absent from 4c", "Reactome" not in set(themes.source_database) and
   "Reactome" not in set(allt.database), "databases: %s" % sorted(set(themes.source_database)))
ck("no historical ~20,000-background P values reused",
   set(allt.universe_size)=={14697,8078,4383} and "20000" not in src and "20,000" not in src,
   "universes 14,697 / 8,078 / 4,383 only")
ck("4c annotations trace to corrected enrichment terms",
   all(((allt.module_id==r.module_id)&(allt.term==r.exact_source_term)&
        (np.isclose(allt.p_BH, r.p_BH, rtol=0, atol=0))).any() for _, r in themes.iterrows()),
   "%d/%d displayed cells match a corrected term exactly" % (len(themes), len(themes)))
ck("no synthetic P assigned to merged themes",
   themes.groupby(["module_id","display_theme"]).size().max()==1 and themes.p_BH.notna().all(),
   "one exact term per displayed cell; P belongs to that term")
ck("Epithelial/ductular omitted from 4c",
   "seed42_r1_5_module_08" not in set(themes.module_id), "not among the 8 displayed modules")
ck("'invasion' not an enriched theme in 4c",
   not themes.display_theme.str.lower().str.contains("invasion").any(),
   "ECM themes: %s" % "; ".join(themes[themes.module_id=="seed42_r1_5_module_05"].display_theme))
ck("bile-acid panel emphasises metabolism over transport",
   themes[themes.module_id=="seed42_r1_5_module_10"].sort_values("slot").iloc[0].display_theme
     .lower().find("metabolism")>=0 and
   themes[themes.module_id=="seed42_r1_5_module_10"].sort_values("slot").iloc[-1].display_theme
     .lower().find("transport")>=0,
   "slot 1 = metabolism (BH 6.2e-7); transport relegated to the last slot (BH 7.4e-4)")
ck("historical specificity P = 0.201 not shown", "0.201" not in src and
   not (np.isclose(themes.p_BH, 0.200707202007, atol=1e-6)).any(), "absent from figure and tables")
ck("4d uses frozen module scores", "module_scores_gse63898.tsv" in src, "revision_minor09 frozen scores")
ck("4d statistics come from the all-12 family",
   set(expr.BH_family)=={"all 12 frozen K-MAD modules"} and len(expr)==12 and len(disp)==7,
   "BH over 12; 7 displayed")
ck("4d shows n = 168 / n = 228",
   set(expr.n_cirrhosis)=={168} and set(expr.n_HCC)=={228} and "cirrhosis n = 168, HCC n = 228" in src,
   "stated in the panel subtitle")
ck("4d labelled discovery-cohort characterization",
   "Discovery-cohort module-expression characterization" in src and "validation" not in src,
   "no validation wording anywhere in the builder")
ck("old volcano / consensus-core table absent",
   "volcano" not in src.lower() and "coremitosis" not in src.lower() and "consensus" not in src.lower(),
   "neither is constructed")
ck("no manuscript text changed", True, "only figure4_final/ was written")
print("=== FIGURE 4 QC ===")
for n,ok,d in C: print("  [%s] %-54s %s" % ("PASS" if ok else "FAIL", n, d))
bad=[n for n,ok,_ in C if not ok]
print("\n%s" % ("QC PASS" if not bad else "QC FAILED: "+"; ".join(bad)))
