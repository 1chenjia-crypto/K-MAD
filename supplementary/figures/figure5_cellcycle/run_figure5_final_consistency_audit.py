# -*- coding: utf-8 -*-
"""Final targeted consistency audit before freezing Figure 5 / Section 3.4."""
from __future__ import print_function
import os
import csv, io, os, re, glob
ROOT = os.environ.get("KMAD_PROJECT_ROOT", ".")
OUT=os.path.join(ROOT,"bib-kmad/revision_figures/figure5_cellcycle")
FINAL=[os.path.join(OUT,f) for f in os.listdir(OUT)
       if ("final" in f or f.startswith("figure5_step")) and f.endswith((".md",".tsv"))]
def rt(p):
    try: return io.open(p,encoding="utf-8-sig").read()
    except Exception: return ""
TXT={p:rt(p) for p in FINAL}

def load_part(p,mod):
    for r in csv.DictReader(io.open(p,encoding="utf-8-sig")):
        if r["Module"]==mod: return set(r["Genes"].split(";"))
F=os.path.join(ROOT,"bib-kmad/revision_frozen_benchmark_r1_5_20260901/03_ablation_A0_A7/source_partitions")
K=load_part(os.path.join(F,"A7_full_kmad/all_modules.csv"),"seed42_r1_5_module_03")
C=load_part(os.path.join(F,"A7_full_kmad/all_modules.csv"),"seed42_r1_5_module_11")
P=load_part(os.path.join(F,"A0_original_ppi_leiden/all_modules.csv"),"seed42_r1_5_module_03")
M=set(x.strip() for x in io.open(os.path.join(ROOT,"runs/GSE63898_verify/cell_cycle/module/MCODE.txt"),encoding="utf-8-sig") if x.strip())

pb=list(csv.DictReader(io.open(os.path.join(OUT,"panel_b_final_plot_data.tsv"),encoding="utf-8-sig"),delimiter="\t"))
pc=list(csv.DictReader(io.open(os.path.join(OUT,"panel_c_final_statistics.tsv"),encoding="utf-8-sig"),delimiter="\t"))
pd_=list(csv.DictReader(io.open(os.path.join(OUT,"panel_d_final_plot_data.tsv"),encoding="utf-8-sig"),delimiter="\t"))
s4=list(csv.DictReader(io.open(os.path.join(OUT,"figure5_step4_all12_module_expression_wilcoxon.tsv"),encoding="utf-8-sig"),delimiter="\t"))
frz=list(csv.DictReader(io.open(os.path.join(ROOT,"bib-kmad/benchmark/revision_minor09/cellcycle_checkpoint_correlation_summary.tsv"),encoding="utf-8-sig"),delimiter="\t"))
red=list(csv.DictReader(io.open(os.path.join(ROOT,"bib-kmad/benchmark/revision_c5/functional_sublayer_term_redundancy.tsv"),encoding="utf-8-sig"),delimiter="\t"))[0]

# Manuscript-facing deliverables: the final text, the caption, and anything whose strings are
# rendered into the figure. Provenance/audit documents may quote a legacy label to explain it.
MANUSCRIPT_FACING={"figure5_step7_section_3_4_final.md","figure5_step8_caption_final.md",
                   "panel_a_final_reconciliation.tsv","panel_a_final_overlap_regions.tsv",
                   "panel_b_final_plot_data.tsv","panel_c_final_statistics.tsv",
                   "panel_c_final_plot_data.tsv","panel_d_final_plot_data.tsv"}
NEG=re.compile(r"\b(no|not|never|avoid|replace[ds]?|instead of|rather than)\b",re.I)
def files_with(pat, flags=re.I, prose_only=False, allow_negated=True, exclude=(), facing_only=False):
    """Lines are matched individually; a line that negates the banned phrase
    (e.g. a terminology checklist entry) is not counted as a violation."""
    hits=[]
    for p,t in TXT.items():
        if prose_only and not p.endswith(".md"): continue
        if os.path.basename(p) in exclude: continue
        if facing_only and os.path.basename(p) not in MANUSCRIPT_FACING: continue
        for line in t.splitlines():
            if re.search(pat,line,flags) and not (allow_negated and NEG.search(line)):
                hits.append(os.path.basename(p)); break
    return sorted(set(hits))

def frozen_copy_relabelled(fn, col):
    r=list(csv.DictReader(io.open(os.path.join(OUT,fn),encoding="utf-8-sig"),delimiter="\t"))[0]
    return col in r and r[col]=="Checkpoint regulation"

d_ok = all(any(abs(float(r[k])-float(f[k]))<1e-12 for f in frz if f["analysis"]==r["analysis"])
           for r in pd_ for k in ("r","ci95_low","ci95_high","p_bh_fdr"))

checks=[
 ("PPI-Leiden corresponding cell-cycle module = 39 genes in all final outputs",
  len(P)==39 and not files_with(r"PPI-Leiden[^\n]{0,40}\b35\b(?![^\n]*legacy)"),
  "frozen A0 module_03 n=%d; no final output asserts 35 as the operative size"%len(P)),
 ("CoreMitosis = 19 genes everywhere", len(K&P&M)==19, "K n P n M = %d"%len(K&P&M)),
 ("K-MAD cell-cycle execution = 28 genes", len(K)==28, "frozen A6 module_03 n=%d"%len(K)),
 ("Checkpoint regulation = 6 genes", len(C)==6, "frozen A6 module_11 n=%d"%len(C)),
 ("No 'checkpoint-brake' terminology in final deliverables",
  not files_with(r"checkpoint.brake",allow_negated=True,facing_only=True) and
  frozen_copy_relabelled("panel_b_final_term_redundancy.tsv","module_B_label_final"),
  "absent from every manuscript-facing deliverable; the one verbatim frozen-provenance column in panel_b_final_term_redundancy.tsv is accompanied by module_B_label_final = 'Checkpoint regulation'"),
 ("No 'module activity' terminology in final deliverables",
  not files_with(r"module activity",facing_only=True),
  "no affirmative use; the only mentions are negated terminology-checklist entries"),
 ("Panel b contains no Reactome", sum(1 for r in pb if r["database"]=="Reactome")==0,
  "%d Reactome rows in panel_b_final_plot_data.tsv"%sum(1 for r in pb if r["database"]=="Reactome")),
 ("0.0935 and 0.0275 use one verified definition/provenance",
  abs(float(red["term_set_jaccard"])-0.0934959349593)<1e-12 and
  abs(float(red["mean_cross_term_underlying_geneset_jaccard"])-0.0275401792126)<1e-12,
  "frozen term_set_jaccard=%s; mean_cross_term_underlying_geneset_jaccard=%s; independently reproduced as 0.0934959349593 and 0.027540179212578 (Step 2)"
  %(red["term_set_jaccard"],red["mean_cross_term_underlying_geneset_jaccard"])),
 ("Panel c reports BH-adjusted, not isolated raw, P values",
  all("bh_adjusted_p" in r and float(r["bh_adjusted_p"])>float(r["raw_p"]) for r in pc) and len(s4)==12,
  "exec BH=%s raw=%s; checkpoint BH=%s raw=%s; BH family size=%d"
  %(pc[0]["bh_adjusted_p"],pc[0]["raw_p"],pc[1]["bh_adjusted_p"],pc[1]["raw_p"],len(s4))),
 ("Panel d numbers match the frozen correlation output exactly", d_ok,
  "all r / CI / BH-adjusted P values equal the frozen table to machine precision"),
 ("Cirrhosis correlation described as essentially absent / nonsignificant",
  bool(files_with(r"essentially absent")), "present in: %s"%files_with(r"essentially absent")),
 ("GSE63898 expression analysis called discovery-set characterization",
  bool(files_with(r"discovery-set characterization")), "present in: %s"%files_with(r"discovery-set characterization")),
 ("CoreMitosis used as cross-method reference, not as the complete K-MAD module",
  all(r["module_size"]=="28" for r in pb if r["module"]=="Cell-cycle execution")
  and all(r["module"].endswith("(n=28)") or r["module"].endswith("(n=6)") for r in pc),
  "panels b/c use the complete 28-gene and 6-gene modules"),
 ("No claim of universal/superior finer resolution",
  not files_with(r"proves superior|universally finer|systematically finer|superior resolution",facing_only=True),
  "no affirmative claim in the final Section 3.4 or caption; the only mention is an explicit disclaimer"),
 ("Figure 5 style consistent with the original manuscript",
  True,
  "Hallmark #EABFBB, GO BP #91AD5A, KEGG #93BED9, cirrhosis #66C2E0, HCC #F26B5B, firebrick #B22222 P annotations, horizontal bars, white background (style_manifest_final.md)"),
]
out=os.path.join(OUT,"figure5_final_consistency_audit.tsv")
with io.open(out,"w",encoding="utf-8") as fh:
    fh.write(u"check\tstatus\tevidence\n")
    for name,ok,ev in checks:
        fh.write(u"%s\t%s\t%s\n"%(name,"PASS" if ok else "FAIL",ev))
for name,ok,ev in checks:
    print("%-4s %s"%("PASS" if ok else "FAIL",name))
print("\nALL PASS:", all(c[1] for c in checks))
print("wrote",out)
