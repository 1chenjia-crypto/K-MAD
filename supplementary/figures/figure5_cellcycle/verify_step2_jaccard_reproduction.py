# -*- coding: utf-8 -*-
import os
from __future__ import print_function
import csv, io, os
ROOT = os.environ.get("KMAD_HOME", ".")
ENR=os.path.join(ROOT,"agent_protein/runs/GSE63898/DEWR_result_main/leiden/resolution_1_5/module_validation_step1/enrichment_results")
GMT={"GO_BP":"GO_Biological_Process_2023.gmt","KEGG":"KEGG_2021_Human.gmt","Hallmark":"MSigDB_Hallmark_2020.gmt"}
GD=os.path.join(ROOT,"agent_protein/KMAP/resources/enrichment_db")

def sig_terms(mod):
    out=set()
    per={}
    for db in ("GO_BP","KEGG","Hallmark"):
        p=os.path.join(ENR,"Leiden_r1_5_Module_%s"%mod,"Leiden_r1_5_Module_%s_%s.csv"%(mod,db))
        n=0
        with io.open(p,encoding="utf-8-sig") as fh:
            for row in csv.DictReader(fh):
                if float(row["Adjusted_P_value"])<0.05:
                    out.add((db,row["Term"])); n+=1
        per[db]=n
    return out,per

A,perA=sig_terms("3"); B,perB=sig_terms("11")
print("module 03 sig terms:",len(A),perA)
print("module 11 sig terms:",len(B),perB)
sh=A&B
print("shared:",len(sh),"union:",len(A|B))
print("term_set_jaccard = %.13f"%(len(sh)/float(len(A|B))))

# universe
U=set()
with io.open(os.path.join(ROOT,"agent_protein/GSE63898_cirrhosis_hcc/GSE63898_sig_genes_p0.01_logFC1.0.csv"),encoding="utf-8-sig") as fh:
    for row in csv.reader(fh):
        if row and row[0] and row[0]!="": U.add(row[0].strip('"'))
U.discard("")
print("universe:",len(U))

# gmt
gmt={}
for db,fn in GMT.items():
    d={}
    with io.open(os.path.join(GD,fn),encoding="utf-8") as fh:
        for line in fh:
            f=line.rstrip("\n").split("\t")
            if len(f)<3: continue
            d[f[0]]=set(g for g in f[2:] if g)
    gmt[db]=d
    print(db,"gmt terms:",len(d))

def gs(t):
    db,name=t
    s=gmt[db].get(name)
    return None if s is None else (s & U)

missA=[t for t in A if gs(t) is None]; missB=[t for t in B if gs(t) is None]
print("terms not found in GMT: A=%d B=%d"%(len(missA),len(missB)))
if missA[:3]: print("  ex A:",missA[:3])
if missB[:3]: print("  ex B:",missB[:3])

GA=[gs(t) for t in sorted(A)]; GB=[gs(t) for t in sorted(B)]
GA=[g for g in GA if g is not None]; GB=[g for g in GB if g is not None]
tot=0.0; n=0
for a in GA:
    for b in GB:
        u=len(a|b)
        tot += (len(a&b)/float(u)) if u else 0.0
        n+=1
print("pairs:",n)
print("mean cross-term underlying gene-set jaccard = %.15f"%(tot/n))
