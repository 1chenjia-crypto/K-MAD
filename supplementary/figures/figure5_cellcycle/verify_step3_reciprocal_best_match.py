# -*- coding: utf-8 -*-
from __future__ import print_function
import os
import csv, io, os, glob
ROOT = os.environ.get("KMAD_HOME", ".")
F=os.path.join(ROOT,"agent_protein/bib-kmad/revision_frozen_benchmark_r1_5_20260901/03_ablation_A0_A7/source_partitions")
def load_partition(p):
    out={}
    with io.open(p,encoding="utf-8-sig") as fh:
        for r in csv.DictReader(fh): out[r["Module"]]=set(r["Genes"].split(";"))
    return out
A6=load_partition(os.path.join(F,"A7_full_kmad/all_modules.csv"))
A0=load_partition(os.path.join(F,"A0_original_ppi_leiden/all_modules.csv"))
MC={}
for p in sorted(glob.glob(os.path.join(ROOT,"agent_protein/runs/GSE63898_HCC_vs_Cirrhosis/mcode/mcode_modules/Cluster_*.txt"))):
    with io.open(p,encoding="utf-8-sig") as fh:
        MC[os.path.basename(p)[:-4]]=set(l.strip() for l in fh if l.strip())
def J(a,b): 
    u=len(a|b); return len(a&b)/float(u) if u else 0.0
K=A6["seed42_r1_5_module_03"]; K11=A6["seed42_r1_5_module_11"]
for name,q in (("K-MAD module_03",K),("K-MAD module_11",K11)):
    print("\n### %s (n=%d)"%(name,len(q)))
    for lbl,coll in (("PPI-Leiden(A0)",A0),("MCODE",MC)):
        rank=sorted(((J(q,s),k,len(q&s),len(s)) for k,s in coll.items()),reverse=True)[:3]
        print("  best %s:"%lbl)
        for j,k,ov,n in rank: print("    %-28s J=%.4f overlap=%d size=%d"%(k,j,ov,n))
# reciprocal check for A0 m03 and MCODE Cluster_1
print("\n### reciprocal best match")
P=A0["seed42_r1_5_module_03"]; C1=MC["Cluster_1"]
for name,q,coll,lbl in (("PPI-Leiden m03",P,A6,"K-MAD"),("PPI-Leiden m03",P,MC,"MCODE"),
                        ("MCODE Cluster_1",C1,A6,"K-MAD"),("MCODE Cluster_1",C1,A0,"PPI-Leiden")):
    j,k,ov,n=sorted(((J(q,s),kk,len(q&s),len(s)) for kk,s in coll.items()),reverse=True)[0]
    print("  %-16s -> best %-11s %-28s J=%.4f overlap=%d"%(name,lbl,k,j,ov))
