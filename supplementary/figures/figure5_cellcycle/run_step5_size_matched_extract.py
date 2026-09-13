# -*- coding: utf-8 -*-
"""Step 5: extract frozen C5 size-matched statistics for the two Figure 5 modules.
Reads frozen outputs only; nothing is recomputed. Quantities absent from the frozen
tables are written as 'not available in frozen output'."""
from __future__ import print_function
import os
import csv, io, os
ROOT = os.environ.get("KMAD_HOME", ".")
C5=os.path.join(ROOT,"agent_protein/bib-kmad/benchmark/revision_c5")
OUT=os.path.join(ROOT,"agent_protein/bib-kmad/revision_figures/figure5_cellcycle",
                 "figure5_step5_size_matched_statistics.tsv")
NA="not available in frozen output"
LAB={"seed42_r1_5_module_03":"Cell-cycle execution (n=28)",
     "seed42_r1_5_module_11":"Checkpoint regulation (n=6)"}

def rd(p):
    return {r["module_id"]:r for r in csv.DictReader(io.open(p,encoding="utf-8-sig"),delimiter="\t")}
sem=rd(os.path.join(C5,"semantic_coherence_size_matched.tsv"))
enr=rd(os.path.join(C5,"enrichment_specificity_size_matched.tsv"))
SEMF=os.path.join(C5,"semantic_coherence_size_matched.tsv")
ENRF=os.path.join(C5,"enrichment_specificity_size_matched.tsv")

rows=[]
for m in ("seed42_r1_5_module_03","seed42_r1_5_module_11"):
    s=sem[m]; e=enr[m]
    rows.append(dict(module_id=m, module=LAB[m], analysis="Disease-context semantic coherence",
        metric_name="mean pairwise upper-triangle propagated semantic similarity",
        observed=s["observed_mean_pairwise_semantic_similarity"],
        observed_secondary="median pairwise = "+s["observed_median_pairwise_semantic_similarity"],
        null_mean=s["null_mean"], null_sd=s["null_sd"], null_interval=NA+" (null percentiles not stored; null mean/SD only)",
        fold_or_z="fold over null = "+s["fold_over_null"]+"; size-matched z = "+s["size_matched_z_score"],
        empirical_p=s["empirical_p_right_tail"], bh_adjusted_p=s["BH_FDR_all_modules"],
        bh_family="all 12 frozen K-MAD modules",
        permutations=s["null_permutations"], random_seed=s["random_seed"],
        null_universe="size-matched random gene sets from %s eligible genes (%s)"%(s["eligible_gene_count_for_null"],s["gene_universe_for_null"]),
        source_file=SEMF))
    rows.append(dict(module_id=m, module=LAB[m], analysis="Enrichment specificity (strongest term)",
        metric_name="-log10(minimum BH-adjusted P) over GO BP + KEGG + Hallmark, 605-gene background, Reactome excluded",
        observed=e["observed_neg_log10_min_FDR"],
        observed_secondary="strongest term = %s (%s), adjusted P = %s"%(e["observed_strongest_term"],e["observed_strongest_db"],e["observed_min_adjusted_p"]),
        null_mean=e["null_mean_neg_log10_min_FDR"], null_sd=e["null_sd_neg_log10_min_FDR"], null_interval=NA+" (null percentiles not stored; null mean/SD only)",
        fold_or_z="size-adjusted z = "+e["size_adjusted_z_neg_log10_min_FDR"],
        empirical_p=e["size_adjusted_empirical_p_min_FDR"], bh_adjusted_p=e["BH_FDR_empirical_min_FDR_all_modules"],
        bh_family="all 12 frozen K-MAD modules",
        permutations=e["null_permutations"], random_seed="42 (functional_sublayer_manifest.json; not stored in this table)",
        null_universe="size-matched random gene sets from the %s-gene candidate background"%e["background_gene_count"],
        source_file=ENRF))
    rows.append(dict(module_id=m, module=LAB[m], analysis="Enrichment specificity (term count)",
        metric_name="total significant terms at FDR < 0.05 over GO BP + KEGG + Hallmark, 605-gene background, Reactome excluded",
        observed=e["observed_total_significant_terms_FDR_lt_0_05"],
        observed_secondary="GO BP %s / KEGG %s / Hallmark %s"%(e["GO_BP_sig_terms"],e["KEGG_sig_terms"],e["Hallmark_sig_terms"]),
        null_mean=e["null_mean_total_sig_terms"], null_sd=e["null_sd_total_sig_terms"], null_interval=NA+" (null percentiles not stored; null mean/SD only)",
        fold_or_z="size-adjusted z = "+e["size_adjusted_z_total_sig_terms"],
        empirical_p=e["size_adjusted_empirical_p_total_sig_terms"], bh_adjusted_p=e["BH_FDR_empirical_total_sig_terms_all_modules"],
        bh_family="all 12 frozen K-MAD modules",
        permutations=e["null_permutations"], random_seed="42 (functional_sublayer_manifest.json; not stored in this table)",
        null_universe="size-matched random gene sets from the %s-gene candidate background"%e["background_gene_count"],
        source_file=ENRF))

cols=["module_id","module","analysis","metric_name","observed","observed_secondary","null_mean","null_sd",
      "null_interval","fold_or_z","empirical_p","bh_adjusted_p","bh_family","permutations","random_seed",
      "null_universe","source_file"]
with io.open(OUT,"w",encoding="utf-8") as fh:
    fh.write(u"\t".join(cols)+u"\n")
    for r in rows: fh.write(u"\t".join(r[c] for c in cols)+u"\n")
for r in rows:
    print("%-28s %-40s obs=%s null=%s+-%s  %s  emp_p=%s BH=%s"%(
        r["module"],r["analysis"],r["observed"][:8],r["null_mean"][:7],r["null_sd"][:7],
        r["fold_or_z"][:40],r["empirical_p"][:12],r["bh_adjusted_p"][:12]))
print("\nwrote",OUT)
