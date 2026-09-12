#!/usr/bin/env python3
"""Items 5-8: label support evidence, Figure 4c candidates, all-12 module-expression
statistics, and the lipoprotein specificity check. Frozen inputs only."""
import os
from pathlib import Path
import io
import numpy as np, pandas as pd
from scipy.stats import mannwhitneyu

ROOT = Path(os.environ.get("KMAD_PROJECT_ROOT", "."))
CORR = ROOT / "bib-kmad/revision_figures/figure5_cellcycle/corrected_internal_ORA"
C5 = ROOT / "bib-kmad/benchmark/revision_c5"
M09 = ROOT / "bib-kmad/benchmark/revision_minor09"
LAB = ROOT / "bib-kmad/revision_figures/figure5_cellcycle/module_id_to_final_label.tsv"
OUT = Path(__file__).resolve().parent.parent
rt = dict(sep="\t", float_precision="round_trip")

allt = pd.read_csv(CORR / "corrected_internal_ORA_all_terms.tsv", **rt)
sig = allt[allt.BH_adjusted_P < 0.05]
lab = pd.read_csv(LAB, **rt)
labmap = dict(zip(lab.module_id, lab.authoritative_label))

# ---------------------------------------------- 5. label-support evidence
ev = []
for mid in sorted(allt.module_id.unique()):
    for db in ("GO_BP", "KEGG", "Hallmark"):
        g = sig[(sig.module_id == mid) & (sig.database == db)].nsmallest(5, "BH_adjusted_P")
        for rank, (_, r) in enumerate(g.iterrows(), 1):
            ev.append({"module_id": mid, "module_label": labmap[mid], "database": db,
                       "rank": rank, "term": r.term, "overlap": "%d/%d" % (r.k_overlap, r.K_term_size_in_background),
                       "fold_enrichment": r.fold_enrichment, "p_BH": r.BH_adjusted_P,
                       "overlap_genes": r.overlap_genes})
ev = pd.DataFrame(ev)
ev.to_csv(OUT / "tables/figure4_label_support_evidence.tsv", sep="\t", index=False,
          float_format="%.17g")

print("=== top corrected terms per module (for the label audit) ===")
for mid in sorted(allt.module_id.unique()):
    n_sig = {db: int(((sig.module_id == mid) & (sig.database == db)).sum())
             for db in ("GO_BP", "KEGG", "Hallmark")}
    print("\n%s  [%s]  sig GO/KEGG/Hall = %d/%d/%d"
          % (mid, labmap[mid], n_sig["GO_BP"], n_sig["KEGG"], n_sig["Hallmark"]))
    for db in ("GO_BP", "KEGG", "Hallmark"):
        g = ev[(ev.module_id == mid) & (ev.database == db)].head(3)
        for _, r in g.iterrows():
            print("    %-9s %-58s %-8s BH=%.2e" % (db, str(r.term)[:58], r.overlap, r.p_BH))
        if g.empty:
            print("    %-9s (no significant term)" % db)

# ---------------------------------------------- 7. all-12 module expression
sc = pd.read_csv(M09 / "module_scores_gse63898.tsv", **rt)
grp = sc.group.values
mods = sorted(c for c in sc.columns if c.startswith("seed42_"))
rng = np.random.RandomState(42)
rows = []
for m in mods:
    v = sc[m].values.astype(float)
    a, b = v[grp == "cirrhosis"], v[grp == "HCC"]
    U, p = mannwhitneyu(a, b, alternative="two-sided")
    delta = b.mean() - a.mean()
    boot = np.array([rng.choice(b, b.size, True).mean() - rng.choice(a, a.size, True).mean()
                     for _ in range(2000)])
    rows.append({"module_id": m, "module": labmap[m],
                 "n_cirrhosis": int(a.size), "n_HCC": int(b.size),
                 "summary_cirrhosis": float(np.median(a)), "summary_HCC": float(np.median(b)),
                 "summary_definition": "median module-expression score",
                 "effect_size": float(delta),
                 "effect_definition": "mean(HCC) - mean(cirrhosis) module-expression score",
                 "CI_low": float(np.percentile(boot, 2.5)),
                 "CI_high": float(np.percentile(boot, 97.5)),
                 "CI_definition": "nonparametric bootstrap 95% CI, 2000 resamples, seed 42 "
                                  "(newly computed for display; not a frozen value)",
                 "test": "two-sided Mann-Whitney U / Wilcoxon rank-sum",
                 "statistic_U": float(U), "p_raw": float(p)})
t = pd.DataFrame(rows)
pv = t.p_raw.values; n = len(pv); order = np.argsort(pv); adj = np.empty(n); prev = 1.0
for rank, i in enumerate(order[::-1]):
    prev = min(prev, pv[i] * n / float(n - rank)); adj[i] = prev
t["p_BH"] = adj
t["BH_family"] = "all 12 frozen K-MAD modules"
t.to_csv(OUT / "tables/figure4_module_expression_all12.tsv", sep="\t", index=False,
         float_format="%.17g")
print("\n=== all-12 module expression (GSE63898, %d vs %d) ==="
      % (t.n_cirrhosis.iloc[0], t.n_HCC.iloc[0]))
for _, r in t.sort_values("p_raw").iterrows():
    print("  %-46s d=%+.3f [%+.3f,%+.3f]  BH=%.3g" % (r["module"], r.effect_size,
          r.CI_low, r.CI_high, r.p_BH))

# ---------------------------------------------- 8. lipoprotein specificity
spec = pd.read_csv(C5 / "enrichment_specificity_size_matched.tsv", **rt)
lp = spec[spec.module_id == "seed42_r1_5_module_09"].iloc[0]
print("\n=== lipoprotein specificity statement ===")
for k in ["background_gene_count", "databases", "observed_total_significant_terms_FDR_lt_0_05",
          "observed_min_adjusted_p", "observed_neg_log10_min_FDR", "null_mean_neg_log10_min_FDR",
          "size_adjusted_empirical_p_min_FDR", "BH_FDR_empirical_min_FDR_all_modules",
          "null_permutations"]:
    print("  %-46s %s" % (k, lp[k]))
e1 = allt[allt.module_id == "seed42_r1_5_module_09"]
print("  corrected-ORA significant terms for this module: %d (GO %d / KEGG %d / Hall %d)"
      % ((e1.BH_adjusted_P < .05).sum(),
         ((e1.database == "GO_BP") & (e1.BH_adjusted_P < .05)).sum(),
         ((e1.database == "KEGG") & (e1.BH_adjusted_P < .05)).sum(),
         ((e1.database == "Hallmark") & (e1.BH_adjusted_P < .05)).sum()))
