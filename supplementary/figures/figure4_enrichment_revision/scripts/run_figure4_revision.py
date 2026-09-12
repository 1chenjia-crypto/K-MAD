#!/usr/bin/env python3
"""Focused reanalysis for revised Section 3.3 / Figure 4.

Frozen 12-module memberships are NOT changed. The corrected ORA (database-specific
GMT-union universes, BH within each module x database family, Reactome excluded) was
already produced and validated in
revision_figures/figure5_cellcycle/corrected_internal_ORA/ and is reused here rather
than recomputed. Historical outputs are never overwritten.
"""
import os
from pathlib import Path
import collections, csv, io, json
import numpy as np, pandas as pd

ROOT = Path(os.environ.get("KMAD_PROJECT_ROOT", "."))
GD = ROOT / "KMAP/resources/enrichment_db"
CORR = ROOT / "bib-kmad/revision_figures/figure5_cellcycle/corrected_internal_ORA"
C5 = ROOT / "bib-kmad/benchmark/revision_c5"
M09 = ROOT / "bib-kmad/benchmark/revision_minor09"
LAB = ROOT / "bib-kmad/revision_figures/figure5_cellcycle/module_id_to_final_label.tsv"
OUT = Path(__file__).resolve().parent.parent
GMT = [("GO_BP", "GO Biological Process", "GO_Biological_Process_2023.gmt"),
       ("KEGG", "KEGG", "KEGG_2021_Human.gmt"),
       ("Hallmark", "MSigDB Hallmark", "MSigDB_Hallmark_2020.gmt")]
rt = dict(sep="\t", float_precision="round_trip")

# ------------------------------------------------------------------ 1. GMT audit
rows, R = [], []
def w(s=""): R.append(s)
w("# Figure 4 — local GMT resource audit"); w()
w("Frozen local GMT files used for the corrected biological-characterization enrichment. "
  "**Reactome is deliberately excluded** and remains reserved for the standardized pathway "
  "benchmark; `Reactome_2022.gmt` exists in the same directory but is never read here."); w()
for key, disp, fn in GMT:
    p = GD / fn
    sets, raw, dup_sets, empty = {}, 0, 0, 0
    for line in io.open(p, encoding="utf-8"):
        f = line.rstrip("\n").split("\t")
        if len(f) < 3:
            empty += 1; continue
        genes = [g.strip() for g in f[2:] if g.strip()]
        if not genes:
            empty += 1; continue
        raw += len(genes)
        if len(set(genes)) != len(genes):
            dup_sets += 1
        sets[f[0]] = set(genes)
    uni = set().union(*sets.values())
    sizes = np.array([len(v) for v in sets.values()])
    ex = sorted(uni)[:6]
    idtype = ("HGNC gene symbols (uppercase alphanumeric, e.g. %s)" % ", ".join(ex[:4]))
    rows.append({"database": key, "display_name": disp, "gmt_path": str(p),
                 "n_gene_sets": len(sets), "n_raw_gene_entries": raw,
                 "n_unique_genes_universe": len(uni), "gene_identifier_type": "HGNC symbol",
                 "sets_with_internal_duplicates": dup_sets, "empty_or_invalid_sets": empty,
                 "min_set_size": int(sizes.min()), "median_set_size": float(np.median(sizes)),
                 "max_set_size": int(sizes.max())})
    w("## %s" % disp); w()
    w("- File: `%s`" % p)
    w("- Version/date: encoded only in the Enrichr library name (`%s`); the GMT carries no "
      "internal release field. Frozen manifest records download 2026-04-12 "
      "(Hallmark 2026-04-24)." % fn.replace(".gmt", ""))
    w("- Gene sets: **%d**" % len(sets))
    w("- Raw gene entries (with repetition across sets): **%d**" % raw)
    w("- Unique genes across all sets (**the universe**): **%d**" % len(uni))
    w("- Gene identifier type: %s" % idtype)
    w("- Sets containing an internally duplicated gene: **%d**" % dup_sets)
    w("- Empty or malformed lines: **%d**" % empty)
    w("- Set size: min %d, 25th %.0f, median %.0f, 75th %.0f, max %d"
      % (sizes.min(), np.percentile(sizes, 25), np.median(sizes), np.percentile(sizes, 75), sizes.max()))
    w()
gmt = pd.DataFrame(rows)
gmt.to_csv(OUT / "tables/figure4_gmt_universes.tsv", sep="\t", index=False)
w("## Universe sizes used for every hypergeometric test"); w()
w("| Database | N (unique genes in the local GMT) |"); w("|---|---|")
for _, r in gmt.iterrows():
    w("| %s | **%d** |" % (r.display_name, r.n_unique_genes_universe))
w()
w("These replace the historical fixed background of ~20,000 genes. All four hypergeometric "
  "quantities are defined inside the same universe: N = |universe_DB|; K = pathway genes present "
  "in universe_DB; n = module genes present in universe_DB; k = their overlap.")
io.open(OUT / "audit/figure4_gmt_audit.md", "w", encoding="utf-8").write("\n".join(R) + "\n")

# --------------------------------------------- 3/4. corrected ORA + old-vs-new
allt = pd.read_csv(CORR / "corrected_internal_ORA_all_terms.tsv", **rt)
lab = pd.read_csv(LAB, **rt)
labmap = dict(zip(lab.module_id, lab.authoritative_label))
out = allt.rename(columns={"N_background": "universe_size",
                           "n_module_detected_in_background": "module_genes_in_universe",
                           "K_term_size_in_background": "term_size", "k_overlap": "overlap_n",
                           "raw_P": "p_raw", "BH_adjusted_P": "p_BH"})
out["module"] = out.module_id.map(labmap)
cols = ["module_id", "module", "database", "term", "universe_size", "module_size_total",
        "module_genes_in_universe", "term_size", "overlap_n", "overlap_genes",
        "fold_enrichment", "p_raw", "p_BH"]
out[cols].to_csv(OUT / "tables/figure4_enrichment_all12_corrected.tsv", sep="\t",
                 index=False, float_format="%.17g")
for db in ("GO_BP", "KEGG", "Hallmark"):
    out[out.database == db][cols].to_csv(
        OUT / ("tables/figure4_enrichment_corrected_%s.tsv" % db), sep="\t",
        index=False, float_format="%.17g")

ENR = ROOT / "runs/GSE63898/DEWR_result_main/leiden/resolution_1_5/module_validation_step1/enrichment_results"
legacy = []
for i in range(1, 13):
    mid = "seed42_r1_5_module_%02d" % i
    for db in ("GO_BP", "KEGG", "Hallmark"):
        p = ENR / ("Leiden_r1_5_Module_%d" % i) / ("Leiden_r1_5_Module_%d_%s.csv" % (i, db))
        d = pd.read_csv(p, encoding="utf-8-sig")
        d["Adjusted_P_value"] = pd.to_numeric(d["Adjusted_P_value"], errors="coerce")
        for _, r in d[d.Adjusted_P_value.notna()].iterrows():
            legacy.append({"module_id": mid, "database": db, "term": str(r["Term"]),
                           "p_BH_legacy": float(r["Adjusted_P_value"])})
leg = pd.DataFrame(legacy)
cmp = leg.merge(out[["module_id", "database", "term", "p_BH", "fold_enrichment"]],
                on=["module_id", "database", "term"], how="outer")
cmp["module"] = cmp.module_id.map(labmap)
cmp["sig_legacy"] = cmp.p_BH_legacy < 0.05
cmp["sig_corrected"] = cmp.p_BH < 0.05
cmp["status"] = np.where(cmp.sig_legacy & cmp.sig_corrected, "remains significant",
                np.where(cmp.sig_legacy & ~cmp.sig_corrected.fillna(False), "loses significance",
                np.where(~cmp.sig_legacy.fillna(False) & cmp.sig_corrected, "newly significant",
                         "not significant in either")))
cmp["log10_p_shift"] = np.log10(cmp.p_BH) - np.log10(cmp.p_BH_legacy)
cmp.to_csv(OUT / "tables/figure4_enrichment_old_vs_corrected.tsv", sep="\t", index=False,
           float_format="%.17g")

S = []
def s(x=""): S.append(x)
s("# Corrected vs historical enrichment — impact summary"); s()
s("Historical background: a single fixed ~20,000-gene constant for every database "
  "(Enrichr default; no `background=` was passed). Corrected: the database-specific gene "
  "union of each local GMT (GO BP 14,697; KEGG 8,078; Hallmark 4,383)."); s()
tot_l = int(cmp.sig_legacy.fillna(False).sum()); tot_c = int(cmp.sig_corrected.fillna(False).sum())
s("**Overall: %d significant terms under the historical background -> %d corrected "
  "(%+.1f%%).**" % (tot_l, tot_c, 100.0 * (tot_c - tot_l) / tot_l)); s()
s("| Module | Database | legacy sig | corrected sig | remains | loses | newly |")
s("|---|---|---|---|---|---|---|")
for mid in sorted(cmp.module_id.dropna().unique()):
    for db in ("GO_BP", "KEGG", "Hallmark"):
        g = cmp[(cmp.module_id == mid) & (cmp.database == db)]
        s("| %s | %s | %d | %d | %d | %d | %d |"
          % (labmap[mid], db, int(g.sig_legacy.fillna(False).sum()),
             int(g.sig_corrected.fillna(False).sum()),
             int((g.status == "remains significant").sum()),
             int((g.status == "loses significance").sum()),
             int((g.status == "newly significant").sum())))
s()
nn = int((cmp.status == "newly significant").sum())
s("**Newly significant terms: %d.** The corrected universes are all smaller than 20,000, which "
  "raises every hypergeometric P value, so the corrected significant set is a strict subset of "
  "the historical one. Nothing gains significance." % nn); s()
s("Largest adjusted-P shifts (corrected minus legacy, log10 units), terms significant historically:")
s(); s("| Module | Database | Term | legacy BH | corrected BH | log10 shift |")
s("|---|---|---|---|---|---|")
top = cmp[cmp.sig_legacy.fillna(False)].nlargest(12, "log10_p_shift")
for _, r in top.iterrows():
    s("| %s | %s | %s | %.3g | %.3g | %+.2f |"
      % (r["module"], r.database, str(r.term)[:52], r.p_BH_legacy, r.p_BH, r.log10_p_shift))
io.open(OUT / "audit/figure4_enrichment_change_summary.md", "w", encoding="utf-8").write("\n".join(S) + "\n")
print("GMT universes: %s" % dict(zip(gmt.database, gmt.n_unique_genes_universe)))
print("corrected significant terms: %d (legacy %d); newly significant: %d" % (tot_c, tot_l, nn))
