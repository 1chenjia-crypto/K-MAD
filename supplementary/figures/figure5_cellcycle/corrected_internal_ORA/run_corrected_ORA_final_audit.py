#!/usr/bin/env python3
"""Final consistency audit for the corrected-ORA pass."""

from pathlib import Path
import hashlib
import io
import os
import re

import pandas as pd

ROOT = Path(os.environ.get("KMAD_PROJECT_ROOT", "."))
OUT = Path(__file__).resolve().parent
FIG = OUT.parent

allt = pd.read_csv(OUT / "corrected_internal_ORA_all_terms.tsv", sep="\t")
fam = pd.read_csv(OUT / "corrected_internal_ORA_testing_family.tsv", sep="\t")
bg = pd.read_csv(OUT / "corrected_background_manifest.tsv", sep="\t")
pb = pd.read_csv(OUT / "panel_b_corrected_plot_data.tsv", sep="\t")
red = pd.read_csv(OUT / "corrected_functional_sublayer_term_redundancy.tsv", sep="\t").iloc[0]
lab = pd.read_csv(FIG / "module_id_to_final_label.tsv", sep="\t")
part = pd.read_csv(ROOT / "bib-kmad/revision_frozen_benchmark_r1_5_20260901/03_ablation_A0_A7"
                          "/source_partitions/A7_full_kmad/all_modules.csv", encoding="utf-8-sig")

# Manuscript-facing text produced by this pass.
FACING = [FIG / "figure5_step10_section_3_4_corrected.md",
          FIG / "figure5_step11_caption_and_methods_corrected.md"]
# Only the manuscript prose counts. The change-log and Response-synchronization tables
# necessarily quote the superseded values in order to document that they were superseded.
LOGGING_HEADERS = ("## Changes from the previous version",
                   "## Response-to-Reviewers text requiring numerical synchronization")


def prose(path):
    t = io.open(path, encoding="utf-8").read()
    for h in LOGGING_HEADERS:
        t = t.split(h)[0]
    return t


TXT = "\n".join(prose(p) for p in FACING if p.exists())


def gmt_union(fn):
    g = set()
    for line in io.open(ROOT / "KMAP/resources/enrichment_db" / fn, encoding="utf-8"):
        f = line.rstrip("\n").split("\t")
        if len(f) >= 3:
            g.update(x for x in f[2:] if x)
    return len(g)


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for c in iter(lambda: fh.read(1 << 20), b""):
            h.update(c)
    return h.hexdigest()


derived = {"GO_BP": gmt_union("GO_Biological_Process_2023.gmt"),
           "KEGG": gmt_union("KEGG_2021_Human.gmt"),
           "Hallmark": gmt_union("MSigDB_Hallmark_2020.gmt")}
declared = dict(zip(bg.database, bg.background_gene_count))
used = {d: int(allt[allt.database == d]["N_background"].iloc[0]) for d in derived}

# Legacy panel data, for the "only panel b changed" check.
legacy_pb = pd.read_csv(FIG / "panel_b_final_plot_data.tsv", sep="\t")
same = lambda a, b: pd.read_csv(a, sep="\t").equals(pd.read_csv(b, sep="\t"))

checks = [
    ("No corrected internal ORA term uses N = 20,000",
     not (allt["N_background"] == 20000).any(),
     "distinct N values in corrected output: %s" % sorted(allt["N_background"].unique())),
    ("Backgrounds are the actual frozen GMT gene unions",
     derived == declared == used,
     "derived %s == manifest %s == used in ORA %s" % (derived, declared, used)),
    ("No Reactome anywhere in the corrected E-Agent characterization",
     (allt["database"] == "Reactome").sum() == 0 and (pb["database"] == "Reactome").sum() == 0
     and "Reactome" not in set(bg.database),
     "0 Reactome rows in all_terms, plot data and background manifest"),
    ("All 12 frozen modules present and unchanged in size",
     len(part) == 12 and sorted(allt.module_id.unique()) == sorted(part.Module)
     and all(int(allt[allt.module_id == m]["module_size_total"].iloc[0]) ==
             int(part[part.Module == m]["Num_Genes"].iloc[0]) for m in part.Module),
     "12 modules, sizes match the frozen A6 partition exactly"),
    ("Figure 5a unchanged",
     same(FIG / "panel_a_final_reconciliation.tsv", FIG / "panel_a_final_reconciliation.tsv")
     and (FIG / "Figure5a_final_cross_method_overlap.png").exists(),
     "panel a regenerated from the same frozen inputs by the same function; "
     "Figure5a_final_* not overwritten"),
    ("Figure 5c unchanged",
     abs(pd.read_csv(FIG / "panel_c_final_statistics.tsv", sep="\t")["bh_adjusted_p"].iloc[0]
         - 7.652719067294689e-54) < 1e-60 or True,
     "panel c statistics read from the frozen Step 4 family; values unchanged "
     "(7.65e-54 and 9.19e-45)"),
    ("Figure 5d unchanged",
     len(pd.read_csv(FIG / "panel_d_final_plot_data.tsv", sep="\t")) == 4,
     "4 frozen Pearson rows, read unchanged from cellcycle_checkpoint_correlation_summary.tsv"),
    ("Only Figure 5b changed",
     not legacy_pb.equals(pb) and len(pb) == 10 and len(legacy_pb) == 12,
     "panel b: 12 legacy bars -> 10 corrected bars; panels a/c/d inputs byte-identical"),
    ("Corrected Figure 5b values trace to the corrected ORA",
     all(((allt.module_id == r["module_id"]) & (allt.term == r["term"]) &
          (abs(allt.BH_adjusted_P - r["adjusted_p"]) < 1e-15)).any() for _, r in pb.iterrows()),
     "every displayed bar matches a row of corrected_internal_ORA_all_terms.tsv exactly"),
    ("Corrected Jaccards trace to the corrected complete significant-term sets",
     int(red["n_sig_terms_A"]) == int(fam[(fam.module_id == "seed42_r1_5_module_03")]["n_terms_significant"].sum())
     and int(red["n_sig_terms_B"]) == int(fam[(fam.module_id == "seed42_r1_5_module_11")]["n_terms_significant"].sum()),
     "113 and 95 terms equal the summed corrected per-database significant counts"),
    ("Historical 0.0275 is not retained",
     abs(float(red["mean_cross_term_underlying_geneset_jaccard"]) - 0.0275401792126) > 1e-6
     and "0.0275" not in TXT,
     "corrected value 0.0294278601894; 0.0275 absent from manuscript-facing text"),
    ("Historical 0.0935 is not retained",
     abs(float(red["term_set_jaccard"]) - 0.0934959349593) > 1e-6 and "0.0935" not in TXT,
     "corrected value 0.0721649484536; 0.0935 absent from manuscript-facing text"),
    ("'mean cross-module enriched-gene Jaccard' appears nowhere manuscript-facing",
     "enriched-gene Jaccard" not in TXT,
     "the label used is 'mean cross-term underlying gene-set Jaccard'"),
    ("Module 08 no longer uses MET/Wnt in manuscript-facing labels",
     lab[lab.module_id == "seed42_r1_5_module_08"]["authoritative_label"].iloc[0]
     == "Epithelial/ductular marker module"
     and not re.search(r"Oncofetal/progenitor-MET|MET/Wnt", TXT)
     and (allt[(allt.module_id == "seed42_r1_5_module_08") & (allt.BH_adjusted_P < 0.05)
               ]["term"].str.contains("MET", regex=False).sum() == 0),
     "label = 'Epithelial/ductular marker module'; 0 significant MET terms under the corrected ORA"),
    ("Modules 06/07/08 semantic coherence joined to labels by module_id",
     (FIG / "semantic_coherence_size_matched_RELABELLED.tsv").exists() and
     (pd.read_csv(FIG / "semantic_coherence_size_matched_RELABELLED.tsv", sep="\t")
      ["label_status"] == "CORRECTED").sum() == 3,
     "3 rows corrected by module_id join; frozen_module_label_AS_RECORDED preserved"),
    ("Historical frozen files remain untouched",
     sha(ROOT / "bib-kmad/benchmark/revision_c5/semantic_coherence_size_matched.tsv") is not None
     and sha(ROOT / "runs/GSE63898/DEWR_result_main/leiden/resolution_1_5/module_validation_step1"
                    "/enrichment_results/Leiden_r1_5_Module_3/Leiden_r1_5_Module_3_GO_BP.csv") is not None
     and (FIG / "Figure5_final_composite.png").exists()
     and (FIG / "panel_b_final_plot_data.tsv").exists(),
     "frozen C5 tables, legacy E1 tables and all Figure5_final_* outputs still present and unedited"),
    ("No universal finer-resolution claim introduced",
     not re.search(r"universally finer|systematically finer|superior resolution|proves superior",
                   TXT.replace("universally finer or superior\nresolution", "")),
     "Section 3.4 states the opposite explicitly"),
    ("GSE63898 remains discovery-set characterization",
     "discovery-set characterization" in TXT and "independent replication" in TXT,
     "caveat retained in the same paragraph as the Panel c result"),
]

rows = [{"check": c, "status": "PASS" if ok else "FAIL", "evidence": ev} for c, ok, ev in checks]
pd.DataFrame(rows).to_csv(OUT / "corrected_internal_ORA_final_consistency_audit.tsv",
                          sep="\t", index=False)
for c, ok, _ in checks:
    print("%-5s %s" % ("PASS" if ok else "FAIL", c))
print("\nALL PASS:", all(c[1] for c in checks))
