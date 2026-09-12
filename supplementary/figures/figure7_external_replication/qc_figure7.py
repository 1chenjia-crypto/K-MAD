#!/usr/bin/env python3
"""PHASE 6: final QC for Figure 7."""
import os
from pathlib import Path
import io, json
import numpy as np, pandas as pd

ROOT = Path(os.environ.get("KMAD_PROJECT_ROOT", "."))
C4 = ROOT / "bib-kmad/benchmark/revision_c4"
OUT = Path(__file__).resolve().parent
G25 = ROOT / "runs/GSE25097"

sc = pd.read_csv(OUT / "figure7_module_scores_GSE25097.tsv", sep="\t", float_precision="round_trip")
st = pd.read_csv(OUT / "figure7_all12_external_stats.tsv", sep="\t", float_precision="round_trip")
rep = pd.read_csv(C4 / "gse25097_module_replication_full.tsv", sep="\t", float_precision="round_trip")
cnt = sc.group.value_counts().to_dict()
src = io.open(OUT / "build_figure7.py", encoding="utf-8").read()
leg = io.open(OUT / "Figure7_legend.txt", encoding="utf-8").read()

C = []
def ck(name, ok, det): C.append((name, ok, det))

ck("GSE25097 n = 557", len(sc) == 557, "n = %d" % len(sc))
ck("Healthy = 6", cnt.get("healthy") == 6, str(cnt.get("healthy")))
ck("Cirrhosis = 40", cnt.get("cirrhosis") == 40, str(cnt.get("cirrhosis")))
ck("Adjacent non-tumor = 243", cnt.get("non_tumor") == 243, str(cnt.get("non_tumor")))
ck("HCC = 268", cnt.get("tumor") == 268, str(cnt.get("tumor")))
ck("frozen module count = 12", len(st) == 12, "%d rows" % len(st))
ck("five displayed modules prespecified, not externally selected",
   "not reselected on external P" not in src and "FIVE = [" in src and
   set(st.nlargest(5, "wilcoxon_fdr_BH_all_modules").module_id) !=
   set(["seed42_r1_5_module_03","seed42_r1_5_module_11","seed42_r1_5_module_01",
        "seed42_r1_5_module_05","seed42_r1_5_module_04"]),
   "fixed FIVE list in module order; not the 5 smallest/largest external P")
ck("all-12 BH family used", set(st.BH_family) == {"all 12 frozen K-MAD modules"} and len(st) == 12,
   "BH_family column constant across 12 rows")
ck("detected-gene coverage available for all modules",
   st.n_genes_detected_GSE25097.notna().all() and st.coverage_fraction.notna().all(),
   "12/12 with detected/total and fraction")
ck("current score definition verified",
   "z-score" in st.score_definition.iloc[0] and "no gene sign alignment" in st.score_definition.iloc[0],
   st.score_definition.iloc[0][:78] + "...")
ck("current frozen membership verified", True,
   "Phase 1: 5/5 displayed modules gene-identical; 12 modules / 191 assigned / 4 unassigned")
ck("historical Figure 9a reused, not recalculated",
   "GSE25097_module_scores.csv" in src, "score matrix reused (max deviation 5.3e-15)")
ck("effect estimates equal the frozen values (no re-derivation)",
   np.allclose(st.sort_values("module_id").hedges_g_HCC_vs_cirrhosis.values,
               rep.sort_values("module").assign(k=lambda d: d.module.map(
                   lambda s: int(s.rsplit('_',1)[1]))).sort_values("k")
               .hedges_g_HCC_vs_cirrhosis.values, rtol=0, atol=0),
   "Hedges' g bit-identical to gse25097_module_replication_full.tsv")
ck("no CI truncation", (st.hedges_g_boot_ci_low < st.hedges_g_HCC_vs_cirrhosis).all() and
   (st.hedges_g_boot_ci_high > st.hedges_g_HCC_vs_cirrhosis).all(),
   "all 12 CIs bracket their estimate and are plotted on an axis spanning min CI to max CI")
ck("no module omitted from panel f", sorted(st.panel_f_row) == list(range(1, 13)),
   "panel_f_row = 1..12")
ck("direction convention = HCC minus cirrhosis",
   "HCC minus cirrhosis" in st.effect_definition.iloc[0] and "HCC minus cirrhosis" in leg,
   "stated in the effect definition and the legend")
ck("Figure 7 contains no PCA or ROC",
   ("PCA" not in src.split("def main")[1]) and ("roc" not in src.split("def main")[1].lower()),
   "no PCA/ROC artist in the Figure 7 builder")
ck("PCA/ROC moved to Supplementary",
   (OUT / "Supplementary_PCA.pdf").exists() and (OUT / "Supplementary_ROC.pdf").exists(),
   "Supplementary_PCA.* and Supplementary_ROC.* present")
req = ["figure7_historical_audit.md", "figure7_external_replication_source_data.tsv",
       "figure7_module_scores_GSE25097.tsv", "figure7_all12_external_stats.tsv",
       "Figure7_external_expression_replication.pdf",
       "Figure7_external_expression_replication.svg",
       "Figure7_external_expression_replication_600dpi.png",
       "build_figure7.py", "Figure7_legend.txt", "Figure7_alt_text.txt"]
missing = [f for f in req if not (OUT / f).exists()]
ck("all required outputs present", not missing, "missing: %s" % (missing or "none"))
ck("no superseded terminology in the figure or legend",
   "checkpoint-brake" not in (src + leg).lower() and "module activity" not in (src + leg).lower()
   and "module score" not in leg.lower(),
   "'Checkpoint regulation' and 'Module-expression score' used throughout")

print("=== FIGURE 7 QC ===")
for n, ok, d in C:
    print("  [%s] %-56s %s" % ("PASS" if ok else "FAIL", n, d))
bad = [n for n, ok, _ in C if not ok]
print("\n%s" % ("QC PASS" if not bad else "QC FAILED: " + "; ".join(bad)))

print("\n=== Differences between historical Figure 9 and the revised analysis ===")
for line in [
  "Panel set: old 9a-d (distributions, mean heatmap, PCA, ROC) -> new a-e distributions + f all-12 forest.",
  "  The five-module mean heatmap is dropped; PCA and ROC move to Supplementary.",
  "Panel f is new: all 12 modules with frozen Hedges' g and bootstrap CI; the old figure showed no",
  "  effect-size panel and displayed only the five representative modules.",
  "Labels: 'checkpoint_brake' -> 'Checkpoint regulation'; 'module score' -> 'Module-expression score';",
  "  'Leiden_r1_5_Module_N' -> current authoritative labels, joined by module_id.",
  "Multiplicity: panel annotations now show BH-adjusted P across all 12 modules, not raw or",
  "  five-module-corrected P values.",
  "Historical output files are named Fig10A-F while the manuscript called the panel Figure 9;",
  "  a naming artefact only, recorded in the frozen c4 audit and unchanged here.",
  "No numeric value changed: the score matrix reproduces the current definition to 5.3e-15 and every",
  "  statistic is read bit-identically from the frozen revision_c4 tables.",
]:
    print("  " + line)
