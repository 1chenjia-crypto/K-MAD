#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
Figure 6a:
Gene overlap between K-MAD and PPI-Leiden ECM/fibrosis/invasion modules.

Input:
    KMAD.txt
    PPI-Leiden.txt

Output:
    - Venn diagram PDF/PNG
    - overlap summary csv
    - shared genes txt
    - K-MAD unique genes txt
    - PPI-Leiden unique genes txt
"""
# --- K-MAD release: project-root resolution (added during packaging) -----------
import os as _os
PROJECT_ROOT = _os.environ.get(
    'KMAD_PROJECT_ROOT',
    _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')))
# -------------------------------------------------------------------------------

from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt

try:
    from matplotlib_venn import venn2
except ImportError:
    venn2 = None


# ============================================================
# 0. Path settings
# ============================================================

BASE_DIR = Path(PROJECT_ROOT + "/runs/GSE63898_verify/ECM")

KMAD_FILE = BASE_DIR / "KMAD.txt"
PPI_FILE = BASE_DIR / "PPI-Leiden.txt"

OUT_DIR = BASE_DIR / "overlap"
OUT_DIR.mkdir(parents=True, exist_ok=True)

PNG_OUT = OUT_DIR / "Figure6a_ECM_KMAD_PPILeiden_venn.png"
PDF_OUT = OUT_DIR / "Figure6a_ECM_KMAD_PPILeiden_venn.pdf"

SUMMARY_OUT = OUT_DIR / "ECM_KMAD_PPILeiden_overlap_summary.csv"
SHARED_OUT = OUT_DIR / "ECM_shared_genes.txt"
KMAD_UNIQUE_OUT = OUT_DIR / "ECM_KMAD_unique_genes.txt"
PPI_UNIQUE_OUT = OUT_DIR / "ECM_PPILeiden_unique_genes.txt"


# ============================================================
# 1. Helper functions
# ============================================================

def normalize_gene(g: str) -> str:
    if g is None:
        return ""
    g = str(g).replace("\ufeff", "").strip().upper()
    return g


def load_gene_list(path: Path):
    if not path.exists():
        raise FileNotFoundError(f"Gene file not found: {path}")

    text = path.read_text(encoding="utf-8", errors="ignore")

    # 支持一行一个基因，也支持逗号/分号/制表符/空格分隔
    for sep in [",", ";", "\t", "\r"]:
        text = text.replace(sep, "\n")

    genes = []
    for line in text.split("\n"):
        g = normalize_gene(line)
        if g:
            genes.append(g)

    # 去重但保留排序
    genes = sorted(set(genes))
    return genes


def write_gene_list(genes, path: Path):
    with open(path, "w", encoding="utf-8") as f:
        for g in sorted(genes):
            f.write(g + "\n")


# ============================================================
# 2. Load genes
# ============================================================

kmad_genes = set(load_gene_list(KMAD_FILE))
ppi_genes = set(load_gene_list(PPI_FILE))

shared_genes = kmad_genes & ppi_genes
kmad_unique_genes = kmad_genes - ppi_genes
ppi_unique_genes = ppi_genes - kmad_genes

print("=" * 80)
print("ECM module overlap: K-MAD vs PPI-Leiden")
print("=" * 80)
print(f"K-MAD genes       : {len(kmad_genes)}")
print(f"PPI-Leiden genes : {len(ppi_genes)}")
print(f"Shared genes     : {len(shared_genes)}")
print(f"K-MAD unique     : {len(kmad_unique_genes)}")
print(f"PPI unique       : {len(ppi_unique_genes)}")

print("\nShared genes:")
print(", ".join(sorted(shared_genes)))

print("\nK-MAD unique genes:")
print(", ".join(sorted(kmad_unique_genes)))

print("\nPPI-Leiden unique genes:")
print(", ".join(sorted(ppi_unique_genes)))


# ============================================================
# 3. Save gene lists and summary table
# ============================================================

write_gene_list(shared_genes, SHARED_OUT)
write_gene_list(kmad_unique_genes, KMAD_UNIQUE_OUT)
write_gene_list(ppi_unique_genes, PPI_UNIQUE_OUT)

summary_df = pd.DataFrame([
    {
        "Comparison": "K-MAD",
        "Gene_Count": len(kmad_genes),
        "Shared_Gene_Count": len(shared_genes),
        "Unique_Gene_Count": len(kmad_unique_genes),
        "Shared_Genes": ";".join(sorted(shared_genes)),
        "Unique_Genes": ";".join(sorted(kmad_unique_genes)),
    },
    {
        "Comparison": "PPI-Leiden",
        "Gene_Count": len(ppi_genes),
        "Shared_Gene_Count": len(shared_genes),
        "Unique_Gene_Count": len(ppi_unique_genes),
        "Shared_Genes": ";".join(sorted(shared_genes)),
        "Unique_Genes": ";".join(sorted(ppi_unique_genes)),
    },
])

summary_df.to_csv(SUMMARY_OUT, index=False, encoding="utf-8-sig")


# ============================================================
# 4. Plot Venn diagram
# ============================================================

if venn2 is None:
    raise ImportError(
        "matplotlib-venn is not installed. Please install it first:\n"
        "pip install matplotlib-venn"
    )

plt.figure(figsize=(5.8, 5.2))

v = venn2(
    subsets=(len(kmad_unique_genes), len(ppi_unique_genes), len(shared_genes)),
    set_labels=("K-MAD ", "PPI-Leiden "),
)

# 美化颜色
if v.get_patch_by_id("10") is not None:
    v.get_patch_by_id("10").set_color("#F26B5B")
    v.get_patch_by_id("10").set_alpha(0.65)

if v.get_patch_by_id("01") is not None:
    v.get_patch_by_id("01").set_color("#66C2E0")
    v.get_patch_by_id("01").set_alpha(0.65)

if v.get_patch_by_id("11") is not None:
    v.get_patch_by_id("11").set_color("#9E77ED")
    v.get_patch_by_id("11").set_alpha(0.70)

# 调整字体
for text in v.set_labels:
    if text is not None:
        text.set_fontsize(12)
        text.set_fontweight("bold")

for text in v.subset_labels:
    if text is not None:
        text.set_fontsize(14)
        text.set_fontweight("bold")

plt.title(
    "Gene overlap of ECM/fibrosis/invasion modules",
    fontsize=14,
    fontweight="bold",
    pad=12,
)

plt.tight_layout()
plt.savefig(PNG_OUT, dpi=400, bbox_inches="tight")
plt.savefig(PDF_OUT, bbox_inches="tight")
plt.close()

print("\nSaved files:")
print(f"PNG     : {PNG_OUT}")
print(f"PDF     : {PDF_OUT}")
print(f"Summary : {SUMMARY_OUT}")
print(f"Shared  : {SHARED_OUT}")
print(f"K-MAD unique : {KMAD_UNIQUE_OUT}")
print(f"PPI unique   : {PPI_UNIQUE_OUT}")
print("=" * 80)