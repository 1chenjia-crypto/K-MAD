#!/usr/bin/env python
# -*- coding: utf-8 -*-

# --- K-MAD release: project-root resolution (added during packaging) -----------
import os as _os
PROJECT_ROOT = _os.environ.get(
    'KMAD_PROJECT_ROOT',
    _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')))
# -------------------------------------------------------------------------------
from pathlib import Path
import pandas as pd

# =========================
# 路径配置
# =========================
BASE_DIR = Path(PROJECT_ROOT + "/runs/GSE63898_verify/cell_cycle/module")

KMAD_FILE = BASE_DIR / "KMAD_r1_5_Module_3.txt"
LEIDEN_FILE = BASE_DIR / "Leiden_r1_5_Module_3.txt"
MCODE_FILE = BASE_DIR / "Mcode_1.txt"

OUT_DIR = BASE_DIR / "venn_output"
OUT_DIR.mkdir(parents=True, exist_ok=True)

CSV_OUT = OUT_DIR / "venn_region_summary.csv"
TXT_OUT = OUT_DIR / "venn_region_summary.txt"


def load_gene_set(file_path):
    genes = set()
    with open(file_path, "r", encoding="utf-8") as f:
        for line in f:
            gene = line.strip().upper()
            if gene:
                genes.add(gene)
    return genes


def main():
    K = load_gene_set(KMAD_FILE)
    L = load_gene_set(LEIDEN_FILE)
    M = load_gene_set(MCODE_FILE)

    # 各区域集合
    regions = {
        "K-MAD only": K - L - M,
        "PPI-Leiden only": L - K - M,
        "MCODE only": M - K - L,
        "K-MAD ∩ PPI-Leiden only": (K & L) - M,
        "K-MAD ∩ MCODE only": (K & M) - L,
        "PPI-Leiden ∩ MCODE only": (L & M) - K,
        "K-MAD ∩ PPI-Leiden ∩ MCODE": K & L & M,
    }

    # 可读命名
    region_name_map = {
        "K-MAD only": "K-MAD-only1",
        "PPI-Leiden only": "LeidenOnly7",
        "MCODE only": "MCODE-only",
        "K-MAD ∩ PPI-Leiden only": "Shared8",
        "K-MAD ∩ MCODE only": "K-MAD-MCODE shared",
        "PPI-Leiden ∩ MCODE only": "Leiden-MCODE shared1",
        "K-MAD ∩ PPI-Leiden ∩ MCODE": "CoreMitosis",
    }

    interpretation_map = {
        "K-MAD only": "K-MAD-specific peripheral gene",
        "PPI-Leiden only": "Topology-expanded peripheral layer",
        "MCODE only": "MCODE-specific gene",
        "K-MAD ∩ PPI-Leiden only": "Shared peripheral replication/regulatory layer",
        "K-MAD ∩ MCODE only": "Shared by K-MAD and MCODE only",
        "PPI-Leiden ∩ MCODE only": "Shared by PPI-Leiden and MCODE but excluded from K-MAD",
        "K-MAD ∩ PPI-Leiden ∩ MCODE": "Shared mitotic execution core",
    }

    rows = []
    for region, genes in regions.items():
        if len(genes) == 0:
            continue
        rows.append({
            "Region": region,
            "Count": len(genes),
            "Gene_set_name": region_name_map[region],
            "Genes": "; ".join(sorted(genes)),
            "Interpretation": interpretation_map[region]
        })

    df = pd.DataFrame(rows)
    df = df.sort_values(by="Count", ascending=False)

    # 保存 CSV
    df.to_csv(CSV_OUT, index=False)

    # 保存简易 txt
    with open(TXT_OUT, "w", encoding="utf-8") as f:
        for _, row in df.iterrows():
            f.write("=" * 80 + "\n")
            f.write(f"Region         : {row['Region']}\n")
            f.write(f"Count          : {row['Count']}\n")
            f.write(f"Gene set name  : {row['Gene_set_name']}\n")
            f.write(f"Interpretation : {row['Interpretation']}\n")
            f.write(f"Genes          : {row['Genes']}\n\n")

    print(df.to_string(index=False))
    print(f"\nSaved CSV to: {CSV_OUT}")
    print(f"Saved TXT to: {TXT_OUT}")


if __name__ == "__main__":
    main()