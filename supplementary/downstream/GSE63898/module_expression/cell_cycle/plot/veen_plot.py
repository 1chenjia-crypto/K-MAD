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
import matplotlib.pyplot as plt

# ============================================================
# 0. 路径配置
# ============================================================

BASE_DIR = Path(PROJECT_ROOT + "/runs/GSE63898_verify/cell_cycle/module")

KMAD_FILE = BASE_DIR / "KMAD.txt"
LEIDEN_FILE = BASE_DIR / "PPI-Leiden.txt"
MCODE_FILE = BASE_DIR / "MCODE.txt"

OUT_DIR = BASE_DIR / "venn_output_1"
OUT_DIR.mkdir(parents=True, exist_ok=True)

CSV_OUT = OUT_DIR / "venn_region_summary.csv"
TXT_OUT = OUT_DIR / "venn_region_summary.txt"

CORE_TXT_OUT = OUT_DIR / "CoreMitosis_genes.txt"
CORE_CSV_OUT = OUT_DIR / "CoreMitosis_genes.csv"

VENN_PNG_OUT = OUT_DIR / "CoreMitosis_venn.png"
VENN_PDF_OUT = OUT_DIR / "CoreMitosis_venn.pdf"


# ============================================================
# 1. 工具函数
# ============================================================

def load_gene_set(file_path: Path) -> set:
    """
    读取基因列表文件。
    支持每行一个基因,也兼容逗号/分号/空格分隔。
    """
    genes = set()

    if not file_path.exists():
        raise FileNotFoundError(f"File not found: {file_path}")

    with open(file_path, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue

            # 兼容多种分隔符
            line = line.replace(",", "\n").replace(";", "\n").replace("\t", "\n")
            for item in line.split("\n"):
                gene = item.strip().upper()
                if gene:
                    genes.add(gene)

    return genes


def save_gene_list(genes: set, txt_out: Path, csv_out: Path, set_name: str = "CoreChemo"):
    genes_sorted = sorted(genes)

    with open(txt_out, "w", encoding="utf-8") as f:
        for g in genes_sorted:
            f.write(g + "\n")

    pd.DataFrame({
        "Gene_set": set_name,
        "Gene": genes_sorted
    }).to_csv(csv_out, index=False, encoding="utf-8-sig")


def plot_venn(K: set, L: set, M: set):
    """
    绘制三集合 Venn 图 - 不显示区域数字,仅显示颜色区分。
    """
    try:
        from matplotlib_venn import venn3
    except ImportError:
        print("[WARN] matplotlib_venn is not installed. Skip Venn plotting.")
        print("Install with: pip install matplotlib-venn")
        return

    # ========================================================
    # 1. 手动计算 7 个 Venn 区域
    # ========================================================

    only_K = len(K - L - M)
    only_L = len(L - K - M)
    K_L_only = len((K & L) - M)

    only_M = len(M - K - L)
    K_M_only = len((K & M) - L)
    L_M_only = len((L & M) - K)

    K_L_M = len(K & L & M)

    subsets = (
        only_K,      # 100
        only_L,      # 010
        K_L_only,    # 110
        only_M,      # 001
        K_M_only,    # 101
        L_M_only,    # 011
        K_L_M        # 111
    )

    print("\n[Venn region counts]")
    print("100 K-MAD only:", only_K)
    print("010 PPI-Leiden only:", only_L)
    print("110 K-MAD ∩ PPI-Leiden only:", K_L_only)
    print("001 MCODE only:", only_M)
    print("101 K-MAD ∩ MCODE only:", K_M_only)
    print("011 PPI-Leiden ∩ MCODE only:", L_M_only)
    print("111 all three:", K_L_M)

    # ========================================================
    # 2. 绘图 - 参考富集图的配色,不显示数字
    # ========================================================

    plt.figure(figsize=(7.5, 6.5))

    venn = venn3(
        subsets=subsets,
        set_labels=("K-MAD", "PPI-Leiden", "MCODE")
    )

    # 参考富集图的柔和配色方案
    colors = {
        "100": "#FFB6A3",  # K-MAD only - 浅粉红/珊瑚色
        "010": "#A8DCD1",  # PPI-Leiden only - 青绿色
        "001": "#C9E6C9",  # MCODE only - 浅绿色
        "110": "#FFE08C",  # K-MAD ∩ PPI-Leiden - 浅黄色
        "101": "#D4A5C4",  # K-MAD ∩ MCODE - 粉紫色
        "011": "#B3D9E6",  # PPI-Leiden ∩ MCODE - 浅蓝色
        "111": "#C4B5D6",  # 三者交集 - 淡紫色
    }

    for region_id, color in colors.items():
        patch = venn.get_patch_by_id(region_id)
        if patch is not None:
            patch.set_color(color)
            patch.set_alpha(0.85)
            patch.set_edgecolor("white")
            patch.set_linewidth(1.5)

    # 字体调整 - 仅保留集合标签
    for text in venn.set_labels:
        if text is not None:
            text.set_fontsize(13)
            text.set_fontweight("bold")
            text.set_color("#2C3E50")

    # ========================================================
    # 3. 隐藏所有区域数字标签
    # ========================================================
    for text in venn.subset_labels:
        if text is not None:
            text.set_visible(False)  # 隐藏数字

    plt.title(
        "Overlap of chemokine/immune-inflammatory modules",
        fontsize=16,
        fontweight="bold",
        pad=20,
        color="#2C3E50"
    )

    # 设置白色背景
    plt.gca().set_facecolor('white')
    plt.gcf().patch.set_facecolor('white')

    plt.tight_layout()

    plt.savefig(VENN_PNG_OUT, dpi=400, bbox_inches="tight", facecolor='white')
    plt.savefig(VENN_PDF_OUT, bbox_inches="tight", facecolor='white')
    plt.close()

    print(f"[Saved] {VENN_PNG_OUT}")
    print(f"[Saved] {VENN_PDF_OUT}")

# ============================================================
# 2. 主流程
# ============================================================

def main():
    print("=" * 80)
    print("Chemokine/immune-inflammatory module overlap analysis")
    print("=" * 80)

    K = load_gene_set(KMAD_FILE)
    L = load_gene_set(LEIDEN_FILE)
    M = load_gene_set(MCODE_FILE)

    print(f"K-MAD genes          : {len(K)}")
    print(f"Topology-Leiden genes: {len(L)}")
    print(f"MCODE genes          : {len(M)}")

    # ========================================================
    # Venn 各区域集合
    # ========================================================

    regions = {
        "K-MAD only": K - L - M,
        "Topology-Leiden only": L - K - M,
        "MCODE only": M - K - L,
        "K-MAD ∩ Topology-Leiden only": (K & L) - M,
        "K-MAD ∩ MCODE only": (K & M) - L,
        "Topology-Leiden ∩ MCODE only": (L & M) - K,
        "K-MAD ∩ Topology-Leiden ∩ MCODE": K & L & M,
    }

    # ========================================================
    # 可读命名和解释
    # ========================================================

    region_name_map = {
        "K-MAD only": "K-MAD-specific signaling/metabolic interface",
        "Topology-Leiden only": "Leiden-expanded immune/endothelial peripheral layer",
        "MCODE only": "MCODE-specific chemokine genes",
        "K-MAD ∩ Topology-Leiden only": "SharedImmunePeripheral",
        "K-MAD ∩ MCODE only": "K-MAD-MCODE shared chemokine genes",
        "Topology-Leiden ∩ MCODE only": "Leiden-MCODE shared chemokine genes",
        "K-MAD ∩ Topology-Leiden ∩ MCODE": "CoreChemo",
    }

    interpretation_map = {
        "K-MAD only": "K-MAD-specific genes adjacent to the chemokine core, potentially reflecting GPCR/MAPK/inflammatory metabolic regulation.",
        "Topology-Leiden only": "Topology-Leiden-specific expanded immune/endothelial peripheral layer.",
        "MCODE only": "Genes retained only by the dense MCODE chemokine cluster.",
        "K-MAD ∩ Topology-Leiden only": "Shared immune peripheral layer retained by both Leiden-based methods but not by MCODE.",
        "K-MAD ∩ MCODE only": "Chemokine genes shared by K-MAD and MCODE but not topology-Leiden.",
        "Topology-Leiden ∩ MCODE only": "Chemokine genes shared by topology-Leiden and MCODE but not K-MAD.",
        "K-MAD ∩ Topology-Leiden ∩ MCODE": "Shared chemokine ligand-receptor core recovered by all three methods.",
    }

    rows = []
    for region, genes in regions.items():
        rows.append({
            "Region": region,
            "Gene_set_name": region_name_map[region],
            "Count": len(genes),
            "Genes": "; ".join(sorted(genes)),
            "Interpretation": interpretation_map[region],
        })

    df = pd.DataFrame(rows)

    # 建议按交集层级排序
    region_order = [
        "K-MAD ∩ Topology-Leiden ∩ MCODE",
        "K-MAD ∩ Topology-Leiden only",
        "K-MAD ∩ MCODE only",
        "Topology-Leiden ∩ MCODE only",
        "K-MAD only",
        "Topology-Leiden only",
        "MCODE only",
    ]

    df["Region"] = pd.Categorical(df["Region"], categories=region_order, ordered=True)
    df = df.sort_values("Region").reset_index(drop=True)

    # 保存 summary
    df.to_csv(CSV_OUT, index=False, encoding="utf-8-sig")

    with open(TXT_OUT, "w", encoding="utf-8") as f:
        for _, row in df.iterrows():
            f.write("=" * 80 + "\n")
            f.write(f"Region         : {row['Region']}\n")
            f.write(f"Gene set name  : {row['Gene_set_name']}\n")
            f.write(f"Count          : {row['Count']}\n")
            f.write(f"Interpretation : {row['Interpretation']}\n")
            f.write(f"Genes          : {row['Genes']}\n\n")

    # 保存 CoreChemo
    core_chemo = regions["K-MAD ∩ Topology-Leiden ∩ MCODE"]
    save_gene_list(core_chemo, CORE_TXT_OUT, CORE_CSV_OUT, set_name="CoreChemo")

    print("\nCoreChemo genes:")
    print("; ".join(sorted(core_chemo)))
    print(f"CoreChemo count: {len(core_chemo)}")

    print("\nCoreCYP genes:")
    print("; ".join(sorted(core_chemo)))
    print(f"CoreCYP count: {len(core_chemo)}")

    print(f"\n[Saved] {CSV_OUT}")
    print(f"[Saved] {TXT_OUT}")
    print(f"[Saved] {CORE_TXT_OUT}")
    print(f"[Saved] {CORE_CSV_OUT}")

    # 绘制 Venn
    plot_venn(K, L, M)

    print("=" * 80)
    print("Done.")
    print("=" * 80)


if __name__ == "__main__":
    main()