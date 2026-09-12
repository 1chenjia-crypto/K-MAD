#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
比较 MCODE, pure Leiden, KG-Leiden 中核心细胞周期模块的基因交并关系
输出：
1. 三集合填充韦恩图（3个圈）
2. 模块统计表
3. 各交集区域的基因明细表
4. 三者共同核心基因表
"""
# --- K-MAD release: project-root resolution (added during packaging) -----------
import os as _os
PROJECT_ROOT = _os.environ.get(
    'KMAD_PROJECT_ROOT',
    _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')))
# -------------------------------------------------------------------------------

import os
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib_venn import venn3

# =========================================================
# 配置：请修改为你的实际文件路径
# =========================================================
MODULE_FILES = {
    "MCODE": PROJECT_ROOT + "/runs/GSE63898_HCC_vs_Cirrhosis/mcode/mcode_modules/Cluster_1.txt",
    "pure Leiden": PROJECT_ROOT + "/runs/GSE63898/leiden/pure_leiden/modules/Leiden_r1_5_Module_3.txt",
    "KG-Leiden": PROJECT_ROOT + "/runs/GSE63898/DEWR_result_main/leiden/resolution_1_5/Leiden_r1_5_Module_3.txt",
}

OUTPUT_DIR = PROJECT_ROOT + "/runs/GSE63898/comparsion/cell_cycle"
os.makedirs(OUTPUT_DIR, exist_ok=True)

# 是否在图中显示每个交集区域的数字
SHOW_REGION_COUNTS = True

# 颜色配置（可按需修改）
SET_COLORS = {
    "MCODE": "#F4A6A6",        # 柔和红
    "pure Leiden": "#9EC9F5",  # 柔和蓝
    "KG-Leiden": "#A8D5A2",    # 柔和绿
}

PATCH_ALPHA = 0.55
EDGE_COLOR = "black"
EDGE_LINEWIDTH = 1.2


# =========================================================
# 读取基因列表
# =========================================================
def read_gene_list(file_path):
    """读取每行一个基因的 txt 文件，返回基因集合（大写）"""
    with open(file_path, "r", encoding="utf-8") as f:
        genes = {line.strip().upper() for line in f if line.strip()}
    return genes


gene_sets = {}
for name, path in MODULE_FILES.items():
    if not os.path.exists(path):
        raise FileNotFoundError(f"文件不存在: {path}")
    gene_sets[name] = read_gene_list(path)
    print(f"{name}: {len(gene_sets[name])} 个基因")


# =========================================================
# 基础集合
# =========================================================
A_name = "MCODE"
B_name = "pure Leiden"
C_name = "KG-Leiden"

A = gene_sets[A_name]
B = gene_sets[B_name]
C = gene_sets[C_name]

all_genes = A | B | C
print(f"\n总基因数（并集）: {len(all_genes)}")


# =========================================================
# 7个韦恩区域
# =========================================================
A_only = A - B - C
B_only = B - A - C
C_only = C - A - B

AB_only = (A & B) - C
AC_only = (A & C) - B
BC_only = (B & C) - A

ABC = A & B & C

print("\n7个区域大小：")
print(f"{A_name} only: {len(A_only)}")
print(f"{B_name} only: {len(B_only)}")
print(f"{C_name} only: {len(C_only)}")
print(f"{A_name} ∩ {B_name} only: {len(AB_only)}")
print(f"{A_name} ∩ {C_name} only: {len(AC_only)}")
print(f"{B_name} ∩ {C_name} only: {len(BC_only)}")
print(f"{A_name} ∩ {B_name} ∩ {C_name}: {len(ABC)}")

print("\n三者共同核心基因：")
print(sorted(ABC))


# =========================================================
# 保存模块统计表
# =========================================================
stats = pd.DataFrame([
    {"Method": A_name, "Gene_Count": len(A), "Unique_Genes": len(A_only)},
    {"Method": B_name, "Gene_Count": len(B), "Unique_Genes": len(B_only)},
    {"Method": C_name, "Gene_Count": len(C), "Unique_Genes": len(C_only)},
])
stats.to_csv(os.path.join(OUTPUT_DIR, "module_stats.csv"), index=False, encoding="utf-8-sig")


# =========================================================
# 保存7个区域的基因明细
# =========================================================
region_data = [
    {"Region": f"{A_name} only", "Size": len(A_only), "Genes": ";".join(sorted(A_only))},
    {"Region": f"{B_name} only", "Size": len(B_only), "Genes": ";".join(sorted(B_only))},
    {"Region": f"{C_name} only", "Size": len(C_only), "Genes": ";".join(sorted(C_only))},
    {"Region": f"{A_name} & {B_name} only", "Size": len(AB_only), "Genes": ";".join(sorted(AB_only))},
    {"Region": f"{A_name} & {C_name} only", "Size": len(AC_only), "Genes": ";".join(sorted(AC_only))},
    {"Region": f"{B_name} & {C_name} only", "Size": len(BC_only), "Genes": ";".join(sorted(BC_only))},
    {"Region": f"{A_name} & {B_name} & {C_name}", "Size": len(ABC), "Genes": ";".join(sorted(ABC))},
]
region_df = pd.DataFrame(region_data)
region_df.to_csv(os.path.join(OUTPUT_DIR, "venn_regions.csv"), index=False, encoding="utf-8-sig")


# =========================================================
# 单独保存三者共同核心基因
# =========================================================
shared_core_df = pd.DataFrame({"Shared_Core_Genes": sorted(ABC)})
shared_core_df.to_csv(
    os.path.join(OUTPUT_DIR, "shared_core_genes.csv"),
    index=False,
    encoding="utf-8-sig"
)


# =========================================================
# 绘制三集合填充韦恩图
# =========================================================
plt.figure(figsize=(8, 8))

venn = venn3(
    subsets=(
        len(A_only),   # 100
        len(B_only),   # 010
        len(AB_only),  # 110
        len(C_only),   # 001
        len(AC_only),  # 101
        len(BC_only),  # 011
        len(ABC),      # 111
    ),
    set_labels=(A_name, B_name, C_name)
)

# 给各区域填色
region_color_map = {
    "100": SET_COLORS[A_name],
    "010": SET_COLORS[B_name],
    "001": SET_COLORS[C_name],
    "110": "#DAB6E6",  # MCODE + pure Leiden
    "101": "#D6B38A",  # MCODE + KG-Leiden
    "011": "#A9D8D6",  # pure Leiden + KG-Leiden
    "111": "#CFCFCF",  # 三者交集
}

region_ids = ["100", "010", "110", "001", "101", "011", "111"]
for rid in region_ids:
    patch = venn.get_patch_by_id(rid)
    if patch is not None:
        patch.set_facecolor(region_color_map[rid])
        patch.set_alpha(PATCH_ALPHA)
        patch.set_edgecolor(EDGE_COLOR)
        patch.set_linewidth(EDGE_LINEWIDTH)

# 集合标签样式
for text in venn.set_labels:
    if text is not None:
        text.set_fontsize(13)

# 区域数字样式
for text in venn.subset_labels:
    if text is not None:
        if SHOW_REGION_COUNTS:
            text.set_fontsize(11)
        else:
            text.set_text("")

plt.title("Overlap of core cell-cycle module genes", fontsize=14)
plt.tight_layout()
plt.savefig(
    os.path.join(OUTPUT_DIR, "venn3_core_cell_cycle_filled.png"),
    dpi=300,
    bbox_inches="tight",
    transparent=False
)
plt.show()

print("\n分析完成！结果保存在:", OUTPUT_DIR)
print("主要输出文件：")
print("- module_stats.csv")
print("- venn_regions.csv")
print("- shared_core_genes.csv")
print("- venn3_core_cell_cycle_filled.png")