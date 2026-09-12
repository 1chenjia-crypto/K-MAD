#!/usr/bin/env python
# -*- coding: utf-8 -*-

# --- K-MAD release: project-root resolution (added during packaging) -----------
import os as _os
PROJECT_ROOT = _os.environ.get(
    'KMAD_PROJECT_ROOT',
    _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')))
# -------------------------------------------------------------------------------
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

# =========================================================
# 输出目录
# =========================================================
OUT_DIR = Path(PROJECT_ROOT + "/runs/GSE63898_verify/cell_cycle/moduel/summary_heatmap")
OUT_DIR.mkdir(parents=True, exist_ok=True)

PNG_OUT = OUT_DIR / "cell_cycle_summary_heatmap.png"
PDF_OUT = OUT_DIR / "cell_cycle_summary_heatmap.pdf"
RAW_CSV_OUT = OUT_DIR / "cell_cycle_summary_raw_pvalues.csv"
LOG_CSV_OUT = OUT_DIR / "cell_cycle_summary_neglog10p.csv"


# =========================================================
# 1. 手动录入你现在选定的 4×3 数据
#    数值为 adjP
# =========================================================
raw_p = pd.DataFrame(
    {
        "K-MAD": [4.974242e-10, 1.072189e-08, 6.507996e-24, 2.229768e-24],
        "topology-Leiden": [4.241299e-09, 3.168744e-11, 3.835800e-28, 3.547314e-22],
        "MCODE": [2.151972e-09, 2.086990e-08, 2.564426e-20, 2.779637e-23],
    },
    index=[
        "GO: Mitotic cell cycle\nphase transition",
        "KEGG: Cell cycle",
        "Reactome: Cell Cycle,\nMitotic",
        "Hallmark: G2-M\ncheckpoint",
    ]
)

# 保存原始 p 值
raw_p.to_csv(RAW_CSV_OUT, encoding="utf-8")

# 转换成 -log10(adjP)
neglog10_p = -np.log10(raw_p)
neglog10_p.to_csv(LOG_CSV_OUT, encoding="utf-8")


# =========================================================
# 2. 画热图
# =========================================================
fig, ax = plt.subplots(figsize=(7.2, 4.6))

# 使用 imshow 画热图
im = ax.imshow(neglog10_p.values, aspect="auto")

# 坐标轴标签
ax.set_xticks(np.arange(len(neglog10_p.columns)))
ax.set_xticklabels(neglog10_p.columns, fontsize=11)

ax.set_yticks(np.arange(len(neglog10_p.index)))
ax.set_yticklabels(neglog10_p.index, fontsize=10)

# 标题
ax.set_title(
    "Cell-cycle enrichment summary across K-MAD, topology-Leiden, and MCODE",
    fontsize=12,
    pad=12
)

# 给每个格子加数值注释（显示 -log10(adjP)）
for i in range(neglog10_p.shape[0]):
    for j in range(neglog10_p.shape[1]):
        value = neglog10_p.iloc[i, j]
        ax.text(
            j, i,
            f"{value:.2f}",
            ha="center",
            va="center",
            fontsize=10
        )

# 加 colorbar
cbar = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
cbar.set_label("-log10(adjP)", fontsize=11)

# 调整边框和刻度
ax.tick_params(top=False, bottom=True, labeltop=False, labelbottom=True)
plt.xticks(rotation=0)
plt.yticks(rotation=0)

# 可选：画白色网格线，让格子更清楚
ax.set_xticks(np.arange(-0.5, neglog10_p.shape[1], 1), minor=True)
ax.set_yticks(np.arange(-0.5, neglog10_p.shape[0], 1), minor=True)
ax.grid(which="minor", color="white", linestyle="-", linewidth=1.5)
ax.tick_params(which="minor", bottom=False, left=False)

# 底部说明
plt.figtext(
    0.5, -0.03,
    "Values indicate -log10(adjusted P value) for representative terms from four annotation databases.",
    ha="center",
    fontsize=9
)

plt.tight_layout()

# 保存
plt.savefig(PNG_OUT, dpi=400, bbox_inches="tight")
plt.savefig(PDF_OUT, bbox_inches="tight")
plt.close()

print("=" * 70)
print("Done.")
print(f"Saved heatmap PNG : {PNG_OUT}")
print(f"Saved heatmap PDF : {PDF_OUT}")
print(f"Saved raw p-value : {RAW_CSV_OUT}")
print(f"Saved -log10 data : {LOG_CSV_OUT}")
print("=" * 70)