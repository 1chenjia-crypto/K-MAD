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
import re

infile = Path(PROJECT_ROOT + "/runs/GSE63898_verify/cell_cycle/module/heatmap/heat_cell_cycle.csv")
outfile = infile.parent / "heat_cell_cycle_clean.csv"

# 读取时保留原始内容
df = pd.read_csv(infile, dtype=str)

# 只保留前4列
df = df.iloc[:, :4].copy()
df.columns = ["Method", "Category", "Term", "adjP"]

def clean_text(x: str) -> str:
    if pd.isna(x):
        return ""
    x = str(x)
    x = x.replace("\n", " ").replace("\r", " ")
    x = re.sub(r"\s+", " ", x).strip()
    return x

# 清洗四列
for col in ["Method", "Category", "Term", "adjP"]:
    df[col] = df[col].apply(clean_text)

# 去掉空行
df = df[(df["Method"] != "") & (df["Category"] != "") & (df["Term"] != "") & (df["adjP"] != "")]

# 把 adjP 转成数值
df["adjP"] = pd.to_numeric(df["adjP"], errors="coerce")
df = df.dropna(subset=["adjP"])

# 可选：统一 Method 名称
df["Method"] = df["Method"].replace({
    "KG_leiden(KMAD)_1": "K-MAD",
    "pure_leiden_1": "topology-Leiden",
    "Mcode_1": "MCODE"
})

# 保存
df.to_csv(outfile, index=False, encoding="utf-8")

print("Saved cleaned file to:", outfile)
print(df.head(10).to_string(index=False))