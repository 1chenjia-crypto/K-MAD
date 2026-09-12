#!/usr/bin/env python
# -*- coding: utf-8 -*-

# --- K-MAD release: project-root resolution (added during packaging) -----------
import os as _os
PROJECT_ROOT = _os.environ.get(
    'KMAD_PROJECT_ROOT',
    _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')))
# -------------------------------------------------------------------------------
import os
import pandas as pd
import gseapy as gp

# =========================
# 输入路径
# =========================
dea_dir = PROJECT_ROOT + "/GSE63898_cirrhosis_hcc/DEA/result"

sig_file = os.path.join(dea_dir, "GSE63898_gene_level_sig.csv")
up_file = os.path.join(dea_dir, "GSE63898_gene_level_up.csv")
down_file = os.path.join(dea_dir, "GSE63898_gene_level_down.csv")

# 你的本地 GMT 目录，根据实际情况修改
gmt_dir = PROJECT_ROOT + "/KMAP/resources/enrichment_db"

outdir = os.path.join(dea_dir, "DEG_enrichment")
os.makedirs(outdir, exist_ok=True)

# =========================
# 本地 gene set 文件
# 如果某些文件不存在，脚本会自动跳过
# =========================
gene_sets = {
    "GO_BP": os.path.join(gmt_dir, "GO_Biological_Process_2023.gmt"),
    "KEGG": os.path.join(gmt_dir, "KEGG_2021_Human.gmt"),
    "Reactome": os.path.join(gmt_dir, "Reactome_2022.gmt"),
    "Hallmark": os.path.join(gmt_dir, "MSigDB_Hallmark_2020.gmt"),
}

gene_sets = {
    name: path for name, path in gene_sets.items()
    if os.path.exists(path)
}

print("可用富集库：")
for k, v in gene_sets.items():
    print(f"  {k}: {v}")

if len(gene_sets) == 0:
    raise FileNotFoundError("未找到任何 GMT 文件，请检查 gmt_dir 和文件名。")


# =========================
# 读取基因列表
# =========================
def read_gene_list(csv_file):
    df = pd.read_csv(csv_file)
    if "gene_symbol" not in df.columns:
        raise ValueError(f"{csv_file} 中没有 gene_symbol 列")
    genes = (
        df["gene_symbol"]
        .dropna()
        .astype(str)
        .str.strip()
        .replace("", pd.NA)
        .dropna()
        .unique()
        .tolist()
    )
    return genes


gene_lists = {
    "All_sig_DEGs": read_gene_list(sig_file),
    "Up_DEGs": read_gene_list(up_file),
    "Down_DEGs": read_gene_list(down_file),
}

for name, genes in gene_lists.items():
    print(f"{name}: {len(genes)} genes")


# =========================
# 富集分析
# =========================
all_results = []

for list_name, genes in gene_lists.items():
    list_outdir = os.path.join(outdir, list_name)
    os.makedirs(list_outdir, exist_ok=True)

    for gs_name, gs_path in gene_sets.items():
        print(f"\nRunning enrichment: {list_name} - {gs_name}")

        enr = gp.enrichr(
            gene_list=genes,
            gene_sets=gs_path,
            organism="Human",
            outdir=None,
            cutoff=1.0,
            no_plot=True
        )

        if enr.results is None or enr.results.empty:
            print(f"  No result: {list_name} - {gs_name}")
            continue

        res = enr.results.copy()
        res["Gene_List"] = list_name
        res["Gene_Set_DB"] = gs_name

        # 统一列名
        if "Adjusted P-value" in res.columns:
            res = res.rename(columns={"Adjusted P-value": "Adjusted_P_value"})
        if "P-value" in res.columns:
            res = res.rename(columns={"P-value": "P_value"})
        if "Overlap" in res.columns:
            res = res.rename(columns={"Overlap": "Overlap_Ratio"})

        res = res.sort_values("Adjusted_P_value")

        save_path = os.path.join(list_outdir, f"{list_name}_{gs_name}_enrichment.csv")
        res.to_csv(save_path, index=False)

        sig_res = res[res["Adjusted_P_value"] < 0.05].copy()
        sig_save_path = os.path.join(list_outdir, f"{list_name}_{gs_name}_enrichment_sig.csv")
        sig_res.to_csv(sig_save_path, index=False)

        print(f"  Total terms: {res.shape[0]}")
        print(f"  Significant terms adj.P < 0.05: {sig_res.shape[0]}")

        all_results.append(res)

# =========================
# 合并所有结果
# =========================
if all_results:
    all_df = pd.concat(all_results, ignore_index=True)
    all_df.to_csv(os.path.join(outdir, "GSE63898_DEG_enrichment_all_results.csv"), index=False)

    sig_all_df = all_df[all_df["Adjusted_P_value"] < 0.05].copy()
    sig_all_df.to_csv(os.path.join(outdir, "GSE63898_DEG_enrichment_sig_results.csv"), index=False)

    print("\n富集分析完成！")
    print("输出目录：", outdir)
else:
    print("没有生成任何富集结果。")