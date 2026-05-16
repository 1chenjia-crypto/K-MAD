# tools/k_tools/abstract_loader.py
# -*- coding: utf-8 -*-

import os
import re
import pandas as pd

from tools.shared.text_utils import normalize_text, normalize_gene


def load_abstracts(file_path):
    """
    读取 workflow 已经筛好的候选文献库。
    文献格式示例：
        PMID:10376532 ### AUTHOR:[...] ### TITLE:... ### ABSTRACT:...
    返回：
        abstracts: List[str]
        pmids: List[str]
    """
    if not os.path.exists(file_path):
        raise FileNotFoundError(f"摘要文件不存在: {file_path}")

    with open(file_path, "r", encoding="utf-8", errors="ignore") as f:
        content = f.read()

    raw_abstracts = content.split("PMID:")
    abstracts = []
    pmids = []

    for raw in raw_abstracts:
        raw = raw.strip()
        if not raw:
            continue

        pmid_match = re.match(r"(\d+)", raw)
        pmid = pmid_match.group(1) if pmid_match else f"DOC_{len(pmids)+1}"

        if "ABSTRACT:" in raw:
            parts = raw.split("ABSTRACT:")
            abstract = parts[1].strip()

            # 若后面还有 ### 字段，截掉
            if "###" in abstract:
                abstract = abstract.split("###")[0].strip()
        else:
            # 若没有 ABSTRACT 字段，则退化为整段文本
            abstract = raw
            if "###" in abstract:
                abstract = abstract.split("###")[-1].strip()

        abstract = normalize_text(abstract)
        if abstract:
            abstracts.append(abstract)
            pmids.append(pmid)

    return abstracts, pmids


def load_ppi_genes(ppi_file=None):
    """
    从 workflow 生成的 PPI 子网文件中读取基因集合。
    兼容两种情况：
        1) 带表头：gene1  gene2  combined_score
        2) 不带表头：前两列是基因名
    """
    if ppi_file is None:
        return None
    if not os.path.exists(ppi_file):
        raise FileNotFoundError(f"PPI 文件不存在: {ppi_file}")

    # 先尝试按有表头读取
    try:
        df = pd.read_csv(ppi_file, sep="\t")
        cols_lower = [str(c).strip().lower() for c in df.columns]

        if len(df.columns) >= 2 and (
            "gene1" in cols_lower or "protein1" in cols_lower or "node1" in cols_lower
        ):
            col1 = df.columns[0]
            col2 = df.columns[1]
        else:
            # 若表头不符合预期，则按无表头重新读
            df = pd.read_csv(ppi_file, sep="\t", header=None)
            if df.shape[1] < 2:
                raise ValueError("PPI 文件至少需要两列")
            col1 = df.columns[0]
            col2 = df.columns[1]

    except Exception:
        df = pd.read_csv(ppi_file, sep="\t", header=None)
        if df.shape[1] < 2:
            raise ValueError("PPI 文件至少需要两列")
        col1 = df.columns[0]
        col2 = df.columns[1]

    genes = set(df[col1].astype(str).map(normalize_gene)) | \
            set(df[col2].astype(str).map(normalize_gene))

    # 去掉可能的表头脏值
    bad_tokens = {"GENE1", "GENE2", "PROTEIN1", "PROTEIN2", "NODE1", "NODE2"}
    genes = {g for g in genes if g and g not in bad_tokens}

    return genes