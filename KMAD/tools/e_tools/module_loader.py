# tools/e_tools/module_loader.py
# -*- coding: utf-8 -*-

import os
import re
import json
from pathlib import Path

import pandas as pd

from tools.shared.text_utils import normalize_gene


GENE_COL_CANDIDATES = [
    "genes", "Genes", "gene_list", "Gene_List", "Module_Genes",
    "members", "Members", "gene_symbols", "GeneSymbols"
]

MODULE_COL_CANDIDATES = [
    "module_id", "Module_ID", "Module", "module", "cluster", "Cluster",
    "community", "Community"
]

RESOLUTION_COL_CANDIDATES = [
    "resolution", "Resolution", "leiden_resolution", "Leiden_Resolution"
]


def _split_genes(x):
    if x is None or pd.isna(x):
        return []
    s = str(x)
    parts = re.split(r"[,\s;|]+", s)
    genes = [normalize_gene(g) for g in parts if normalize_gene(g)]
    return sorted(set(genes))


def _find_first_col(df, candidates):
    for c in candidates:
        if c in df.columns:
            return c
    return None


def _read_module_summary_csv(path):
    """
    Read a summary CSV if it contains module genes in one column.
    """
    if not path or not os.path.exists(path):
        return []

    df = pd.read_csv(path)
    gene_col = _find_first_col(df, GENE_COL_CANDIDATES)
    if gene_col is None:
        return []

    module_col = _find_first_col(df, MODULE_COL_CANDIDATES)
    res_col = _find_first_col(df, RESOLUTION_COL_CANDIDATES)

    rows = []
    for idx, r in df.iterrows():
        genes = _split_genes(r[gene_col])
        if not genes:
            continue

        module_id = str(r[module_col]) if module_col else f"Module_{idx + 1}"
        resolution = r[res_col] if res_col else None

        rows.append({
            "Module_ID": module_id,
            "Resolution": resolution,
            "Genes": genes,
            "Source": str(path),
        })

    return rows


def _read_txt_module_file(path, module_id=None, resolution=None):
    genes = []
    with open(path, "r", encoding="utf-8-sig") as f:
        for line in f:
            for token in re.split(r"[,\s;|]+", line.strip()):
                g = normalize_gene(token)
                if g:
                    genes.append(g)

    genes = sorted(set(genes))
    if not genes:
        return None

    return {
        "Module_ID": module_id or Path(path).stem,
        "Resolution": resolution,
        "Genes": genes,
        "Source": str(path),
    }


def _load_modules_from_dir(module_dir, resolution=None):
    """
    Robustly parse module files from a resolution directory.

    Supports:
      - summary CSV with genes column
      - txt files containing one gene per line
    """
    module_dir = Path(module_dir)
    if not module_dir.exists():
        return []

    modules = []

    for csv_file in sorted(module_dir.glob("*.csv")):
        if csv_file.name in {"filtered_edges.csv"}:
            continue

        parsed = _read_module_summary_csv(str(csv_file))
        if parsed:
            for m in parsed:
                if m.get("Resolution") is None:
                    m["Resolution"] = resolution
            modules.extend(parsed)

    for txt_file in sorted(module_dir.glob("*.txt")):
        parsed = _read_txt_module_file(
            str(txt_file),
            module_id=txt_file.stem,
            resolution=resolution,
        )
        if parsed:
            modules.append(parsed)

    seen = set()
    out = []
    for m in modules:
        key = (str(m["Resolution"]), str(m["Module_ID"]), tuple(m["Genes"]))
        if key in seen:
            continue
        seen.add(key)
        out.append(m)

    return out


def load_modules(
    module_summary_file=None,
    magent_result_file=None,
    magent_output_dir=None,
    min_module_size=3,
):
    """
    Load modules from M-Agent outputs.

    Priority:
      1. magent_result_file cluster_proposals
      2. module_summary_file with genes column
      3. magent_output_dir/resolution_* directories
    """
    modules = []

    # 1. M-Agent result JSON
    if magent_result_file and os.path.exists(magent_result_file):
        with open(magent_result_file, "r", encoding="utf-8") as f:
            data = json.load(f)

        proposals = data.get("cluster_proposals", [])
        for p in proposals:
            module_dir = p.get("module_dir")
            resolution = p.get("resolution")
            if module_dir:
                modules.extend(_load_modules_from_dir(module_dir, resolution=resolution))

    # 2. CSV summary if it contains genes
    if not modules and module_summary_file and os.path.exists(module_summary_file):
        modules.extend(_read_module_summary_csv(module_summary_file))

    # 3. Output dir fallback
    if not modules and magent_output_dir and os.path.exists(magent_output_dir):
        for d in sorted(Path(magent_output_dir).glob("resolution_*")):
            res = None
            m = re.search(r"resolution_([0-9]+)_([0-9]+)", d.name)
            if m:
                res = float(f"{m.group(1)}.{m.group(2)}")
            modules.extend(_load_modules_from_dir(d, resolution=res))

    out = []
    for i, m in enumerate(modules):
        genes = sorted(set([normalize_gene(g) for g in m["Genes"] if normalize_gene(g)]))
        if len(genes) < min_module_size:
            continue

        module_id = str(m.get("Module_ID") or f"Module_{i + 1}")
        resolution = m.get("Resolution")

        if resolution is not None and not str(module_id).startswith("Leiden_r"):
            module_id = f"Leiden_r{str(resolution).replace('.', '_')}_{module_id}"

        out.append({
            "Module_ID": module_id,
            "Resolution": resolution,
            "Genes": genes,
            "Num_Genes": len(genes),
            "Source": m.get("Source", ""),
        })

    if not out:
        raise ValueError(
            "No valid modules loaded. Please check magent_result_file, module_summary_file, or magent_output_dir."
        )

    return out
