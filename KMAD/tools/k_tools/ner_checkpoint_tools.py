# tools/k_tools/ner_checkpoint_tools.py
# -*- coding: utf-8 -*-

import os
import json
import pickle
import tempfile
from collections import defaultdict, Counter


def _atomic_pickle_dump(obj, filepath):
    os.makedirs(os.path.dirname(filepath), exist_ok=True)
    with tempfile.NamedTemporaryFile("wb", delete=False, dir=os.path.dirname(filepath)) as tmp:
        pickle.dump(obj, tmp)
        tmp_path = tmp.name
    os.replace(tmp_path, filepath)


def _atomic_json_dump(obj, filepath):
    os.makedirs(os.path.dirname(filepath), exist_ok=True)
    with tempfile.NamedTemporaryFile("w", delete=False, encoding="utf-8", dir=os.path.dirname(filepath)) as tmp:
        json.dump(obj, tmp, ensure_ascii=False, indent=2)
        tmp_path = tmp.name
    os.replace(tmp_path, filepath)


def _pickle_load(filepath):
    with open(filepath, "rb") as f:
        return pickle.load(f)


def _json_load(filepath):
    with open(filepath, "r", encoding="utf-8") as f:
        return json.load(f)


def get_ner_ckpt_paths(checkpoint_dir):
    return {
        "abstracts_entities": os.path.join(checkpoint_dir, "abstracts_entities.pkl"),
        "raw_gene_papers": os.path.join(checkpoint_dir, "raw_gene_papers.pkl"),
        "gene_concept_edges": os.path.join(checkpoint_dir, "gene_concept_edges.pkl"),
        "pathway_match_counter": os.path.join(checkpoint_dir, "pathway_match_counter.pkl"),
        "process_match_counter": os.path.join(checkpoint_dir, "process_match_counter.pkl"),
        "meta": os.path.join(checkpoint_dir, "ner_checkpoint_meta.json"),
    }


def ner_checkpoint_exists(checkpoint_dir, require_complete=False):
    """
    require_complete=False:
        只要 partial checkpoint 文件齐全，就允许恢复
    require_complete=True:
        必须 metadata 里 is_complete=True，才算完整 checkpoint
    """
    if not checkpoint_dir:
        return False

    paths = get_ner_ckpt_paths(checkpoint_dir)
    required = [
        paths["abstracts_entities"],
        paths["raw_gene_papers"],
        paths["gene_concept_edges"],
        paths["pathway_match_counter"],
        paths["process_match_counter"],
        paths["meta"],
    ]

    if not all(os.path.exists(p) for p in required):
        return False

    try:
        meta = _json_load(paths["meta"])
    except Exception:
        return False

    if require_complete:
        return bool(meta.get("is_complete", False))

    return True


def save_ner_checkpoint(
    checkpoint_dir,
    abstracts_entities,
    raw_gene_to_papers,
    gene_concept_edges,
    pathway_match_counter,
    process_match_counter,
    last_idx,
    total_abstracts,
    is_complete=False,
):
    """
    last_idx:
        当前已处理到的最后一个摘要下标（0-based）
    """
    paths = get_ner_ckpt_paths(checkpoint_dir)

    # 为了更稳妥，落盘前转成普通结构
    raw_gene_to_papers_serializable = {
        k: sorted(list(v)) for k, v in raw_gene_to_papers.items()
    }
    pathway_match_counter_serializable = dict(pathway_match_counter)
    process_match_counter_serializable = dict(process_match_counter)

    _atomic_pickle_dump(abstracts_entities, paths["abstracts_entities"])
    _atomic_pickle_dump(raw_gene_to_papers_serializable, paths["raw_gene_papers"])
    _atomic_pickle_dump(gene_concept_edges, paths["gene_concept_edges"])
    _atomic_pickle_dump(pathway_match_counter_serializable, paths["pathway_match_counter"])
    _atomic_pickle_dump(process_match_counter_serializable, paths["process_match_counter"])

    meta = {
        "last_idx": last_idx,
        "processed_count": last_idx + 1 if last_idx >= 0 else 0,
        "total_abstracts": total_abstracts,
        "is_complete": is_complete,
    }
    _atomic_json_dump(meta, paths["meta"])


def load_ner_checkpoint(checkpoint_dir):
    paths = get_ner_ckpt_paths(checkpoint_dir)

    abstracts_entities = _pickle_load(paths["abstracts_entities"])
    raw_gene_to_papers_tmp = _pickle_load(paths["raw_gene_papers"])
    gene_concept_edges = _pickle_load(paths["gene_concept_edges"])
    pathway_match_counter_tmp = _pickle_load(paths["pathway_match_counter"])
    process_match_counter_tmp = _pickle_load(paths["process_match_counter"])
    meta = _json_load(paths["meta"])

    # 恢复成运行时结构
    raw_gene_to_papers = defaultdict(set)
    for k, v in raw_gene_to_papers_tmp.items():
        raw_gene_to_papers[k] = set(v)

    pathway_match_counter = Counter(pathway_match_counter_tmp)
    process_match_counter = Counter(process_match_counter_tmp)

    return (
        abstracts_entities,
        raw_gene_to_papers,
        gene_concept_edges,
        pathway_match_counter,
        process_match_counter,
        meta,
    )