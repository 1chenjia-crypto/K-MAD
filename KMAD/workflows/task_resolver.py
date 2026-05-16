#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
TaskResolver for K-MAD multi-agent workflow.

User only provides:
  1. cancer-related keywords
  2. candidate gene list

TaskResolver automatically:
  1. creates timestamped run directory
  2. resolves pre-configured local resources
  3. prepares output directories for all agents
  4. returns a unified task dictionary for the orchestrator
"""

import os
import re
import uuid
import json
from pathlib import Path
from datetime import datetime

from resources import resource_config

def _json_safe(obj):
    """
    Recursively convert Path-like objects to strings for JSON serialization.
    """
    if isinstance(obj, Path):
        return str(obj)
    if isinstance(obj, dict):
        return {str(k): _json_safe(v) for k, v in obj.items()}
    if isinstance(obj, list):
        return [_json_safe(v) for v in obj]
    if isinstance(obj, tuple):
        return [_json_safe(v) for v in obj]
    return obj


def _safe_tag_from_keywords(keywords, max_len=120):
    if isinstance(keywords, str):
        keywords = [keywords]

    tag = "_".join([str(k).strip() for k in keywords if str(k).strip()])
    tag = re.sub(r"[^A-Za-z0-9_]+", "_", tag)
    tag = re.sub(r"_+", "_", tag).strip("_")

    if not tag:
        tag = "KMAD_task"

    return tag[:max_len]


def _mkdir(path):
    Path(path).mkdir(parents=True, exist_ok=True)
    return str(Path(path).resolve())


def _get_resource_attr(name, default=None):
    return getattr(resource_config, name, default)


def _resolve_resources():
    """
    这里尽量兼容你现有 resource_config.py 里的变量命名。
    如果某个变量名对不上，后面根据实际报错再微调。
    """

    resources_dir = Path(__file__).resolve().parents[1] / "resources"

    resources = {
        "resources_dir": str(resources_dir),

        "literature_corpus": _get_resource_attr(
            "LOCAL_LITERATURE_CORPUS",
            str(resources_dir / "literature_db" / "Tumor.pubmed.abstract.txt")
        ),

        "string_ppi_background": _get_resource_attr(
            "STRING_PPI_BACKGROUND",
            str(resources_dir / "string_db" / "human_string_all.tsv")
        ),

        "biobert_model_dir": _get_resource_attr(
            "BIOBERT_MODEL_DIR",
            str(resources_dir / "models" / "biobert-model")
        ),

        "gene_alias_map": _get_resource_attr(
            "GENE_ALIAS_MAP",
            str(resources_dir / "mygene_local" / "gene_alias_map.pkl")
        ),

        "concept_db_dir": _get_resource_attr(
            "CONCEPT_DB_DIR",
            str(resources_dir / "concept_db")
        ),

        "pathway_terms_file": _get_resource_attr(
            "PATHWAY_TERMS_FILE",
            str(resources_dir / "concept_db" / "pathway_terms.txt")
        ),

        "process_terms_file": _get_resource_attr(
            "PROCESS_TERMS_FILE",
            str(resources_dir / "concept_db" / "process_terms.txt")
        ),

        "concept_synonym_file": _get_resource_attr(
            "CONCEPT_SYNONYM_FILE",
            str(resources_dir / "concept_db" / "concept_synonym_map.json")
        ),

        "enrichment_manifest": _get_resource_attr(
            "ENRICHMENT_MANIFEST",
            str(resources_dir / "enrichment_db" / "enrichment_manifest.json")
        ),

        "enrichment_db_dir": _get_resource_attr(
            "ENRICHMENT_DB_DIR",
            str(resources_dir / "enrichment_db")
        ),
    }

    return resources


def _check_required_files(task):
    required_paths = {
        "gene_list_path": task["gene_list_path"],
        "literature_corpus": task["resources"]["literature_corpus"],
        "string_ppi_background": task["resources"]["string_ppi_background"],
        "biobert_model_dir": task["resources"]["biobert_model_dir"],
        "gene_alias_map": task["resources"]["gene_alias_map"],
        "pathway_terms_file": task["resources"]["pathway_terms_file"],
        "process_terms_file": task["resources"]["process_terms_file"],
        "concept_synonym_file": task["resources"]["concept_synonym_file"],
        "enrichment_manifest": task["resources"]["enrichment_manifest"],
    }

    missing = {}
    for name, path in required_paths.items():
        if path is None or not os.path.exists(path):
            missing[name] = path

    task["resource_check"] = {
        "ok": len(missing) == 0,
        "missing": missing,
    }

    if missing:
        msg = ["Missing required files/resources:"]
        for k, v in missing.items():
            msg.append(f"  - {k}: {v}")
        raise FileNotFoundError("\n".join(msg))


def resolve_user_task(keywords, gene_list_path, run_base_dir):
    keywords = [str(k).strip() for k in keywords if str(k).strip()]
    if not keywords:
        raise ValueError("keywords cannot be empty")

    gene_list_path = str(Path(gene_list_path).resolve())
    run_base_dir = str(Path(run_base_dir).resolve())

    if not os.path.exists(gene_list_path):
        raise FileNotFoundError(f"candidate gene list not found: {gene_list_path}")

    timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    keyword_tag = _safe_tag_from_keywords(keywords)
    run_id = str(uuid.uuid4())
    task_name = f"{keyword_tag}_{timestamp}"

    run_dir = Path(run_base_dir) / task_name
    _mkdir(run_dir)

    agent_output_dirs = {
        "input": _mkdir(run_dir / "input"),
        "K-Agent": _mkdir(run_dir / "KAgent_output"),
        "NodePriority-Agent": _mkdir(run_dir / "NodePriority_output"),
        "DEWR-Agent": _mkdir(run_dir / "DEWR_output"),
        "M-Agent": _mkdir(run_dir / "MAgent_output"),
        "E-Agent": _mkdir(run_dir / "EAgent_output"),
        "MACP-Agent": _mkdir(run_dir / "MACP_output"),
        "Final": _mkdir(run_dir / "Final_modules"),
        "logs": _mkdir(run_dir / "logs"),
        "messages": _mkdir(run_dir / "messages"),
    }

    resources = _resolve_resources()

    task = {
        "run_id": run_id,
        "task_name": task_name,
        "timestamp": timestamp,
        "keywords": keywords,
        "gene_list_path": gene_list_path,
        "run_base_dir": run_base_dir,
        "run_dir": str(run_dir.resolve()),
        "agent_output_dirs": agent_output_dirs,
        "resources": resources,

        "user_inputs": {
            "keywords": keywords,
            "candidate_gene_list": gene_list_path,
        },

        "framework_profile": "kmad_main_analysis_conservative",
        "framework_profile_defaults": {
            "description": (
                "Article-aligned conservative K-MAD main analysis: "
                "DEWR only reweights topology-supported edges, "
                "M-Agent starts from Leiden resolution 1.5, "
                "and MACP only triggers upstream adjustment when "
                "E-Agent quality criteria are not satisfied."
            ),
            "paper_sections": {
                "overview": "2.2",
                "k_agent": "2.3",
                "dewr_agent": "2.4",
                "m_agent": "2.5",
                "e_agent": "2.6",
                "macp": "2.7",
            },
            "task_resolver_resources": [
                "local literature corpus",
                "STRING PPI background",
                "concept dictionaries",
                "gene alias mappings",
                "BioBERT model files",
                "enrichment gene sets",
            ],
            "conservative_defaults": {
                "dewr_topology_supported_only": True,
                "allow_semantic_only_edges": False,
                "magent_initial_resolution": 1.5,
                "macp_enable_feedback": True,
                "macp_max_iterations": 3,
            },
        },

        "status": "resolved",
    }

    _check_required_files(task)

    task = _json_safe(task)

    task_json = run_dir / "resolved_task.json"
    with open(task_json, "w", encoding="utf-8") as f:
        json.dump(task, f, indent=2, ensure_ascii=False)

    return task
