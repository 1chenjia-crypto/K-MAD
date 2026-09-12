#!/usr/bin/env python3
# --- K-MAD release: project-root resolution (added during packaging) -----------
import os as _os
PROJECT_ROOT = _os.environ.get(
    'KMAD_PROJECT_ROOT',
    _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')))
# -------------------------------------------------------------------------------
import json
import os
import sys
from pathlib import Path


KMAP_DIR = Path(PROJECT_ROOT + "/KMAP_multiagent")
if str(KMAP_DIR) not in sys.path:
    sys.path.insert(0, str(KMAP_DIR))

from workflows.task_resolver import resolve_user_task
from workflows.kmad_orchestrator import KMADOrchestrator


KEYWORDS = [
    "Barrett's esophagus",
    "esophageal adenocarcinoma",
    "Barrett's esophagus to esophageal adenocarcinoma progression",
]
GENE_LIST = PROJECT_ROOT + "/multi-disease/barrett-esophagus/GSE26886_kmad_gene_list.txt"
PRIMARY_PPI = PROJECT_ROOT + "/multi-disease/barrett-esophagus/ppi/GSE26886_candidate_ppi_edges_score700.tsv"
RUN_BASE_DIR = PROJECT_ROOT + "/runs"


def main():
    os.environ.setdefault("KAGENT_MAX_DOCS", "50000")

    task = resolve_user_task(
        keywords=KEYWORDS,
        gene_list_path=GENE_LIST,
        run_base_dir=RUN_BASE_DIR,
    )
    task["primary_ppi_file"] = PRIMARY_PPI
    task["user_inputs"]["primary_ppi_file"] = PRIMARY_PPI
    task["resources"]["gse20916_candidate_ppi"] = PRIMARY_PPI

    task_json = Path(task["run_dir"]) / "resolved_task.with_gse20916_ppi.json"
    with open(task_json, "w", encoding="utf-8") as f:
        json.dump(task, f, indent=2, ensure_ascii=False)

    print("=" * 80)
    print("GSE26886 K-MAD run")
    print("=" * 80)
    print(f"run_dir     : {task['run_dir']}")
    print(f"keywords    : {task['keywords']}")
    print(f"gene_list   : {task['gene_list_path']}")
    print(f"primary_ppi : {PRIMARY_PPI}")
    print(f"KAGENT_MAX_DOCS: {os.environ.get('KAGENT_MAX_DOCS')}")
    print("=" * 80)

    orchestrator = KMADOrchestrator(task)
    summary = orchestrator.run_dry()
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
