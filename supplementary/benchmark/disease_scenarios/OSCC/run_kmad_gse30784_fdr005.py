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
import shutil
from pathlib import Path


KMAP_DIR = Path(PROJECT_ROOT + "/KMAP_multiagent")
if str(KMAP_DIR) not in sys.path:
    sys.path.insert(0, str(KMAP_DIR))

from workflows.task_resolver import resolve_user_task
from workflows.kmad_orchestrator import KMADOrchestrator


KEYWORDS = [
    "oral epithelial dysplasia",
    "oral squamous cell carcinoma",
    "oral epithelial dysplasia to oral squamous cell carcinoma progression",
]
GENE_LIST = PROJECT_ROOT + "/multi-disease/OSCC/GSE30784_kmad_gene_list_FDR0.05_logFC1.txt"
PRIMARY_PPI = PROJECT_ROOT + "/multi-disease/OSCC/ppi_fdr005/GSE30784_candidate_ppi_edges_score700.tsv"
DEA_INPUT = PROJECT_ROOT + "/multi-disease/OSCC/GSE30784_OSCC_vs_Dysplasia_DEA/GSE30784_OSCC_vs_Dysplasia_DEG_FDR0.05_logFC1.csv"
PREVIOUS_NER_CHECKPOINT = PROJECT_ROOT + "/runs/oral_epithelial_dysplasia_oral_squamous_cell_carcinoma_oral_epithelial_dysplasia_to_oral_squamous_cell_carcinoma_progres_20260830_200002/KAgent_output/checkpoints/ner"
RUN_BASE_DIR = PROJECT_ROOT + "/runs"


def main():
    os.environ.setdefault("KAGENT_MAX_DOCS", "50000")
    os.environ.setdefault("CUDA_VISIBLE_DEVICES", "1")

    task = resolve_user_task(
        keywords=KEYWORDS,
        gene_list_path=GENE_LIST,
        run_base_dir=RUN_BASE_DIR,
    )
    task["primary_ppi_file"] = PRIMARY_PPI
    task["user_inputs"]["primary_ppi_file"] = PRIMARY_PPI
    task["resources"]["gse30784_candidate_ppi_fdr005"] = PRIMARY_PPI
    task["dea_input_file"] = DEA_INPUT
    task["dea_input_protocol"] = "GSE30784 OSCC - oral epithelial dysplasia; processed gcRMA; limma/eBayes/BH; DEG threshold FDR < 0.05 and abs(logFC) > 1"
    task["benchmark_scenario"] = "GSE30784_OSCC_Dysplasia_FDR0.05_logFC1_595_gene_exploratory"
    task["frozen_keywords"] = KEYWORDS

    previous_checkpoint = Path(PREVIOUS_NER_CHECKPOINT)
    current_checkpoint = Path(task["agent_output_dirs"]["K-Agent"]) / "checkpoints" / "ner"
    if previous_checkpoint.exists() and not current_checkpoint.exists():
        current_checkpoint.parent.mkdir(parents=True, exist_ok=True)
        shutil.copytree(previous_checkpoint, current_checkpoint)
        print(f"reused prior OSCC NER checkpoint: {previous_checkpoint}")

    task_json = Path(task["run_dir"]) / "resolved_task.with_gse30784_fdr005_ppi.json"
    with open(task_json, "w", encoding="utf-8") as f:
        json.dump(task, f, indent=2, ensure_ascii=False)

    print("=" * 80)
    print("GSE30784 OSCC vs dysplasia K-MAD run, FDR0.05 595-gene input")
    print("=" * 80)
    print(f"run_dir     : {task['run_dir']}")
    print(f"keywords    : {task['keywords']}")
    print(f"gene_list   : {task['gene_list_path']}")
    print(f"dea_input   : {DEA_INPUT}")
    print("deg_rule    : FDR < 0.05 and abs(logFC) > 1")
    print(f"primary_ppi : {PRIMARY_PPI}")
    print(f"KAGENT_MAX_DOCS: {os.environ.get('KAGENT_MAX_DOCS')}")
    print(f"CUDA_VISIBLE_DEVICES: {os.environ.get('CUDA_VISIBLE_DEVICES')}")
    print("=" * 80)

    orchestrator = KMADOrchestrator(task)
    summary = orchestrator.run_dry()
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
