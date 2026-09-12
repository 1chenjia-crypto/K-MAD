# run_kmad_pipeline.py
# -*- coding: utf-8 -*-

# --- K-MAD release: project-root resolution (added during packaging) -----------
# The original script used an absolute personal path.  Set KMAD_PROJECT_ROOT to the
# directory that holds runs/, gene_list/, resources/ ...; it defaults to the package
# root two levels above this file.  No other line of the original code was changed.
import os as _os
PROJECT_ROOT = _os.environ.get(
    'KMAD_PROJECT_ROOT',
    _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')))
# -------------------------------------------------------------------------------
import os
import json
import traceback

from schemas.task_schema import UserTaskInput
from workflows.task_resolver import resolve_user_task


def to_dict_compat(model_obj):
    """
    兼容 pydantic v1 / v2
    """
    if hasattr(model_obj, "model_dump"):
        return model_obj.model_dump()
    return model_obj.dict()


def save_json(data, path: str):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", encoding="utf-8") as f:
        json.dump(data, f, indent=2, ensure_ascii=False)


# ==========================================================
# 目录与文件检查
# ==========================================================
def ensure_task_dirs_dict(resolved_task: dict):
    """
    对 resolved_task_dict 做运行前兜底：
    - 补齐各 agent 输出目录
    - 补齐 run_dewr 开关
    """
    output_dir = resolved_task["output_dir"]

    resolved_task.setdefault("kagent_output_dir", os.path.join(output_dir, "KAgent_output"))
    resolved_task.setdefault("dewr_output_dir", os.path.join(output_dir, "DEWR_output"))
    resolved_task.setdefault("magent_output_dir", os.path.join(output_dir, "MAgent_output"))
    resolved_task.setdefault("eagent_output_dir", os.path.join(output_dir, "EAgent_output"))
    resolved_task.setdefault("macp_output_dir", os.path.join(output_dir, "MACP_output"))
    resolved_task.setdefault("run_dewr", True)

    os.makedirs(resolved_task["output_dir"], exist_ok=True)
    os.makedirs(resolved_task["kagent_output_dir"], exist_ok=True)
    os.makedirs(resolved_task["dewr_output_dir"], exist_ok=True)
    os.makedirs(resolved_task["magent_output_dir"], exist_ok=True)
    os.makedirs(resolved_task["eagent_output_dir"], exist_ok=True)
    os.makedirs(resolved_task["macp_output_dir"], exist_ok=True)

    return resolved_task


def kagent_outputs_exist(kagent_output_dir: str) -> bool:
    required_files = [
        "protein_semantic_matrix.csv",
        "Knowledge_Frame.json",
        "disease_related_genes.txt",
        "gene_embeddings.pkl",
        "W_semantic.pkl",
        "intent_vec.npy",
        "candidate_ppi.tsv",
    ]
    return all(os.path.exists(os.path.join(kagent_output_dir, f)) for f in required_files)


def dewr_outputs_exist(dewr_output_dir: str) -> bool:
    required_files = [
        "DEWR_Frame.json",
        "dewr_reconstructed_edges.csv",
        "W_final_matrix.npy",
        "delta_report.csv",
        "edge_evidence.json",
        "dewr_config.json",
    ]
    return all(os.path.exists(os.path.join(dewr_output_dir, f)) for f in required_files)


def get_ppi_file_for_dewr(kagent_outputs):
    """
    DEWR 所需 ppi_file 的获取逻辑：
    1) 优先直接使用 KAgent_output/candidate_ppi.tsv
    2) 若不存在，再从 KAgent_output/Knowledge_Frame.json 中读取 ppi_file
    """
    kagent_output_dir = kagent_outputs.get("output_dir")
    if not kagent_output_dir:
        raise ValueError("kagent_outputs 中缺少 output_dir，无法确定 DEWR 所需的 ppi_file")

    candidate_ppi = os.path.join(kagent_output_dir, "candidate_ppi.tsv")
    if os.path.exists(candidate_ppi):
        return candidate_ppi

    kf_path = os.path.join(kagent_output_dir, "Knowledge_Frame.json")
    if os.path.exists(kf_path):
        with open(kf_path, "r", encoding="utf-8") as f:
            kf = json.load(f)
        ppi_file = kf.get("ppi_file")
        if ppi_file and os.path.exists(ppi_file):
            return ppi_file

    raise ValueError(
        "K-Agent 输出目录中找不到 candidate_ppi.tsv，也无法从 Knowledge_Frame.json 中解析 ppi_file"
    )


# ==========================================================
# 各 Agent 执行函数
# ==========================================================
def try_run_kagent(resolved_task: dict):
    print("\n[RUN] K-Agent")

    if kagent_outputs_exist(resolved_task["kagent_output_dir"]):
        print(f"[SKIP] 检测到已有 K-Agent 输出，直接复用: {resolved_task['kagent_output_dir']}")
        return {
            "status": "completed_reused",
            "output_dir": resolved_task["kagent_output_dir"],
            "outputs": {
                "protein_semantic_matrix": os.path.join(
                    resolved_task["kagent_output_dir"], "protein_semantic_matrix.csv"
                ),
                "knowledge_frame": os.path.join(
                    resolved_task["kagent_output_dir"], "Knowledge_Frame.json"
                ),
                "disease_related_genes": os.path.join(
                    resolved_task["kagent_output_dir"], "disease_related_genes.txt"
                ),
                "gene_embeddings": os.path.join(
                    resolved_task["kagent_output_dir"], "gene_embeddings.pkl"
                ),
                "W_semantic": os.path.join(
                    resolved_task["kagent_output_dir"], "W_semantic.pkl"
                ),
                "intent_vec": os.path.join(
                    resolved_task["kagent_output_dir"], "intent_vec.npy"
                ),
                "candidate_ppi": os.path.join(
                    resolved_task["kagent_output_dir"], "candidate_ppi.tsv"
                ),
                "candidate_abstracts": os.path.join(
                    resolved_task["kagent_output_dir"], "candidate_abstracts.txt"
                ),
            },
            "metrics": {},
        }

    from workflows.kagent_workflow import KAgentWorkflow

    user_inputs = {
        "keywords": resolved_task["keywords"],
        "candidate_gene_list_file": resolved_task["gene_list_path"],
        "literature_db_file": resolved_task["literature_db_file"],
        "string_db_file": resolved_task["string_db_file"],
        "output_dir": resolved_task["kagent_output_dir"],

        "biobert_path": PROJECT_ROOT + "/KMAP/resources/models/biobert-model",
        "alias_map_file": PROJECT_ROOT + "/KMAP/resources/mygene_local/gene_alias_map.pkl",
        "concept_db_dir": PROJECT_ROOT + "/KMAP/resources/concept_db",

        "reuse_cached_ner": True,
        "ner_save_every": 500,
    }

    wf = KAgentWorkflow()
    result = wf.run(user_inputs=user_inputs)

    outputs = getattr(result, "outputs", {}) or {}
    metrics = getattr(result, "metrics", {}) or {}

    return {
        "status": result.status,
        "output_dir": resolved_task["kagent_output_dir"],
        "outputs": outputs,
        "metrics": metrics,
    }


def try_run_dewr(resolved_task: dict, kagent_outputs: dict):
    print("\n[RUN] DEWR")

    if dewr_outputs_exist(resolved_task["dewr_output_dir"]):
        print(f"[SKIP] 检测到已有 DEWR 输出，直接复用: {resolved_task['dewr_output_dir']}")
        return {
            "status": "completed_reused",
            "output_dir": resolved_task["dewr_output_dir"],
            "outputs": {
                "dewr_frame_file": os.path.join(
                    resolved_task["dewr_output_dir"], "DEWR_Frame.json"
                ),
                "reconstructed_edge_file": os.path.join(
                    resolved_task["dewr_output_dir"], "dewr_reconstructed_edges.csv"
                ),
                "weight_matrix_file": os.path.join(
                    resolved_task["dewr_output_dir"], "W_final_matrix.npy"
                ),
            },
            "metrics": {},
        }

    from workflows.dewr_workflow import DEWRWorkflow

    ppi_file = get_ppi_file_for_dewr(kagent_outputs)

    user_inputs = {
        "kagent_output_dir": kagent_outputs.get("output_dir"),
        "ppi_file": ppi_file,
        "output_dir": resolved_task["dewr_output_dir"],
    }

    summary = {
        "task_name": resolved_task["task_name"],
        "kagent_output_dir": kagent_outputs.get("output_dir"),
        "ppi_file": ppi_file,
        "output_dir": resolved_task["dewr_output_dir"],
        "status": "running",
    }
    save_json(summary, os.path.join(resolved_task["dewr_output_dir"], "dewr_task_summary.json"))

    wf = DEWRWorkflow()
    result = wf.run(inputs=user_inputs)

    outputs = getattr(result, "outputs", {}) or {}
    metrics = getattr(result, "metrics", {}) or {}

    return {
        "status": result.status,
        "output_dir": resolved_task["dewr_output_dir"],
        "outputs": outputs,
        "metrics": metrics,
        "num_genes": outputs.get("num_genes"),
        "num_edges": outputs.get("num_edges"),
        "dewr_frame_file": outputs.get("dewr_frame_file"),
        "reconstructed_edge_file": outputs.get("reconstructed_edge_file"),
        "weight_matrix_file": outputs.get("weight_matrix_file"),
    }


def try_run_magent(resolved_task: dict, kagent_outputs: dict):
    print("\n[RUN] M-Agent")

    from workflows.magent_workflow import MAgentWorkflow

    dewr_output_dir = resolved_task.get("dewr_output_dir")
    if not dewr_output_dir:
        raise ValueError("resolved_task 中缺少 dewr_output_dir，M-Agent 无法运行")

    user_inputs = {
        "dewr_output_dir": dewr_output_dir,
        "kagent_output_dir": kagent_outputs.get("output_dir"),
        "output_dir": resolved_task["magent_output_dir"],
        "resolution_list": [0.6, 0.8, 1.0, 1.2, 1.5],
        "min_module_size": 3,
        "leiden_seed": 42,
    }

    summary = {
        "task_name": resolved_task["task_name"],
        "dewr_output_dir": dewr_output_dir,
        "kagent_output_dir": kagent_outputs.get("output_dir"),
        "output_dir": resolved_task["magent_output_dir"],
        "status": "running",
        "resolution_list": user_inputs["resolution_list"],
        "min_module_size": user_inputs["min_module_size"],
        "leiden_seed": user_inputs["leiden_seed"],
    }
    save_json(summary, os.path.join(resolved_task["magent_output_dir"], "magent_task_summary.json"))

    wf = MAgentWorkflow()
    result = wf.run(inputs=user_inputs)

    outputs = getattr(result, "outputs", {}) or {}
    metrics = getattr(result, "metrics", {}) or {}

    return {
        "status": result.status,
        "output_dir": resolved_task["magent_output_dir"],
        "outputs": outputs,
        "metrics": metrics,
        "num_candidate_partitions": outputs.get("num_candidate_partitions"),
        "num_total_modules": outputs.get("num_total_modules"),
        "all_cluster_proposals_file": outputs.get("all_cluster_proposals_file"),
        "multi_resolution_summary_file": outputs.get("multi_resolution_summary_file"),
        "candidate_manifest_file": outputs.get("candidate_manifest_file"),
        "weighted_edge_file": outputs.get("weighted_edge_file"),
    }


def try_run_eagent(resolved_task: dict, kagent_outputs: dict, magent_outputs: dict):
    print("\n[RUN] E-Agent")

    from workflows.eagent_workflow import EAgentWorkflow

    user_inputs = {
        "magent_output_dir": magent_outputs.get("output_dir"),
        "kagent_output_dir": kagent_outputs.get("output_dir"),
        "dewr_output_dir": resolved_task.get("dewr_output_dir"),
        "output_dir": resolved_task["eagent_output_dir"],
        "weighted_edges_path": os.path.join(
            magent_outputs.get("output_dir"),
            "filtered_edges.csv"
        ),
        "enrich_sets": [
            "GO_Biological_Process_2023",
            "KEGG_2021_Human",
        ],
        "w_topology": 0.22,
        "w_enrichment": 0.28,
        "w_alignment": 0.20,
        "w_cohesion": 0.15,
        "w_evidence": 0.15,
        "accept_confidence_threshold": 0.60,
        "accept_mean_confidence_threshold": 0.50,
        "min_sig_module_ratio": 0.30,
        "min_alignment_threshold": 0.35,
    }

    summary = {
        "task_name": resolved_task["task_name"],
        "kagent_output_dir": kagent_outputs.get("output_dir"),
        "dewr_output_dir": resolved_task.get("dewr_output_dir"),
        "magent_output_dir": magent_outputs.get("output_dir"),
        "output_dir": resolved_task["eagent_output_dir"],
        "status": "running",
    }
    save_json(summary, os.path.join(resolved_task["eagent_output_dir"], "eagent_task_summary.json"))

    wf = EAgentWorkflow()
    result = wf.run(inputs=user_inputs)

    outputs = getattr(result, "outputs", {}) or {}
    metrics = getattr(result, "metrics", {}) or {}

    return {
        "status": result.status,
        "output_dir": resolved_task["eagent_output_dir"],
        "outputs": outputs,
        "metrics": metrics,
        "accept": outputs.get("accept", False),
        "feedback_action": outputs.get("feedback_action", "UNKNOWN"),
        "best_resolution": outputs.get("best_resolution"),
        "best_module": outputs.get("best_module"),
        "best_module_confidence": outputs.get("best_module_confidence"),
    }


def try_run_macp(resolved_task: dict, eagent_outputs: dict):
    print("\n[RUN] MACP")

    summary = {
        "task_name": resolved_task["task_name"],
        "eagent_output_dir": eagent_outputs.get("output_dir"),
        "feedback_action": eagent_outputs.get("feedback_action", "UNKNOWN"),
        "accept": eagent_outputs.get("accept", False),
        "best_resolution": eagent_outputs.get("best_resolution"),
        "best_module": eagent_outputs.get("best_module"),
        "output_dir": resolved_task["macp_output_dir"],
        "status": "prepared",
    }
    save_json(summary, os.path.join(resolved_task["macp_output_dir"], "macp_task_summary.json"))

    return {
        "status": "prepared",
        "output_dir": resolved_task["macp_output_dir"],
        "feedback_action": eagent_outputs.get("feedback_action", "UNKNOWN"),
    }


# ==========================================================
# Main
# ==========================================================
def main():
    try:
        user_task = UserTaskInput(
            gene_list_path=PROJECT_ROOT + "/gene_list/GSE63898.txt",
            keywords=["HCC", "hepatocellular carcinoma", "liver cancer", "cirrhosis"],
            mode="full",
        )

        resolved_task_obj = resolve_user_task(user_task)
        resolved_task = ensure_task_dirs_dict(to_dict_compat(resolved_task_obj))

        # 强制复用旧运行目录
        resolved_task["output_dir"] = PROJECT_ROOT + "/runs/GSE63898_HCC_vs_Cirrhosis/20260413_144755"
        resolved_task["kagent_output_dir"] = os.path.join(resolved_task["output_dir"], "KAgent_output")
        resolved_task["dewr_output_dir"] = os.path.join(resolved_task["output_dir"], "DEWR_output")
        resolved_task["magent_output_dir"] = os.path.join(resolved_task["output_dir"], "MAgent_output")
        resolved_task["eagent_output_dir"] = os.path.join(resolved_task["output_dir"], "EAgent_output")
        resolved_task["macp_output_dir"] = os.path.join(resolved_task["output_dir"], "MACP_output")

        os.makedirs(resolved_task["dewr_output_dir"], exist_ok=True)
        os.makedirs(resolved_task["magent_output_dir"], exist_ok=True)
        os.makedirs(resolved_task["eagent_output_dir"], exist_ok=True)
        os.makedirs(resolved_task["macp_output_dir"], exist_ok=True)

        print("=" * 80)
        print("Resolved Task")
        print("=" * 80)
        print(json.dumps(resolved_task, indent=2, ensure_ascii=False))

        save_json(
            resolved_task,
            os.path.join(resolved_task["output_dir"], "resolved_task.json")
        )

        kagent_outputs = {}
        dewr_outputs = {}
        magent_outputs = {}
        eagent_outputs = {}
        macp_outputs = {}

        if resolved_task.get("run_kagent", True):
            kagent_outputs = try_run_kagent(resolved_task)

        if resolved_task.get("run_dewr", True):
            dewr_outputs = try_run_dewr(resolved_task, kagent_outputs)

        if resolved_task.get("run_magent", True):
            magent_outputs = try_run_magent(resolved_task, kagent_outputs)

        if resolved_task.get("run_eagent", True):
            eagent_outputs = try_run_eagent(resolved_task, kagent_outputs, magent_outputs)

        if resolved_task.get("enable_macp", False):
            macp_outputs = try_run_macp(resolved_task, eagent_outputs)

        final_summary = {
            "task_name": resolved_task["task_name"],
            "resolved_task": resolved_task,
            "kagent_outputs": kagent_outputs,
            "dewr_outputs": dewr_outputs,
            "magent_outputs": magent_outputs,
            "eagent_outputs": eagent_outputs,
            "macp_outputs": macp_outputs,
            "status": "finished",
        }

        save_json(final_summary, os.path.join(resolved_task["output_dir"], "pipeline_summary.json"))

        print("\n" + "=" * 80)
        print("✅ KMAD Pipeline finished.")
        print(f"Output dir: {resolved_task['output_dir']}")
        print("=" * 80)

    except Exception as e:
        print("\n" + "=" * 80)
        print("❌ KMAD Pipeline failed")
        print("=" * 80)
        print(repr(e))
        traceback.print_exc()


if __name__ == "__main__":
    main()