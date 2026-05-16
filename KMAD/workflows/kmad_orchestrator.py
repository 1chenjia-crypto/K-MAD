#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
K-MAD multi-agent orchestrator.

This orchestrator is structured to follow the manuscript-style K-MAD flow:
  TaskResolver -> K-Agent -> NodePriority-Agent -> DEWR-Agent
  -> M-Agent -> E-Agent -> MACP-Agent

The default execution profile is the conservative main-analysis setting
described in the manuscript:
  - DEWR only reweights topology-supported PPI edges
  - M-Agent starts from Leiden resolution 1.5
  - MACP triggers adjustments only when E-Agent criteria are not satisfied
"""

import json
import os
import uuid
from pathlib import Path
from datetime import datetime

from protocol.messages import AgentMessage
from agents.dewr_agent import DEWRAgent
from agents.m_agent import MAgent
from agents.e_agent import EAgent
from agents.macp_agent import MACPAgent
from agents.node_priority_agent import NodePriorityAgent
from workflows.kagent_workflow import KAgentWorkflow


def _now():
    return datetime.now().strftime("%Y-%m-%d %H:%M:%S")


def _save_json(obj, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8") as f:
        json.dump(obj, f, indent=2, ensure_ascii=False)


def _append_jsonl(obj, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "a", encoding="utf-8") as f:
        f.write(json.dumps(obj, ensure_ascii=False) + "\n")


def make_message(run_id, sender, receiver, task_type, inputs=None, outputs=None, status="created"):
    return {
        "message_id": str(uuid.uuid4()),
        "run_id": run_id,
        "sender": sender,
        "receiver": receiver,
        "task_type": task_type,
        "inputs": inputs or {},
        "outputs": outputs or {},
        "status": status,
        "timestamp": _now(),
    }


def agent_message_to_dict(msg):
    """
    Convert AgentMessage dataclass/object to dict for logging.
    """
    return {
        "message_id": msg.message_id,
        "run_id": msg.run_id,
        "sender": msg.sender,
        "receiver": msg.receiver,
        "task_type": msg.task_type,
        "inputs": msg.inputs,
        "outputs": msg.outputs,
        "status": msg.status,
        "timestamp": _now(),
    }


class KMADOrchestrator:
    def __init__(self, task):
        self.task = task
        self.run_id = task["run_id"]
        self.run_dir = Path(task["run_dir"])
        self.messages_dir = Path(task["agent_output_dirs"]["messages"])
        self.message_log = self.run_dir / "run_state_messages.jsonl"

    def _profile(self):
        return self.task.get("framework_profile_defaults", {}) or {}

    def _resolve_kagent_max_docs(self):
        explicit = self.task.get("kagent_max_docs")
        if explicit is not None:
            return explicit

        env_value = os.environ.get("KAGENT_MAX_DOCS", os.environ.get("KAGENT_MAX_ABSTRACTS"))
        if env_value is None or str(env_value).strip() == "":
            return None

        env_value = int(env_value)
        return None if env_value <= 0 else env_value

    def _build_article_aligned_config(self):
        return {
            "k_agent": {
                "literature_max_docs": self._resolve_kagent_max_docs(),
                "ner_save_every": 100,
            },
            "node_priority": {
                "score_threshold": 0.70,
                "high_seed_percent": 0.12,
                "secondary_seed_percent": 0.25,
                "min_neighbor_support": 2,
                "min_edge_weight": 0.70,
                "min_neighbor_priority": 0.40,
                "min_neighbor_topology": 0.30,
            },
            "m_agent": {
                "resolution_list": [1.5],
                "min_module_size": 3,
                "leiden_seed": 42,
                "weight_col": "W_final",
                "select_best": True,
            },
            "e_agent": {
                "enrichment_adj_p_cutoff": 0.05,
                "min_module_size": 3,
                "topology_weight": 0.25,
                "enrichment_weight": 0.30,
                "semantic_weight": 0.25,
                "evidence_weight": 0.20,
                "confidence_accept_threshold": 0.45,
                "min_accepted_modules": 3,
            },
            "macp": {
                "enable_feedback": True,
                "max_iterations": int(
                    self._profile()
                    .get("conservative_defaults", {})
                    .get("macp_max_iterations", 3)
                ),
            },
        }

    def _export_framework_manifest(self, messages, iteration_history, final_status):
        manifest = {
            "run_id": self.run_id,
            "task_name": self.task["task_name"],
            "framework_profile": self.task.get("framework_profile"),
            "paper_sections": self._profile().get("paper_sections", {}),
            "status": final_status,
            "run_dir": str(self.run_dir),
            "message_log": str(self.message_log),
            "resources": self.task.get("resources", {}),
            "iteration_history": iteration_history,
            "final_outputs": {
                "K-Agent": messages["k_msg"].get("outputs", {}),
                "NodePriority-Agent": messages["node_msg"].get("outputs", {}),
                "DEWR-Agent": messages["dewr_msg"].get("outputs", {}),
                "M-Agent": messages["m_msg"].get("outputs", {}),
                "E-Agent": messages["e_msg"].get("outputs", {}),
                "MACP-Agent": messages["macp_msg"].get("outputs", {}),
            },
            "created_at": _now(),
        }
        manifest_path = self.run_dir / "kmad_framework_manifest.json"
        _save_json(manifest, manifest_path)
        return manifest_path

    def _next_magent_inputs(self, current_inputs, macp_outputs):
        next_inputs = dict(current_inputs)
        recommendations = macp_outputs.get("parameter_recommendations", {}) or {}
        updates = recommendations.get("parameter_updates", {}) or {}

        if "resolution_list" in updates:
            next_inputs["resolution_list"] = updates["resolution_list"]
        if "min_module_size" in updates:
            next_inputs["min_module_size"] = updates["min_module_size"]
        if "select_best" in updates:
            next_inputs["select_best"] = updates["select_best"]

        return next_inputs

    def record_message(self, message):
        """
        Record one message dict into:
          1. messages/*.json
          2. run_state_messages.jsonl
        """
        safe_receiver = str(message["receiver"]).replace("/", "_")
        message_path = self.messages_dir / f"{message['message_id']}_{safe_receiver}.json"
        _save_json(message, message_path)
        _append_jsonl(message, self.message_log)

    def placeholder_agent_step(self, sender, receiver, task_type, inputs, outputs):
        msg = make_message(
            run_id=self.run_id,
            sender=sender,
            receiver=receiver,
            task_type=task_type,
            inputs=inputs,
            outputs=outputs,
            status="completed_placeholder",
        )
        self.record_message(msg)
        return msg



    def run_real_k_agent(self, sender, inputs, config=None):
        """
        Run real K-Agent through KAgentWorkflow.

        KAgentWorkflow performs:
          - candidate literature retrieval
          - candidate PPI extraction
          - K-Agent semantic knowledge extraction
        """
        running_msg = make_message(
            run_id=self.run_id,
            sender=sender,
            receiver="K-Agent",
            task_type="semantic_knowledge_extraction",
            inputs={
                "user_inputs": inputs,
                "config": config or {},
            },
            outputs={},
            status="running",
        )
        self.record_message(running_msg)

        workflow = KAgentWorkflow(run_state=None)
        result = workflow.run(user_inputs=inputs, config=config or {})

        outputs = getattr(result, "outputs", {}) or {}
        outputs = dict(outputs)

        # Standardize output key for downstream agents.
        outputs.setdefault("kagent_output_dir", inputs["output_dir"])
        outputs.setdefault("output_dir", inputs["output_dir"])

        completed_msg = make_message(
            run_id=self.run_id,
            sender="K-Agent",
            receiver="NodePriority-Agent",
            task_type="semantic_knowledge_extraction",
            inputs={
                "user_inputs": inputs,
                "config": config or {},
            },
            outputs=outputs,
            status=getattr(result, "status", "completed"),
        )
        completed_msg["message_id"] = running_msg["message_id"]

        self.record_message(completed_msg)
        return completed_msg

    def run_real_node_priority_agent(self, sender, inputs):
        """
        Run real NodePriority-Agent.

        It consumes K-Agent output and a primary high-confidence PPI file,
        then generates a core PPI subnetwork for DEWR-Agent.
        """
        running_msg = make_message(
            run_id=self.run_id,
            sender=sender,
            receiver="NodePriority-Agent",
            task_type="node_priority_core_subnetwork",
            inputs=inputs,
            outputs={},
            status="running",
        )
        self.record_message(running_msg)

        agent_msg = AgentMessage(
            message_id=running_msg["message_id"],
            run_id=running_msg["run_id"],
            sender=running_msg["sender"],
            receiver=running_msg["receiver"],
            task_type=running_msg["task_type"],
            inputs=running_msg["inputs"],
            outputs={},
            status="running",
        )

        agent = NodePriorityAgent()
        result = agent.run(agent_msg)

        completed_msg = make_message(
            run_id=self.run_id,
            sender="NodePriority-Agent",
            receiver="DEWR-Agent",
            task_type="node_priority_core_subnetwork",
            inputs=inputs,
            outputs=result.outputs,
            status=result.status,
        )
        completed_msg["message_id"] = running_msg["message_id"]

        self.record_message(completed_msg)
        return completed_msg

    def run_real_dewr_agent(self, sender, inputs):
        """
        Run real DEWR-Agent instead of placeholder.
        """
        running_msg = make_message(
            run_id=self.run_id,
            sender=sender,
            receiver="DEWR-Agent",
            task_type="topology_semantic_ppi_reconstruction",
            inputs=inputs,
            outputs={},
            status="running",
        )
        self.record_message(running_msg)

        agent_msg = AgentMessage(
            message_id=running_msg["message_id"],
            run_id=running_msg["run_id"],
            sender=running_msg["sender"],
            receiver=running_msg["receiver"],
            task_type=running_msg["task_type"],
            inputs=running_msg["inputs"],
            outputs={},
            status="running",
        )

        agent = DEWRAgent()
        result = agent.run(agent_msg)

        completed_msg = make_message(
            run_id=self.run_id,
            sender="DEWR-Agent",
            receiver="M-Agent",
            task_type="topology_semantic_ppi_reconstruction",
            inputs=inputs,
            outputs=result.outputs,
            status=result.status,
        )
        completed_msg["message_id"] = running_msg["message_id"]

        self.record_message(completed_msg)
        return completed_msg

    def run_real_m_agent(self, sender, inputs):
        """
        Run real M-Agent instead of placeholder.
        """
        running_msg = make_message(
            run_id=self.run_id,
            sender=sender,
            receiver="M-Agent",
            task_type="weighted_module_discovery",
            inputs=inputs,
            outputs={},
            status="running",
        )
        self.record_message(running_msg)

        agent = MAgent()
        result = agent.run(running_msg)

        completed_msg = make_message(
            run_id=self.run_id,
            sender="M-Agent",
            receiver="E-Agent",
            task_type="weighted_module_discovery",
            inputs=inputs,
            outputs=result["outputs"],
            status=result["status"],
        )
        completed_msg["message_id"] = running_msg["message_id"]

        self.record_message(completed_msg)
        return completed_msg

    def run_real_e_agent(self, sender, m_msg, dewr_msg, k_msg, evaluation_overrides=None):
        """
        Run real E-Agent after M-Agent.

        E-Agent evaluates candidate modules using:
          - topological compactness
          - functional enrichment
          - disease-context semantic alignment
          - evidence support
        """
        m_outputs = m_msg.get("outputs", {})
        dewr_outputs = dewr_msg.get("outputs", {})

        module_summary_file = (
            m_outputs.get("module_summary_file")
            or m_outputs.get("multi_resolution_summary_file")
        )

        magent_result_file = m_outputs.get("result_file")
        magent_output_dir = m_outputs.get("magent_output_dir")

        reconstructed_edge_file = (
            dewr_outputs.get("compat_reconstructed_edge_file")
            or dewr_outputs.get("reconstructed_edge_file")
        )

        if not reconstructed_edge_file:
            reconstructed_edge_file = str(
                Path(self.task["agent_output_dirs"]["DEWR-Agent"]) / "dewr_reconstructed_edges.csv"
            )

        kagent_output_dir = (
            self.task.get("test_kagent_output_dir")
            or self.task.get("kagent_output_dir")
            or k_msg.get("outputs", {}).get("kagent_output_dir")
        )

        enrichment_manifest = (
            self.task.get("enrichment_manifest")
            or self.task.get("resources", {}).get("enrichment_manifest")
            or str(Path("resources") / "enrichment_db" / "enrichment_manifest.json")
        )

        inputs = {
            "module_summary_file": module_summary_file,
            "magent_result_file": magent_result_file,
            "magent_output_dir": magent_output_dir,

            "reconstructed_edge_file": reconstructed_edge_file,
            "kagent_output_dir": kagent_output_dir,
            "enrichment_manifest": enrichment_manifest,
            "output_dir": self.task["agent_output_dirs"]["E-Agent"],

            "enrichment_adj_p_cutoff": 0.05,
            "min_module_size": 3,

            "topology_weight": 0.25,
            "enrichment_weight": 0.30,
            "semantic_weight": 0.25,
            "evidence_weight": 0.20,

            "confidence_accept_threshold": 0.45,
            "min_accepted_modules": 3,
        }
        if evaluation_overrides:
            inputs.update(evaluation_overrides)

        running_msg = make_message(
            run_id=self.run_id,
            sender=sender,
            receiver="E-Agent",
            task_type="module_evaluation",
            inputs=inputs,
            outputs={},
            status="running",
        )
        self.record_message(running_msg)

        agent_msg = AgentMessage(
            message_id=running_msg["message_id"],
            run_id=running_msg["run_id"],
            sender=running_msg["sender"],
            receiver=running_msg["receiver"],
            task_type=running_msg["task_type"],
            inputs=running_msg["inputs"],
            outputs={},
            status="running",
        )

        agent = EAgent()
        result = agent.run(agent_msg)

        completed_msg = make_message(
            run_id=self.run_id,
            sender="E-Agent",
            receiver="MACP-Agent",
            task_type="module_evaluation",
            inputs=inputs,
            outputs=result.outputs,
            status=result.status,
        )
        completed_msg["message_id"] = running_msg["message_id"]

        self.record_message(completed_msg)
        return completed_msg


    def run_real_macp_agent(self, sender, e_msg, current_iteration=1):
        """
        Run real MACP-Agent after E-Agent.

        MACP-Agent consumes E-Agent diagnostics and generates:
          - decision
          - feedback_target
          - next_action
          - feedback_decision.json
          - MACP_Result.json
        """
        e_outputs = e_msg.get("outputs", {})

        inputs = {
            "evaluation_outputs": e_outputs,
            "current_iteration": current_iteration,
            "output_dir": self.task["agent_output_dirs"]["MACP-Agent"],
        }

        running_msg = make_message(
            run_id=self.run_id,
            sender=sender,
            receiver="MACP-Agent",
            task_type="feedback_control",
            inputs=inputs,
            outputs={},
            status="running",
        )
        self.record_message(running_msg)

        agent_msg = AgentMessage(
            message_id=running_msg["message_id"],
            run_id=running_msg["run_id"],
            sender=running_msg["sender"],
            receiver=running_msg["receiver"],
            task_type=running_msg["task_type"],
            inputs=running_msg["inputs"],
            outputs={},
            status="running",
        )

        agent = MACPAgent()
        result = agent.run(agent_msg)

        completed_msg = make_message(
            run_id=self.run_id,
            sender="MACP-Agent",
            receiver="orchestrator",
            task_type="feedback_control",
            inputs=inputs,
            outputs=result.outputs,
            status=result.status,
        )
        completed_msg["message_id"] = running_msg["message_id"]

        self.record_message(completed_msg)
        return completed_msg

    def run(self):
        """
        Run the full article-aligned K-MAD pipeline.

        Default behavior follows the conservative main-analysis profile:
          1. K-Agent extracts disease-context semantic priors
          2. NodePriority-Agent builds the core topology-supported subnetwork
          3. DEWR-Agent reconstructs edge weights on the core PPI only
          4. M-Agent starts from Leiden resolution 1.5
          5. E-Agent evaluates candidate modules
          6. MACP decides accept vs. hierarchical adjustment
        """
        print("=" * 80)
        print("K-MAD multi-agent orchestrator")
        print("=" * 80)

        profile_config = self._build_article_aligned_config()
        if profile_config["k_agent"]["literature_max_docs"] is None:
            print("[CONFIG] K-Agent literature_max_docs = ALL matched abstracts")
        else:
            print(
                "[CONFIG] K-Agent literature_max_docs = "
                f"{profile_config['k_agent']['literature_max_docs']}"
            )

        k_msg = self.run_real_k_agent(
            sender="TaskResolver",
            inputs={
                "keywords": self.task["keywords"],
                "candidate_gene_list_file": self.task["gene_list_path"],
                "literature_db_file": self.task["resources"]["literature_corpus"],
                "string_db_file": self.task["resources"]["string_ppi_background"],
                "biobert_path": self.task["resources"]["biobert_model_dir"],
                "alias_map_file": self.task["resources"]["gene_alias_map"],
                "concept_db_dir": self.task["resources"]["concept_db_dir"],
                "output_dir": self.task["agent_output_dirs"]["K-Agent"],
                "reuse_cached_ner": True,
                "ner_save_every": profile_config["k_agent"]["ner_save_every"],
            },
            config=profile_config["k_agent"],
        )

        node_msg = self.run_real_node_priority_agent(
            sender="K-Agent",
            inputs={
                "kagent_output_dir": k_msg["outputs"]["kagent_output_dir"],
                "ppi_file": self.task["resources"]["string_ppi_background"],
                "candidate_gene_file": self.task["gene_list_path"],
                "output_dir": self.task["agent_output_dirs"]["NodePriority-Agent"],
                **profile_config["node_priority"],
            },
        )

        dewr_msg = self.run_real_dewr_agent(
            sender="NodePriority-Agent",
            inputs={
                "kagent_output_dir": k_msg["outputs"]["kagent_output_dir"],
                "ppi_file": node_msg["outputs"]["core_ppi_file"],
                "output_dir": self.task["agent_output_dirs"]["DEWR-Agent"],
            },
        )

        m_inputs = {
            "reconstructed_edge_file": (
                dewr_msg["outputs"].get("compat_reconstructed_edge_file")
                or dewr_msg["outputs"].get("reconstructed_edge_file")
            ),
            "output_dir": self.task["agent_output_dirs"]["M-Agent"],
            **profile_config["m_agent"],
        }

        iteration_history = []
        max_iterations = max(1, int(profile_config["macp"]["max_iterations"]))
        enable_feedback = bool(profile_config["macp"]["enable_feedback"])

        m_msg = None
        e_msg = None
        macp_msg = None

        for iteration in range(1, max_iterations + 1):
            m_msg = self.run_real_m_agent(sender="DEWR-Agent", inputs=m_inputs)
            e_msg = self.run_real_e_agent(
                sender="M-Agent",
                m_msg=m_msg,
                dewr_msg=dewr_msg,
                k_msg=k_msg,
                evaluation_overrides=profile_config["e_agent"],
            )
            macp_msg = self.run_real_macp_agent(
                sender="E-Agent",
                e_msg=e_msg,
                current_iteration=iteration,
            )

            macp_outputs = macp_msg.get("outputs", {})
            iteration_history.append(
                {
                    "iteration": iteration,
                    "m_agent_resolution_list": m_inputs.get("resolution_list"),
                    "eagent_accept": e_msg.get("outputs", {}).get("accept"),
                    "best_resolution": e_msg.get("outputs", {}).get("best_resolution"),
                    "macp_decision": macp_outputs.get("decision"),
                    "feedback_target": macp_outputs.get("feedback_target"),
                    "next_action": macp_outputs.get("next_action"),
                }
            )

            if macp_outputs.get("accept"):
                break

            if not enable_feedback:
                break

            if macp_outputs.get("feedback_target") == "M-Agent":
                m_inputs = self._next_magent_inputs(m_inputs, macp_outputs)
                continue

            break

        messages = {
            "k_msg": k_msg,
            "node_msg": node_msg,
            "dewr_msg": dewr_msg,
            "m_msg": m_msg,
            "e_msg": e_msg,
            "macp_msg": macp_msg,
        }
        manifest_path = self._export_framework_manifest(
            messages=messages,
            iteration_history=iteration_history,
            final_status="completed",
        )

        summary = {
            "run_id": self.run_id,
            "task_name": self.task["task_name"],
            "run_dir": str(self.run_dir),
            "framework_manifest": str(manifest_path),
            "message_log": str(self.message_log),
            "iterations": iteration_history,
            "final_decision": macp_msg.get("outputs", {}).get("decision") if macp_msg else None,
            "accept": macp_msg.get("outputs", {}).get("accept") if macp_msg else None,
            "created_at": _now(),
        }
        summary_path = self.run_dir / "run_summary.json"
        _save_json(summary, summary_path)

        print("[OK] run completed")
        print(f"[SAVE] message log: {self.message_log}")
        print(f"[SAVE] manifest   : {manifest_path}")
        print(f"[SAVE] summary    : {summary_path}")
        print("=" * 80)

        return summary

    def run_dry(self):
        """
        Dry run:
          - K-Agent placeholder
          - NodePriority-Agent placeholder
          - DEWR-Agent real if existing KAgent output + core PPI are provided
          - M-Agent real if reconstructed edge file is available
          - E-Agent real if M-Agent completed and reconstructed network is available
          - MACP-Agent placeholder
        """
        print("=" * 80)
        print("K-MAD multi-agent orchestrator dry run")
        print("=" * 80)

        # 1. K-Agent: reuse existing output or run real KAgentWorkflow
        if self.task.get("test_kagent_output_dir"):
            k_msg = self.placeholder_agent_step(
                sender="TaskResolver",
                receiver="K-Agent",
                task_type="semantic_knowledge_extraction",
                inputs={
                    "keywords": self.task["keywords"],
                    "gene_list_path": self.task["gene_list_path"],
                    "mode": "reuse_existing_kagent_output",
                    "test_kagent_output_dir": self.task["test_kagent_output_dir"],
                },
                outputs={
                    "kagent_output_dir": self.task["test_kagent_output_dir"],
                    "output_dir": self.task["test_kagent_output_dir"],
                    "expected_files": [
                        "Knowledge_Frame.json",
                        "gene_embeddings.pkl",
                        "W_semantic.pkl",
                        "intent_vec.npy",
                        "S_semantic_init.npy",
                        "genes_order.txt",
                    ],
                },
            )
        else:
            kagent_max_docs = int(
                os.environ.get(
                    "KAGENT_MAX_DOCS",
                    os.environ.get("KAGENT_MAX_ABSTRACTS", "100")
                )
            )

            k_msg = self.run_real_k_agent(
                sender="TaskResolver",
                inputs={
                    "keywords": self.task["keywords"],
                    "candidate_gene_list_file": self.task["gene_list_path"],
                    "literature_db_file": self.task["resources"]["literature_corpus"],
                    "string_db_file": self.task["resources"]["string_ppi_background"],
                    "biobert_path": self.task["resources"]["biobert_model_dir"],
                    "alias_map_file": self.task["resources"]["gene_alias_map"],
                    "concept_db_dir": self.task["resources"]["concept_db_dir"],
                    "output_dir": self.task["agent_output_dirs"]["K-Agent"],
                    "reuse_cached_ner": True,
                    "ner_save_every": 100,
                },
                config={
                    "literature_max_docs": kagent_max_docs,
                    "ner_save_every": 100,
                },
            )

        # 2. NodePriority-Agent real
        primary_ppi_file = (
            self.task.get("test_primary_ppi_file")
            or self.task.get("primary_ppi_file")
            or self.task.get("resources", {}).get("string_ppi_background")
            or "/export/home/bs2021/Chenjia/agent_protein/GSE63898_cirrhosis_hcc/GSE63898_PPI_700.tsv"
        )

        kagent_for_node = (
            self.task.get("test_kagent_output_dir")
            or k_msg.get("outputs", {}).get("kagent_output_dir")
        )

        if primary_ppi_file and kagent_for_node:
            node_msg = self.run_real_node_priority_agent(
                sender="K-Agent",
                inputs={
                    "kagent_output_dir": kagent_for_node,
                    "ppi_file": primary_ppi_file,
                    "candidate_gene_file": self.task["gene_list_path"],
                    "score_threshold": 0.70,
                    "output_dir": self.task["agent_output_dirs"]["NodePriority-Agent"],

                    "high_seed_percent": 0.12,
                    "secondary_seed_percent": 0.25,
                    "min_neighbor_support": 2,
                    "min_edge_weight": 0.70,
                    "min_neighbor_priority": 0.40,
                    "min_neighbor_topology": 0.30,
                },
            )
        else:
            node_msg = self.placeholder_agent_step(
                sender="K-Agent",
                receiver="NodePriority-Agent",
                task_type="node_priority_core_subnetwork",
                inputs={
                    "kagent_output_dir": kagent_for_node,
                    "candidate_gene_list": self.task["gene_list_path"],
                    "string_ppi_background": self.task.get("resources", {}).get("string_ppi_background"),
                    "output_dir": self.task["agent_output_dirs"]["NodePriority-Agent"],
                },
                outputs={
                    "node_priority_output_dir": self.task["agent_output_dirs"]["NodePriority-Agent"],
                    "core_ppi_file": None,
                },
            )

        # 3. DEWR-Agent
        kagent_for_dewr = (
            self.task.get("test_kagent_output_dir")
            or k_msg["outputs"]["kagent_output_dir"]
        )

        node_core_ppi_file = node_msg.get("outputs", {}).get("core_ppi_file")

        if node_core_ppi_file and not Path(node_core_ppi_file).exists():
            node_core_ppi_file = None

        ppi_for_dewr = (
            node_core_ppi_file
            or self.task.get("test_core_ppi_file")
        )

        if kagent_for_dewr and ppi_for_dewr:
            dewr_msg = self.run_real_dewr_agent(
                sender="NodePriority-Agent",
                inputs={
                    "kagent_output_dir": kagent_for_dewr,
                    "ppi_file": ppi_for_dewr,
                    "output_dir": self.task["agent_output_dirs"]["DEWR-Agent"],
                },
            )
        else:
            dewr_msg = self.placeholder_agent_step(
                sender="NodePriority-Agent",
                receiver="DEWR-Agent",
                task_type="topology_semantic_ppi_reconstruction",
                inputs={
                    "kagent_output_dir": k_msg["outputs"]["kagent_output_dir"],
                    "ppi_file": node_msg["outputs"]["core_ppi_file"],
                    "output_dir": self.task["agent_output_dirs"]["DEWR-Agent"],
                },
                outputs={
                    "dewr_output_dir": self.task["agent_output_dirs"]["DEWR-Agent"],
                    "reconstructed_edge_file": str(
                        Path(self.task["agent_output_dirs"]["DEWR-Agent"])
                        / "dewr_reconstructed_edges.csv"
                    ),
                    "compat_reconstructed_edge_file": str(
                        Path(self.task["agent_output_dirs"]["DEWR-Agent"])
                        / "dewr_reconstructed_edges.csv"
                    ),
                },
            )

        # 4. M-Agent
        if dewr_msg["status"] == "completed" and dewr_msg["outputs"].get("compat_reconstructed_edge_file"):
            m_input_edge_file = dewr_msg["outputs"]["compat_reconstructed_edge_file"]
        elif dewr_msg["status"] == "completed" and dewr_msg["outputs"].get("reconstructed_edge_file"):
            m_input_edge_file = dewr_msg["outputs"]["reconstructed_edge_file"]
        elif self.task.get("test_reconstructed_edge_file"):
            m_input_edge_file = self.task["test_reconstructed_edge_file"]
        else:
            m_input_edge_file = None

        if m_input_edge_file:
            m_msg = self.run_real_m_agent(
                sender="DEWR-Agent",
                inputs={
                    "reconstructed_edge_file": m_input_edge_file,
                    "output_dir": self.task["agent_output_dirs"]["M-Agent"],
                    "resolution_list": [1.5],
                    "min_module_size": 3,
                    "leiden_seed": 42,
                    "weight_col": "W_final",
                    "select_best": True,
                },
            )
        else:
            m_msg = self.placeholder_agent_step(
                sender="DEWR-Agent",
                receiver="M-Agent",
                task_type="weighted_module_discovery",
                inputs={
                    "reconstructed_edge_file": dewr_msg["outputs"]["reconstructed_edge_file"],
                    "output_dir": self.task["agent_output_dirs"]["M-Agent"],
                    "resolution_list": [0.6, 0.8, 1.0, 1.2, 1.5, 1.8, 2.0],
                    "min_module_size": 3,
                },
                outputs={
                    "magent_output_dir": self.task["agent_output_dirs"]["M-Agent"],
                    "module_summary_file": str(
                        Path(self.task["agent_output_dirs"]["M-Agent"])
                        / "multi_resolution_module_summary.csv"
                    ),
                },
            )

        # 5. E-Agent
        if m_msg["status"] == "completed" and m_input_edge_file:
            e_msg = self.run_real_e_agent(
                sender="M-Agent",
                m_msg=m_msg,
                dewr_msg=dewr_msg,
                k_msg=k_msg,
            )
        else:
            e_msg = self.placeholder_agent_step(
                sender="M-Agent",
                receiver="E-Agent",
                task_type="module_evaluation",
                inputs={
                    "module_summary_file": m_msg["outputs"].get("module_summary_file")
                    or m_msg["outputs"].get("multi_resolution_summary_file"),
                    "reconstructed_edge_file": m_input_edge_file
                    or dewr_msg["outputs"].get("reconstructed_edge_file"),
                    "kagent_output_dir": self.task.get(
                        "test_kagent_output_dir",
                        k_msg["outputs"]["kagent_output_dir"]
                    ),
                    "enrichment_manifest": self.task["resources"]["enrichment_manifest"],
                    "output_dir": self.task["agent_output_dirs"]["E-Agent"],
                },
                outputs={
                    "eagent_output_dir": self.task["agent_output_dirs"]["E-Agent"],
                    "evaluation_summary_file": str(
                        Path(self.task["agent_output_dirs"]["E-Agent"])
                        / "module_evaluation_summary.csv"
                    ),
                    "accept": True,
                    "diagnostics": {
                        "status": "placeholder_accept",
                        "reason": "Dry run only. Real E-Agent evaluation not executed.",
                    },
                },
            )

        # 6. MACP-Agent real
        macp_msg = self.run_real_macp_agent(
            sender="E-Agent",
            e_msg=e_msg,
        )

        e_outputs = e_msg.get("outputs", {})
        macp_outputs = macp_msg.get("outputs", {})

        final_summary = {
            "run_id": self.run_id,
            "task_name": self.task["task_name"],
            "run_dir": str(self.run_dir),
            "status": "dry_run_completed",
            "message_log": str(self.message_log),
            "final_decision": macp_outputs.get("decision"),
            "created_at": _now(),
            "dewr_agent_mode": (
                "real"
                if self.task.get("test_kagent_output_dir") and self.task.get("test_core_ppi_file")
                else "placeholder"
            ),
            "m_agent_mode": "real" if m_input_edge_file else "placeholder",
            "e_agent_mode": "real" if e_msg["status"] == "completed" else "placeholder",
            "e_agent_accept": e_outputs.get("accept"),
            "e_agent_best_resolution": e_outputs.get("best_resolution"),
        }

        final_summary_path = self.run_dir / "dry_run_summary.json"
        _save_json(final_summary, final_summary_path)

        print("[OK] dry run completed")
        print(f"[SAVE] message log: {self.message_log}")
        print(f"[SAVE] summary    : {final_summary_path}")
        print("=" * 80)

        return final_summary
