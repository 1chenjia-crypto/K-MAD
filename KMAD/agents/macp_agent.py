#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
MACP-Agent: Multi-Agent Collaboration Protocol controller for K-MAD.

This agent consumes E-Agent diagnostics and turns them into structured,
machine-readable feedback decisions that downstream orchestration can act on.
"""

import json
from pathlib import Path
from datetime import datetime

from protocol.messages import AgentMessage


def _now():
    return datetime.now().strftime("%Y-%m-%d %H:%M:%S")


def _save_json(obj, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8") as f:
        json.dump(obj, f, indent=2, ensure_ascii=False)


def _load_json(path):
    with open(path, "r", encoding="utf-8") as f:
        return json.load(f)


def _build_recommendations(action, feedback_target, best_resolution):
    recommendations = {
        "target_agent": feedback_target,
        "priority": "accept" if action == "ACCEPT" else "adjust",
        "parameter_updates": {},
        "notes": [],
    }

    if action == "ACCEPT":
        recommendations["notes"].append(
            "Current partition satisfies E-Agent quality criteria."
        )
        return recommendations

    if feedback_target == "M-Agent":
        center = 1.5 if best_resolution is None else float(best_resolution)
        recommendations["parameter_updates"] = {
            "resolution_list": sorted(
                list({
                    round(max(0.4, center - 0.3), 2),
                    round(center, 2),
                    round(center + 0.3, 2),
                })
            ),
            "min_module_size": 3,
            "select_best": True,
        }
        recommendations["notes"].append(
            "Adjust Leiden resolution first before upstream reconstruction changes."
        )
    elif feedback_target == "DEWR-Agent":
        recommendations["parameter_updates"] = {
            "review_semantic_topology_fusion": True,
            "review_low_evidence_penalty": True,
            "review_edge_weight_filtering": True,
        }
        recommendations["notes"].append(
            "DEWR adjustment should preserve topology-supported edges in conservative mode."
        )
    elif feedback_target == "K-Agent":
        recommendations["parameter_updates"] = {
            "expand_literature_context": True,
            "review_concept_dictionary_matching": True,
            "review_gene_standardization": True,
        }
        recommendations["notes"].append(
            "Increase disease-context coverage before altering downstream clustering."
        )
    else:
        recommendations["notes"].append(
            "Fallback recommendation: inspect orchestrator settings and rerun."
        )

    return recommendations


class MACPAgent:
    """
    MACP-Agent performs hierarchical feedback control based on E-Agent
    diagnostics.
    """

    def run(self, message: AgentMessage):
        print("[MACP-Agent] ============================================================")
        print("[MACP-Agent] Starting feedback-control decision")
        print("[MACP-Agent] ============================================================")

        inputs = message.inputs or {}

        evaluation_outputs = inputs.get("evaluation_outputs", {}) or {}
        current_iteration = int(inputs.get("current_iteration", 1))
        output_dir = Path(inputs.get("output_dir", "MACP_output"))
        output_dir.mkdir(parents=True, exist_ok=True)

        diagnostics = evaluation_outputs.get("diagnostics", {}) or {}
        diagnostics_file = evaluation_outputs.get("diagnostics_file")
        if not diagnostics and diagnostics_file and Path(diagnostics_file).exists():
            diagnostics = _load_json(diagnostics_file)

        accept = bool(diagnostics.get("accept", evaluation_outputs.get("accept", False)))
        action = diagnostics.get("action")
        reason = diagnostics.get("reason", "")
        best_resolution = diagnostics.get(
            "best_resolution",
            evaluation_outputs.get("best_resolution"),
        )
        feedback_target = diagnostics.get("feedback_target")

        if accept:
            decision = "ACCEPT"
            next_action = "export_final_modules"
            feedback_target = None
            feedback_message = (
                f"Current candidate modules are accepted. "
                f"Best resolution={best_resolution}. Reason: {reason}"
            )
        else:
            decision = "ADJUST"
            next_action = action or "ADJUST_PARAMETERS"

            if feedback_target is None:
                if next_action == "ADJUST_RESOLUTION":
                    feedback_target = "M-Agent"
                elif "DEWR" in next_action:
                    feedback_target = "DEWR-Agent"
                elif "KAGENT" in next_action or "K-Agent" in next_action:
                    feedback_target = "K-Agent"
                else:
                    feedback_target = "M-Agent"

            feedback_message = (
                f"Current candidate modules are not accepted. "
                f"Recommended action={next_action}. "
                f"Feedback target={feedback_target}. "
                f"Reason: {reason}"
            )

        if not accept and isinstance(feedback_target, str) and "M-Agent" in feedback_target:
            feedback_target = "M-Agent"

        recommendations = _build_recommendations(
            action=decision if decision == "ACCEPT" else next_action,
            feedback_target=feedback_target,
            best_resolution=best_resolution,
        )

        feedback_decision = {
            "agent": "MACP-Agent",
            "protocol": "MACP",
            "timestamp": _now(),
            "current_iteration": current_iteration,
            "decision": decision,
            "accept": accept,
            "next_action": next_action,
            "feedback_target": feedback_target,
            "feedback_message": feedback_message,
            "best_resolution": best_resolution,
            "parameter_recommendations": recommendations,
            "upstream_adjustment_order": [
                "M-Agent",
                "DEWR-Agent",
                "NodePriority-Agent",
                "K-Agent",
            ],
            "eagent_summary": {
                "num_modules_evaluated": diagnostics.get(
                    "num_modules_evaluated",
                    evaluation_outputs.get("num_modules_evaluated"),
                ),
                "num_high_confidence_modules": diagnostics.get(
                    "num_high_confidence_modules",
                    evaluation_outputs.get("num_high_confidence_modules"),
                ),
                "confidence_accept_threshold": diagnostics.get(
                    "confidence_accept_threshold"
                ),
                "min_accepted_modules": diagnostics.get("min_accepted_modules"),
                "score_weights": diagnostics.get("score_weights", {}),
                "reason": reason,
                "action": action,
            },
            "source_files": {
                "evaluation_summary_file": evaluation_outputs.get(
                    "evaluation_summary_file"
                ),
                "enrichment_detail_file": evaluation_outputs.get(
                    "enrichment_detail_file"
                ),
                "diagnostics_file": evaluation_outputs.get("diagnostics_file"),
                "eagent_result_file": evaluation_outputs.get("result_file"),
            },
        }

        feedback_file = output_dir / "feedback_decision.json"
        result_file = output_dir / "MACP_Result.json"
        _save_json(feedback_decision, feedback_file)
        _save_json(feedback_decision, result_file)

        outputs = {
            "macp_output_dir": str(output_dir),
            "decision": decision,
            "accept": accept,
            "feedback_target": feedback_target,
            "next_action": next_action,
            "feedback_message": feedback_message,
            "best_resolution": best_resolution,
            "parameter_recommendations": recommendations,
            "feedback_decision_file": str(feedback_file),
            "result_file": str(result_file),
        }

        print(
            "[MACP-Agent] Completed: "
            f"decision={decision}, next_action={next_action}, "
            f"target={feedback_target}"
        )

        return AgentMessage(
            message_id=message.message_id,
            run_id=message.run_id,
            sender="MACP-Agent",
            receiver="orchestrator",
            task_type=message.task_type,
            inputs=message.inputs,
            outputs=outputs,
            status="completed",
        )
