#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
MACP-Agent: Multi-Agent Collaboration Protocol Agent.

This lightweight version consumes E-Agent diagnostics and produces a formal
feedback decision for the K-MAD multi-agent workflow.

Current responsibility:
  - Read E-Agent evaluation outputs
  - Decide whether current modules are accepted
  - Generate feedback target and next action
  - Save machine-readable feedback decision files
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


class MACPAgent:
    """
    MACP-Agent performs feedback control based on E-Agent diagnostics.

    Input message should contain:
      inputs = {
          "evaluation_outputs": {...},
          "current_iteration": 1,
          "output_dir": ".../MACP_output"
      }

    Expected E-Agent outputs:
      {
          "accept": true/false,
          "best_resolution": ...,
          "diagnostics": {
              "accept": true/false,
              "action": "ACCEPT" / "ADJUST_RESOLUTION" / ...,
              "feedback_target": null / "...",
              "reason": "...",
              ...
          },
          "diagnostics_file": ".../eagent_diagnostics.json"
      }
    """

    def run(self, message: AgentMessage):
        print("[MACP-Agent] ============================================================")
        print("[MACP-Agent] 启动 MACP-Agent：feedback control")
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

        accept = bool(
            diagnostics.get(
                "accept",
                evaluation_outputs.get("accept", False)
            )
        )

        action = diagnostics.get("action")
        reason = diagnostics.get("reason", "")

        best_resolution = diagnostics.get(
            "best_resolution",
            evaluation_outputs.get("best_resolution")
        )

        feedback_target = diagnostics.get("feedback_target")

        if accept:
            decision = "ACCEPT"
            next_action = "export_final_modules"
            feedback_target = None
            feedback_message = (
                f"Current candidate modules are accepted. "
                f"Best resolution = {best_resolution}. "
                f"Reason: {reason}"
            )
        else:
            decision = "ADJUST"
            next_action = action or "ADJUST_PARAMETERS"

            if feedback_target is None:
                if next_action == "ADJUST_RESOLUTION":
                    feedback_target = "M-Agent"
                elif next_action == "ADJUST_DEWR_WEIGHTS":
                    feedback_target = "DEWR-Agent"
                elif next_action == "EXPAND_KNOWLEDGE_CONTEXT":
                    feedback_target = "K-Agent"
                else:
                    feedback_target = "orchestrator"

            feedback_message = (
                f"Current candidate modules are not accepted. "
                f"Recommended action = {next_action}. "
                f"Feedback target = {feedback_target}. "
                f"Reason: {reason}"
            )

        feedback_decision = {
            "agent": "MACP-Agent",
            "timestamp": _now(),
            "current_iteration": current_iteration,

            "decision": decision,
            "accept": accept,
            "next_action": next_action,
            "feedback_target": feedback_target,
            "feedback_message": feedback_message,

            "best_resolution": best_resolution,

            "eagent_summary": {
                "num_modules_evaluated": diagnostics.get(
                    "num_modules_evaluated",
                    evaluation_outputs.get("num_modules_evaluated")
                ),
                "num_high_confidence_modules": diagnostics.get(
                    "num_high_confidence_modules",
                    evaluation_outputs.get("num_high_confidence_modules")
                ),
                "confidence_accept_threshold": diagnostics.get("confidence_accept_threshold"),
                "min_accepted_modules": diagnostics.get("min_accepted_modules"),
                "score_weights": diagnostics.get("score_weights", {}),
                "reason": reason,
                "action": action,
            },

            "source_files": {
                "evaluation_summary_file": evaluation_outputs.get("evaluation_summary_file"),
                "enrichment_detail_file": evaluation_outputs.get("enrichment_detail_file"),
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
            "feedback_decision_file": str(feedback_file),
            "result_file": str(result_file),
        }

        print(
            f"[MACP-Agent] ✅ MACP-Agent 完成！"
            f"decision={decision}, next_action={next_action}, target={feedback_target}"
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
