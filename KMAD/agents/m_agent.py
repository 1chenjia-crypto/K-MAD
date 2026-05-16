#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
M-Agent for K-MAD.

Responsibility:
  - receive DEWR reconstructed edge file
  - perform weighted Leiden module discovery
  - generate multi-resolution candidate modules
  - return module summary files to E-Agent

This Agent calls:
  tools.m_tools.leiden_tools.run_leiden(config)
"""

import os
import json
from pathlib import Path
from datetime import datetime

from tools.m_tools.leiden_tools import run_leiden


def _now():
    return datetime.now().strftime("%Y-%m-%d %H:%M:%S")


def _save_json(obj, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8") as f:
        json.dump(obj, f, indent=2, ensure_ascii=False)


class MAgent:
    name = "M-Agent"

    def __init__(self):
        pass

    def run(self, message, run_state=None):
        """
        message can be either:
          1. dict-style message from KMADOrchestrator
          2. object-style AgentMessage with .inputs and .outputs

        Required message.inputs:
          - reconstructed_edge_file OR input_edge_file
          - output_dir

        Optional:
          - resolution_list
          - min_module_size
          - leiden_seed
          - weight_col
          - select_best
        """

        # --------------------------------------------------
        # 1. Compatible message parsing
        # --------------------------------------------------
        if isinstance(message, dict):
            inputs = message.get("inputs", {})
            run_id = message.get("run_id", None)
            message_id = message.get("message_id", None)
        else:
            inputs = getattr(message, "inputs", {})
            run_id = getattr(message, "run_id", None)
            message_id = getattr(message, "message_id", None)

        input_edge_file = (
            inputs.get("input_edge_file")
            or inputs.get("reconstructed_edge_file")
        )

        output_dir = inputs.get("output_dir")

        if input_edge_file is None:
            raise ValueError("M-Agent input missing: input_edge_file or reconstructed_edge_file")

        if output_dir is None:
            raise ValueError("M-Agent input missing: output_dir")

        if not os.path.exists(input_edge_file):
            raise FileNotFoundError(f"M-Agent reconstructed edge file not found: {input_edge_file}")

        # --------------------------------------------------
        # 2. Build Leiden config
        # --------------------------------------------------
        leiden_config = {
            "input_edge_file": input_edge_file,
            "output_dir": output_dir,
            "resolution_list": inputs.get(
                "resolution_list",
                [0.6, 0.8, 1.0, 1.2, 1.5, 1.8, 2.0]
            ),
            "min_module_size": int(inputs.get("min_module_size", 3)),
            "leiden_seed": int(inputs.get("leiden_seed", 42)),
            "weight_col": inputs.get("weight_col", "W_final"),
            "select_best": bool(inputs.get("select_best", True)),
        }

        # --------------------------------------------------
        # 3. Run real M-Agent tool
        # --------------------------------------------------
        result = run_leiden(leiden_config)

        # --------------------------------------------------
        # 4. Standardize outputs
        # --------------------------------------------------
        outputs = {
            "magent_output_dir": output_dir,
            "module_summary_file": result.get("multi_resolution_summary_file"),
            "multi_resolution_summary_file": result.get("multi_resolution_summary_file"),
            "result_file": result.get("result_file"),
            "num_modules_total": result.get("num_modules_total"),
            "num_graph_nodes": result.get("num_graph_nodes"),
            "num_graph_edges": result.get("num_graph_edges"),
            "best_resolution": result.get("best_resolution"),
            "resolution_ranking_file": result.get("resolution_ranking_file"),
            "cluster_proposals": result.get("cluster_proposals", []),
        }

        agent_result = {
            "run_id": run_id,
            "message_id": message_id,
            "sender": self.name,
            "receiver": "E-Agent",
            "task_type": "weighted_module_discovery",
            "status": "completed",
            "inputs": inputs,
            "outputs": outputs,
            "timestamp": _now(),
        }

        _save_json(agent_result, Path(output_dir) / "MAgent_Result.json")

        # If message is dict, return dict.
        if isinstance(message, dict):
            return agent_result

        # If message is object-style, update object when possible.
        try:
            message.outputs = outputs
            message.status = "completed"
            return message
        except Exception:
            return agent_result
