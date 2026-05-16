# workflows/dewr_workflow.py
# -*- coding: utf-8 -*-

import os
import uuid
from dataclasses import asdict

from protocol.messages import AgentMessage
from agents.dewr_agent import DEWRAgent
from schemas.dewr_schema import DEWRInput


class DEWRWorkflow:
    def __init__(self, run_state=None):
        self.run_state = run_state

    def run(self, inputs: dict):
        dewr_in = DEWRInput(**inputs)

        run_id = str(uuid.uuid4())
        message_id = str(uuid.uuid4())

        msg = AgentMessage(
            message_id=message_id,
            run_id=run_id,
            sender="workflow",
            receiver="DEWR-Agent",
            task_type="edge_weight_reconstruction",
            inputs=asdict(dewr_in),
            outputs={},
            status="running",
        )

        agent = DEWRAgent()
        result = agent.run(msg, self.run_state)

        if getattr(result, "outputs", None) is None:
            result.outputs = {}

        result.outputs.update({
            "run_id": run_id,
            "message_id": message_id,
        })

        return result