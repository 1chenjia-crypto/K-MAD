# workflows/eagent_workflow.py
# -*- coding: utf-8 -*-

import uuid
from dataclasses import asdict

from protocol.messages import AgentMessage
from agents.e_agent import EAgent
from schemas.eagent_schema import EAgentInput


class EAgentWorkflow:
    def __init__(self, run_state=None):
        self.run_state = run_state

    def run(self, inputs: dict):
        eagent_in = EAgentInput(**inputs)

        run_id = str(uuid.uuid4())
        message_id = str(uuid.uuid4())

        msg = AgentMessage(
            message_id=message_id,
            run_id=run_id,
            sender="workflow",
            receiver="E-Agent",
            task_type="module_evaluation_and_feedback",
            inputs=asdict(eagent_in),
            outputs={},
            status="running",
        )

        agent = EAgent()
        result = agent.run(msg, self.run_state)

        if getattr(result, "outputs", None) is None:
            result.outputs = {}

        result.outputs.update({
            "run_id": run_id,
            "message_id": message_id,
        })

        return result