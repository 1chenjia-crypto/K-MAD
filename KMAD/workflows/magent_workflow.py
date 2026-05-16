# workflows/magent_workflow.py
# -*- coding: utf-8 -*-

import uuid
from dataclasses import asdict

from protocol.messages import AgentMessage
from agents.m_agent import MAgent
from schemas.magent_schema import MAgentInput


class MAgentWorkflow:
    def __init__(self, run_state=None):
        self.run_state = run_state

    def run(self, inputs: dict):
        magent_in = MAgentInput(**inputs)

        run_id = str(uuid.uuid4())
        message_id = str(uuid.uuid4())

        msg = AgentMessage(
            message_id=message_id,
            run_id=run_id,
            sender="workflow",
            receiver="M-Agent",
            task_type="module_discovery",
            inputs=asdict(magent_in),
            outputs={},
            status="running",
        )

        agent = MAgent()
        result = agent.run(msg, self.run_state)

        if getattr(result, "outputs", None) is None:
            result.outputs = {}

        result.outputs.update({
            "run_id": run_id,
            "message_id": message_id,
        })

        return result