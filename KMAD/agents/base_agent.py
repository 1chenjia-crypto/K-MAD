# agents/base_agent.py
# -*- coding: utf-8 -*-

import os


class BaseAgent:
    name = "BaseAgent"

    def __init__(self, output_dir=None):
        self.output_dir = output_dir

    def log(self, msg: str):
        """
        统一日志接口
        """
        print(f"[{self.name}] {msg}")

    def set_output_dir(self, output_dir: str):
        self.output_dir = output_dir
        if output_dir is not None:
            os.makedirs(output_dir, exist_ok=True)