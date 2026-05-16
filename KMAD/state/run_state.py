from __future__ import annotations

from dataclasses import dataclass, field, asdict
from typing import Any, Dict, List, Optional
import time


def now_ts() -> float:
    return time.time()


@dataclass
class RunEvent:
    """
    记录一次运行中的某个关键事件。
    """
    event_type: str
    agent_name: str
    detail: Dict[str, Any] = field(default_factory=dict)
    timestamp: float = field(default_factory=now_ts)

    def to_dict(self) -> Dict[str, Any]:
        return asdict(self)


@dataclass
class RunState:
    """
    由 MACP-Agent 维护的全局运行状态。
    """
    run_id: str
    current_round: int = 1
    max_rounds: int = 3

    # 记录流程历史
    history: List[RunEvent] = field(default_factory=list)

    # 记录每个 Agent 最近一次输出目录 / 文件 / 关键结果
    latest_outputs: Dict[str, Any] = field(default_factory=dict)

    # 记录每个 Agent 最近一次质量指标
    latest_metrics: Dict[str, Any] = field(default_factory=dict)

    # 记录最终决策
    final_decision: Dict[str, Any] = field(default_factory=dict)

    # 记录错误
    last_error: Optional[str] = None

    def add_event(self, event_type: str, agent_name: str, detail: Optional[Dict[str, Any]] = None) -> None:
        self.history.append(
            RunEvent(
                event_type=event_type,
                agent_name=agent_name,
                detail=detail or {},
            )
        )

    def update_outputs(self, agent_name: str, outputs: Dict[str, Any]) -> None:
        self.latest_outputs[agent_name] = outputs

    def update_metrics(self, agent_name: str, metrics: Dict[str, Any]) -> None:
        self.latest_metrics[agent_name] = metrics

    def set_error(self, error: str) -> None:
        self.last_error = error

    def set_final_decision(self, decision: Dict[str, Any]) -> None:
        self.final_decision = decision

    def next_round(self) -> None:
        self.current_round += 1

    def can_retry(self) -> bool:
        return self.current_round < self.max_rounds

    def to_dict(self) -> Dict[str, Any]:
        return {
            "run_id": self.run_id,
            "current_round": self.current_round,
            "max_rounds": self.max_rounds,
            "history": [e.to_dict() for e in self.history],
            "latest_outputs": self.latest_outputs,
            "latest_metrics": self.latest_metrics,
            "final_decision": self.final_decision,
            "last_error": self.last_error,
        }

    def short_summary(self) -> str:
        return (
            f"RunState(run_id={self.run_id}, "
            f"current_round={self.current_round}/{self.max_rounds}, "
            f"history_events={len(self.history)})"
        )