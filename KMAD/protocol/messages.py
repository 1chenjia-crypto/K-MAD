from __future__ import annotations

from dataclasses import dataclass, field, asdict
from typing import Any, Dict, Optional
import time
import uuid


def generate_message_id(prefix: str = "msg") -> str:
    return f"{prefix}_{uuid.uuid4().hex[:12]}"


def now_ts() -> float:
    return time.time()


@dataclass
class AgentMessage:
    """
    多智能体之间传递的标准消息结构。
    """
    message_id: str
    run_id: str
    sender: str
    receiver: str
    task_type: str

    iteration: int = 1
    status: str = "pending"   # pending / success / failed / retry / skipped

    inputs: Dict[str, Any] = field(default_factory=dict)
    outputs: Dict[str, Any] = field(default_factory=dict)
    metrics: Dict[str, Any] = field(default_factory=dict)
    feedback: Dict[str, Any] = field(default_factory=dict)

    error: Optional[str] = None
    timestamp: float = field(default_factory=now_ts)

    def to_dict(self) -> Dict[str, Any]:
        return asdict(self)

    @classmethod
    def create(
        cls,
        run_id: str,
        sender: str,
        receiver: str,
        task_type: str,
        iteration: int = 1,
        status: str = "pending",
        inputs: Optional[Dict[str, Any]] = None,
        outputs: Optional[Dict[str, Any]] = None,
        metrics: Optional[Dict[str, Any]] = None,
        feedback: Optional[Dict[str, Any]] = None,
        error: Optional[str] = None,
    ) -> "AgentMessage":
        return cls(
            message_id=generate_message_id(),
            run_id=run_id,
            sender=sender,
            receiver=receiver,
            task_type=task_type,
            iteration=iteration,
            status=status,
            inputs=inputs or {},
            outputs=outputs or {},
            metrics=metrics or {},
            feedback=feedback or {},
            error=error,
        )

    def is_success(self) -> bool:
        return self.status == "success"

    def is_failed(self) -> bool:
        return self.status == "failed"

    def short_summary(self) -> str:
        return (
            f"[{self.task_type}] {self.sender} -> {self.receiver} | "
            f"status={self.status} | iteration={self.iteration}"
        )