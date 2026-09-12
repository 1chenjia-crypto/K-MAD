# schemas/task_schema.py
# -*- coding: utf-8 -*-

from typing import List, Optional
from pydantic import BaseModel, Field, validator


class UserTaskInput(BaseModel):
    """
    面向用户的最小输入：
    用户只需要提供：
    1. 候选基因列表文件
    2. 疾病关键词
    """
    gene_list_path: str = Field(..., description="候选基因列表文件路径")
    keywords: List[str] = Field(..., description="疾病关键词列表")
    task_name: Optional[str] = Field(default=None, description="任务名，可选，不填则自动推断")
    mode: str = Field(default="full", description="运行模式：full / fast / ablation")

    @validator("gene_list_path")
    def validate_gene_list_path(cls, v: str) -> str:
        v = str(v).strip()
        if not v:
            raise ValueError("gene_list_path 不能为空")
        return v

    @validator("keywords")
    def validate_keywords(cls, v: List[str]) -> List[str]:
        vals = [str(x).strip() for x in v if str(x).strip()]
        if not vals:
            raise ValueError("keywords 不能为空")
        return vals

    @validator("mode")
    def validate_mode(cls, v: str) -> str:
        v = str(v).strip().lower()
        allowed = {"full", "fast", "ablation"}
        if v not in allowed:
            raise ValueError(f"mode 必须是 {allowed} 之一")
        return v