# schemas/dewr_schema.py
# -*- coding: utf-8 -*-

from dataclasses import dataclass, field
from typing import Optional, Dict, List


@dataclass
class DEWRInput:
    """
    DEWR Agent 真正接收的输入
    """
    kagent_output_dir: str
    ppi_file: str
    output_dir: str

    # 拓扑项
    tom_weight: float = 0.4

    # K-Agent 多语义矩阵融合权重
    eta_cooccur: float = 0.20
    eta_embed: float = 0.20
    eta_shared: float = 0.25
    eta_seminit: float = 0.35

    # GAT 语义传播后与 K-Agent 语义融合
    eta_prior_semantic: float = 0.55
    eta_gat_semantic: float = 0.45

    # adaptive lambda
    base_lambda: float = 0.5
    lambda_min: float = 0.3
    lambda_max: float = 0.7

    # 额外增强项
    gamma_intent: float = 0.10
    gamma_shared_neighbor: float = 0.08
    gamma_node_semantic: float = 0.12

    # GAT 超参
    gat_epochs: int = 10
    gat_hidden: int = 128
    gat_out: int = 64
    gat_heads: int = 2
    gat_dropout: float = 0.2
    gat_neg_ratio: int = 2
    gat_topk: int = 30
    gat_threshold: float = 0.25

    # 稀疏传播
    propagation_alpha: float = 0.3
    propagation_iters: int = 2


@dataclass
class DEWROutput:
    output_dir: str
    num_genes: int = 0
    num_edges: int = 0
    dewr_frame_file: Optional[str] = None
    reconstructed_edge_file: Optional[str] = None
    weight_matrix_file: Optional[str] = None
    files: Dict[str, str] = field(default_factory=dict)