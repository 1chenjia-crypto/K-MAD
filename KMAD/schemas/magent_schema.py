# schemas/magent_schema.py
# -*- coding: utf-8 -*-

from dataclasses import dataclass, field
from typing import List, Optional, Dict


@dataclass
class MAgentInput:
    dewr_output_dir: str
    kagent_output_dir: str
    output_dir: str

    # 仅负责生成候选模块，不负责评价
    resolution_list: List[float] = field(default_factory=lambda: [0.6, 0.8, 1.0, 1.2, 1.5])
    min_module_size: int = 3
    leiden_seed: int = 42


@dataclass
class MAgentOutput:
    output_dir: str
    num_candidate_partitions: int = 0
    num_total_modules: int = 0
    num_total_edges: int = 0
    num_total_nodes: int = 0

    candidate_manifest_file: Optional[str] = None
    all_cluster_proposals_file: Optional[str] = None
    multi_resolution_summary_file: Optional[str] = None
    weighted_edge_file: Optional[str] = None

    files: Dict[str, str] = field(default_factory=dict)