# schemas/eagent_schema.py
# -*- coding: utf-8 -*-

from dataclasses import dataclass, field
from typing import List, Optional, Dict


@dataclass
class EAgentInput:
    magent_output_dir: str
    kagent_output_dir: str
    dewr_output_dir: Optional[str] = None
    output_dir: str = ""

    weighted_edges_path: Optional[str] = None

    enrich_sets: List[str] = field(default_factory=lambda: [
        "GO_Biological_Process_2023",
        "KEGG_2021_Human",
    ])

    w_topology: float = 0.22
    w_enrichment: float = 0.28
    w_alignment: float = 0.20
    w_cohesion: float = 0.15
    w_evidence: float = 0.15

    accept_confidence_threshold: float = 0.60
    accept_mean_confidence_threshold: float = 0.50
    min_sig_module_ratio: float = 0.30
    min_alignment_threshold: float = 0.35


@dataclass
class EAgentOutput:
    output_dir: str
    num_modules: int = 0
    num_candidate_partitions: int = 0
    best_resolution: Optional[float] = None
    best_module: Optional[str] = None
    best_module_confidence: float = 0.0
    accept: bool = False

    unified_evaluation_file: Optional[str] = None
    resolution_ranking_file: Optional[str] = None
    final_module_ranking_file: Optional[str] = None
    best_module_report_file: Optional[str] = None
    feedback_decision_file: Optional[str] = None

    files: Dict[str, str] = field(default_factory=dict)