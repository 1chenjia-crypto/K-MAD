# schemas/eagent_schema.py
# -*- coding: utf-8 -*-

from dataclasses import dataclass, field
from typing import Optional, List, Dict


@dataclass
class EAgentInput:
    """
    E-Agent input schema.

    E-Agent evaluates candidate modules using:
      1. topology compactness
      2. functional enrichment
      3. disease-context semantic alignment
      4. evidence support
    """
    module_summary_file: Optional[str] = None
    magent_result_file: Optional[str] = None
    magent_output_dir: Optional[str] = None

    reconstructed_edge_file: str = ""
    kagent_output_dir: str = ""
    enrichment_manifest: Optional[str] = None
    output_dir: str = ""

    # Enrichment settings
    enrichment_adj_p_cutoff: float = 0.05
    min_module_size: int = 3
    max_terms_per_db: int = 10

    # Confidence score weights
    topology_weight: float = 0.25
    enrichment_weight: float = 0.30
    semantic_weight: float = 0.25
    evidence_weight: float = 0.20

    # Decision settings
    confidence_accept_threshold: float = 0.45
    min_accepted_modules: int = 3


@dataclass
class EAgentOutput:
    output_dir: str
    evaluation_summary_file: Optional[str] = None
    enrichment_detail_file: Optional[str] = None
    diagnostics_file: Optional[str] = None
    result_file: Optional[str] = None
    accept: bool = False
    best_resolution: Optional[float] = None
    num_modules_evaluated: int = 0
    num_high_confidence_modules: int = 0
    diagnostics: Dict = field(default_factory=dict)
