# schemas/kagent_schema.py
# -*- coding: utf-8 -*-

from dataclasses import dataclass, field
from typing import List, Optional, Dict


@dataclass
class KAgentUserInput:
    """
    用户层输入：
    用户真正提供的是关键词 + 候选基因列表 + 本地资源路径
    """
    keywords: List[str]
    candidate_gene_list_file: str

    literature_db_file: str
    string_db_file: str
    concept_db_dir: str
    alias_map_file: str
    biobert_path: str

    output_dir: str

    # 新增：允许外层直接传入 NER 续跑参数
    reuse_cached_ner: bool = True
    ner_save_every: int = 500


@dataclass
class KAgentConfig:
    sentence_cap_per_gene: int = 20
    embed_batch_size: int = 16
    cooccur_same_abs_weight: float = 0.3
    similarity_threshold: float = 0.5

    semantic_alpha: float = 0.35
    semantic_beta: float = 0.35
    semantic_gamma: float = 0.30

    shared_disease_weight: float = 0.35
    shared_pathway_weight: float = 0.35
    shared_process_weight: float = 0.30

    literature_max_docs: int = 50000
    random_seed: int = 42

    reuse_cached_literature: bool = True
    reuse_cached_ppi: bool = True
    reuse_cached_ner: bool = True

    # 新增：NER partial checkpoint 保存频率
    ner_save_every: int = 500


@dataclass
class KAgentResolvedInput:
    keywords: List[str]
    abstract_file: str
    ppi_file: str

    biobert_path: str
    alias_map_file: str
    concept_db_dir: str
    output_dir: str

    sentence_cap_per_gene: int = 20
    embed_batch_size: int = 16
    cooccur_same_abs_weight: float = 0.3
    similarity_threshold: float = 0.5

    semantic_alpha: float = 0.35
    semantic_beta: float = 0.35
    semantic_gamma: float = 0.30

    shared_disease_weight: float = 0.35
    shared_pathway_weight: float = 0.35
    shared_process_weight: float = 0.30

    random_seed: int = 42
    reuse_cached_ner: bool = True

    # 新增
    ner_save_every: int = 500


@dataclass
class KAgentOutput:
    """
    K-Agent Core 输出摘要
    """
    output_dir: str
    candidate_abstract_file: Optional[str] = None
    candidate_ppi_file: Optional[str] = None
    workflow_summary_file: Optional[str] = None
    knowledge_frame_file: Optional[str] = None

    n_candidate_docs: int = 0
    n_candidate_genes: int = 0
    n_final_genes: int = 0
    n_kg_nodes: int = 0
    n_kg_edges: int = 0
    n_embeddings: int = 0

    files: Dict[str, str] = field(default_factory=dict)