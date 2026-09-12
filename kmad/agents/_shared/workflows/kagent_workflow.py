# workflows/kagent_workflow.py
# -*- coding: utf-8 -*-

import os
import uuid
from dataclasses import asdict

from protocol.messages import AgentMessage
from agents.k_agent import KAgent

from schemas.kagent_schema import (
    KAgentUserInput,
    KAgentResolvedInput,
    KAgentConfig,
)

from tools.k_tools.literature_retrieval_tools import build_candidate_literature_db
from tools.k_tools.ppi_tools import extract_ppi_subnetwork
from tools.shared.io_utils import save_json


class KAgentWorkflow:
    def __init__(self, run_state=None):
        self.run_state = run_state

    def run(self, user_inputs: dict, config: dict = None):
        """
        user_inputs:
            用户原始输入，应该能构造成 KAgentUserInput

        config:
            可选，覆盖默认 KAgentConfig
        """
        # --------------------------------------------------
        # 1. 解析 schema
        # --------------------------------------------------
        user_in = KAgentUserInput(**user_inputs)

        if config is None:
            cfg = KAgentConfig()
        elif isinstance(config, KAgentConfig):
            cfg = config
        else:
            cfg = KAgentConfig(**config)

        # 允许 user_inputs 直接覆盖部分 config，尤其是运行控制参数
        # 这样 run_kmad_pipeline.py 里传入的 reuse_cached_ner / ner_save_every 会真正生效
        if hasattr(user_in, "reuse_cached_ner"):
            cfg.reuse_cached_ner = user_in.reuse_cached_ner
        if hasattr(user_in, "ner_save_every"):
            cfg.ner_save_every = user_in.ner_save_every

        out_dir = user_in.output_dir
        os.makedirs(out_dir, exist_ok=True)

        # --------------------------------------------------
        # 2. 定义中间产物路径
        # --------------------------------------------------
        candidate_abstract_file = os.path.join(out_dir, "candidate_abstracts.txt")
        candidate_ppi_file = os.path.join(out_dir, "candidate_ppi.tsv")
        workflow_summary_file = os.path.join(out_dir, "workflow_summary.json")

        # --------------------------------------------------
        # 3. Step A: 从大文献库中筛选候选文献
        # --------------------------------------------------
        lit_stats = build_candidate_literature_db(
            literature_db_file=user_in.literature_db_file,
            keywords=user_in.keywords,
            output_file=candidate_abstract_file,
            match_fields=("TITLE", "ABSTRACT"),
            max_docs=cfg.literature_max_docs,
        )

        # --------------------------------------------------
        # 4. Step B: 从 STRING 全库中抽取子网络
        # --------------------------------------------------
        ppi_stats = extract_ppi_subnetwork(
            gene_list_file=user_in.candidate_gene_list_file,
            full_db_file=user_in.string_db_file,
            output_file=candidate_ppi_file,
        )

        # --------------------------------------------------
        # 5. Step C: 构造 K-Agent Core 的 resolved input
        # --------------------------------------------------
        resolved = KAgentResolvedInput(
            keywords=user_in.keywords,
            abstract_file=candidate_abstract_file,
            ppi_file=candidate_ppi_file,
            biobert_path=user_in.biobert_path,
            alias_map_file=user_in.alias_map_file,
            concept_db_dir=user_in.concept_db_dir,
            output_dir=user_in.output_dir,

            sentence_cap_per_gene=cfg.sentence_cap_per_gene,
            embed_batch_size=cfg.embed_batch_size,
            cooccur_same_abs_weight=cfg.cooccur_same_abs_weight,
            similarity_threshold=cfg.similarity_threshold,

            semantic_alpha=cfg.semantic_alpha,
            semantic_beta=cfg.semantic_beta,
            semantic_gamma=cfg.semantic_gamma,

            shared_disease_weight=cfg.shared_disease_weight,
            shared_pathway_weight=cfg.shared_pathway_weight,
            shared_process_weight=cfg.shared_process_weight,

            random_seed=cfg.random_seed,
            reuse_cached_ner=cfg.reuse_cached_ner,
            ner_save_every=cfg.ner_save_every,
        )

        # --------------------------------------------------
        # 6. 保存 workflow summary
        # --------------------------------------------------
        workflow_summary = {
            "workflow": "KAgentWorkflow",
            "user_input": asdict(user_in),
            "config": asdict(cfg),
            "intermediate_files": {
                "candidate_abstract_file": candidate_abstract_file,
                "candidate_ppi_file": candidate_ppi_file,
            },
            "literature_stats": lit_stats,
            "ppi_stats": ppi_stats,
        }
        save_json(workflow_summary, workflow_summary_file)

        # --------------------------------------------------
        # 7. Step D: 调用 K-Agent Core
        # --------------------------------------------------
        run_id = str(uuid.uuid4())
        message_id = str(uuid.uuid4())

        msg = AgentMessage(
            message_id=message_id,
            run_id=run_id,
            sender="workflow",
            receiver="K-Agent",
            task_type="knowledge_extraction",
            inputs=asdict(resolved),
            outputs={},
            status="running",
        )

        agent = KAgent()
        result = agent.run(msg, self.run_state)

        # --------------------------------------------------
        # 8. 合并 workflow 层统计信息
        # --------------------------------------------------
        if getattr(result, "metrics", None) is None:
            result.metrics = {}

        result.metrics.update({
            "workflow_candidate_docs": lit_stats["kept_docs"],
            "workflow_total_docs_scanned": lit_stats["total_docs"],
            "workflow_input_genes": ppi_stats["n_input_genes"],
            "workflow_total_string_edges_scanned": ppi_stats["total_edges_scanned"],
            "workflow_kept_string_edges": ppi_stats["kept_edges"],
        })

        if getattr(result, "outputs", None) is None:
            result.outputs = {}

        result.outputs.update({
            "candidate_abstract_file": candidate_abstract_file,
            "candidate_ppi_file": candidate_ppi_file,
            "workflow_summary_file": workflow_summary_file,
            "run_id": run_id,
            "message_id": message_id,
        })

        return result