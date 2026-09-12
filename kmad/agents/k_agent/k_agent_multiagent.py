# agents/k_agent.py
# -*- coding: utf-8 -*-

"""
K-Agent Core
职责：
    只负责对 workflow 预先筛好的候选文献库 + PPI 子网络做知识提取，
    输出 Knowledge_Frame 及后续 DEWR / M-Agent / E-Agent 所需中间结果。

新模式说明：
    用户原始输入应该是：
        1) keywords
        2) candidate_gene_list_file
    这些原始输入先由 workflow 转换为：
        - abstract_file  (候选文献库)
        - ppi_file       (STRING 子网络)
    然后再调用本 K-Agent Core。

输入 message.inputs:
    {
        "keywords": [...],
        "abstract_file": ".../candidate_abstracts.txt",
        "ppi_file": ".../candidate_ppi.tsv",
        "biobert_path": "...",
        "alias_map_file": "...",
        "concept_db_dir": "...",
        "output_dir": "...",

        # 可选参数
        "sentence_cap_per_gene": 20,
        "embed_batch_size": 16,
        "cooccur_same_abs_weight": 0.3,
        "similarity_threshold": 0.5,
        "semantic_alpha": 0.35,
        "semantic_beta": 0.35,
        "semantic_gamma": 0.30,
        "shared_disease_weight": 0.35,
        "shared_pathway_weight": 0.35,
        "shared_process_weight": 0.30,
        "random_seed": 42,

        # NER 断点参数
        "reuse_cached_ner": True,
        "ner_save_every": 500,
    }

输出 message.outputs:
    {
        "output_dir": "...",
        "n_genes": ...,
        "n_kg_nodes": ...,
        "n_kg_edges": ...,
        "n_embeddings": ...,
        "knowledge_frame_file": ".../Knowledge_Frame.json"
    }
"""

import os
import json
import random
from collections import defaultdict

import numpy as np
import spacy

from agents.base_agent import BaseAgent
from protocol.messages import AgentMessage

from tools.shared.io_utils import save_json, save_pickle, write_lines
from tools.shared.text_utils import normalize_gene
from tools.k_tools.abstract_loader import load_abstracts, load_ppi_genes
from tools.k_tools.concept_tools import (
    load_term_list,
    load_synonym_map,
    compile_concept_patterns,
)
from tools.k_tools.ner_tools import run_ner_on_abstracts
from tools.k_tools.gene_tools import standardize_genes, build_sentence_index
from tools.k_tools.embedding_tools import (
    encode_genes,
    build_intent_vector,
    compute_w_semantic,
)
from tools.k_tools.matrix_tools import (
    build_s_cooccur,
    build_s_embed,
    build_s_shared_concept,
)
from tools.k_tools.kg_builder import build_heterogeneous_kg
from tools.shared.encoder_utils import init_encoder


class KAgent(BaseAgent):
    """知识语义提取核心智能体（仅处理已筛选子集）"""
    name = "K-Agent"

    def run(self, message: AgentMessage, run_state) -> AgentMessage:
        inputs = message.inputs

        # --------------------------------------------------
        # 0. 读取参数
        # --------------------------------------------------
        out = inputs["output_dir"]
        self.output_dir = out
        os.makedirs(out, exist_ok=True)

        keywords = inputs["keywords"]
        abstract_file = inputs["abstract_file"]
        ppi_file = inputs.get("ppi_file")
        biobert_path = inputs["biobert_path"]
        alias_map_file = inputs["alias_map_file"]
        concept_db_dir = inputs["concept_db_dir"]

        sentence_cap_per_gene = inputs.get("sentence_cap_per_gene", 20)
        embed_batch_size = inputs.get("embed_batch_size", 16)
        cooccur_same_abs_weight = inputs.get("cooccur_same_abs_weight", 0.3)
        similarity_threshold = inputs.get("similarity_threshold", 0.5)

        semantic_alpha = inputs.get("semantic_alpha", 0.35)
        semantic_beta = inputs.get("semantic_beta", 0.35)
        semantic_gamma = inputs.get("semantic_gamma", 0.30)

        shared_disease_weight = inputs.get("shared_disease_weight", 0.35)
        shared_pathway_weight = inputs.get("shared_pathway_weight", 0.35)
        shared_process_weight = inputs.get("shared_process_weight", 0.30)

        random_seed = inputs.get("random_seed", 42)

        # NER 相关
        reuse_cached_ner = inputs.get("reuse_cached_ner", True)
        ner_save_every = inputs.get("ner_save_every", 500)

        # Optional testing parameter:
        # limit the number of candidate abstracts used by K-Agent.
        # This does not change the multi-agent framework; it only reduces
        # K-Agent runtime during dry-run validation.
        max_abstracts = inputs.get("max_abstracts", None)
        if max_abstracts is not None:
            max_abstracts = int(max_abstracts)

        random.seed(random_seed)
        np.random.seed(random_seed)

        self.log("=" * 60)
        self.log("启动 K-Agent Core：候选文献库 + PPI 子网络知识提取")
        self.log("=" * 60)
        self.log(f"output_dir={out}")
        self.log(f"abstract_file={abstract_file}")
        self.log(f"ppi_file={ppi_file}")

        # --------------------------------------------------
        # 1. 加载 concept_db
        # --------------------------------------------------
        self.log("[Step 1] 加载概念词典...")
        pw_terms = load_term_list(os.path.join(concept_db_dir, "pathway_terms.txt"))
        pr_terms = load_term_list(os.path.join(concept_db_dir, "process_terms.txt"))
        syn_map = load_synonym_map(os.path.join(concept_db_dir, "concept_synonym_map.json"))

        pw_patterns = compile_concept_patterns(pw_terms, syn_map)
        pr_patterns = compile_concept_patterns(pr_terms, syn_map)

        self.log(f"  pathway={len(pw_terms)}, process={len(pr_terms)}, synonyms={len(syn_map)}")

        # --------------------------------------------------
        # 2. 读取候选文献 + PPI 基因集
        # --------------------------------------------------
        self.log("[Step 2] 读取候选文献库与 PPI 子网络...")
        abstracts, pmids = load_abstracts(abstract_file)

        if max_abstracts is not None and max_abstracts > 0:
            original_n_abstracts = len(abstracts)
            abstracts = abstracts[:max_abstracts]
            pmids = pmids[:max_abstracts]
            self.log(
                f"  [LIMIT] max_abstracts={max_abstracts}: "
                f"{original_n_abstracts} -> {len(abstracts)}"
            )

        ppi_genes = load_ppi_genes(ppi_file)

        if len(abstracts) == 0:
            return self._fail(message, "候选文献库为空，无法继续")

        if ppi_genes is None or len(ppi_genes) == 0:
            return self._fail(message, "PPI 子网络为空，无法继续")

        write_lines(os.path.join(out, "ppi_genes.txt"), sorted(ppi_genes))
        self.log(f"  n_candidate_abstracts={len(abstracts)}")
        self.log(f"  n_ppi_genes={len(ppi_genes)}")

        # --------------------------------------------------
        # 3. NER + concept 抽取（新版：由 ner_tools 内部处理 checkpoint / resume）
        # --------------------------------------------------
        self.log("[Step 3] NER 实体抽取 + 概念匹配...")

        spacy_model_name = "en_ner_bionlp13cg_md"
        ner_checkpoint_dir = os.path.join(out, "checkpoints", "ner")
        os.makedirs(ner_checkpoint_dir, exist_ok=True)

        self.log(f"  NER checkpoint dir={ner_checkpoint_dir}")
        self.log(f"  reuse_cached_ner={reuse_cached_ner}")
        self.log(f"  ner_save_every={ner_save_every}")

        try:
            try:
                gpu_ok = spacy.prefer_gpu()
                self.log(f"  spaCy GPU available={gpu_ok}")
            except Exception:
                self.log("  spaCy GPU 检测失败，将继续加载模型")

            nlp_ner = spacy.load(spacy_model_name)
        except OSError:
            return self._fail(message, f"找不到 spaCy 模型 {spacy_model_name}")

        # 若用户不想复用旧 checkpoint，则先删除旧 checkpoint 目录中的元数据文件，
        # 最稳妥的做法是直接更换输出目录；这里仅做逻辑控制：
        effective_checkpoint_dir = ner_checkpoint_dir if reuse_cached_ner else None

        (
            abstracts_entities,
            raw_gene_papers,
            gene_concept_edges,
            pw_counter,
            pr_counter,
        ) = run_ner_on_abstracts(
            abstracts=abstracts,
            pmids=pmids,
            pw_patterns=pw_patterns,
            pr_patterns=pr_patterns,
            nlp_ner=nlp_ner,
            checkpoint_dir=effective_checkpoint_dir,
            save_every=ner_save_every,
        )

        self.log(
            f"  [NER done] 原始基因={len(raw_gene_papers)}, "
            f"pathway种类={len(pw_counter)}, process种类={len(pr_counter)}"
        )

        concept_match_stats = {
            "n_unique_pathways_matched": len(pw_counter),
            "n_unique_processes_matched": len(pr_counter),
            "top_pathways": pw_counter.most_common(100) if hasattr(pw_counter, "most_common") else [],
            "top_processes": pr_counter.most_common(100) if hasattr(pr_counter, "most_common") else [],
        }
        save_json(concept_match_stats, os.path.join(out, "concept_match_stats.json"))

        # --------------------------------------------------
        # 4-5. 基因标准化 + PPI 交集
        # --------------------------------------------------
        self.log("[Step 4-5] 基因标准化 + PPI 对齐...")
        gene_mapping, std_gene_papers, valid_genes, std_gene_to_raw_mentions = standardize_genes(
            raw_gene_to_papers=raw_gene_papers,
            alias_map_file=alias_map_file,
            ppi_genes=ppi_genes,
        )
        self.log(f"  有效基因数={len(valid_genes)}")

        if len(valid_genes) == 0:
            return self._fail(message, "文献基因与 PPI 交集为 0，无法继续")

        write_lines(os.path.join(out, "genes_in_ppi_intersection.txt"), sorted(valid_genes))

        # --------------------------------------------------
        # 6. 构建异质 KG
        # --------------------------------------------------
        self.log("[Step 6] 构建异质知识图谱...")
        KG, relations = build_heterogeneous_kg(
            abstracts=abstracts,
            pmids=pmids,
            abstracts_entities=abstracts_entities,
            gene_mapping=gene_mapping,
            valid_genes=valid_genes,
            gene_concept_edges=gene_concept_edges,
        )

        save_pickle(KG, os.path.join(out, "knowledge_graph.pkl"))
        save_pickle(KG, os.path.join(out, "heterogeneous_knowledge_graph.pkl"))

        self.log(f"  KG 节点={KG.number_of_nodes()}, 边={KG.number_of_edges()}")

        # 保存关系表
        rel_rows = []
        for h, r, t, pmid, sent in relations:
            rel_rows.append({
                "head": h,
                "relation": r,
                "tail": t,
                "pmid": pmid,
                "sentence": sent,
            })
        self._save_table(rel_rows, os.path.join(out, "extracted_relations.csv"))

        # 保存 concept_edges
        edge_rows = []
        for item in gene_concept_edges:
            # 兼容 tuple/list 和 dict 两种形式
            if isinstance(item, dict):
                edge_rows.append(item)
            else:
                if len(item) == 4:
                    gene_raw, concept, ctype, pmid = item
                    edge_rows.append({
                        "gene_raw": gene_raw,
                        "concept": concept,
                        "concept_type": ctype,
                        "pmid": pmid,
                    })
                elif len(item) >= 6:
                    edge_rows.append({
                        "gene_raw": item[0],
                        "gene_type": item[1],
                        "concept": item[2],
                        "concept_type": item[3],
                        "relation": item[4],
                        "pmid": item[5],
                    })

        self._save_table(edge_rows, os.path.join(out, "gene_concept_edges.csv"))

        # --------------------------------------------------
        # 7. 句子索引
        # --------------------------------------------------
        self.log("[Step 7] 构建句子索引...")
        all_sents, sent_papers, sent_pmids, gene_sents = build_sentence_index(
            abstracts=abstracts,
            pmids=pmids,
            std_gene_to_papers=std_gene_papers,
            valid_genes=valid_genes,
            std_gene_to_raw_mentions=std_gene_to_raw_mentions,
            sentence_cap_per_gene=sentence_cap_per_gene,
            random_seed=random_seed,
            min_sentences_for_gene=1,
            use_abstract_fallback=True,
            abstract_fallback_cap=3,
        )

        save_pickle(gene_sents, os.path.join(out, "gene_sentences.pkl"))
        save_pickle(all_sents, os.path.join(out, "all_sentences.pkl"))
        save_pickle(sent_papers, os.path.join(out, "sentence_to_paper.pkl"))
        save_pickle(sent_pmids, os.path.join(out, "sentence_pmids.pkl"))

        self.log(f"  句子总数={len(all_sents)}")

        # --------------------------------------------------
        # 8-9. 加载编码器 + 基因向量
        # --------------------------------------------------
        self.log("[Step 8] 加载 BioBERT...")
        try:
            init_encoder(biobert_path)
        except Exception as e:
            return self._fail(message, f"加载 BioBERT 失败: {e}")

        self.log("[Step 9] 生成基因 embeddings...")
        gene_embeddings, failed = encode_genes(
            valid_genes=valid_genes,
            gene_sents=gene_sents,
            all_sents=all_sents,
            embed_batch_size=embed_batch_size,
        )
        save_pickle(gene_embeddings, os.path.join(out, "gene_embeddings.pkl"))

        if failed:
            write_lines(os.path.join(out, "failed_encoding_genes.txt"), sorted(failed))

        self.log(f"  编码成功={len(gene_embeddings)}, 失败={len(failed)}")

        if len(gene_embeddings) == 0:
            return self._fail(message, "没有成功生成任何 gene embeddings")

        # --------------------------------------------------
        # 10. 统一基因顺序
        # --------------------------------------------------
        self.log("[Step 10] 统一基因顺序...")
        genes_order = sorted(gene_embeddings.keys())
        N = len(genes_order)
        gene2idx = {g: i for i, g in enumerate(genes_order)}

        write_lines(os.path.join(out, "genes_order.txt"), genes_order)
        write_lines(os.path.join(out, "genes_final_modeling.txt"), genes_order)
        save_json(gene2idx, os.path.join(out, "gene2idx.json"))

        # --------------------------------------------------
        # 11-12. intent_vec + W_semantic
        # --------------------------------------------------
        self.log("[Step 11] 构建意图向量...")
        intent_vec = build_intent_vector(
            keywords=keywords,
            abstracts=abstracts,
            embed_batch_size=embed_batch_size,
            random_seed=random_seed,
        )
        np.save(os.path.join(out, "intent_vec.npy"), intent_vec)

        self.log("[Step 12] 计算 W_semantic...")
        W_semantic = compute_w_semantic(
            genes_order=genes_order,
            gene_embeddings=gene_embeddings,
            std_gene_to_papers=std_gene_papers,
            intent_vec=intent_vec,
        )
        save_pickle(W_semantic, os.path.join(out, "W_semantic.pkl"))

        # --------------------------------------------------
        # 13-17. 语义矩阵
        # --------------------------------------------------
        self.log("[Step 13] 构建 S_cooccur...")
        S_cooccur = build_s_cooccur(
            genes_order=genes_order,
            gene_sents=gene_sents,
            std_gene_to_papers=std_gene_papers,
            cooccur_same_abs_weight=cooccur_same_abs_weight,
        )
        np.save(os.path.join(out, "S_cooccur.npy"), S_cooccur)

        self.log("[Step 14] 构建 S_embed...")
        S_embed = build_s_embed(
            genes_order=genes_order,
            gene_embeddings=gene_embeddings,
            similarity_threshold=similarity_threshold,
        )
        np.save(os.path.join(out, "S_embed.npy"), S_embed)

        self.log("[Step 15-16] 提取 gene-concept 映射并构建 S_shared_concept...")
        gene_to_diseases, gene_to_pathways, gene_to_processes = self._extract_gene_concepts(
            KG=KG,
            concept_edges=edge_rows,
            gene_mapping=gene_mapping,
            valid_genes=valid_genes,
        )

        save_json(
            {k: sorted(list(v)) for k, v in gene_to_diseases.items()},
            os.path.join(out, "gene_to_diseases.json"),
        )
        save_json(
            {k: sorted(list(v)) for k, v in gene_to_pathways.items()},
            os.path.join(out, "gene_to_pathways.json"),
        )
        save_json(
            {k: sorted(list(v)) for k, v in gene_to_processes.items()},
            os.path.join(out, "gene_to_processes.json"),
        )

        S_shared = build_s_shared_concept(
            genes_order=genes_order,
            gene_to_diseases=gene_to_diseases,
            gene_to_pathways=gene_to_pathways,
            gene_to_processes=gene_to_processes,
            shared_disease_weight=shared_disease_weight,
            shared_pathway_weight=shared_pathway_weight,
            shared_process_weight=shared_process_weight,
        )
        np.save(os.path.join(out, "S_shared_concept.npy"), S_shared)

        self.log("[Step 17] 三源融合构建 S_semantic_init...")
        coef_sum = semantic_alpha + semantic_beta + semantic_gamma
        if abs(coef_sum - 1.0) > 1e-8:
            semantic_alpha = semantic_alpha / coef_sum
            semantic_beta = semantic_beta / coef_sum
            semantic_gamma = semantic_gamma / coef_sum

        S_init = (
            semantic_alpha * S_cooccur
            + semantic_beta * S_embed
            + semantic_gamma * S_shared
        ).astype(np.float32)
        S_init = np.clip(S_init, 0.0, 1.0)

        np.save(os.path.join(out, "S_semantic_init.npy"), S_init)

        # --------------------------------------------------
        # 18. protein_semantic_matrix.csv
        # --------------------------------------------------
        self.log("[Step 18] 保存 protein_semantic_matrix.csv...")
        feature_rows = []
        for g in genes_order:
            row = {
                "gene": g,
                "W_semantic": float(W_semantic[g]),
                "n_diseases": len(gene_to_diseases.get(g, set())),
                "n_pathways": len(gene_to_pathways.get(g, set())),
                "n_processes": len(gene_to_processes.get(g, set())),
            }
            vec = gene_embeddings[g]
            for i, v in enumerate(vec):
                row[f"emb_{i}"] = float(v)
            feature_rows.append(row)
        self._save_table(feature_rows, os.path.join(out, "protein_semantic_matrix.csv"))

        # --------------------------------------------------
        # 19. disease_related_genes
        # --------------------------------------------------
        self.log("[Step 19] 提取 disease_related_genes...")
        disease_keywords = [str(k).lower() for k in keywords] + [
            "cancer", "tumor", "carcinoma", "hepat"
        ]
        disease_related_genes = set()

        for g in genes_order:
            ds = gene_to_diseases.get(g, set())
            if any(any(kw in d.lower() for kw in disease_keywords) for d in ds):
                disease_related_genes.add(g)

        if len(disease_related_genes) == 0:
            # 没有显式 disease 节点时，回退为所有最终建模基因
            disease_related_genes = set(genes_order)

        write_lines(
            os.path.join(out, "disease_related_genes.txt"),
            sorted(disease_related_genes),
        )

        # --------------------------------------------------
        # 20. Knowledge_Frame
        # --------------------------------------------------
        self.log("[Step 20] 输出 Knowledge_Frame.json...")
        kf = {
            "sender": self.name,
            "version": "core_refactored_v2_resumeable_ner",
            "mode": "resolved_input_only",
            "keywords": keywords,
            "abstract_file": abstract_file,
            "ppi_file": ppi_file,
            "n_abstracts": len(abstracts),
            "n_raw_genes": len(raw_gene_papers),
            "n_valid_genes": len(valid_genes),
            "n_genes": N,
            "n_kg_nodes": KG.number_of_nodes(),
            "n_kg_edges": KG.number_of_edges(),
            "n_embeddings": len(gene_embeddings),
            "semantic_weights": {
                "semantic_alpha_cooccur": semantic_alpha,
                "semantic_beta_embed": semantic_beta,
                "semantic_gamma_shared_concept": semantic_gamma,
                "shared_disease_weight": shared_disease_weight,
                "shared_pathway_weight": shared_pathway_weight,
                "shared_process_weight": shared_process_weight,
            },
            "ner_config": {
                "reuse_cached_ner": reuse_cached_ner,
                "ner_save_every": ner_save_every,
                "ner_checkpoint_dir": ner_checkpoint_dir,
                "spacy_model_name": spacy_model_name,
            },
            "files": {
                "knowledge_graph": "knowledge_graph.pkl",
                "heterogeneous_knowledge_graph": "heterogeneous_knowledge_graph.pkl",
                "gene_concept_edges": "gene_concept_edges.csv",
                "extracted_relations": "extracted_relations.csv",
                "concept_match_stats": "concept_match_stats.json",
                "gene_embeddings": "gene_embeddings.pkl",
                "intent_vec": "intent_vec.npy",
                "W_semantic": "W_semantic.pkl",
                "S_cooccur": "S_cooccur.npy",
                "S_embed": "S_embed.npy",
                "S_shared_concept": "S_shared_concept.npy",
                "S_semantic_init": "S_semantic_init.npy",
                "gene_to_diseases": "gene_to_diseases.json",
                "gene_to_pathways": "gene_to_pathways.json",
                "gene_to_processes": "gene_to_processes.json",
                "gene_sentences": "gene_sentences.pkl",
                "all_sentences": "all_sentences.pkl",
                "sentence_to_paper": "sentence_to_paper.pkl",
                "sentence_pmids": "sentence_pmids.pkl",
                "genes_order": "genes_order.txt",
                "genes_final_modeling": "genes_final_modeling.txt",
                "gene2idx": "gene2idx.json",
                "protein_semantic_matrix": "protein_semantic_matrix.csv",
                "disease_related_genes": "disease_related_genes.txt",
            },
            "recommended_for_dewr": {
                "use_S_cooccur": True,
                "use_S_embed": True,
                "use_S_shared_concept": True,
                "use_S_semantic_init": True,
                "use_W_semantic": True,
                "use_intent_vec": True,
            }
        }
        kf_file = os.path.join(out, "Knowledge_Frame.json")
        save_json(kf, kf_file)

        # --------------------------------------------------
        # 完成
        # --------------------------------------------------
        self.log(
            f"✅ K-Agent Core 完成！基因={N}, "
            f"KG节点={KG.number_of_nodes()}, KG边={KG.number_of_edges()}"
        )

        result = AgentMessage(
            message_id=message.message_id,
            run_id=message.run_id,
            sender=self.name,
            receiver=message.sender,
            task_type=message.task_type,
            inputs=message.inputs,
            outputs={
                "output_dir": out,
                "n_genes": N,
                "n_kg_nodes": KG.number_of_nodes(),
                "n_kg_edges": KG.number_of_edges(),
                "n_embeddings": len(gene_embeddings),
                "knowledge_frame_file": kf_file,
            },
            status="completed",
        )

        result.metrics = {
            "n_abstracts": len(abstracts),
            "n_raw_genes": len(raw_gene_papers),
            "n_valid_genes": len(valid_genes),
            "n_pathways_matched": concept_match_stats.get("n_unique_pathways_matched", 0),
            "n_processes_matched": concept_match_stats.get("n_unique_processes_matched", 0),
            "n_ppi_genes": len(ppi_genes),
            "s_cooccur_density": float(np.count_nonzero(S_cooccur) / (N * N)),
            "s_embed_density": float(np.count_nonzero(S_embed) / (N * N)),
            "s_shared_density": float(np.count_nonzero(S_shared) / (N * N)),
            "s_init_density": float(np.count_nonzero(S_init) / (N * N)),
        }

        if run_state is not None:
            try:
                run_state.record("k_agent_done", self.name, result.outputs)
            except Exception:
                pass

        return result

    # --------------------------------------------------
    # 内部辅助函数
    # --------------------------------------------------
    def _extract_gene_concepts(self, KG, concept_edges, gene_mapping, valid_genes):
        """
        从 KG 和 concept_edges 提取 gene -> disease/pathway/process 映射
        """
        gene_to_diseases = defaultdict(set)
        gene_to_pathways = defaultdict(set)
        gene_to_processes = defaultdict(set)
        valid_gene_set = set(valid_genes)

        # 1) 从 KG 中提取 gene-disease
        for n, d in KG.nodes(data=True):
            if d.get("node_type") != "DISEASE":
                continue

            for neighbor in list(KG.predecessors(n)) + list(KG.successors(n)):
                if KG.nodes.get(neighbor, {}).get("node_type") == "GENE" and neighbor in valid_gene_set:
                    gene_to_diseases[neighbor].add(n)

        # 2) 从 concept_edges 中提取 pathway/process
        for row in concept_edges:
            if not isinstance(row, dict):
                continue

            gene_raw = row.get("gene_raw") or row.get("gene")
            concept = row.get("concept")
            ctype = row.get("concept_type")

            if not gene_raw or not concept or not ctype:
                continue

            gene_std = gene_mapping.get(normalize_gene(gene_raw), normalize_gene(gene_raw))
            if gene_std not in valid_gene_set:
                continue

            if ctype == "PATHWAY":
                gene_to_pathways[gene_std].add(concept)
            elif ctype == "PROCESS":
                gene_to_processes[gene_std].add(concept)

        return gene_to_diseases, gene_to_pathways, gene_to_processes

    def _save_table(self, rows, path):
        """
        轻量保存表格，避免强依赖 pandas
        """
        if rows is None:
            rows = []

        if len(rows) == 0:
            with open(path, "w", encoding="utf-8") as f:
                f.write("")
            return

        cols = []
        seen = set()
        for row in rows:
            for k in row.keys():
                if k not in seen:
                    cols.append(k)
                    seen.add(k)

        with open(path, "w", encoding="utf-8") as f:
            f.write(",".join(cols) + "\n")
            for row in rows:
                vals = []
                for c in cols:
                    v = row.get(c, "")
                    v = str(v).replace("\n", " ").replace("\r", " ").replace(",", ";")
                    vals.append(v)
                f.write(",".join(vals) + "\n")

    def _fail(self, message, reason):
        result = AgentMessage(
            message_id=message.message_id,
            run_id=message.run_id,
            sender=self.name,
            receiver=message.sender,
            task_type=message.task_type,
            inputs=message.inputs,
            outputs={"error": reason},
            status="failed",
        )
        self.log(f"❌ {reason}")
        return result