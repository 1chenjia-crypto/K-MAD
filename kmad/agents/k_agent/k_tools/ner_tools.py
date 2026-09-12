# tools/k_tools/ner_tools.py
# -*- coding: utf-8 -*-

from collections import defaultdict, Counter

from tools.shared.text_utils import normalize_text, normalize_gene
from tools.k_tools.concept_tools import extract_dictionary_terms
from tools.k_tools.ner_checkpoint_tools import (
    ner_checkpoint_exists,
    load_ner_checkpoint,
    save_ner_checkpoint,
)

KEEP_LABELS = {"GENE_OR_GENE_PRODUCT", "DISEASE", "CELL", "TISSUE", "ORGAN"}


def run_ner_on_abstracts(
    abstracts,
    pmids,
    pw_patterns,
    pr_patterns,
    nlp_ner,
    checkpoint_dir=None,
    save_every=500,
):
    """
    对候选摘要做 NER + pathway/process 词典匹配
    支持 partial checkpoint 续跑

    返回：
        abstracts_entities
        raw_gene_to_papers
        gene_concept_edges
        pathway_match_counter
        process_match_counter
    """
    total_abstracts = len(abstracts)

    # ---------------------------
    # 1) 尝试从 checkpoint 恢复
    # ---------------------------
    if checkpoint_dir and ner_checkpoint_exists(checkpoint_dir, require_complete=False):
        (
            abstracts_entities,
            raw_gene_to_papers,
            gene_concept_edges,
            pathway_match_counter,
            process_match_counter,
            meta,
        ) = load_ner_checkpoint(checkpoint_dir)

        last_idx = meta.get("last_idx", -1)
        start_idx = last_idx + 1

        print(
            f"[run_ner_on_abstracts] detected checkpoint | "
            f"processed_count={meta.get('processed_count', 0)}/{total_abstracts} | "
            f"is_complete={meta.get('is_complete', False)}"
        )

        if meta.get("is_complete", False):
            print("[run_ner_on_abstracts] full checkpoint already complete, reuse directly")
            return (
                abstracts_entities,
                raw_gene_to_papers,
                gene_concept_edges,
                pathway_match_counter,
                process_match_counter,
            )

        print(f"[run_ner_on_abstracts] resume from idx={start_idx}")
    else:
        abstracts_entities = []
        raw_gene_to_papers = defaultdict(set)
        pathway_match_counter = Counter()
        process_match_counter = Counter()
        gene_concept_edges = []
        start_idx = 0

        print("[run_ner_on_abstracts] no checkpoint found, start from scratch")

    # ---------------------------
    # 2) 基本参数
    # ---------------------------
    ner_batch_size = 8
    ner_n_process = 1

    print(f"[run_ner_on_abstracts] total_abstracts={total_abstracts}")
    print(f"[run_ner_on_abstracts] start_idx={start_idx}")
    print(f"[run_ner_on_abstracts] ner_batch_size={ner_batch_size}, ner_n_process={ner_n_process}")
    print(f"[run_ner_on_abstracts] save_every={save_every}")

    if start_idx >= total_abstracts:
        print("[run_ner_on_abstracts] all abstracts already processed")
        return (
            abstracts_entities,
            raw_gene_to_papers,
            gene_concept_edges,
            pathway_match_counter,
            process_match_counter,
        )

    remaining_abstracts = abstracts[start_idx:]

    # ---------------------------
    # 3) 只处理剩余部分
    # ---------------------------
    with nlp_ner.select_pipes(enable=["ner"]):
        for idx, doc in enumerate(
            nlp_ner.pipe(
                remaining_abstracts,
                batch_size=ner_batch_size,
                n_process=ner_n_process
            ),
            start=start_idx
        ):
            abstract = abstracts[idx]
            entities = []

            # 1) NER 实体
            for ent in doc.ents:
                if ent.label_ in KEEP_LABELS:
                    ent_text = normalize_text(ent.text)
                    entities.append((ent_text, ent.label_, ent.start_char, ent.end_char))

                    if ent.label_ == "GENE_OR_GENE_PRODUCT":
                        raw_gene_to_papers[normalize_gene(ent_text)].add(idx)

            # 2) pathway / process 词典匹配
            found_pathways = extract_dictionary_terms(abstract, pw_patterns)
            found_processes = extract_dictionary_terms(abstract, pr_patterns)

            for p in found_pathways:
                entities.append((p, "PATHWAY", -1, -1))
                pathway_match_counter[p] += 1

            for p in found_processes:
                entities.append((p, "PROCESS", -1, -1))
                process_match_counter[p] += 1

            # 3) 粗粒度 gene-concept 关联
            gene_mentions = [e[0] for e in entities if e[1] == "GENE_OR_GENE_PRODUCT"]
            for g in gene_mentions:
                for p in found_pathways:
                    gene_concept_edges.append((g, p, "PATHWAY", pmids[idx]))
                for p in found_processes:
                    gene_concept_edges.append((g, p, "PROCESS", pmids[idx]))

            abstracts_entities.append(entities)

            # 进度打印
            if (idx + 1) % 10 == 0 or (idx + 1) == total_abstracts:
                print(
                    f"[run_ner_on_abstracts] processed {idx + 1}/{total_abstracts} "
                    f"| raw_genes={len(raw_gene_to_papers)} "
                    f"| pathways={len(pathway_match_counter)} "
                    f"| processes={len(process_match_counter)}"
                )

            # partial checkpoint
            if checkpoint_dir and ((idx + 1) % save_every == 0):
                save_ner_checkpoint(
                    checkpoint_dir=checkpoint_dir,
                    abstracts_entities=abstracts_entities,
                    raw_gene_to_papers=raw_gene_to_papers,
                    gene_concept_edges=gene_concept_edges,
                    pathway_match_counter=pathway_match_counter,
                    process_match_counter=process_match_counter,
                    last_idx=idx,
                    total_abstracts=total_abstracts,
                    is_complete=False,
                )
                print(f"[run_ner_on_abstracts] ✓ saved partial checkpoint: {idx + 1}/{total_abstracts}")

    # ---------------------------
    # 4) 全部完成后保存 final checkpoint
    # ---------------------------
    if checkpoint_dir:
        save_ner_checkpoint(
            checkpoint_dir=checkpoint_dir,
            abstracts_entities=abstracts_entities,
            raw_gene_to_papers=raw_gene_to_papers,
            gene_concept_edges=gene_concept_edges,
            pathway_match_counter=pathway_match_counter,
            process_match_counter=process_match_counter,
            last_idx=total_abstracts - 1,
            total_abstracts=total_abstracts,
            is_complete=True,
        )
        print(f"[run_ner_on_abstracts] ✓ saved final checkpoint: {total_abstracts}/{total_abstracts}")

    print("[run_ner_on_abstracts] done")
    return abstracts_entities, raw_gene_to_papers, gene_concept_edges, pathway_match_counter, process_match_counter