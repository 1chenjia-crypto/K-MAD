# tools/k_tools/gene_tools.py
# -*- coding: utf-8 -*-

import re
import random
from collections import defaultdict

import spacy

from tools.shared.io_utils import load_pickle
from tools.shared.text_utils import normalize_gene, normalize_text


def _load_alias_map(path):
    """Load the alias -> standard-symbol map.

    The distributed map is gzipped JSON rather than a pickle: unpickling executes
    arbitrary code, which is not an acceptable property for a file a public
    repository asks users to load.  Pickles are still accepted so existing local
    resource packs keep working.
    """
    import gzip, json, os
    if path.endswith(".json.gz"):
        with gzip.open(path, "rt", encoding="utf-8") as f:
            return json.load(f)
    if path.endswith(".json"):
        with open(path, encoding="utf-8") as f:
            return json.load(f)
    if path.endswith((".pkl", ".pickle")):
        return load_pickle(path)
    # no extension given: prefer the safe formats if either exists
    for ext in (".json.gz", ".json"):
        if os.path.exists(path + ext):
            return _load_alias_map(path + ext)
    return load_pickle(path)

def standardize_genes(raw_gene_to_papers, alias_map_file, ppi_genes=None):
    """
    输入：
        raw_gene_to_papers: dict[raw_gene] -> set(paper_idx)
        alias_map_file: pickle, alias -> standard symbol
        ppi_genes: set[str] or None

    返回：
        gene_mapping: dict[raw_gene_norm] -> std_gene
        std_gene_to_papers: dict[std_gene] -> set(paper_idx)
        valid_genes: List[str]
        std_gene_to_raw_mentions: dict[std_gene] -> set(raw_gene_mentions)
    """
    alias_to_symbol = _load_alias_map(alias_map_file)

    gene_mapping = {}
    std_gene_to_papers = defaultdict(set)
    std_gene_to_raw_mentions = defaultdict(set)

    for raw_gene in raw_gene_to_papers.keys():
        raw_norm = normalize_gene(raw_gene)
        std = alias_to_symbol.get(raw_norm)

        # 兼容：alias map 没命中时，允许 raw_norm 自身直接作为候选
        if std is None:
            std = raw_norm

        std = normalize_gene(std)
        gene_mapping[raw_norm] = std
        std_gene_to_papers[std].update(raw_gene_to_papers[raw_gene])
        std_gene_to_raw_mentions[std].add(raw_gene)

    if ppi_genes is not None:
        valid_genes = sorted(set(std_gene_to_papers.keys()) & set(ppi_genes))
    else:
        valid_genes = sorted(std_gene_to_papers.keys())

    std_gene_to_papers = {g: std_gene_to_papers[g] for g in valid_genes}
    std_gene_to_raw_mentions = {
        g: std_gene_to_raw_mentions[g] for g in valid_genes
    }

    return gene_mapping, std_gene_to_papers, valid_genes, std_gene_to_raw_mentions


def _safe_gene_pattern(text: str):
    """
    为 gene mention 构造更稳健的 regex。
    对常见符号做转义，并允许大小写不敏感匹配。
    """
    return re.compile(r"\b" + re.escape(str(text)) + r"\b", flags=re.IGNORECASE)


def build_sentence_index(
    abstracts,
    pmids,
    std_gene_to_papers,
    valid_genes,
    std_gene_to_raw_mentions=None,
    sentence_cap_per_gene=20,
    random_seed=42,
    min_sentences_for_gene=1,
    use_abstract_fallback=True,
    abstract_fallback_cap=3,
):
    """
    coverage 更高版句子索引构建：

    1. 先切分句子
    2. 对每个标准基因，同时用：
       - 标准 symbol
       - 原始 mention 集合
       去匹配句子
    3. 如果句子一个都没有，且 use_abstract_fallback=True，
       就从该基因出现过的摘要中抽若干句子作为 fallback

    返回：
        all_sentences
        sentence_to_paper
        sentence_pmids
        gene_sentences
    """
    random.seed(random_seed)

    nlp_sent = spacy.blank("en")
    nlp_sent.add_pipe("sentencizer")

    all_sentences = []
    sentence_to_paper = []
    sentence_pmids = []
    paper_to_sentence_idxs = defaultdict(list)

    # ---------------------------------------
    # Step 1: 切句
    # ---------------------------------------
    for idx, abstract in enumerate(abstracts):
        doc = nlp_sent(abstract)
        for sent in doc.sents:
            sent_text = normalize_text(sent.text)
            if sent_text:
                sidx = len(all_sentences)
                all_sentences.append(sent_text)
                sentence_to_paper.append(idx)
                sentence_pmids.append(pmids[idx])
                paper_to_sentence_idxs[idx].append(sidx)

    gene_sentences = defaultdict(list)
    valid_gene_set = set(valid_genes)

    if std_gene_to_raw_mentions is None:
        std_gene_to_raw_mentions = {g: {g} for g in valid_genes}

    # ---------------------------------------
    # Step 2: 构建 gene -> mention patterns
    # ---------------------------------------
    gene_patterns = {}
    for gene in valid_gene_set:
        mentions = set(std_gene_to_raw_mentions.get(gene, set()))
        mentions.add(gene)  # 标准 symbol 也加入
        pats = []
        for m in mentions:
            m = str(m).strip()
            if not m:
                continue
            try:
                pats.append(_safe_gene_pattern(m))
            except Exception:
                continue
        gene_patterns[gene] = pats

    # ---------------------------------------
    # Step 3: 句子级匹配
    # ---------------------------------------
    for gene in valid_gene_set:
        paper_ids = set(std_gene_to_papers.get(gene, set()))
        pats = gene_patterns.get(gene, [])

        matched_sent_idxs = []
        for sidx, (sent, pid) in enumerate(zip(all_sentences, sentence_to_paper)):
            if pid not in paper_ids:
                continue

            hit = False
            for pat in pats:
                if pat.search(sent):
                    hit = True
                    break

            if hit:
                matched_sent_idxs.append(sidx)

        # -----------------------------------
        # Step 4: 摘要级 fallback
        # -----------------------------------
        if len(matched_sent_idxs) < min_sentences_for_gene and use_abstract_fallback:
            fallback_idxs = []
            for pid in paper_ids:
                fallback_idxs.extend(paper_to_sentence_idxs.get(pid, []))

            # 去重
            fallback_idxs = list(dict.fromkeys(fallback_idxs))

            if len(fallback_idxs) > abstract_fallback_cap:
                fallback_idxs = random.sample(fallback_idxs, abstract_fallback_cap)

            matched_sent_idxs = list(dict.fromkeys(matched_sent_idxs + fallback_idxs))

        # -----------------------------------
        # Step 5: 上限裁剪
        # -----------------------------------
        if len(matched_sent_idxs) > sentence_cap_per_gene:
            matched_sent_idxs = random.sample(matched_sent_idxs, sentence_cap_per_gene)

        if len(matched_sent_idxs) >= min_sentences_for_gene:
            gene_sentences[gene] = matched_sent_idxs

    return all_sentences, sentence_to_paper, sentence_pmids, dict(gene_sentences)