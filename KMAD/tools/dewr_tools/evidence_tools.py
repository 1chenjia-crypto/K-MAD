# tools/dewr_tools/evidence_tools.py
# -*- coding: utf-8 -*-

import json


def build_edge_evidence(dewr_edges, gene_sentences, all_sentences, sentence_pmids):
    edge_evidence = {}
    for _, row in dewr_edges.iterrows():
        g1, g2 = row["gene1"], row["gene2"]
        key = f"{g1}|{g2}"

        idx1 = set(gene_sentences.get(g1, []))
        idx2 = set(gene_sentences.get(g2, []))
        shared_idx = list(idx1 & idx2)

        shared_sents = []
        shared_pmids = []

        for sid in shared_idx[:5]:
            if sid < len(all_sentences):
                shared_sents.append(all_sentences[sid])
            if sid < len(sentence_pmids):
                shared_pmids.append(sentence_pmids[sid])

        edge_evidence[key] = {
            "gene1": g1,
            "gene2": g2,
            "n_shared_sentences": len(shared_idx),
            "supporting_pmids": list(dict.fromkeys(shared_pmids)),
            "supporting_sentences": shared_sents,
        }

    return edge_evidence