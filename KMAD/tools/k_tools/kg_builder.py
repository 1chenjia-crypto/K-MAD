# tools/k_tools/kg_builder.py
import spacy
import networkx as nx
from tools.shared.text_utils import normalize_text, normalize_concept, normalize_gene

RELATION_TRIGGERS = {
    'regulates', 'inhibits', 'activates', 'binds', 'interacts', 'phosphorylates',
    'upregulates', 'downregulates', 'induces', 'suppresses', 'promotes', 'blocks',
    'associate', 'associated', 'correlate', 'correlated', 'interact'
}


def build_heterogeneous_kg(abstracts, pmids, abstracts_entities, gene_mapping, valid_genes, gene_concept_edges=None):
    nlp_sent = spacy.blank("en")
    nlp_sent.add_pipe("sentencizer")

    KG = nx.MultiDiGraph()
    relations = []
    valid_gene_set = set(valid_genes)

    for idx, abstract in enumerate(abstracts):
        entities = abstracts_entities[idx]
        doc = nlp_sent(abstract)

        normalized_entities = []

        for ent_text, ent_label, start, end in entities:
            node_name = ent_text
            node_type = ent_label

            if ent_label == "GENE_OR_GENE_PRODUCT":
                mapped = gene_mapping.get(normalize_gene(ent_text))
                if mapped and mapped in valid_gene_set:
                    node_name = mapped
                    node_type = "GENE"
                else:
                    continue
            elif ent_label == "DISEASE":
                node_name = normalize_concept(ent_text)
                node_type = "DISEASE"
            elif ent_label in {"PATHWAY", "PROCESS"}:
                node_type = ent_label
            elif ent_label in {"CELL", "TISSUE", "ORGAN"}:
                node_name = normalize_concept(ent_text)
                node_type = ent_label
            else:
                continue

            KG.add_node(node_name, node_type=node_type)
            normalized_entities.append((node_name, node_type, start, end))

        for sent in doc.sents:
            sent_text = normalize_text(sent.text)
            sent_text_norm = normalize_concept(sent_text)
            sent_start, sent_end = sent.start_char, sent.end_char

            sent_entities = []
            for node_name, node_type, st, ed in normalized_entities:
                if st == -1 and ed == -1:
                    if node_type in {"PATHWAY", "PROCESS"}:
                        if normalize_concept(node_name) in sent_text_norm:
                            sent_entities.append((node_name, node_type, st, ed))
                else:
                    if st >= sent_start and ed <= sent_end:
                        sent_entities.append((node_name, node_type, st, ed))

            if len(sent_entities) < 2:
                continue

            for i, ent1 in enumerate(sent_entities):
                for j, ent2 in enumerate(sent_entities):
                    if i == j:
                        continue

                    n1, t1, s1, e1_end = ent1
                    n2, t2, s2, e2_end = ent2

                    if t1 == "GENE" and t2 in {"DISEASE", "PATHWAY", "PROCESS", "CELL", "TISSUE", "ORGAN"}:
                        KG.add_edge(n1, n2, relation="associated_with", pmid=pmids[idx], sentence=sent_text)

                    if t1 == "GENE" and t2 == "GENE" and s1 != -1 and s2 != -1:
                        start = min(e1_end, s2)
                        end = max(s1, e2_end)
                        between_text = sent_text[max(0, start - sent_start):max(0, end - sent_start)].lower()

                        hit_rel = None
                        for trig in RELATION_TRIGGERS:
                            if trig in between_text:
                                hit_rel = trig
                                break

                        if hit_rel:
                            KG.add_edge(n1, n2, relation=hit_rel, pmid=pmids[idx], sentence=sent_text)
                            relations.append((n1, hit_rel, n2, pmids[idx], sent_text))

    return KG, relations