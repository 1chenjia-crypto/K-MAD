# tools/k_tools/concept_tools.py
import os
import re
import json
from tools.shared.text_utils import normalize_text, normalize_concept


def load_term_list(path):
    if not os.path.exists(path):
        raise FileNotFoundError(f"term list not found: {path}")
    terms = []
    with open(path, "r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            x = line.strip()
            if x:
                terms.append(normalize_text(x))
    return sorted(set(terms))


def load_synonym_map(path):
    if path is None:
        return {}
    if not os.path.exists(path):
        raise FileNotFoundError(f"concept synonym map not found: {path}")

    with open(path, "r", encoding="utf-8") as f:
        syn = json.load(f)

    syn_norm = {}
    for k, v in syn.items():
        kk = normalize_concept(k)
        vv = normalize_text(v)
        if kk and vv:
            syn_norm[kk] = vv
    return syn_norm


def build_canonical_lookup(pathway_terms, process_terms):
    lookup = {}
    for x in pathway_terms + process_terms:
        lookup[normalize_concept(x)] = x
    return lookup


def compile_concept_patterns(terms, synonym_map=None):
    synonym_map = synonym_map or {}
    compiled = []
    seen = set()
    term_set = set(terms)

    for term in terms:
        surface = normalize_concept(term)
        if not surface or surface in seen:
            continue
        pat = re.compile(r"\b" + re.escape(surface) + r"\b", flags=re.IGNORECASE)
        compiled.append((surface, term, pat))
        seen.add(surface)

    for syn_key, canonical in synonym_map.items():
        if canonical not in term_set:
            continue
        surface = normalize_concept(syn_key)
        if not surface or surface in seen:
            continue
        pat = re.compile(r"\b" + re.escape(surface) + r"\b", flags=re.IGNORECASE)
        compiled.append((surface, canonical, pat))
        seen.add(surface)

    return compiled


def extract_dictionary_terms(text, compiled_patterns):
    text_norm = normalize_concept(text)
    found = set()
    for _, canonical, pat in compiled_patterns:
        if pat.search(text_norm):
            found.add(canonical)
    return found