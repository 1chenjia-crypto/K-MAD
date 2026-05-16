# tools/shared/text_utils.py
import re


def normalize_text(x):
    if x is None:
        return ""
    return re.sub(r"\s+", " ", str(x).replace("\n", " ").replace("\t", " ")).strip()


def normalize_gene(x):
    if x is None:
        return ""
    return str(x).strip().upper()


def clean_gene_name(x):
    """
    兼容旧代码，等价于 normalize_gene
    """
    return normalize_gene(x)


def normalize_concept(x):
    x = normalize_text(x).lower()
    x = x.replace("–", "-").replace("—", "-")
    x = x.replace("tgfβ", "tgf-beta")
    x = x.replace("nf-κb", "nf-kb")
    x = x.replace("nfκb", "nfkb")
    x = x.replace("pi3k/akt", "pi3k-akt")
    x = x.replace("jak/stat", "jak-stat")
    x = re.sub(r"\s+", " ", x).strip()
    return x