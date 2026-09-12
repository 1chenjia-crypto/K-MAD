# tools/k_tools/literature_retrieval_tools.py
import os
import re
from tools.shared.text_utils import normalize_text


def keyword_hit(text: str, keywords):
    text_low = normalize_text(text).lower()
    for kw in keywords:
        if normalize_text(kw).lower() in text_low:
            return True
    return False


def build_candidate_literature_db(
    literature_db_file: str,
    keywords,
    output_file: str,
    match_fields=("TITLE", "ABSTRACT"),
    max_docs=None,
):
    """
    从超大本地肿瘤文献库中筛选候选文献，输出为 candidate_abstracts.txt
    """
    if not os.path.exists(literature_db_file):
        raise FileNotFoundError(f"文献库不存在: {literature_db_file}")

    kept = 0
    total = 0

    with open(literature_db_file, "r", encoding="utf-8", errors="ignore") as fin, \
         open(output_file, "w", encoding="utf-8") as fout:

        for line in fin:
            total += 1
            raw = line.strip()
            if not raw:
                continue

            # 简单抽取 title / abstract
            title_match = re.search(r"###\s*TITLE:\s*(.*?)\s*###\s*ABSTRACT:", raw)
            abs_match = re.search(r"###\s*ABSTRACT:\s*(.*)$", raw)

            title = title_match.group(1).strip() if title_match else ""
            abstract = abs_match.group(1).strip() if abs_match else ""

            target_text = " ".join([title, abstract])

            if keyword_hit(target_text, keywords):
                fout.write(raw + "\n")
                kept += 1

                if max_docs is not None and kept >= max_docs:
                    break

    return {
        "total_docs": total,
        "kept_docs": kept,
        "output_file": output_file,
    }