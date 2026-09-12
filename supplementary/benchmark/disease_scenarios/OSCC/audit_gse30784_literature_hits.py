#!/usr/bin/env python3
# --- K-MAD release: project-root resolution (added during packaging) -----------
import os as _os
PROJECT_ROOT = _os.environ.get(
    'KMAD_PROJECT_ROOT',
    _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')))
# -------------------------------------------------------------------------------
import csv
import json
import os
import re
from pathlib import Path

KEYWORDS = [
    "oral epithelial dysplasia",
    "oral squamous cell carcinoma",
    "oral epithelial dysplasia to oral squamous cell carcinoma progression",
]
LITERATURE_DB = Path(PROJECT_ROOT + "/KMAP_multiagent/resources/literature_db/Tumor.pubmed.abstract.txt")
OUT_DIR = Path(PROJECT_ROOT + "/multi-disease/OSCC/literature_audit_fdr005")
WS_RE = re.compile(r"\s+")
TITLE_ABS_RE = re.compile(r"###\s*TITLE:\s*(.*?)\s*###\s*ABSTRACT:\s*(.*)$")


def normalize_text_fast(x: str) -> str:
    return WS_RE.sub(" ", str(x).replace("\n", " ").replace("\t", " ")).strip().lower()


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    if not LITERATURE_DB.exists():
        raise FileNotFoundError(LITERATURE_DB)

    normalized_keywords = {kw: normalize_text_fast(kw) for kw in KEYWORDS}
    keyword_hits = {kw: 0 for kw in KEYWORDS}
    union_hits = 0
    total_docs = 0
    nonempty_docs = 0

    with LITERATURE_DB.open("r", encoding="utf-8", errors="ignore") as fin:
        for line in fin:
            total_docs += 1
            raw = line.strip()
            if not raw:
                continue
            nonempty_docs += 1
            match = TITLE_ABS_RE.search(raw)
            target = f"{match.group(1)} {match.group(2)}" if match else raw
            text_low = normalize_text_fast(target)
            hit_any = False
            for kw, kw_low in normalized_keywords.items():
                if kw_low in text_low:
                    keyword_hits[kw] += 1
                    hit_any = True
            if hit_any:
                union_hits += 1

    with (OUT_DIR / "keyword_hit_counts.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["keyword", "hit_abstracts"], delimiter="\t", lineterminator="\n")
        w.writeheader()
        for kw in KEYWORDS:
            w.writerow({"keyword": kw, "hit_abstracts": keyword_hits[kw]})

    cap = int(os.environ.get("KAGENT_MAX_DOCS", "50000"))
    summary = {
        "literature_db_file": str(LITERATURE_DB),
        "total_lines_scanned": total_docs,
        "nonempty_abstract_records": nonempty_docs,
        "keywords": KEYWORDS,
        "per_keyword_hits": keyword_hits,
        "union_unique_candidate_abstracts_no_cap": union_hits,
        "frozen_KAGENT_MAX_DOCS": cap,
        "would_cap_apply": union_hits > cap,
        "expected_actual_abstracts_processed_by_KAgent": min(union_hits, cap),
        "selection_rule": "same title+abstract normalized substring keyword hit as KMAP_multiagent/tools/k_tools/literature_retrieval_tools.py; audit scans full local literature DB without early stop",
    }
    with (OUT_DIR / "literature_audit_summary.json").open("w") as f:
        json.dump(summary, f, indent=2, ensure_ascii=False, sort_keys=True)
    print(json.dumps(summary, indent=2, ensure_ascii=False, sort_keys=True))


if __name__ == "__main__":
    main()
