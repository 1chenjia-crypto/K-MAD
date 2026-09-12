# workflows/task_resolver.py
# -*- coding: utf-8 -*-

# --- K-MAD release: project-root resolution (added during packaging) -----------
# The original script used an absolute personal path.  Set KMAD_PROJECT_ROOT to the
# directory that holds runs/, gene_list/, resources/ ...; it defaults to the package
# root two levels above this file.  No other line of the original code was changed.
import os as _os
PROJECT_ROOT = _os.environ.get(
    'KMAD_PROJECT_ROOT',
    _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')))
# -------------------------------------------------------------------------------
import os
import re
from datetime import datetime

from schemas.task_schema import UserTaskInput
from schemas.resolved_task_schema import ResolvedTaskInput


def _safe_mkdir(path: str):
    os.makedirs(path, exist_ok=True)
    return path


def _sanitize_name(x: str) -> str:
    x = str(x).strip()
    x = x.replace(" ", "_")
    x = re.sub(r"[^A-Za-z0-9_\-\.]+", "_", x)
    x = re.sub(r"_+", "_", x)
    return x.strip("_")


def infer_task_name(gene_list_path: str, keywords: list) -> str:
    stem = os.path.splitext(os.path.basename(gene_list_path))[0]
    stem = _sanitize_name(stem)

    kw_text = " ".join([str(k).lower() for k in keywords])

    if "cirrhosis" in kw_text and (
        "hcc" in kw_text
        or "hepatocellular carcinoma" in kw_text
        or "liver cancer" in kw_text
    ):
        return f"{stem}_HCC_vs_Cirrhosis"

    if "hcc" in kw_text or "hepatocellular carcinoma" in kw_text:
        return f"{stem}_HCC"

    return stem


def _get_registry():
    try:
        from resources.registry import ResourceRegistry
        return ResourceRegistry()
    except Exception:
        return None


def _resolve_default_literature_db_file(registry):
    candidates = []

    if registry is not None:
        for method_name in [
            "get_default_literature_path",
            "get_literature_db_path",
            "get_literature_path",
        ]:
            if hasattr(registry, method_name):
                try:
                    p = getattr(registry, method_name)()
                    if p:
                        candidates.append(str(p))
                except Exception:
                    pass

    candidates.extend([
        PROJECT_ROOT + "/abstract/Tumor.pubmed.abstract.txt",
        PROJECT_ROOT + "/KMAP/resources/literature_db/Tumor.pubmed.abstract.txt",
    ])

    for p in candidates:
        if os.path.exists(p):
            return p

    raise FileNotFoundError("未能自动解析 literature_db_file")


def _resolve_default_string_db_file(registry):
    candidates = []

    # 优先从 registry 的 key 读取
    if registry is not None:
        for key in ["string_db_file", "string_db_dir", "string_full_db_file", "ppi_full_db_file"]:
            try:
                if key == "string_db_dir":
                    if registry.exists(key):
                        p = os.path.join(registry.get(key), "human_string_all.tsv")
                        candidates.append(p)
                else:
                    if registry.exists(key):
                        candidates.append(registry.get(key))
            except Exception:
                pass

    # 兜底路径
    candidates.extend([
        PROJECT_ROOT + "/KMAP/resources/string_db/human_string_all.tsv",
        PROJECT_ROOT + "/STRING_local/human_string_all.tsv",
    ])

    for p in candidates:
        if p and os.path.exists(p):
            return p

    raise FileNotFoundError(
        "未能自动解析 string_db_file，请把 STRING 全库路径注册到 registry 或默认路径中"
    )

def _resolve_output_root(registry):
    candidates = []

    if registry is not None:
        for method_name in [
            "get_default_output_root",
            "get_output_root",
        ]:
            if hasattr(registry, method_name):
                try:
                    p = getattr(registry, method_name)()
                    if p:
                        candidates.append(str(p))
                except Exception:
                    pass

    candidates.extend([
        PROJECT_ROOT + "/runs",
        PROJECT_ROOT + "/KMAP_runs",
    ])

    for p in candidates:
        try:
            _safe_mkdir(p)
            return p
        except Exception:
            continue

    raise RuntimeError("未能自动创建 output_root")


def resolve_user_task(user_input: UserTaskInput) -> ResolvedTaskInput:
    gene_list_path = str(user_input.gene_list_path).strip()
    if not os.path.exists(gene_list_path):
        raise FileNotFoundError(f"找不到 gene_list_path: {gene_list_path}")

    registry = _get_registry()

    task_name = user_input.task_name or infer_task_name(
        gene_list_path=gene_list_path,
        keywords=user_input.keywords,
    )
    task_name = _sanitize_name(task_name)

    literature_db_file = _resolve_default_literature_db_file(registry)
    string_db_file = _resolve_default_string_db_file(registry)
    output_root = _resolve_output_root(registry)

    timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    output_dir = _safe_mkdir(os.path.join(output_root, task_name, timestamp))

    mode = user_input.mode.lower()

    run_kagent = True
    run_magent = True
    run_eagent = True
    enable_macp = True

    if mode == "fast":
        enable_macp = False
    elif mode == "ablation":
        enable_macp = False

    kagent_output_dir = _safe_mkdir(os.path.join(output_dir, "KAgent_output"))
    magent_output_dir = _safe_mkdir(os.path.join(output_dir, "MAgent_output"))
    eagent_output_dir = _safe_mkdir(os.path.join(output_dir, "EAgent_output"))
    macp_output_dir = _safe_mkdir(os.path.join(output_dir, "MACP_output"))

    return ResolvedTaskInput(
        task_name=task_name,
        gene_list_path=gene_list_path,
        keywords=user_input.keywords,
        mode=mode,
        literature_db_file=literature_db_file,
        string_db_file=string_db_file,
        output_dir=output_dir,
        run_kagent=run_kagent,
        run_magent=run_magent,
        run_eagent=run_eagent,
        enable_macp=enable_macp,
        kagent_output_dir=kagent_output_dir,
        magent_output_dir=magent_output_dir,
        eagent_output_dir=eagent_output_dir,
        macp_output_dir=macp_output_dir,
    )