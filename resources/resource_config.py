from __future__ import annotations

from pathlib import Path


# KMAP 项目根目录
PROJECT_ROOT = Path(__file__).resolve().parent.parent

# resources 目录
RESOURCES_ROOT = PROJECT_ROOT / "resources"

# 各类资源目录
CONCEPT_DB_DIR = RESOURCES_ROOT / "concept_db"
MYGENE_LOCAL_DIR = RESOURCES_ROOT / "mygene_local"
MODELS_DIR = RESOURCES_ROOT / "models"
METADATA_DIR = RESOURCES_ROOT / "metadata"
LITERATURE_DB_DIR = RESOURCES_ROOT / "literature_db"
STRING_DB_DIR = RESOURCES_ROOT / "string_db"

# 可选示例目录
EXAMPLES_DIR = RESOURCES_ROOT / "examples"

# 富集资源目录
ENRICHMENT_DB_DIR = RESOURCES_ROOT / "enrichment_db"
ENRICHMENT_META_FILE = ENRICHMENT_DB_DIR / "enrichment_manifest.json"


RESOURCE_CONFIG = {
    # ===== 概念库 =====
    "concept_db_dir": CONCEPT_DB_DIR,
    "pathway_terms_file": CONCEPT_DB_DIR / "pathway_terms.txt",
    "process_terms_file": CONCEPT_DB_DIR / "process_terms.txt",
    "concept_synonym_file": CONCEPT_DB_DIR / "concept_synonym_map.json",

    # ===== 基因别名字典 =====
    "mygene_local_dir": MYGENE_LOCAL_DIR,
    "alias_map_file": MYGENE_LOCAL_DIR / "gene_alias_map.json.gz",

    # ===== 本地模型 =====
    "models_dir": MODELS_DIR,
    "biobert_model_path": MODELS_DIR / "biobert-model",

    # ===== 文献库 =====
    "literature_db_dir": LITERATURE_DB_DIR,
    "literature_db_file": LITERATURE_DB_DIR / "Tumor.pubmed.abstract.txt",

    # ===== STRING 全库 =====
    "string_db_dir": STRING_DB_DIR,
    "string_db_file": STRING_DB_DIR / "human_string_all.tsv",

    # ===== 示例输入（可选） =====
    "examples_dir": EXAMPLES_DIR,
    "sample_abstract_file": EXAMPLES_DIR / "sample_abstracts.txt",
    "sample_ppi_file": EXAMPLES_DIR / "sample_ppi.tsv",

    # ===== 资源元数据 =====
    "metadata_dir": METADATA_DIR,
    "resource_versions_file": METADATA_DIR / "resource_versions.json",

    # ===== 本地富集资源 =====
    "enrichment_db_dir": ENRICHMENT_DB_DIR,
    "enrichment_meta_file": ENRICHMENT_META_FILE,
    "go_bp_gmt": ENRICHMENT_DB_DIR / "GO_Biological_Process_2023.gmt",
    "kegg_gmt": ENRICHMENT_DB_DIR / "KEGG_2021_Human.gmt",
    "reactome_gmt": ENRICHMENT_DB_DIR / "Reactome_2022.gmt",
}