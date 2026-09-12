from __future__ import annotations

import json
from pathlib import Path
from typing import Dict, Any

from resources.resource_config import RESOURCE_CONFIG


class ResourceRegistry:
    """
    统一管理 KMAP 项目资源路径的注册器。
    """

    def __init__(self, config: Dict[str, Any] | None = None) -> None:
        self.config = config or RESOURCE_CONFIG

    def get(self, key: str) -> str:
        """
        返回某个资源的字符串路径，并检查是否存在。
        """
        if key not in self.config:
            raise KeyError(f"Resource key not found: {key}")

        path = Path(self.config[key])

        if not path.exists():
            raise FileNotFoundError(f"Resource path not found for key '{key}': {path}")

        return str(path)

    def get_path(self, key: str) -> Path:
        """
        返回 Path 对象形式的资源路径，并检查是否存在。
        """
        if key not in self.config:
            raise KeyError(f"Resource key not found: {key}")

        path = Path(self.config[key])

        if not path.exists():
            raise FileNotFoundError(f"Resource path not found for key '{key}': {path}")

        return path

    def optional(self, key: str) -> str | None:
        """
        返回某个资源路径；如果不存在则返回 None。
        适合示例文件、可选模型等。
        """
        if key not in self.config:
            return None

        path = Path(self.config[key])
        return str(path) if path.exists() else None

    def exists(self, key: str) -> bool:
        """
        判断某个资源是否存在。
        """
        if key not in self.config:
            return False
        return Path(self.config[key]).exists()

    def list_all(self) -> Dict[str, str]:
        """
        列出当前 registry 中定义的所有资源。
        """
        return {k: str(v) for k, v in self.config.items()}

    def validate_required(self, keys: list[str]) -> None:
        """
        校验一组必须存在的资源。
        """
        missing = []
        for key in keys:
            if key not in self.config or not Path(self.config[key]).exists():
                missing.append(key)

        if missing:
            raise FileNotFoundError(f"Missing required resources: {missing}")

    # =========================================================
    # 新增：本地富集资源相关方法
    # =========================================================

    def get_enrichment_manifest(self) -> dict:
        """
        读取 enrichment_manifest.json
        """
        meta_key = "enrichment_meta_file"
        meta_path = self.get_path(meta_key)

        with open(meta_path, "r", encoding="utf-8") as f:
            return json.load(f)

    def get_gmt_path(self, gene_set_name: str) -> Path:
        """
        根据富集库名称返回 GMT 文件路径。
        优先从 enrichment_manifest.json 里查映射；
        如果没写映射，则退回 enrichment_db_dir/<gene_set_name>.gmt
        """
        manifest = self.get_enrichment_manifest()
        enrichment_db_dir = self.get_path("enrichment_db_dir")

        rel = manifest.get("gmt_sets", {}).get(gene_set_name)
        if rel:
            gmt_path = enrichment_db_dir / rel
        else:
            gmt_path = enrichment_db_dir / f"{gene_set_name}.gmt"

        if not gmt_path.exists():
            raise FileNotFoundError(f"GMT file not found for gene set '{gene_set_name}': {gmt_path}")

        return gmt_path

    def get_available_enrichment_sets(self) -> Dict[str, str]:
        """
        返回 manifest 中登记的可用富集库
        """
        manifest = self.get_enrichment_manifest()
        return manifest.get("gmt_sets", {})