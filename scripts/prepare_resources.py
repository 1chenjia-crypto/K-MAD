#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
Prepare the public K-MAD resource layout.

This script does not redistribute private or large project resources.
Instead, it:
  1. creates the expected directory structure
  2. validates which required local files are still missing
  3. optionally copies user-supplied local files into place

Example:
  python scripts/prepare_resources.py --root ./KMAD
  python scripts/prepare_resources.py --root ./KMAD --string-file /path/to/human_string_all.tsv
"""

from __future__ import annotations

import argparse
import shutil
from pathlib import Path


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Prepare local K-MAD resources.")
    parser.add_argument("--root", default="KMAD", help="Path to the KMAD project root.")
    parser.add_argument("--literature-file", default=None, help="Local literature corpus file.")
    parser.add_argument("--string-file", default=None, help="Local STRING background file.")
    parser.add_argument("--alias-map-file", default=None, help="Local gene alias mapping pickle.")
    parser.add_argument("--biobert-dir", default=None, help="Local BioBERT model directory.")
    return parser


def ensure_dirs(resources_root: Path) -> dict[str, Path]:
    targets = {
        "literature_dir": resources_root / "literature_db",
        "string_dir": resources_root / "string_db",
        "alias_dir": resources_root / "mygene_local",
        "models_dir": resources_root / "models" / "biobert-model",
    }
    for path in targets.values():
        path.mkdir(parents=True, exist_ok=True)
    return targets


def copy_if_provided(src: str | None, dst: Path) -> str:
    if not src:
        return "not_provided"
    src_path = Path(src).expanduser().resolve()
    if not src_path.exists():
        return f"missing_source:{src_path}"
    if src_path.is_dir():
        if dst.exists():
            shutil.rmtree(dst)
        shutil.copytree(src_path, dst)
    else:
        shutil.copy2(src_path, dst)
    return f"copied:{src_path}"


def main() -> None:
    args = build_parser().parse_args()
    root = Path(args.root).resolve()
    resources_root = root / "resources"
    targets = ensure_dirs(resources_root)

    report = {
        "project_root": str(root),
        "resources_root": str(resources_root),
        "actions": {
            "literature": copy_if_provided(
                args.literature_file,
                targets["literature_dir"] / "Tumor.pubmed.abstract.txt",
            ),
            "string": copy_if_provided(
                args.string_file,
                targets["string_dir"] / "human_string_all.tsv",
            ),
            "alias_map": copy_if_provided(
                args.alias_map_file,
                targets["alias_dir"] / "gene_alias_map.pkl",
            ),
            "biobert": copy_if_provided(
                args.biobert_dir,
                targets["models_dir"],
            ),
        },
    }

    expected = {
        "literature": targets["literature_dir"] / "Tumor.pubmed.abstract.txt",
        "string": targets["string_dir"] / "human_string_all.tsv",
        "alias_map": targets["alias_dir"] / "gene_alias_map.pkl",
        "biobert_config": targets["models_dir"] / "config.json",
        "biobert_vocab": targets["models_dir"] / "vocab.txt",
    }
    report["exists"] = {k: v.exists() for k, v in expected.items()}

    print("K-MAD resource preparation summary")
    for key, value in report["actions"].items():
        print(f"- {key}: {value}")
    for key, exists in report["exists"].items():
        print(f"- check:{key}={exists}")


if __name__ == "__main__":
    main()
