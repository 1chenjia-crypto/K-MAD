#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
Public-resource download skeleton for K-MAD.

This script is intentionally conservative. It does not hard-code downloads for
resources that may have licensing, registration, or redistribution limits.

What it can do now:
  - create the expected directory layout
  - print guidance for public resources that users can fetch themselves

What you can customize later:
  - add project-approved URLs
  - add checksum validation
  - add optional Hugging Face model pulls
"""

from __future__ import annotations

import argparse
from pathlib import Path


def main() -> None:
    parser = argparse.ArgumentParser(description="K-MAD public resource download skeleton.")
    parser.add_argument("--root", default="KMAD", help="Path to the KMAD project root.")
    args = parser.parse_args()

    root = Path(args.root).resolve()
    resources = root / "resources"

    for rel in [
        "literature_db",
        "string_db",
        "mygene_local",
        "models/biobert-model",
    ]:
        (resources / rel).mkdir(parents=True, exist_ok=True)

    print("K-MAD public resource skeleton")
    print(f"- project root: {root}")
    print("- enrichment gene sets are already included in this public repository")
    print("- concept dictionaries are already included in this public repository")
    print("- please add your local literature corpus to resources/literature_db/")
    print("- please add the STRING human PPI background to resources/string_db/")
    print("- please add your gene alias mapping pickle to resources/mygene_local/")
    print("- please add a BioBERT-compatible checkpoint to resources/models/biobert-model/")
    print("- if you later decide to automate these downloads, add URLs only for resources you are allowed to redistribute")


if __name__ == "__main__":
    main()
