#!/usr/bin/env python3
"""Export a GitHub-ready copy of the K-MAD repository.

This script creates a clean public-release folder without modifying the
current local workspace. It is intended for preparing a clean pushable copy
while keeping bundled public resources and removing transient run artifacts.
"""

from __future__ import annotations

import argparse
import shutil
from pathlib import Path


EXCLUDED_DIR_NAMES = {
    ".git",
    ".idea",
    ".vscode",
    "__pycache__",
    "runs",
}

EXCLUDED_FILE_SUFFIXES = {
    ".pyc",
    ".pyo",
    ".pyd",
    ".log",
    ".tmp",
}

PRUNED_TOP_LEVEL_DIRS = [
    Path("KMAD/outputs"),
]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Create a GitHub-ready public copy of this repository."
    )
    parser.add_argument(
        "--source",
        default=".",
        help="Source repository root. Defaults to the current directory.",
    )
    parser.add_argument(
        "--dest",
        required=True,
        help="Destination directory for the cleaned export.",
    )
    parser.add_argument(
        "--force",
        action="store_true",
        help="Overwrite the destination directory if it already exists.",
    )
    return parser.parse_args()


def should_skip_dir(path: Path) -> bool:
    return path.name in EXCLUDED_DIR_NAMES


def should_skip_file(path: Path) -> bool:
    if path.name.startswith("~$") and path.suffix.lower() == ".docx":
        return True
    return path.suffix.lower() in EXCLUDED_FILE_SUFFIXES


def ensure_placeholder(directory: Path) -> None:
    directory.mkdir(parents=True, exist_ok=True)
    gitkeep = directory / ".gitkeep"
    if not gitkeep.exists():
        gitkeep.write_text("", encoding="utf-8")


def copy_repo(source: Path, dest: Path) -> tuple[list[str], list[str]]:
    copied_files: list[str] = []
    skipped_items: list[str] = []

    for item in source.rglob("*"):
        rel_path = item.relative_to(source)

        if any(part in EXCLUDED_DIR_NAMES for part in rel_path.parts):
            skipped_items.append(str(rel_path))
            continue

        if item.is_dir():
            if should_skip_dir(item):
                skipped_items.append(str(rel_path))
            continue

        if should_skip_file(item):
            skipped_items.append(str(rel_path))
            continue

        destination = dest / rel_path
        destination.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(item, destination)
        copied_files.append(str(rel_path))

    return copied_files, skipped_items


def prune_paths(dest: Path) -> list[str]:
    pruned: list[str] = []

    for rel_path in PRUNED_TOP_LEVEL_DIRS:
        target = dest / rel_path
        if target.exists():
            shutil.rmtree(target)
            pruned.append(str(rel_path))

    return pruned


def write_summary(
    dest: Path,
    source: Path,
    copied_files: list[str],
    skipped_items: list[str],
    pruned: list[str],
) -> None:
    summary_lines = [
        "K-MAD public release export summary",
        f"Source: {source.resolve()}",
        f"Destination: {dest.resolve()}",
        "",
        f"Copied files: {len(copied_files)}",
        f"Skipped items during copy: {len(skipped_items)}",
        f"Pruned private/heavy directories after copy: {len(pruned)}",
        "",
        "Pruned directories:",
    ]
    summary_lines.extend(f"- {path}" for path in pruned)
    summary_lines.extend(
        [
            "",
            "Notes:",
            "- This export keeps the code and bundled public resources.",
            "- Run outputs and transient caches are intentionally excluded.",
            "- Review CITATION.cff, README.md, and repository URL placeholders before publishing.",
        ]
    )
    (dest / "PUBLIC_RELEASE_SUMMARY.txt").write_text(
        "\n".join(summary_lines) + "\n",
        encoding="utf-8",
    )


def main() -> None:
    args = parse_args()
    source = Path(args.source).resolve()
    dest = Path(args.dest).resolve()

    if not source.exists():
        raise SystemExit(f"Source path does not exist: {source}")
    if not (source / "README.md").exists():
        raise SystemExit(f"Source does not look like a repository root: {source}")

    if dest.exists():
        if not args.force:
            raise SystemExit(
                f"Destination already exists: {dest}. Use --force to overwrite."
            )
        shutil.rmtree(dest)

    dest.mkdir(parents=True, exist_ok=True)

    copied_files, skipped_items = copy_repo(source, dest)
    pruned = prune_paths(dest)
    write_summary(dest, source, copied_files, skipped_items, pruned)

    print(f"Created public export at: {dest}")
    print(f"Copied files: {len(copied_files)}")
    print(f"Skipped items: {len(skipped_items)}")
    print(f"Pruned directories: {len(pruned)}")


if __name__ == "__main__":
    main()
