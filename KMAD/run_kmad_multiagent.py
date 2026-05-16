#!/usr/bin/env python
# -*- coding: utf-8 -*-

import argparse
from pathlib import Path

from workflows.task_resolver import resolve_user_task
from workflows.kmad_orchestrator import KMADOrchestrator


def parse_args():
    parser = argparse.ArgumentParser(
        description="Run the article-aligned K-MAD multi-agent workflow."
    )

    parser.add_argument(
        "--keywords",
        nargs="+",
        required=True,
        help="Disease or cancer keywords, e.g. HCC hepatocellular_carcinoma liver_cancer cirrhosis",
    )
    parser.add_argument(
        "--gene-list",
        required=True,
        help="Path to the candidate gene list file.",
    )
    parser.add_argument(
        "--run-base-dir",
        default=str((Path(__file__).resolve().parents[1] / "runs").resolve()),
        help="Base directory for K-MAD run outputs.",
    )
    parser.add_argument(
        "--mode",
        choices=["run", "dry-run"],
        default="run",
        help="Use 'run' for the full article-style workflow or 'dry-run' for validation.",
    )
    parser.add_argument(
        "--n-abstracts",
        type=int,
        default=None,
        help=(
            "Optional cap on the number of keyword-matched abstracts used by K-Agent. "
            "If omitted, K-Agent uses all matched abstracts."
        ),
    )
    parser.add_argument(
        "--test-reconstructed-edge-file",
        default=None,
        help="Optional existing DEWR reconstructed edge file for isolated M-Agent testing.",
    )
    parser.add_argument(
        "--test-kagent-output-dir",
        default=None,
        help="Optional existing K-Agent output directory for DEWR/M/E/MACP reuse.",
    )
    parser.add_argument(
        "--test-core-ppi-file",
        default=None,
        help="Optional existing core-PPI file for DEWR reuse.",
    )

    return parser.parse_args()


def print_task_summary(task):
    print("=" * 80)
    print("K-MAD task resolved successfully")
    print("=" * 80)
    print(f"task_name           : {task['task_name']}")
    print(f"run_id              : {task['run_id']}")
    print(f"run_dir             : {task['run_dir']}")
    print(f"framework_profile   : {task['framework_profile']}")
    print(f"keywords            : {task['keywords']}")
    print(f"gene_list           : {task['gene_list_path']}")
    print("-" * 80)
    print("Agent output directories:")
    for k, v in task["agent_output_dirs"].items():
        print(f"  {k}: {v}")
    print("=" * 80)


def main():
    args = parse_args()

    task = resolve_user_task(
        keywords=args.keywords,
        gene_list_path=args.gene_list,
        run_base_dir=args.run_base_dir,
    )

    if args.test_reconstructed_edge_file:
        task["test_reconstructed_edge_file"] = args.test_reconstructed_edge_file
    if args.test_kagent_output_dir:
        task["test_kagent_output_dir"] = args.test_kagent_output_dir
    if args.test_core_ppi_file:
        task["test_core_ppi_file"] = args.test_core_ppi_file
    if args.n_abstracts is not None:
        task["kagent_max_docs"] = None if args.n_abstracts <= 0 else int(args.n_abstracts)

    print_task_summary(task)
    orchestrator = KMADOrchestrator(task)

    if args.mode == "dry-run":
        orchestrator.run_dry()
    else:
        orchestrator.run()


if __name__ == "__main__":
    main()
