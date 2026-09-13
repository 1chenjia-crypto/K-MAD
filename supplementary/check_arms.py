#!/usr/bin/env python3
"""Assert the frozen component-arm convention.

A6 is the no-GAT variant (raw K-Agent embeddings in place of GAT-refined ones).
A7 is the complete framework, Full K-MAD.

This file exists because the A6/A7 identifiers were swapped once. The rename had
to happen at the arm-id level: any code that maps a display label onto a row by
sorted position or by a fixed index would otherwise keep the old pairing and
attach the wrong label to the wrong numbers without raising anything. These
assertions pin the arm ids, the reference arm of each comparison family, and the
supported/total counts that belong to A6 and A7 in each disease.

Run from the repository root:  python supplementary/check_arms.py
"""

import os
import sys

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
TABLES = os.path.join(HERE, "main_analysis", "supplementary_tables")
CODE = os.path.join(HERE, "main_analysis", "code")

FULL_ARM = "A7_full_kmad"
NOGAT_ARM = "A6_full_no_gat"
BASE_ARM = "A0_baseline"

# supported / total, frozen. These must not change under a rename.
EXPECTED = {
    NOGAT_ARM: {
        "HCC": (101, 227),
        "colorectal adenocarcinoma": (79, 197),
        "melanoma": (104, 516),
    },
    FULL_ARM: {
        "HCC": (109, 258),
        "colorectal adenocarcinoma": (56, 154),
        "melanoma": (103, 428),
    },
}

RETIRED_IDS = ("A6_full_kmad", "A7_full_no_gat")

# Finalized HCC partition, as reported in the manuscript. `genes_assigned` in the
# source tables counted every gene placed in any raw Leiden community (193),
# which is not the manuscript's retained-module count; that column is now named
# genes_in_raw_communities so the two cannot be confused.
FINAL_NODES = 195
GENES_IN_RETAINED_MODULES = 191
UNASSIGNED_AFTER_RETENTION = 4
RETAINED_MODULES = 12
MIN_MODULE_SIZE = 3


def check(cond, msg, failures):
    if not cond:
        failures.append(msg)
    return cond


def main():
    failures = []

    sys.path.insert(0, CODE)
    import arms_config as AC

    check(AC.FULL == FULL_ARM,
          "arms_config.FULL is %r, expected %r" % (AC.FULL, FULL_ARM), failures)
    check(NOGAT_ARM in AC.ARMS,
          "%s missing from arms_config.ARMS" % NOGAT_ARM, failures)
    check(AC.ARMS[FULL_ARM]["label"].strip().endswith("Full K-MAD"),
          "A7 label is %r" % AC.ARMS[FULL_ARM]["label"], failures)
    check("no-GAT" in AC.ARMS[NOGAT_ARM]["label"],
          "A6 label is %r" % AC.ARMS[NOGAT_ARM]["label"], failures)
    check(FULL_ARM not in AC.FAMILY_B,
          "family B must exclude its own reference arm", failures)
    check(len(AC.FAMILY_A) == 7, "family A has %d arms" % len(AC.FAMILY_A), failures)
    check(len(AC.FAMILY_B) == 6, "family B has %d arms" % len(AC.FAMILY_B), failures)

    counts = pd.read_csv(os.path.join(TABLES, "S4_ablation_counts.tsv"), sep="\t")
    for arm, per_disease in EXPECTED.items():
        for scenario, (supported, total) in per_disease.items():
            row = counts[(counts.scenario == scenario) & (counts.arm == arm)]
            if not check(len(row) == 1,
                         "%s / %s: %d rows in S4_ablation_counts" % (arm, scenario, len(row)),
                         failures):
                continue
            row = row.iloc[0]
            got = (int(row.supported_pathways), int(row.significant_pathways))
            check(got == (supported, total),
                  "%s / %s is %d/%d, expected %d/%d"
                  % (arm, scenario, got[0], got[1], supported, total), failures)

    stats = pd.read_csv(os.path.join(TABLES, "S4_ablation_statistics.tsv"), sep="\t")
    fam_a, fam_b = stats[stats.family_id == "A"], stats[stats.family_id == "B"]
    check(sorted(fam_a.method_b.unique()) == [BASE_ARM],
          "family A reference is %s" % sorted(fam_a.method_b.unique()), failures)
    check(sorted(fam_b.method_a.unique()) == [FULL_ARM],
          "family B reference is %s" % sorted(fam_b.method_a.unique()), failures)

    # Finalized partition accounting must stay internally consistent.
    check(GENES_IN_RETAINED_MODULES + UNASSIGNED_AFTER_RETENTION == FINAL_NODES,
          "191 + 4 must equal 195", failures)
    a7 = counts[(counts.scenario == "HCC") & (counts.arm == FULL_ARM)]
    if check(len(a7) == 1, "no HCC A7 row for the partition check", failures):
        a7 = a7.iloc[0]
        check(int(a7.graph_nodes) == FINAL_NODES,
              "HCC A7 graph_nodes is %s, expected %d" % (a7.graph_nodes, FINAL_NODES), failures)
        check(int(a7.modules) == RETAINED_MODULES,
              "HCC A7 modules is %s, expected %d" % (a7.modules, RETAINED_MODULES), failures)
        check("genes_assigned" not in counts.columns,
              "S4 still exposes an ambiguous 'genes_assigned' column", failures)

    # No reviewer-facing table may present a raw-community count as an assigned
    # or retained count.
    for name in ("S3_benchmark_counts.tsv", "S4_ablation_counts.tsv"):
        cols = pd.read_csv(os.path.join(TABLES, name), sep="\t", nrows=0).columns
        check("genes_assigned" not in cols,
              "%s still has a 'genes_assigned' column" % name, failures)

    # The retired identifiers must not survive anywhere under main_analysis.
    for root, dirs, names in os.walk(os.path.join(HERE, "main_analysis")):
        dirs[:] = [d for d in dirs if d != "__pycache__"]
        for name in names:
            path = os.path.join(root, name)
            try:
                with open(path, encoding="utf-8") as fh:
                    body = fh.read()
            except (UnicodeDecodeError, OSError):
                continue
            for retired in RETIRED_IDS:
                check(retired not in body,
                      "retired id %s still present in %s"
                      % (retired, os.path.relpath(path, HERE)), failures)

    for line in failures:
        print("FAIL  " + line)
    print("%d checks failed" % len(failures) if failures
          else "arm convention OK: A6 = no-GAT, A7 = Full K-MAD")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
