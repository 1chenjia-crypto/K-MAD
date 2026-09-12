#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Background-universe sensitivity comparison.

Compares the primary, genome-scale per-database enrichment against the
preserved 605-gene candidate-universe arm, at both module x database and
partition level.  Read-only with respect to both runs: it consumes their
outputs and writes two new files.

Usage:
    python compare_universes.py [--primary DIR] [--sensitivity DIR] [--out DIR]
"""

import argparse
import io
import json
import os

import config
import reports

DATABASES = ("GO_BP", "KEGG", "Hallmark")


def read_tsv(path):
    with io.open(path, "r", encoding="utf-8") as fh:
        lines = fh.read().splitlines()
    if not lines:
        return []
    header = lines[0].split("\t")
    return [dict(zip(header, line.split("\t"))) for line in lines[1:]]


def read_json(path):
    with io.open(path, "r", encoding="utf-8") as fh:
        return json.load(fh)


def load_arm(root):
    """Everything the comparison needs from one run directory."""
    summary = {r["module_id"]: r
               for r in read_tsv(os.path.join(root, "reports", "module_summary.tsv"))}
    concordance = {r["module_id"]: r
                   for r in read_tsv(os.path.join(root, "themes",
                                                  "manual_vs_auto_theme_concordance.tsv"))}
    flags = {}
    for row in read_tsv(os.path.join(root, "diagnostics", "diagnostic_flags.tsv")):
        flags.setdefault(row["module_id"], []).append(row["flag"])

    partition = read_json(os.path.join(root, "diagnostics",
                                       "partition_level_summary.json"))

    counts = {}
    for module_id, row in summary.items():
        counts[module_id] = {db: int(row["%s_significant" % db]) for db in DATABASES}

    backgrounds = {}
    family_path = os.path.join(root, "enrichment", "enrichment_testing_family.tsv")
    for row in read_tsv(family_path):
        if "background_size" in row:
            backgrounds[row["database"]] = int(row["background_size"])

    return {
        "root": root,
        "summary": summary,
        "counts": counts,
        "concordance": concordance,
        "flags": flags,
        "partition": partition,
        "backgrounds": backgrounds,
    }


def _flagset(arm, module_id):
    return sorted(set(arm["flags"].get(module_id, [])))


def build_rows(primary, sensitivity):
    rows = []
    for module_id in primary["summary"]:
        p_sum = primary["summary"][module_id]
        s_sum = sensitivity["summary"].get(module_id, {})

        theme_p = p_sum.get("primary_theme", "")
        theme_s = s_sum.get("primary_theme", "")
        p_flags = _flagset(primary, module_id)
        s_flags = _flagset(sensitivity, module_id)

        for db in DATABASES:
            n_genome = primary["counts"][module_id][db]
            n_605 = sensitivity["counts"].get(module_id, {}).get(db, 0)
            rows.append({
                "module_id": module_id,
                "database": db,
                "n_sig_genome_background": n_genome,
                "n_sig_605_background": n_605,
                "delta_n_sig": n_genome - n_605,
                "primary_theme_genome": theme_p,
                "primary_theme_605": theme_s,
                "theme_changed": "yes" if theme_p != theme_s else "no",
                "diagnostic_flags_genome": ",".join(p_flags) or "none",
                "diagnostic_flags_605": ",".join(s_flags) or "none",
                "diagnostic_changed": "yes" if p_flags != s_flags else "no",
                "background_size_genome": primary["backgrounds"].get(db, ""),
                "concordance_genome": primary["concordance"].get(
                    module_id, {}).get("concordance", ""),
                "concordance_605": sensitivity["concordance"].get(
                    module_id, {}).get("concordance", ""),
            })
    return rows


def build_partition_summary(primary, sensitivity, rows):
    modules = sorted(primary["summary"])
    n = len(modules)

    per_db = {}
    for db in DATABASES:
        per_db[db] = {
            "background_size_genome": primary["backgrounds"].get(db),
            "n_modules_with_significant_terms_genome": sum(
                1 for m in modules if primary["counts"][m][db] > 0),
            "n_modules_with_significant_terms_605": sum(
                1 for m in modules
                if sensitivity["counts"].get(m, {}).get(db, 0) > 0),
            "total_significant_terms_genome": sum(
                primary["counts"][m][db] for m in modules),
            "total_significant_terms_605": sum(
                sensitivity["counts"].get(m, {}).get(db, 0) for m in modules),
        }

    changed = [m for m in modules
               if primary["summary"][m].get("primary_theme")
               != sensitivity["summary"].get(m, {}).get("primary_theme")]

    def verdicts(arm):
        out = {"full": 0, "partial": 0, "divergent": 0}
        for module_id in modules:
            v = arm["concordance"].get(module_id, {}).get("concordance")
            if v in out:
                out[v] += 1
        return out

    flag_delta = {}
    for module_id in modules:
        p, s = set(_flagset(primary, module_id)), set(_flagset(sensitivity, module_id))
        if p != s:
            flag_delta[module_id] = {
                "genome": sorted(p) or ["none"],
                "sensitivity_605": sorted(s) or ["none"],
                "gained_under_genome_background": sorted(p - s),
                "lost_under_genome_background": sorted(s - p),
            }

    stable = [
        {
            "module_id": m,
            "primary_theme": primary["summary"][m].get("primary_theme"),
            "manual_label": primary["concordance"].get(m, {}).get("manual_label"),
        }
        for m in modules if m not in changed
    ]

    return {
        "comparison": "genome-scale per-database GMT background (primary) vs "
                      "605-gene candidate background (sensitivity)",
        "primary_run": primary["root"],
        "sensitivity_run": sensitivity["root"],
        "background_sizes_genome": primary["backgrounds"],
        "background_size_605": {
            "note": "the preserved sensitivity run used a flat 605-gene "
                    "background for all three databases",
            "GO_BP": 605, "KEGG": 605, "Hallmark": 605,
        },
        "n_modules": n,
        "significant_modules_per_database": per_db,
        "per_module_per_database_significant_term_counts": [
            {
                "module_id": r["module_id"], "database": r["database"],
                "genome": r["n_sig_genome_background"],
                "candidate_605": r["n_sig_605_background"],
                "delta": r["delta_n_sig"],
            }
            for r in rows
        ],
        "primary_theme_changes": {
            "n_changed": len(changed),
            "fraction_changed": round(len(changed) / n, 6) if n else 0.0,
            "changed_modules": [
                {
                    "module_id": m,
                    "genome": primary["summary"][m].get("primary_theme"),
                    "candidate_605": sensitivity["summary"].get(m, {}).get("primary_theme"),
                }
                for m in changed
            ],
        },
        "manual_vs_auto_concordance": {
            "genome_background": verdicts(primary),
            "candidate_605_background": verdicts(sensitivity),
            "per_module": [
                {
                    "module_id": m,
                    "genome": primary["concordance"].get(m, {}).get("concordance"),
                    "candidate_605": sensitivity["concordance"].get(m, {}).get("concordance"),
                }
                for m in modules
            ],
        },
        "diagnostic_flag_changes": {
            "n_modules_with_changed_flags": len(flag_delta),
            "detail": flag_delta,
            "flag_counts_genome": primary["partition"].get("diagnostic_flag_counts", {}),
            "flag_counts_605": sensitivity["partition"].get("diagnostic_flag_counts", {}),
        },
        "stable_biological_interpretations": {
            "n_stable": len(stable),
            "fraction_stable": round(len(stable) / n, 6) if n else 0.0,
            "modules": stable,
        },
        "note": ("Descriptive comparison only. Neither arm re-ran M-Agent, "
                 "changed a parameter or removed a module."),
    }


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--primary", default=config.OUTPUT_ROOT)
    parser.add_argument("--sensitivity", default=os.path.join(
        config.OUTPUT_ROOT, "sensitivity_universe_605"))
    parser.add_argument("--out", default=config.OUTPUT_ROOT)
    args = parser.parse_args(argv)

    primary = load_arm(args.primary)
    sensitivity = load_arm(args.sensitivity)

    rows = build_rows(primary, sensitivity)
    summary = build_partition_summary(primary, sensitivity, rows)

    tsv_path = os.path.join(args.out, "sensitivity_universe_comparison.tsv")
    reports.write_tsv(tsv_path, rows, [
        "module_id", "database",
        "n_sig_genome_background", "n_sig_605_background", "delta_n_sig",
        "primary_theme_genome", "primary_theme_605", "theme_changed",
        "diagnostic_flags_genome", "diagnostic_flags_605", "diagnostic_changed",
        "background_size_genome", "concordance_genome", "concordance_605",
    ])

    json_path = os.path.join(args.out, "sensitivity_universe_summary.json")
    reports.write_json(json_path, summary)

    print("wrote %s (%d rows)" % (tsv_path, len(rows)))
    print("wrote %s" % json_path)
    print("primary themes changed: %d/%d"
          % (summary["primary_theme_changes"]["n_changed"], summary["n_modules"]))
    print("concordance genome=%s  605=%s"
          % (summary["manual_vs_auto_concordance"]["genome_background"],
             summary["manual_vs_auto_concordance"]["candidate_605_background"]))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
