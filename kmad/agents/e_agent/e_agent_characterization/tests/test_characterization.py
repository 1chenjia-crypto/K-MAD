#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
G. Test suite for the E-Agent characterization component.

Run with:
    cd ${KMAD_PROJECT_ROOT}
    PYTHONHASHSEED=0 TRANSFORMERS_OFFLINE=1 \
    PYTHONPATH=KMAP_multiagent:e_agent_characterization \
    <python-env> \
        e_agent_characterization/tests/test_characterization.py

Test 10 (bit-identical re-run) re-executes the whole pipeline into a temporary
directory; pass --fast to skip it.
"""
# --- K-MAD release: project-root resolution (added during packaging) -----------
import os as _os
PROJECT_ROOT = _os.environ.get('KMAD_PROJECT_ROOT', _os.path.abspath(
    _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')))
# -------------------------------------------------------------------------------

import hashlib
import json
import os
import subprocess
import sys
import tempfile

import numpy as np

import config
import diagnostics as diag
import enrichment as enr
import frozen_guard as guard
import reports
import themes as theme_mod

RESULTS = config.OUTPUT_ROOT
FAILURES = []


def check(name, condition, detail=""):
    status = "PASS" if condition else "FAIL"
    print("[%s] %s%s" % (status, name, ("  -- " + detail) if detail else ""))
    if not condition:
        FAILURES.append(name)
    return condition


def _load(path):
    with open(path, "r", encoding="utf-8") as fh:
        return json.load(fh)


def _read_tsv(path):
    with open(path, "r", encoding="utf-8") as fh:
        lines = fh.read().splitlines()
    header = lines[0].split("\t")
    return [dict(zip(header, line.split("\t"))) for line in lines[1:]]


# ---------------------------------------------------------------------------
def test_01_no_reactome():
    """Enrichment database list must not contain Reactome."""
    names = " ".join(sorted(config.ENRICHMENT_DATABASES) +
                     list(config.ENRICHMENT_DATABASES.values())).lower()
    ok = ("reactome" not in names and
          sorted(config.ENRICHMENT_DATABASES) == ["GO_BP", "Hallmark", "KEGG"])

    # the loader must actively refuse a Reactome-shaped database
    original = dict(config.ENRICHMENT_DATABASES)
    refused = False
    try:
        config.ENRICHMENT_DATABASES["Reactome_2022"] = "Reactome_2022.gmt"
        try:
            enr.load_databases()
        except guard.FrozenPartitionViolation:
            refused = True
    finally:
        config.ENRICHMENT_DATABASES.clear()
        config.ENRICHMENT_DATABASES.update(original)

    # and no emitted term may carry a Reactome identifier
    rows = _read_tsv(os.path.join(RESULTS, "enrichment",
                                  "enrichment_significant.tsv"))
    no_hsa = not any("R-HSA" in r["term_id"] or "R-HSA" in r["term_name"]
                     for r in rows)
    check("01 enrichment database list excludes Reactome",
          ok and refused and no_hsa,
          "databases=%s, loader refuses Reactome=%s, no R-HSA term=%s"
          % (sorted(config.ENRICHMENT_DATABASES), refused, no_hsa))


def test_02_bh_correction():
    """BH adjustment must match an independent reference implementation."""
    def reference_bh(pvals):
        p = np.asarray(pvals, dtype=float)
        n = p.size
        order = np.argsort(p, kind="mergesort")
        ranked = p[order]
        adjusted = ranked * n / np.arange(1, n + 1)
        adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
        out = np.empty(n)
        out[order] = np.clip(adjusted, 0.0, 1.0)
        return out

    rng = np.random.RandomState(config.RANDOM_SEED)
    cases = [
        [0.001, 0.008, 0.039, 0.041, 0.042, 0.06, 0.074, 0.205],
        [0.01],
        [0.5, 0.5, 0.5, 0.5],
        list(rng.uniform(0, 1, 500)),
        list(rng.beta(0.3, 5.0, 250)),
    ]
    ok = all(
        np.allclose(enr._project_bh_adjust(case), reference_bh(case), atol=1e-12)
        for case in cases
    )

    # monotonicity and fdr >= p on the real output
    rows = _read_tsv(os.path.join(RESULTS, "enrichment",
                                  "enrichment_significant.tsv"))
    sane = all(float(r["fdr"]) >= float(r["p_value"]) - 1e-12 for r in rows)
    below = all(float(r["fdr"]) < config.FDR_THRESHOLD for r in rows)
    # every significant row must also appear in the all-tests table
    all_rows = _read_tsv(os.path.join(RESULTS, "enrichment",
                                      "enrichment_all_tests.tsv"))
    sig_keys = {(r["module_id"], r["database"], r["term_id"]) for r in rows}
    all_flagged = {(r["module_id"], r["database"], r["term_id"])
                   for r in all_rows if r["significant"] == "true"}
    consistent = sig_keys == all_flagged

    check("02 Benjamini-Hochberg correction is correct",
          ok and sane and below and consistent,
          "reference match=%s, fdr>=p=%s, all emitted fdr<%.2f=%s, "
          "all_tests consistent=%s (%d tested, %d significant)"
          % (ok, sane, config.FDR_THRESHOLD, below, consistent,
             len(all_rows), len(rows)))


def test_03_universe_is_gmt_gene_union():
    """Each enrichment universe equals the complete gene union of its GMT."""
    databases = enr.load_databases()
    candidate_set = guard.load_frozen_candidate_set()
    universes, mode = enr.build_universes(databases, candidate_set,
                                          "per_database_gmt")

    expected = {db: enr.gmt_gene_universe(meta["gene_sets"])
                for db, meta in databases.items()}
    exact = all(universes[db] == expected[db] for db in expected)
    non_empty = all(len(u) > 0 for u in universes.values())

    # term genes must never fall outside their own background
    contained = True
    for db, meta in databases.items():
        for genes in meta["gene_sets"].values():
            if not set(genes) <= universes[db]:
                contained = False
                break

    # the three backgrounds must not be assumed equal
    sizes = {db: len(u) for db, u in universes.items()}
    distinct = len(set(sizes.values())) == len(sizes)

    # the guard and the manifest must agree with what was actually used
    restricted = {db: enr.restrict_to_universe(meta["gene_sets"], universes[db])
                  for db, meta in databases.items()}
    guard.assert_enrichment_universes(universes, databases, restricted, mode)

    manifest = _load(os.path.join(RESULTS, "manifest", "e_agent_manifest.json"))
    recorded = manifest["enrichment"]["background_sizes_per_database"]
    manifest_ok = (manifest["enrichment"]["universe_mode"] == "per_database_gmt"
                   and all(recorded[db] == sizes[db] for db in sizes))
    for db in sizes:
        entry = manifest["enrichment"]["database_versions"][db]
        manifest_ok = manifest_ok and entry["background_gene_count"] == sizes[db]

    # the 605 candidate set is recorded, but only as the upstream candidate set
    candidate_ok = (
        manifest["enrichment"]["upstream_candidate_set"]["size"] == 605
        and len(candidate_set) == 605
    )

    check("03 each universe equals its GMT collection gene union",
          exact and non_empty and contained and distinct and manifest_ok
          and candidate_ok,
          "sizes=%s, exact=%s, term genes contained=%s, manifest agrees=%s"
          % (sizes, exact, contained, manifest_ok))


def test_04_all_modules_reported():
    """All 12 modules produce a JSON, a Markdown report and a summary row."""
    modules = guard.load_frozen_partition()
    ids = [m["module_id"] for m in modules]
    have_json = all(os.path.exists(os.path.join(RESULTS, "reports", "%s.json" % i))
                    for i in ids)
    have_md = all(os.path.exists(os.path.join(RESULTS, "reports", "%s.md" % i))
                  for i in ids)
    summary = _read_tsv(os.path.join(RESULTS, "reports", "module_summary.tsv"))
    have_rows = [r["module_id"] for r in summary] == ids
    check("04 all 12 modules produce JSON + Markdown + TSV row",
          len(ids) == 12 and have_json and have_md and have_rows,
          "json=%s md=%s tsv_rows=%d" % (have_json, have_md, len(summary)))


def test_05_no_module_dropped():
    """No module is removed, renamed away or resized anywhere in the pipeline."""
    modules = guard.load_frozen_partition()
    payload = _load(os.path.join(RESULTS, "reports", "all_modules.json"))
    records = payload["modules"]
    same_ids = [m["module_id"] for m in modules] == [r["module_id"] for r in records]
    same_genes = all(m["genes"] == r["genes"] for m, r in zip(modules, records))
    total = sum(r["module_size"] for r in records)
    audit = _load(os.path.join(RESULTS, "manifest", "frozen_partition_audit.json"))
    check("05 no module removed and membership unchanged",
          same_ids and same_genes and total == 191 and len(records) == 12
          and audit["all_assertions_passed"],
          "modules=%d genes=%d audit_passed=%s"
          % (len(records), total, audit["all_assertions_passed"]))


def test_06_theme_generation_deterministic():
    """Theme generation returns identical output for identical input."""
    theme_mod.init_embedding_model()
    names = ["mitotic cell cycle", "g2 m transition of mitotic cell cycle",
             "xenobiotic metabolic process", "chemokine mediated signaling pathway",
             "bile acid metabolic process"]
    first = theme_mod.embed_terms(names)
    second = theme_mod.embed_terms(names)
    same_embedding = np.array_equal(first, second)

    overlaps = [{"A", "B"}, {"A", "B", "C"}, {"D"}, {"E", "F"}, {"D", "G"}]
    sim_a = theme_mod.build_similarity(first, overlaps)
    sim_b = theme_mod.build_similarity(second, overlaps)
    labels_a, info_a = theme_mod.cluster_terms(sim_a)
    labels_b, info_b = theme_mod.cluster_terms(sim_b)

    check("06 theme generation is deterministic for fixed input",
          same_embedding and np.array_equal(sim_a, sim_b)
          and list(labels_a) == list(labels_b) and info_a == info_b,
          "embeddings identical=%s, clustering identical=%s"
          % (same_embedding, list(labels_a) == list(labels_b)))


def test_07_diagnostics_change_nothing():
    """Running diagnostics must not mutate configuration or module membership."""
    before_thresholds = json.dumps(config.DIAGNOSTIC_THRESHOLDS, sort_keys=True)
    before_weights = json.dumps(config.THEME_SCORE_WEIGHTS, sort_keys=True)
    before_dbs = json.dumps(config.ENRICHMENT_DATABASES, sort_keys=True)
    before_fdr = config.FDR_THRESHOLD

    payload = _load(os.path.join(RESULTS, "reports", "all_modules.json"))
    records = payload["modules"]
    genes_before = json.dumps([r["genes"] for r in records])

    diag.compute_module_indices(records)
    for record in records:
        record["diagnostics"] = diag.evaluate_module(record)
    diag.evaluate_partition(records)

    unchanged = (
        json.dumps(config.DIAGNOSTIC_THRESHOLDS, sort_keys=True) == before_thresholds
        and json.dumps(config.THEME_SCORE_WEIGHTS, sort_keys=True) == before_weights
        and json.dumps(config.ENRICHMENT_DATABASES, sort_keys=True) == before_dbs
        and config.FDR_THRESHOLD == before_fdr
        and json.dumps([r["genes"] for r in records]) == genes_before
        and len(records) == 12
    )
    check("07 diagnostics modify no parameter and no module", unchanged)


def test_08_recommendation_fields():
    """Every diagnostic record carries trigger / reason / direction / flag."""
    rows = _read_tsv(os.path.join(RESULTS, "diagnostics", "diagnostic_flags.tsv"))
    required = ("flag", "trigger", "reason", "recommendation",
                "parameter_direction", "recommendation_only")
    complete = all(row.get(field) for row in rows for field in required)
    advisory = all(row["recommendation_only"] == "true" for row in rows)

    summary = _load(os.path.join(RESULTS, "diagnostics", "partition_level_summary.json"))
    partition_ok = all(
        flag["recommendation_only"] is True and flag["trigger"] and flag["reason"]
        and flag["recommendation"] and flag["parameter_direction"]
        for flag in summary["partition_level_flags"]
    )
    check("08 every recommendation has trigger/reason/direction and is advisory",
          bool(rows) and complete and advisory and partition_ok,
          "%d diagnostic record(s)" % len(rows))


def test_09_json_serialisable():
    """Every emitted JSON round-trips and carries the documented schema."""
    required_top = (
        "module_id", "genes", "module_size", "topology",
        "functional_characterization", "functional_interpretation",
        "semantic_characterization", "evidence_support", "diagnostics",
    )
    required_topology = ("internal_connectivity", "pair_density",
                         "weighted_density", "mean_internal_W_final")
    required_interpretation = ("primary_theme", "secondary_themes", "theme_score",
                               "supporting_databases", "supporting_terms",
                               "supporting_genes", "annotation_confidence")

    ok = True
    detail = ""
    for module in guard.load_frozen_partition():
        record = _load(os.path.join(RESULTS, "reports", "%s.json" % module["module_id"]))
        for field in required_top:
            if field not in record:
                ok, detail = False, "missing %s in %s" % (field, module["module_id"])
        for field in required_topology:
            if field not in record["topology"]:
                ok, detail = False, "missing topology.%s" % field
        for field in required_interpretation:
            if field not in record["functional_interpretation"]:
                ok, detail = False, "missing functional_interpretation.%s" % field
        for db_name in ("GO_BP", "KEGG", "Hallmark"):
            if db_name not in record["functional_characterization"]:
                ok, detail = False, "missing functional_characterization.%s" % db_name
        try:
            json.loads(json.dumps(record))
        except (TypeError, ValueError) as exc:
            ok, detail = False, "not serialisable: %s" % exc

    # the no-result sentinel must be used, never a non-significant back-fill
    empties = _read_tsv(os.path.join(RESULTS, "enrichment",
                                     "modules_without_significant_terms.tsv"))
    sentinel_ok = all(row["result"] == enr.NO_SIGNIFICANT_TERMS for row in empties)
    check("09 module JSON is schema-complete and serialisable",
          ok and sentinel_ok, detail or "%d empty database result(s) use the sentinel"
          % len(empties))


def test_10_rerun_identical():
    """A second full run reproduces every output byte-for-byte."""
    # Only the artefacts a single primary run produces are compared.  The
    # sensitivity arm and the cross-arm comparison are generated by separate
    # commands and are not part of this run's output.
    skip_prefixes = ("sensitivity_universe_605" + os.sep,)
    skip_names = ("sensitivity_universe_comparison.tsv",
                  "sensitivity_universe_summary.json",
                  "E_AGENT_AUDIT_REPORT.md")

    def digest(root):
        out = {}
        for base, _, files in os.walk(root):
            for name in sorted(files):
                path = os.path.join(base, name)
                rel = os.path.relpath(path, root)
                if rel.startswith(skip_prefixes) or rel in skip_names:
                    continue
                # the manifest embeds wall-clock timestamps by design
                if rel.endswith("e_agent_manifest.json"):
                    continue
                with open(path, "rb") as fh:
                    out[rel] = hashlib.sha256(fh.read()).hexdigest()
        return out

    runner = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                          "run_characterization.py")
    with tempfile.TemporaryDirectory(prefix="e_agent_rerun_") as tmp:
        env = dict(os.environ)
        env["PYTHONHASHSEED"] = "0"
        env["TRANSFORMERS_OFFLINE"] = "1"
        proc = subprocess.run(
            [sys.executable, runner, "--output-root", tmp],
            env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        if proc.returncode != 0:
            check("10 re-run reproduces identical outputs", False,
                  "re-run exited %d" % proc.returncode)
            return
        first, second = digest(RESULTS), digest(tmp)

    differing = sorted(k for k in set(first) | set(second)
                       if first.get(k) != second.get(k))
    check("10 re-run reproduces identical outputs",
          not differing and len(first) > 0,
          "%d files compared, %d differing%s"
          % (len(first), len(differing),
             (": " + ", ".join(differing[:5])) if differing else ""))


def main():
    fast = "--fast" in sys.argv
    print("=" * 72)
    print("E-Agent characterization test suite")
    print("results root: %s" % RESULTS)
    print("=" * 72)

    test_01_no_reactome()
    test_02_bh_correction()
    test_03_universe_is_gmt_gene_union()
    test_04_all_modules_reported()
    test_05_no_module_dropped()
    test_06_theme_generation_deterministic()
    test_07_diagnostics_change_nothing()
    test_08_recommendation_fields()
    test_09_json_serialisable()
    if fast:
        print("[SKIP] 10 re-run reproduces identical outputs  -- --fast requested")
    else:
        test_10_rerun_identical()

    print("=" * 72)
    if FAILURES:
        print("FAILED: %s" % ", ".join(FAILURES))
        return 1
    print("All tests passed.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
