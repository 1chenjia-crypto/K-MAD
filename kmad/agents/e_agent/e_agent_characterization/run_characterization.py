#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
E-Agent functional characterization -- main entry point.

Usage
-----
    cd ${KMAD_PROJECT_ROOT}
    PYTHONHASHSEED=0 TRANSFORMERS_OFFLINE=1 \
    PYTHONPATH=KMAP_multiagent:e_agent_characterization \
    <python-env> \
        e_agent_characterization/run_characterization.py

What this does
--------------
Reads the frozen K-MAD primary partition (12 modules / 191 genes) and produces,
per module: enrichment over GO BP / KEGG / Hallmark against the frozen 605-gene
universe, automatically generated functional themes, topology and semantic
characterization, evidence support, descriptive diagnostics, and standardised
JSON / TSV / Markdown reports -- plus a partition-level summary and a run
manifest.

What this does NOT do
---------------------
It does not re-run M-Agent, does not choose a partition, does not drop, filter
or reorder modules, does not call Reactome, does not adjust any parameter, and
does not contact any external service.
"""
# --- K-MAD release: project-root resolution (added during packaging) -----------
import os as _os
PROJECT_ROOT = _os.environ.get('KMAD_PROJECT_ROOT', _os.path.abspath(
    _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')))
# -------------------------------------------------------------------------------

import argparse
import os
import random
import sys

os.environ.setdefault("PYTHONHASHSEED", "0")
os.environ.setdefault("TRANSFORMERS_OFFLINE", "1")
os.environ.setdefault("HF_HUB_OFFLINE", "1")
os.environ.setdefault("TOKENIZERS_PARALLELISM", "false")

import numpy as np

import config
import diagnostics as diag
import enrichment as enr
import frozen_guard as guard
import manifest as manifest_mod
import reports
import themes as theme_mod


def _seed_everything():
    random.seed(config.RANDOM_SEED)
    np.random.seed(config.RANDOM_SEED)
    try:
        import torch
        torch.manual_seed(config.RANDOM_SEED)
        torch.use_deterministic_algorithms(False)
        torch.set_grad_enabled(False)
    except Exception:
        pass


def _load_context():
    from tools.e_tools.network_metrics import (
        build_edge_lookup, load_reconstructed_edges)
    from tools.e_tools.semantic_metrics import load_kagent_semantic_context

    edges = load_reconstructed_edges(config.DEWR_EDGE_FILE)
    lookup = build_edge_lookup(edges)
    semantic = load_kagent_semantic_context(config.KAGENT_OUTPUT_DIR)
    return lookup, semantic, len(edges)


def _concept_support_map():
    """Concept support keyed by resolved gene symbol.

    The existing semantic_metrics helper groups gene_concept_edges.csv on a
    'gene'/'Gene' column that file does not have (its column is 'gene_raw'),
    so its concept counter is always empty.  K-Agent's own resolved maps are
    used instead.
    """
    import json
    counts = {}
    for name in ("gene_to_pathways.json", "gene_to_processes.json"):
        path = os.path.join(config.KAGENT_OUTPUT_DIR, name)
        if not os.path.exists(path):
            continue
        with open(path, "r", encoding="utf-8") as fh:
            data = json.load(fh)
        for gene, concepts in data.items():
            key = str(gene).strip().upper()
            counts[key] = counts.get(key, 0) + len(concepts or [])
    return counts


def _topology_block(module, lookup):
    from tools.e_tools.network_metrics import compute_module_topology_metrics
    metrics = compute_module_topology_metrics(module["genes"], lookup)
    return {
        "internal_connectivity": int(metrics["Internal_Edge_Count"]),
        "pair_density": round(float(metrics["PairDensity"]), 6),
        "weighted_density": round(float(metrics["WeightedDensity"]), 6),
        "mean_internal_W_final": round(float(metrics["Mean_Wfinal"]), 6),
        "mean_internal_W_topo": round(float(metrics["Mean_Wtopo"]), 6),
        "mean_internal_W_semantic": round(float(metrics["Mean_Wsemantic"]), 6),
    }


def _semantic_and_evidence(module, semantic, concept_counts):
    from tools.e_tools.semantic_metrics import compute_module_semantic_metrics
    metrics = compute_module_semantic_metrics(module["genes"], semantic)

    alignment = round(float(metrics["IntentAlignment"]), 6)
    if alignment >= 0.80:
        band = "strong"
    elif alignment >= 0.40:
        band = "moderate"
    else:
        band = "weak"

    sentences = semantic.get("gene_sentences", {})
    w_semantic = semantic.get("W_semantic", {})
    supported = sorted(
        g for g in module["genes"]
        if w_semantic.get(g, 0.0) > 0
        or len(sentences.get(g, [])) > 0
        or concept_counts.get(g, 0) > 0
    )
    concept_values = [concept_counts.get(g, 0) for g in module["genes"]]

    semantic_block = {
        "disease_alignment_score": alignment,
        "mean_node_semantic": round(float(metrics["Mean_NodeSemantic"]), 6),
        "summary": ("%s alignment between the module's mean K-Agent gene "
                    "embedding and the HCC/cirrhosis disease intent vector "
                    "(cosine %.3f); %d/%d genes carry K-Agent evidence"
                    % (band, alignment, len(supported), module["module_size"])),
    }
    evidence_block = {
        "supported_genes": supported,
        "supported_gene_ratio": round(len(supported) / module["module_size"], 6),
        "gene_concept_support": round(float(np.mean(concept_values)) if concept_values else 0.0, 6),
        "gene_concept_support_by_gene": {
            g: int(concept_counts.get(g, 0)) for g in module["genes"]
        },
        "mean_literature_support": round(float(metrics["Mean_LiteratureSupport"]), 6),
    }
    return semantic_block, evidence_block


def _apply_output_root(root):
    """Redirect every output directory (used by the reproducibility test)."""
    config.OUTPUT_ROOT = root
    for key in list(config.OUTPUT_DIRS):
        config.OUTPUT_DIRS[key] = os.path.join(root, key)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output-root", default=None,
        help="write outputs under this directory instead of the configured "
             "results/e_agent (used by the reproducibility test)")
    parser.add_argument(
        "--universe-mode", default=None, choices=config.VALID_UNIVERSE_MODES,
        help="enrichment background: 'per_database_gmt' (primary, genome-scale) "
             "or 'frozen_605' (candidate-universe sensitivity analysis)")
    args = parser.parse_args(argv)
    if args.output_root:
        _apply_output_root(os.path.abspath(args.output_root))
    universe_mode = args.universe_mode or config.ENRICHMENT_UNIVERSE_MODE
    config.ENRICHMENT_UNIVERSE_MODE = universe_mode

    started_at = manifest_mod.timestamp()
    _seed_everything()
    reports.ensure_output_dirs()

    print("=" * 78)
    print("E-Agent functional characterization (descriptive; frozen partition)")
    print("=" * 78)

    # --- E. frozen safety checks ------------------------------------------
    modules = guard.load_frozen_partition()
    candidate_set = guard.load_frozen_candidate_set()
    guard.assert_frozen_partition(modules, candidate_set)
    guard.assert_no_forbidden_dependencies()
    print("[guard] %d modules / %d genes / upstream candidate set %d "
          "-- assertions passed"
          % (len(modules), sum(m["module_size"] for m in modules),
             len(candidate_set)))

    lookup, semantic, n_edges = _load_context()
    concept_counts = _concept_support_map()
    print("[input] DEWR edges=%d, K-Agent genes with embeddings=%d, "
          "genes with concept links=%d"
          % (n_edges, len(semantic["gene_embeddings"]), len(concept_counts)))

    # --- A. enrichment -----------------------------------------------------
    significant, all_tested, family_stats, databases, universes, universe_mode = \
        enr.run_enrichment(modules, candidate_set, universe_mode)
    restricted = {
        db: enr.restrict_to_universe(meta["gene_sets"], universes[db])
        for db, meta in databases.items()
    }
    guard.assert_enrichment_universes(universes, databases, restricted, universe_mode)
    print("[enrichment] databases=%s (Reactome excluded)"
          % ", ".join(sorted(config.ENRICHMENT_DATABASES)))
    print("[enrichment] universe mode=%s" % universe_mode)
    for db_name in sorted(universes):
        print("             %-9s background=%6d genes, %5d gene sets, "
              "%5d testable terms"
              % (db_name, len(universes[db_name]),
                 databases[db_name]["n_terms_total"], len(restricted[db_name])))

    # --- B. themes ---------------------------------------------------------
    theme_mod.init_embedding_model()
    intent_vector = semantic["intent_vec"]

    module_records = []
    theme_rows = []
    for module in modules:
        module_id = module["module_id"]
        sig_for_module = significant[module_id]

        all_themes, cluster_info, term_pool = theme_mod.build_themes(
            module, sig_for_module, intent_vector)
        primary, secondary, selection = theme_mod.select_primary_and_secondary(all_themes)

        interpretation = {
            "primary_theme": primary["theme_label"] if primary else None,
            "primary_theme_term_id": primary["label_term_id"] if primary else None,
            "primary_theme_coherence": round(primary["coherence"], 6) if primary else None,
            "primary_theme_coherence_margin":
                round(primary["coherence_margin"], 6) if primary else None,
            "secondary_themes": [t["theme_label"] for t in secondary],
            "theme_score": primary["theme_score"] if primary else None,
            "theme_score_components": primary["theme_score_components"] if primary else None,
            "supporting_databases": primary["supporting_databases"] if primary else [],
            "supporting_terms": [
                {k: t[k] for k in ("database", "term_id", "term_name", "fdr", "overlap_n")}
                for t in (primary["supporting_terms"] if primary else [])
            ],
            "supporting_genes": primary["supporting_genes"] if primary else [],
            "annotation_confidence": primary["annotation_confidence"] if primary else "none",
            "theme_selection": selection,
            "clustering": cluster_info,
            "all_themes": [
                {
                    "theme_label": t["theme_label"],
                    "theme_score": t["theme_score"],
                    "n_terms": t["n_terms"],
                    "coherence": round(t["coherence"], 6),
                    "coherence_margin": round(t["coherence_margin"], 6),
                    "supporting_databases": t["supporting_databases"],
                    "best_fdr": t["best_fdr"],
                    "module_coverage": round(t["module_coverage"], 6),
                    "n_supporting_genes": len(t["supporting_genes"]),
                }
                for t in all_themes
            ],
        }

        semantic_block, evidence_block = _semantic_and_evidence(
            module, semantic, concept_counts)

        record = {
            "module_id": module_id,
            "source_module_id": module["source_module_id"],
            "resolution": module["resolution"],
            "genes": module["genes"],
            "module_size": module["module_size"],
            "topology": _topology_block(module, lookup),
            "functional_characterization": enr.summarize_module(sig_for_module),
            "enrichment_counts": {
                db: len(sig_for_module[db]) for db in sorted(config.ENRICHMENT_DATABASES)
            },
            "n_terms_pooled_for_themes": len(term_pool),
            "functional_interpretation": interpretation,
            "semantic_characterization": semantic_block,
            "evidence_support": evidence_block,
            "diagnostics": [],
        }
        module_records.append(record)

        for rank, theme in enumerate(all_themes, start=1):
            theme_rows.append({
                "module_id": module_id,
                "theme_rank": rank,
                "theme_label": theme["theme_label"],
                "role": ("primary" if theme is primary
                         else ("secondary" if theme in secondary else "additional")),
                "theme_score": theme["theme_score"],
                "n_terms": theme["n_terms"],
                "coherence": round(theme["coherence"], 6),
                "coherence_margin": round(theme["coherence_margin"], 6),
                "best_fdr": theme["best_fdr"],
                "supporting_databases": ",".join(theme["supporting_databases"]),
                "module_coverage": round(theme["module_coverage"], 6),
                "disease_alignment": round(theme["disease_alignment"], 6),
                "n_supporting_genes": len(theme["supporting_genes"]),
                "supporting_genes": ";".join(theme["supporting_genes"]),
                "score_evidence_strength": theme["theme_score_components"]["evidence_strength"],
                "score_overlap_size": theme["theme_score_components"]["overlap_size"],
                "score_module_coverage": theme["theme_score_components"]["module_coverage"],
                "score_cross_db_support": theme["theme_score_components"]["cross_db_support"],
                "score_disease_alignment": theme["theme_score_components"]["disease_alignment"],
            })

    # --- C. diagnostics ----------------------------------------------------
    diag.compute_module_indices(module_records)
    for record in module_records:
        record["diagnostics"] = diag.evaluate_module(record)
    partition_flags, partition_stats = diag.evaluate_partition(module_records)

    every_flag = [f for r in module_records for f in r["diagnostics"]] + partition_flags
    diag.assert_recommendations_are_descriptive(every_flag)

    # --- E. audit after the fact ------------------------------------------
    audit = guard.build_audit_record(
        modules, candidate_set, universes, universe_mode, module_records)
    if not audit["all_assertions_passed"]:
        raise guard.FrozenPartitionViolation(
            "frozen-partition audit failed: %s" % audit["assertions"])

    # --- D. write outputs --------------------------------------------------
    out = config.OUTPUT_DIRS

    reports.write_tsv(
        os.path.join(out["enrichment"], "enrichment_all_tests.tsv"),
        enr.flatten_all_tests(all_tested), enr.ENRICHMENT_FIELDS)
    reports.write_tsv(
        os.path.join(out["enrichment"], "enrichment_significant.tsv"),
        enr.flatten_significant(significant), enr.ENRICHMENT_FIELDS)
    reports.write_tsv(
        os.path.join(out["enrichment"], "enrichment_testing_family.tsv"),
        family_stats,
        ["module_id", "database", "background_size", "module_size_total",
         "module_genes_in_background", "n_terms_in_library",
         "n_terms_testable_in_universe", "n_terms_tested",
         "n_terms_significant", "min_fdr"])

    empty_rows = [
        {"module_id": s["module_id"], "database": s["database"],
         "result": enr.NO_SIGNIFICANT_TERMS, "n_terms_tested": s["n_terms_tested"],
         "min_fdr_observed": s["min_fdr"]}
        for s in family_stats if s["n_terms_significant"] == 0
    ]
    reports.write_tsv(
        os.path.join(out["enrichment"], "modules_without_significant_terms.tsv"),
        empty_rows,
        ["module_id", "database", "result", "n_terms_tested", "min_fdr_observed"])

    reports.write_tsv(
        os.path.join(out["themes"], "module_themes.tsv"), theme_rows,
        ["module_id", "theme_rank", "theme_label", "role", "theme_score", "n_terms",
         "coherence", "best_fdr", "supporting_databases", "module_coverage",
         "disease_alignment", "n_supporting_genes", "score_evidence_strength",
         "score_overlap_size", "score_module_coverage", "score_cross_db_support",
         "score_disease_alignment", "supporting_genes"])

    concordance = [reports.concordance_row(r) for r in module_records]
    reports.write_tsv(
        os.path.join(out["themes"], "manual_vs_auto_theme_concordance.tsv"),
        concordance,
        ["module_id", "manual_label", "auto_primary_theme", "secondary_themes",
         "theme_score", "supporting_databases", "concordance",
         "unsupported_manual_label_tokens", "notes"])

    diag_rows = []
    for record in module_records:
        for flag in record["diagnostics"]:
            row = {"module_id": record["module_id"]}
            row.update(flag)
            diag_rows.append(row)
    for flag in partition_flags:
        row = {"module_id": "PARTITION"}
        row.update(flag)
        diag_rows.append(row)
    reports.write_tsv(
        os.path.join(out["diagnostics"], "diagnostic_flags.tsv"), diag_rows,
        ["module_id", "flag", "scope", "trigger", "reason", "recommendation",
         "parameter_direction", "recommendation_only"])

    summary = reports.partition_summary(module_records, partition_flags, partition_stats)
    reports.write_json(
        os.path.join(out["diagnostics"], "partition_level_summary.json"), summary)

    reports.write_tsv(
        os.path.join(out["reports"], "module_summary.tsv"),
        [reports.module_summary_row(r) for r in module_records],
        ["module_id", "module_size", "internal_connectivity", "pair_density",
         "weighted_density", "mean_internal_W_final", "GO_BP_significant",
         "KEGG_significant", "Hallmark_significant", "primary_theme",
         "secondary_themes", "theme_score", "supporting_databases",
         "annotation_confidence", "disease_alignment_score", "topology_index",
         "functional_index", "diagnostic_flags", "genes"])

    reports.write_tsv(
        os.path.join(out["reports"], "module_id_crosswalk.tsv"),
        guard.module_id_crosswalk(modules),
        ["canonical_module_id", "frozen_partition_id", "label_table_id",
         "legacy_enrichment_table_id", "characterization_tsv_id", "module_size"])

    for record in module_records:
        reports.write_json(
            os.path.join(out["reports"], "%s.json" % record["module_id"]), record)
        path = os.path.join(out["reports"], "%s.md" % record["module_id"])
        with open(path, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(reports.module_markdown(record))

    reports.write_json(
        os.path.join(out["reports"], "all_modules.json"),
        {"modules": module_records, "partition_summary": summary})

    finished_at = manifest_mod.timestamp()
    run_manifest = manifest_mod.build_manifest(
        modules, databases, family_stats, audit, started_at, finished_at,
        universes=universes, universe_mode=universe_mode,
        extra={"concordance_summary": {
            row["module_id"]: row["concordance"] for row in concordance}})
    reports.write_json(
        os.path.join(out["manifest"], "e_agent_manifest.json"), run_manifest)
    reports.write_json(
        os.path.join(out["manifest"], "frozen_partition_audit.json"), audit)

    # --- console summary ---------------------------------------------------
    print("")
    print("%-22s %5s %8s %6s %10s  %s"
          % ("module", "size", "GO/KEGG/HM", "score", "flags", "primary theme"))
    for record in module_records:
        counts = record["enrichment_counts"]
        interpretation = record["functional_interpretation"]
        print("%-22s %5d %8s %6s %10s  %s"
              % (record["module_id"], record["module_size"],
                 "%d/%d/%d" % (counts["GO_BP"], counts["KEGG"], counts["Hallmark"]),
                 ("%.3f" % interpretation["theme_score"]) if interpretation["theme_score"] is not None else "-",
                 ",".join(f["flag"] for f in record["diagnostics"]) or "-",
                 interpretation["primary_theme"] or enr.NO_SIGNIFICANT_TERMS))
    print("")
    for flag in partition_flags:
        print("[partition] %s: %s" % (flag["flag"], flag["reason"]))
    if not partition_flags:
        print("[partition] no partition-level flag raised")
    print("")
    print("modules in = %d, modules out = %d (no module removed)"
          % (len(modules), len(module_records)))
    print("outputs -> %s" % config.OUTPUT_ROOT)
    return 0


if __name__ == "__main__":
    sys.exit(main())
