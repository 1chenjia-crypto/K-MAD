# -*- coding: utf-8 -*-
"""
A. Functional enrichment against a genome-scale, per-database background.

  * databases : GO BP, KEGG, Hallmark  (Reactome is excluded by construction)
  * universe  : PRIMARY -- for each database, the union of every gene covered
                by that GMT collection.  The three collections cover different
                gene sets, so their background sizes differ and must not be
                assumed equal.  A module's effective size is recomputed per
                database as |module genes contained in that background|.
                SENSITIVITY -- the frozen 605-gene candidate set, selectable
                via config.ENRICHMENT_UNIVERSE_MODE, reported separately.
  * test      : one-sided hypergeometric over-representation
  * correction: Benjamini-Hochberg, per (module x database) testing family
  * reporting : only FDR < 0.05 terms are emitted; a module/database with no
                significant term is written as "none (FDR<0.05)" rather than
                being back-filled with the best non-significant hits.

The GMT reader and the BH implementation are reused from the existing project
code (KMAP_multiagent/tools/e_tools/enrichment_tools.py) so this component does
not introduce a second, divergent implementation.
"""

import os

import numpy as np
from scipy.stats import hypergeom

import config
from frozen_guard import FrozenPartitionViolation

# Reuse the project's own GMT loader and BH implementation.
from tools.e_tools.enrichment_tools import load_gmt as _project_load_gmt
from tools.e_tools.enrichment_tools import bh_adjust as _project_bh_adjust

NO_SIGNIFICANT_TERMS = "none (FDR<0.05)"

ENRICHMENT_FIELDS = [
    "module_id", "database", "term_id", "term_name",
    "p_value", "fdr", "module_size", "term_size",
    "overlap_n", "overlap_genes", "background_size", "significant",
]


def gmt_gene_universe(gene_sets):
    """Background = union of every gene covered by the GMT collection."""
    universe = set()
    for genes in gene_sets.values():
        universe |= set(genes)
    return universe


def build_universes(databases, candidate_set, mode=None):
    """Background universe per database, according to the configured mode."""
    mode = mode or config.ENRICHMENT_UNIVERSE_MODE
    if mode not in config.VALID_UNIVERSE_MODES:
        raise FrozenPartitionViolation("unknown universe mode %r" % mode)

    universes = {}
    for db_name, meta in databases.items():
        full = gmt_gene_universe(meta["gene_sets"])
        if mode == "per_database_gmt":
            universes[db_name] = full
        else:
            # sensitivity mode: candidate set, still intersected with the
            # collection so that term genes remain a subset of the background
            universes[db_name] = set(candidate_set) & full
    return universes, mode


def load_databases():
    """Load the three permitted GMT libraries.

    Raises if anything Reactome-shaped is configured, so the exclusion cannot
    be defeated by editing the manifest alone.
    """
    loaded = {}
    for db_name, gmt_basename in sorted(config.ENRICHMENT_DATABASES.items()):
        blob = (db_name + " " + gmt_basename).lower()
        for token in config.FORBIDDEN_ENRICHMENT_TOKENS:
            if token in blob:
                raise FrozenPartitionViolation(
                    "Reactome is reserved for the Section 2.8 benchmark and "
                    "must not enter E-Agent enrichment (got %r)" % db_name
                )
        path = os.path.join(config.ENRICHMENT_DB_DIR, gmt_basename)
        gene_sets = _project_load_gmt(path)
        loaded[db_name] = {
            "path": path,
            "gene_sets": gene_sets,
            "n_terms_total": len(gene_sets),
        }
    return loaded


def split_term_id_and_name(term):
    """Split an Enrichr-style GMT term into a stable id and a display name.

    'Steroid Metabolic Process (GO:0008202)' -> ('GO:0008202', 'Steroid Metabolic Process')
    'Drug metabolism'                        -> ('Drug metabolism', 'Drug metabolism')
    """
    name = str(term).strip()
    if name.endswith(")") and "(GO:" in name:
        head, _, tail = name.rpartition("(GO:")
        return "GO:" + tail[:-1].strip(), head.strip()
    return name, name


def restrict_to_universe(gene_sets, universe):
    """Restrict every gene set to the background and keep testable terms."""
    universe = set(universe)
    restricted = {}
    for term, genes in gene_sets.items():
        hit = genes & universe
        if len(hit) >= config.MIN_TERM_SIZE_IN_UNIVERSE:
            restricted[term] = hit
    return restricted


def enrich_module_database(module_id, module_genes, restricted_sets,
                           universe, db_name):
    """Hypergeometric test + BH for one module against one database.

    Returns every tested term with its BH-adjusted FDR; filtering to
    FDR < 0.05 happens in `run_enrichment` so that the testing family stays
    explicit and auditable.
    """
    universe = set(universe)
    module = set(module_genes) & universe
    M = len(universe)
    N = len(module)

    rows = []
    if M == 0 or N == 0:
        return rows

    # Deterministic iteration order: the BH family and every tie-break below
    # depend on it.
    for term in sorted(restricted_sets):
        term_genes = restricted_sets[term]
        K = len(term_genes)
        overlap = sorted(module & term_genes)
        x = len(overlap)
        if x < config.MIN_OVERLAP:
            continue
        p = float(hypergeom.sf(x - 1, M, K, N))
        term_id, term_name = split_term_id_and_name(term)
        rows.append({
            "module_id": module_id,
            "database": db_name,
            "term_id": term_id,
            "term_name": term_name,
            "raw_term": term,
            "p_value": p,
            "fdr": None,
            "module_size": N,          # module genes present in this background
            "term_size": K,
            "overlap_n": x,
            "overlap_genes": ";".join(overlap),
            "overlap_gene_set": frozenset(overlap),
            "background_size": M,
            "significant": False,
        })

    if rows:
        fdr = _project_bh_adjust([r["p_value"] for r in rows])
        for row, q in zip(rows, fdr):
            row["fdr"] = float(q)
            row["significant"] = bool(q < config.FDR_THRESHOLD)

    rows.sort(key=lambda r: (r["fdr"], r["p_value"], -r["overlap_n"], r["term_name"]))
    return rows


def run_enrichment(modules, candidate_set, mode=None):
    """Run the full enrichment grid: 12 modules x 3 databases.

    Each database is tested against its own background universe.  Returns
    (significant_by_module, all_tested_rows, family_stats, databases,
     universes, mode).  A module/database pair with no significant term yields
    an empty list -- that is a real, reportable result, never back-filled.
    """
    databases = load_databases()
    universes, mode = build_universes(databases, candidate_set, mode)
    restricted = {
        db: restrict_to_universe(meta["gene_sets"], universes[db])
        for db, meta in databases.items()
    }

    significant = {}
    all_tested = []
    family_stats = []

    for module in modules:
        module_id = module["module_id"]
        significant[module_id] = {}
        for db_name in sorted(config.ENRICHMENT_DATABASES):
            universe = universes[db_name]
            tested = enrich_module_database(
                module_id, module["genes"], restricted[db_name], universe, db_name
            )
            sig = [r for r in tested if r["fdr"] < config.FDR_THRESHOLD]
            significant[module_id][db_name] = sig
            all_tested.extend(tested)
            module_in_bg = len(set(module["genes"]) & universe)
            family_stats.append({
                "module_id": module_id,
                "database": db_name,
                "background_size": len(universe),
                "module_size_total": module["module_size"],
                "module_genes_in_background": module_in_bg,
                "n_terms_in_library": databases[db_name]["n_terms_total"],
                "n_terms_testable_in_universe": len(restricted[db_name]),
                "n_terms_tested": len(tested),
                "n_terms_significant": len(sig),
                "min_fdr": (min(r["fdr"] for r in tested) if tested else 1.0),
            })

    return significant, all_tested, family_stats, databases, universes, mode


def summarize_module(significant_for_module):
    """Per-database counts and the explicit no-result sentinel."""
    out = {}
    for db_name in sorted(config.ENRICHMENT_DATABASES):
        rows = significant_for_module.get(db_name, [])
        out[db_name] = {
            "n_significant": len(rows),
            "terms": [
                {
                    "term_id": r["term_id"],
                    "term_name": r["term_name"],
                    "p_value": r["p_value"],
                    "fdr": r["fdr"],
                    "term_size": r["term_size"],
                    "overlap_n": r["overlap_n"],
                    "overlap_genes": r["overlap_genes"].split(";"),
                }
                for r in rows
            ] if rows else NO_SIGNIFICANT_TERMS,
        }
    return out


def flatten_significant(significant):
    """Long-format rows for enrichment_significant.tsv, in a stable order."""
    rows = []
    for module_id in significant:
        for db_name in sorted(config.ENRICHMENT_DATABASES):
            for r in significant[module_id][db_name]:
                rows.append({k: r[k] for k in ENRICHMENT_FIELDS})
    return rows


def flatten_all_tests(all_tested):
    """Long-format rows for enrichment_all_tests.tsv (every tested term)."""
    ordered = sorted(
        all_tested,
        key=lambda r: (r["module_id"], r["database"], r["fdr"],
                       r["p_value"], r["term_name"]),
    )
    return [{k: r[k] for k in ENRICHMENT_FIELDS} for r in ordered]
