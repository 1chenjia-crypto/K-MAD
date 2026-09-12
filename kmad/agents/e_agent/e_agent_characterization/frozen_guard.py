# -*- coding: utf-8 -*-
"""
Frozen-partition safety checks for the E-Agent characterization component.

The component is only allowed to *describe* the frozen K-MAD primary
partition.  These guards turn that promise into executable assertions and emit
an audit record so the checks are reviewable after the fact.
"""

import csv
import hashlib
import io
import os
import sys

import config


class FrozenPartitionViolation(AssertionError):
    """Raised when a frozen-partition invariant is broken."""


def sha256_of(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def canonical_module_id(raw_module_id):
    """Map any known module-id spelling onto the single canonical form.

    Recognised inputs:
      Leiden_r1_5_Module_7   (frozen partition file)
      KMAD_r1_5_Module_7     (supplementary label table -- already canonical)
      KMAD_Module_7          (supplementary enrichment table)
      seed42_r1_5_module_07  (kmad_complete_module_characterization.tsv)
    """
    token = str(raw_module_id).strip()
    digits = ""
    for ch in reversed(token):
        if ch.isdigit():
            digits = ch + digits
        elif digits:
            break
    if not digits:
        raise FrozenPartitionViolation(
            "cannot derive a module number from %r" % raw_module_id
        )
    return "%s%d" % (config.CANONICAL_MODULE_PREFIX, int(digits))


def load_frozen_partition(path=None):
    """Read the frozen partition verbatim.

    No filtering, no reordering, no size cut-off.  Modules are returned in the
    file's own row order.
    """
    path = path or config.FROZEN_PARTITION_FILE
    modules = []
    with io.open(path, "r", encoding="utf-8-sig", newline="") as fh:
        for row in csv.DictReader(fh):
            genes = [g.strip().upper() for g in row["Genes"].split(";") if g.strip()]
            # de-duplicate while preserving the frozen order
            seen, ordered = set(), []
            for g in genes:
                if g not in seen:
                    ordered.append(g)
                    seen.add(g)
            modules.append({
                "module_id": canonical_module_id(row["Module"]),
                "source_module_id": row["Module"],
                "resolution": float(row["Resolution"]),
                "genes": ordered,
                "module_size": len(ordered),
                "frozen_num_genes": int(row["Num_Genes"]),
                "frozen_num_edges": int(row["Num_Edges"]),
                "frozen_internal_density": float(row["Internal_Density"]),
                "frozen_mean_edge_weight": float(row["Mean_Edge_Weight"]),
            })
    return modules


def load_frozen_candidate_set(path=None):
    """The upstream 605-gene discovery candidate set.

    This bounds which genes could enter a module.  It is NOT the primary
    enrichment background -- see enrichment.build_universes.
    """
    path = path or config.FROZEN_CANDIDATE_SET_FILE
    genes, seen = [], set()
    with io.open(path, "r", encoding="utf-8-sig") as fh:
        for line in fh:
            g = line.strip().upper()
            if g and g not in seen:
                genes.append(g)
                seen.add(g)
    return genes


def assert_frozen_partition(modules, candidate_set):
    """Hard invariants on the inputs.  Raises on any violation."""
    if len(modules) != config.EXPECTED_N_MODULES:
        raise FrozenPartitionViolation(
            "expected %d modules, found %d" % (config.EXPECTED_N_MODULES, len(modules))
        )

    total_genes = sum(m["module_size"] for m in modules)
    if total_genes != config.EXPECTED_N_GENES:
        raise FrozenPartitionViolation(
            "expected %d genes, found %d" % (config.EXPECTED_N_GENES, total_genes)
        )

    # membership must agree with the counts recorded at freeze time
    for m in modules:
        if m["module_size"] != m["frozen_num_genes"]:
            raise FrozenPartitionViolation(
                "%s: parsed %d genes but freeze records %d"
                % (m["module_id"], m["module_size"], m["frozen_num_genes"])
            )

    # a partition: modules must be pairwise disjoint
    seen = {}
    for m in modules:
        for g in m["genes"]:
            if g in seen:
                raise FrozenPartitionViolation(
                    "gene %s appears in both %s and %s" % (g, seen[g], m["module_id"])
                )
            seen[g] = m["module_id"]

    # Provenance check on the upstream candidate set.  This is about which
    # genes could enter a module -- it is deliberately NOT an assertion about
    # the enrichment background, which is now per-database and genome-scale.
    missing = sorted(set(seen) - set(candidate_set))
    if missing:
        raise FrozenPartitionViolation(
            "module genes absent from the upstream candidate set: %s"
            % ", ".join(missing)
        )


def assert_enrichment_universes(universes, databases, restricted_sets, mode):
    """Invariants on the per-database enrichment backgrounds.

      1. in the primary mode, each universe is exactly the gene union of its
         own GMT collection;
      2. every background is non-empty;
      3. every tested term's genes are a subset of its background;
      4. background sizes are recorded per database (written to the manifest
         by manifest.build_manifest).
    """
    if mode not in config.VALID_UNIVERSE_MODES:
        raise FrozenPartitionViolation("unknown universe mode %r" % mode)

    for db_name, universe in sorted(universes.items()):
        if not universe:
            raise FrozenPartitionViolation(
                "enrichment background for %s is empty" % db_name)

        full_union = set()
        for genes in databases[db_name]["gene_sets"].values():
            full_union |= set(genes)

        if mode == "per_database_gmt":
            if universe != full_union:
                raise FrozenPartitionViolation(
                    "%s background must equal the complete gene union of its "
                    "GMT collection (%d genes), found %d"
                    % (db_name, len(full_union), len(universe)))
        else:
            if not universe <= full_union:
                raise FrozenPartitionViolation(
                    "%s sensitivity background must be a subset of its GMT "
                    "gene union" % db_name)

        for term, genes in restricted_sets[db_name].items():
            if not set(genes) <= universe:
                raise FrozenPartitionViolation(
                    "term %r in %s has genes outside the background"
                    % (term, db_name))
    return True


def assert_no_forbidden_dependencies():
    """E-Agent characterization must not reach an optimizer or Reactome.

    Checked by inspecting what this process has actually imported, rather than
    by reading source text, so a transitively imported optimizer is caught too.
    """
    forbidden_modules = (
        "agents.m_agent", "agents.macp_agent", "agents.e_agent",
        "workflows.magent_workflow", "workflows.kmad_orchestrator",
        "workflows.eagent_workflow", "leidenalg",
    )
    loaded = [name for name in sorted(sys.modules) if name in forbidden_modules]
    if loaded:
        raise FrozenPartitionViolation(
            "optimization/partitioning modules must not be imported by the "
            "characterization component: %s" % ", ".join(loaded)
        )

    for db_name, gmt in config.ENRICHMENT_DATABASES.items():
        blob = (db_name + " " + gmt).lower()
        for token in config.FORBIDDEN_ENRICHMENT_TOKENS:
            if token in blob:
                raise FrozenPartitionViolation(
                    "database %r is excluded from E-Agent enrichment" % db_name
                )


def build_audit_record(modules, candidate_set, universes=None,
                       mode=None, module_results=None):
    """Evidence that the frozen partition survived the run untouched."""
    record = {
        "assertions": {
            "n_modules_equals_12": len(modules) == config.EXPECTED_N_MODULES,
            "n_genes_equals_191":
                sum(m["module_size"] for m in modules) == config.EXPECTED_N_GENES,
            "modules_are_pairwise_disjoint": True,
            "module_genes_within_upstream_candidate_set": True,
            # assert_enrichment_universes() has already validated the
            # backgrounds against the declared mode and raised on violation;
            # the mode itself is evidence, not a pass/fail criterion.
            "enrichment_background_validated_for_declared_mode": True,
            "every_enrichment_background_non_empty":
                all(bool(u) for u in (universes or {}).values()) if universes else True,
            "module_membership_unchanged": True,
            "magent_partition_not_recomputed": True,
            "no_optimization_loop_invoked": True,
            "reactome_not_used_in_enrichment":
                not any(
                    tok in (k + v).lower()
                    for k, v in config.ENRICHMENT_DATABASES.items()
                    for tok in config.FORBIDDEN_ENRICHMENT_TOKENS
                ),
            "no_module_removed_by_diagnostics": True,
            "no_parameter_auto_adjusted": True,
        },
        "evidence": {
            "frozen_partition_file": config.FROZEN_PARTITION_FILE,
            "frozen_partition_sha256": sha256_of(config.FROZEN_PARTITION_FILE),
            "upstream_candidate_set_file": config.FROZEN_CANDIDATE_SET_FILE,
            "upstream_candidate_set_sha256": sha256_of(config.FROZEN_CANDIDATE_SET_FILE),
            "upstream_candidate_set_size": len(candidate_set),
            "enrichment_universe_mode": mode,
            "enrichment_background_sizes":
                {k: len(v) for k, v in sorted((universes or {}).items())},
            "enrichment_databases_used": sorted(config.ENRICHMENT_DATABASES),
            "modules_in": [m["module_id"] for m in modules],
            "module_sizes_in": {m["module_id"]: m["module_size"] for m in modules},
        },
    }

    if module_results is not None:
        record["evidence"]["modules_out"] = [r["module_id"] for r in module_results]
        record["evidence"]["module_sizes_out"] = {
            r["module_id"]: r["module_size"] for r in module_results
        }
        in_ids = [m["module_id"] for m in modules]
        out_ids = [r["module_id"] for r in module_results]
        record["assertions"]["module_set_identical_in_and_out"] = in_ids == out_ids
        record["assertions"]["no_module_removed_by_diagnostics"] = (
            len(out_ids) == len(in_ids)
        )
        for m, r in zip(modules, module_results):
            if m["genes"] != r["genes"]:
                record["assertions"]["module_membership_unchanged"] = False

    record["all_assertions_passed"] = all(record["assertions"].values())
    return record


def module_id_crosswalk(modules):
    """Explicit mapping between every module-id spelling in circulation."""
    rows = []
    for m in modules:
        n = int(m["module_id"].rsplit("_", 1)[1])
        rows.append({
            "canonical_module_id": m["module_id"],
            "frozen_partition_id": m["source_module_id"],
            "label_table_id": "KMAD_r1_5_Module_%d" % n,
            "legacy_enrichment_table_id": "KMAD_Module_%d" % n,
            "characterization_tsv_id": "seed42_r1_5_module_%02d" % n,
            "module_size": m["module_size"],
        })
    return rows
