# -*- coding: utf-8 -*-
"""
C. Descriptive diagnostics and parameter *review* suggestions.

Every rule below is observational.  A rule may state which direction a
parameter would move if a human decided to revisit the partition, but this
module never changes a parameter, never re-runs M-Agent, never re-clusters and
never removes a module.  `recommendation_only` is hard-wired to True on every
record and is asserted by the test suite.

Rules
-----
R1  many small modules, mostly without significant enrichment
        -> possible over-fragmentation; consider decreasing Leiden resolution
R2  a few very large modules whose primary theme is internally heterogeneous
        -> possible under-partitioning; consider increasing Leiden resolution
R3  strong topology but weak disease-context semantics
        -> weak disease-context specificity; review the semantic contribution
           in DEWR / node-priority weighting
R4  strong functional semantics but weak topology
        -> biologically coherent but structurally diffuse; review the topology
           contribution or the edge-retention criteria
R5  no FDR<0.05 term in any of the three prespecified databases
        -> no significant functional enrichment under prespecified databases
           (never "invalid module"); retain for reporting
R6  the primary theme rests on a single database
        -> limited cross-database support; interpret the label cautiously
"""

import numpy as np

import config

RECOMMENDATION_ONLY = True

MODULE_LEVEL_RULES = ("R3", "R4", "R5", "R6")
PARTITION_LEVEL_RULES = ("R1", "R2")


def _minmax(values):
    arr = np.asarray(values, dtype=float)
    if arr.size == 0:
        return arr
    lo, hi = float(arr.min()), float(arr.max())
    if hi - lo < 1e-12:
        return np.zeros_like(arr)
    return (arr - lo) / (hi - lo)


def compute_module_indices(module_records):
    """Within-partition normalised indices used by R3 and R4.

    Normalisation is min-max *across the 12 frozen modules only*; these indices
    describe relative position inside this partition and are not comparable to
    any other run.
    """
    pair_density = _minmax([r["topology"]["pair_density"] for r in module_records])
    mean_weight = _minmax([r["topology"]["mean_internal_W_final"] for r in module_records])
    functional = _minmax([
        np.log1p(sum(r["enrichment_counts"].values())) for r in module_records
    ])

    for i, record in enumerate(module_records):
        record["topology_index"] = round(float((pair_density[i] + mean_weight[i]) / 2.0), 6)
        record["functional_index"] = round(float(functional[i]), 6)
    return module_records


def _flag(rule_id, trigger, reason, recommendation, parameter_direction, scope):
    return {
        "flag": rule_id,
        "scope": scope,
        "trigger": trigger,
        "reason": reason,
        "recommendation": recommendation,
        "parameter_direction": parameter_direction,
        "recommendation_only": RECOMMENDATION_ONLY,
    }


def evaluate_module(record):
    """R3-R6 for a single module.  Returns a list of flags (possibly empty)."""
    t = config.DIAGNOSTIC_THRESHOLDS
    flags = []

    total_sig = sum(record["enrichment_counts"].values())
    alignment = record["semantic_characterization"]["disease_alignment_score"]
    topo_index = record["topology_index"]
    func_index = record["functional_index"]

    # R5 first: it describes the total absence of enrichment evidence.
    if total_sig == 0:
        flags.append(_flag(
            "R5",
            "0 terms with FDR<%.2f across GO BP, KEGG and Hallmark"
            % config.FDR_THRESHOLD,
            "no significant functional enrichment under prespecified databases; "
            "this is an annotation-coverage observation, not a statement about "
            "the module being wrong",
            "retain for reporting; only if this pattern is widespread across the "
            "partition should partition granularity be reviewed",
            "none",
            "module",
        ))

    if topo_index >= t["topology_index_high"] and alignment <= t["disease_alignment_low"]:
        flags.append(_flag(
            "R3",
            "topology_index %.3f >= %.2f and disease_alignment_score %.3f <= %.2f"
            % (topo_index, t["topology_index_high"], alignment, t["disease_alignment_low"]),
            "weak disease-context specificity: the module is structurally tight "
            "but its genes sit far from the disease intent vector",
            "review the semantic contribution in DEWR / node-priority weighting",
            "review eta_prior_semantic / lambda_sem / knowledge-weight balance",
            "module",
        ))

    if func_index >= t["functional_index_high"] and topo_index <= t["topology_index_low"]:
        flags.append(_flag(
            "R4",
            "functional_index %.3f >= %.2f and topology_index %.3f <= %.2f"
            % (func_index, t["functional_index_high"], topo_index, t["topology_index_low"]),
            "biologically coherent but structurally diffuse: strong functional "
            "signal carried by a sparsely connected sub-network",
            "review the topology contribution or the edge-retention criteria",
            "review lambda_topo / DEWR topk / threshold",
            "module",
        ))

    interpretation = record["functional_interpretation"]
    supporting_dbs = interpretation.get("supporting_databases") or []
    if interpretation.get("primary_theme") and \
            len(supporting_dbs) < t["r6_min_supporting_databases"]:
        flags.append(_flag(
            "R6",
            "primary theme '%s' supported by %d database(s) (< %d)"
            % (interpretation["primary_theme"], len(supporting_dbs),
               t["r6_min_supporting_databases"]),
            "limited cross-database support for the primary functional label",
            "interpret the functional label cautiously; corroborate against the "
            "remaining databases before quoting it as an established annotation",
            "none",
            "module",
        ))

    return flags


def evaluate_partition(module_records):
    """R1 and R2, plus the partition-level roll-up."""
    t = config.DIAGNOSTIC_THRESHOLDS
    flags = []
    n = len(module_records)

    small = [r for r in module_records if r["module_size"] <= t["small_module_size"]]
    small_unenriched = [
        r for r in small if sum(r["enrichment_counts"].values()) == 0
    ]
    small_fraction = len(small) / n if n else 0.0
    unenriched_fraction = len(small_unenriched) / len(small) if small else 0.0

    r1_fired = (small_fraction >= t["r1_small_module_fraction"]
                and unenriched_fraction >= t["r1_unenriched_fraction_among_small"])
    if r1_fired:
        flags.append(_flag(
            "R1",
            "%d/%d modules have size <= %d (%.0f%%) and %d/%d of those have no "
            "FDR<%.2f term (%.0f%%)"
            % (len(small), n, t["small_module_size"], 100 * small_fraction,
               len(small_unenriched), len(small), config.FDR_THRESHOLD,
               100 * unenriched_fraction),
            "possible over-fragmentation: many small modules that carry no "
            "significant functional signal",
            "consider decreasing the Leiden resolution and re-examining the "
            "partition in a separate, explicitly non-frozen analysis",
            "decrease Leiden resolution",
            "partition",
        ))

    large = [r for r in module_records if r["module_size"] >= t["large_module_size"]]
    heterogeneous = [
        r for r in large
        if r["functional_interpretation"].get("primary_theme_coherence_margin") is not None
        and r["functional_interpretation"]["primary_theme_coherence_margin"]
        <= t["r2_primary_theme_coherence_margin_max"]
    ]
    if heterogeneous:
        flags.append(_flag(
            "R2",
            "%d module(s) with size >= %d have primary-theme coherence <= %.2f: %s"
            % (len(heterogeneous), t["large_module_size"],
               t["r2_primary_theme_coherence_max"],
               ", ".join(r["module_id"] for r in heterogeneous)),
            "possible under-partitioning: the largest modules mix several "
            "weakly related biological themes",
            "consider increasing the Leiden resolution and re-examining the "
            "partition in a separate, explicitly non-frozen analysis",
            "increase Leiden resolution",
            "partition",
        ))

    return flags, {
        "n_modules": n,
        "n_small_modules": len(small),
        "small_module_fraction": round(small_fraction, 6),
        "n_small_modules_without_enrichment": len(small_unenriched),
        "n_large_modules": len(large),
        "n_large_modules_heterogeneous": len(heterogeneous),
        "heterogeneous_large_modules": [r["module_id"] for r in heterogeneous],
    }


def assert_recommendations_are_descriptive(all_flags):
    """Structural guarantee: every record is advisory and fully specified."""
    required = ("flag", "trigger", "reason", "recommendation",
                "parameter_direction", "recommendation_only")
    for flag in all_flags:
        for field in required:
            if field not in flag:
                raise AssertionError(
                    "diagnostic %r is missing required field %r"
                    % (flag.get("flag"), field)
                )
        if flag["recommendation_only"] is not True:
            raise AssertionError(
                "diagnostic %r must be recommendation_only" % flag["flag"]
            )
    return True
