"""Module evaluation (R1-R6 + absolute criteria) and parameter advice.

Advisory throughout.  This module returns text and numbers; it never writes a
config, re-runs a stage or re-clusters.  The primary K-MAD analysis is a single
forward pass and keeping evaluation advisory is what preserves that.
"""
import numpy as np

from . import config as C

# rule -> (what it means, which knob, which direction)
ADVICE = {
    "R1": ("Many small modules, most without significant enrichment: the "
           "partition is probably over-split.",
           "M-Agent Leiden resolution",
           "decrease resolution (e.g. 1.5 -> 1.2 or 1.0)"),
    "R2": ("One module holds a large share of the assigned genes and its primary "
           "theme is internally heterogeneous: probably under-split.",
           "M-Agent Leiden resolution",
           "increase resolution (e.g. 1.5 -> 1.8 or 2.0)"),
    "R3": ("Strong topology but weak disease-context annotation.",
           "K-Agent semantic weight / DEWR eta_prior_semantic",
           "raise the semantic contribution, or widen the K-Agent literature context"),
    "R4": ("Strong annotation but weak topology.",
           "DEWR lambda_topo / topk / threshold",
           "raise the topological contribution, or relax the sparse top-k/threshold"),
    "R5": ("No term at FDR<0.05 in any of the three databases.",
           "M-Agent min module size",
           "check the module is above a testable size before changing anything"),
    "R6": ("The primary theme rests on a single database.",
           "none - this is annotation breadth, not a parameter",
           "report as lower annotation confidence; do not tune a parameter for it"),
}


def _minmax(v):
    v = np.asarray(v, dtype=float)
    lo, hi = np.nanmin(v), np.nanmax(v)
    if not np.isfinite(lo) or not np.isfinite(hi) or hi - lo < 1e-12:
        # a constant column carries no ranking information; say so rather than
        # manufacture a spread
        return np.full_like(v, 0.5)
    return (v - lo) / (hi - lo)


# --------------------------------------------------------------------------
# advisory composite score (extended mode only)
# --------------------------------------------------------------------------
def _raw_enrichment(m):
    sig = [r for r in m["enrichment"] if r["significant"]]
    if not sig:
        return 0.0
    best = max(min(r["p_bh"] for r in sig), 1e-300)
    n_db = len({r["database"] for r in sig})
    return float(-np.log10(best)) * (1.0 + 0.25 * (n_db - 1))


def _raw_topology(m):
    t = m["topology"]
    return float(t["weighted_density"] * (1.0 - t["conductance"]))


def _raw_semantic(m):
    th = m["theme"]
    return float(th["theme_score"] * (1.0 + max(th["coherence_margin"], 0.0)))


def add_scores(modules):
    e = _minmax([_raw_enrichment(m) for m in modules])
    t = _minmax([_raw_topology(m) for m in modules])
    s = _minmax([_raw_semantic(m) for m in modules])
    w = C.SCORE_WEIGHTS
    for i, m in enumerate(modules):
        m["EnrichmentScore"] = round(float(e[i]), 4)
        m["TopologyScore"] = round(float(t[i]), 4)
        m["SemanticScore"] = round(float(s[i]), 4)
        m["CompositeScore"] = round(
            w["enrichment"] * e[i] + w["topology"] * t[i] + w["semantic"] * s[i], 4)
    return modules


# --------------------------------------------------------------------------
# qualitative evaluation: available in BOTH modes
# --------------------------------------------------------------------------
def _relative_strength(modules):
    """Within-partition tertile position of enrichment and topology, used by the
    R3/R4 comparison.  Independent of the composite score, so R3/R4 fire
    identically in manuscript mode where no score is computed."""
    e = _minmax([_raw_enrichment(m) for m in modules])
    t = _minmax([_raw_topology(m) for m in modules])
    for i, m in enumerate(modules):
        m["_rel_enrichment"] = float(e[i])
        m["_rel_topology"] = float(t[i])
    return modules


def evaluate_modules(modules):
    """Per-module flags, rules, qualification and annotation confidence."""
    _relative_strength(modules)
    for m in modules:
        sig = [r for r in m["enrichment"] if r["significant"]]
        flags, rules = [], []
        if not sig:
            flags.append("no_significant_term")
            rules.append("R5")
        if m["_rel_topology"] < C.WEAK_SUBSCORE_THRESHOLD:
            flags.append("weak_topology")
        if m["_rel_enrichment"] < C.WEAK_SUBSCORE_THRESHOLD:
            flags.append("weak_enrichment")
        if "weak_topology" in flags and m["_rel_enrichment"] >= 0.5:
            rules.append("R4")
        if "weak_enrichment" in flags and m["_rel_topology"] >= 0.5:
            rules.append("R3")
        if len(m.get("module_databases", [])) == 1 and "R5" not in rules:
            rules.append("R6")
        m["flags"] = flags
        m["rules"] = rules
        # A module QUALIFIES on absolute grounds: it carries evidence, and it is
        # either above testable size or its lack of evidence is explained by size.
        below = m["topology"]["n_genes"] < C.R5_MIN_TESTABLE_SIZE
        m["qualifies"] = bool(sig)
        m["qualification_note"] = (
            "carries >=1 term at FDR<0.05" if sig
            else ("below testable size (%d genes) - absence of enrichment is expected, "
                  "not a defect" % m["topology"]["n_genes"] if below
              else "no term at FDR<0.05 despite testable size"))
        for k in ("_rel_enrichment", "_rel_topology"):
            m.pop(k, None)
    return modules


def evaluate_partition(modules):
    """Absolute acceptance criteria, verdict and parameter advice.

    The criteria are absolute on purpose.  The composite score is a
    within-partition min-max that spans 0..1 however good the partition is, so it
    cannot carry an acceptance threshold; these criteria do not move when the
    partition is rescaled.
    """
    n = len(modules)
    assigned = sum(m["topology"]["n_genes"] for m in modules)
    enriched = [m for m in modules if m["qualifies"]]
    multi_db = [m for m in modules if len(m.get("module_databases", [])) >= 2]
    untestable = [m for m in modules
                  if m["topology"]["n_genes"] < C.R5_MIN_TESTABLE_SIZE]
    fe = len(enriched) / n if n else 0.0
    fm = len(multi_db) / n if n else 0.0

    partition_rules = []
    small = [m for m in modules if m["topology"]["n_genes"] <= C.R1_SMALL_MODULE_SIZE]
    if n and len(small) / n >= C.R1_SMALL_MODULE_FRACTION \
            and any("no_significant_term" in m["flags"] for m in small):
        partition_rules.append("R1")
    if assigned:
        big = max(modules, key=lambda m: m["topology"]["n_genes"])
        if (big["topology"]["n_genes"] / assigned >= C.R2_LARGE_MODULE_FRACTION
                and big["theme"]["coherence_margin"] < C.THEME_HETEROGENEITY_MARGIN):
            partition_rules.append("R2")

    criteria = [
        dict(criterion="every module carries >=1 term at FDR<0.05",
             observed="%d/%d (%.0f%%)" % (len(enriched), n, 100 * fe),
             required=">= %.0f%%" % (100 * C.MIN_ENRICHED_FRACTION),
             passed=bool(fe >= C.MIN_ENRICHED_FRACTION)),
        dict(criterion="module annotated by >=2 of the 3 databases",
             observed="%d/%d (%.0f%%)" % (len(multi_db), n, 100 * fm),
             required=">= %.0f%%" % (100 * C.MIN_MULTI_DB_FRACTION),
             passed=bool(fm >= C.MIN_MULTI_DB_FRACTION)),
        dict(criterion="no over-split signature (R1)",
             observed="fired" if "R1" in partition_rules else "not fired",
             required="not fired", passed="R1" not in partition_rules),
        dict(criterion="no under-split signature (R2)",
             observed="fired" if "R2" in partition_rules else "not fired",
             required="not fired", passed="R2" not in partition_rules),
        dict(criterion="modules below testable size",
             observed="%d (%s)" % (len(untestable),
                                   ", ".join(m["module_id"] for m in untestable) or "none"),
             required="reported, not disqualifying", passed=True),
    ]
    ok = all(c["passed"] for c in criteria)

    triggered = list(partition_rules)
    for m in modules:
        for r in m["rules"]:
            if r not in triggered:
                triggered.append(r)

    if ok:
        action, target = "ACCEPT", None
        reason = ("All absolute criteria pass: %d/%d modules carry significant "
                  "enrichment, %d/%d are annotated by >=2 databases, and no "
                  "partition-shape rule fired." % (len(enriched), n, len(multi_db), n))
    elif "R1" in partition_rules:
        action, target = "ADJUST_RESOLUTION_DOWN", "M-Agent"
        reason = "R1: the partition looks over-split."
    elif "R2" in partition_rules:
        action, target = "ADJUST_RESOLUTION_UP", "M-Agent"
        reason = "R2: the partition looks under-split."
    else:
        failed = [c["criterion"] for c in criteria if not c["passed"]]
        action, target = "REVIEW_MANUALLY", None
        reason = "Failed: " + "; ".join(failed)

    out = dict(
        n_modules=n, n_genes_assigned=assigned,
        n_qualifying=len(enriched),
        criteria=criteria, partition_qualifies=ok,
        recommended_action=action, feedback_target=target, reason=reason,
        rules_triggered=triggered,
        advice=[dict(rule=r, meaning=ADVICE[r][0], parameter=ADVICE[r][1],
                     direction=ADVICE[r][2]) for r in triggered if r in ADVICE],
        binding="advisory_only - no parameter was changed and nothing was re-run")
    if C.MODE == C.MODE_EXTENDED:
        ranked = sorted(modules, key=lambda m: -m.get("CompositeScore", 0.0))
        out["composite_ranking"] = [
            dict(module_id=m["module_id"], composite=m.get("CompositeScore"))
            for m in ranked]
        out["composite_note"] = (
            "within-partition min-max, spans 0..1 by construction; a ranking aid "
            "only, never an acceptance test, and not part of any reported number")
    return out
