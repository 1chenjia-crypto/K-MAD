# -*- coding: utf-8 -*-
"""
D. Standardised module reports: JSON, TSV summary and Markdown.

Plus the manual-vs-auto concordance table required for the revision.  The
concordance verdict compares two *strings* after the fact; it never feeds back
into theme generation, and a divergence is reported as a divergence.
"""

import io
import json
import os
import re

import config
from enrichment import NO_SIGNIFICANT_TERMS


def ensure_output_dirs():
    for path in config.OUTPUT_DIRS.values():
        os.makedirs(path, exist_ok=True)


def write_tsv(path, rows, fieldnames):
    """Deterministic TSV writer; embedded tabs/newlines are neutralised."""
    def clean(value):
        if value is None:
            return ""
        if isinstance(value, bool):
            return "true" if value else "false"
        if isinstance(value, float):
            text = ("%.6g" % value)
        else:
            text = str(value)
        return text.replace("\t", " ").replace("\r", " ").replace("\n", " ")

    with io.open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\t".join(fieldnames) + "\n")
        for row in rows:
            fh.write("\t".join(clean(row.get(k)) for k in fieldnames) + "\n")


def write_json(path, obj):
    with io.open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(json.dumps(obj, indent=2, ensure_ascii=False, sort_keys=False))
        fh.write("\n")


# ---------------------------------------------------------------------------
# manual vs auto concordance
# ---------------------------------------------------------------------------
_LABEL_SEPARATORS = re.compile(r"[^a-z0-9]+")


def _families(text):
    """Biological keyword families present in a label string.

    Separators are flattened first: without this "Cell-cycle execution" would
    fail to match the keyword "cell cycle" purely on punctuation.
    """
    lowered = _LABEL_SEPARATORS.sub(" ", str(text).lower()).strip()
    return {
        name for name, keywords in config.CONCORDANCE_KEYWORD_FAMILIES
        if any(_LABEL_SEPARATORS.sub(" ", keyword).strip() in lowered
               for keyword in keywords)
    }


_STOPWORDS = {
    "module", "and", "or", "of", "the", "a", "an", "in", "to", "via",
    "signaling", "signalling", "pathway", "metabolism", "metabolic",
    "responsive", "related", "like", "process",
}


def _manual_label_tokens(manual_label):
    tokens = [t for t in _LABEL_SEPARATORS.sub(" ", manual_label.lower()).split()
              if len(t) > 2 and t not in _STOPWORDS]
    seen, ordered = set(), []
    for t in tokens:
        if t not in seen:
            ordered.append(t)
            seen.add(t)
    return ordered


def _unsupported_manual_tokens(record, manual_label):
    """Manual-label concepts that no significant term in this module mentions.

    Purely evidential: it explains *why* a manual label and an automatic theme
    diverge, without any module-specific special-casing.
    """
    haystack = []
    for db_name in sorted(config.ENRICHMENT_DATABASES):
        block = record["functional_characterization"][db_name]
        if block["terms"] == NO_SIGNIFICANT_TERMS:
            continue
        for term in block["terms"]:
            haystack.append(_LABEL_SEPARATORS.sub(" ", term["term_name"].lower()))
    joined = " ".join(haystack)
    words = set(joined.split())
    return [t for t in _manual_label_tokens(manual_label)
            if t not in words and t not in joined]


def concordance_row(record):
    manual = config.MANUAL_LABELS.get(record["module_id"], "")
    interpretation = record["functional_interpretation"]
    primary = interpretation.get("primary_theme") or ""
    secondary = interpretation.get("secondary_themes") or []

    manual_families = _families(manual)
    primary_families = _families(primary)
    secondary_families = set()
    for theme in secondary:
        secondary_families |= _families(theme)

    if manual_families and primary_families & manual_families:
        verdict = "full"
        notes = "primary theme and manual label share biological family: %s" % \
                ", ".join(sorted(primary_families & manual_families))
    elif manual_families and secondary_families & manual_families:
        verdict = "partial"
        notes = ("manual label matched by a secondary theme, not the primary "
                 "theme (%s)" % ", ".join(sorted(secondary_families & manual_families)))
    else:
        verdict = "divergent"
        notes = ("no shared biological family between manual label and the "
                 "automatically generated themes")

    if not primary:
        verdict = "divergent"
        notes = "no significant term under the prespecified databases, so no automatic theme"

    unsupported = _unsupported_manual_tokens(record, manual)
    if unsupported:
        notes += ("; manual-label concept(s) absent from every significant GO BP / "
                  "KEGG / Hallmark term of this module: %s" % ", ".join(unsupported))

    return {
        "module_id": record["module_id"],
        "manual_label": manual,
        "auto_primary_theme": primary or NO_SIGNIFICANT_TERMS,
        "secondary_themes": " | ".join(secondary) if secondary else "",
        "theme_score": interpretation.get("theme_score"),
        "supporting_databases": ",".join(interpretation.get("supporting_databases") or []),
        "concordance": verdict,
        "unsupported_manual_label_tokens": ",".join(unsupported),
        "notes": notes,
    }


# ---------------------------------------------------------------------------
# per-module outputs
# ---------------------------------------------------------------------------
def module_summary_row(record):
    interpretation = record["functional_interpretation"]
    return {
        "module_id": record["module_id"],
        "module_size": record["module_size"],
        "internal_connectivity": record["topology"]["internal_connectivity"],
        "pair_density": record["topology"]["pair_density"],
        "weighted_density": record["topology"]["weighted_density"],
        "mean_internal_W_final": record["topology"]["mean_internal_W_final"],
        "GO_BP_significant": record["enrichment_counts"]["GO_BP"],
        "KEGG_significant": record["enrichment_counts"]["KEGG"],
        "Hallmark_significant": record["enrichment_counts"]["Hallmark"],
        "primary_theme": interpretation.get("primary_theme") or NO_SIGNIFICANT_TERMS,
        "secondary_themes": " | ".join(interpretation.get("secondary_themes") or []),
        "theme_score": interpretation.get("theme_score"),
        "supporting_databases": ",".join(interpretation.get("supporting_databases") or []),
        "annotation_confidence": interpretation.get("annotation_confidence"),
        "disease_alignment_score":
            record["semantic_characterization"]["disease_alignment_score"],
        "topology_index": record["topology_index"],
        "functional_index": record["functional_index"],
        "diagnostic_flags": ",".join(f["flag"] for f in record["diagnostics"]) or "none",
        "genes": ";".join(record["genes"]),
    }


def _fmt_terms(terms, limit=10):
    if terms == NO_SIGNIFICANT_TERMS or not terms:
        return ["  %s" % NO_SIGNIFICANT_TERMS]
    lines = []
    for term in terms[:limit]:
        lines.append("  - %s (%s) — FDR %.3g, overlap %d/%d"
                     % (term["term_name"], term["term_id"], term["fdr"],
                        term["overlap_n"], term["term_size"]))
    if len(terms) > limit:
        lines.append("  - … %d further significant term(s) in the enrichment table"
                     % (len(terms) - limit))
    return lines


def module_markdown(record):
    interpretation = record["functional_interpretation"]
    out = []
    out.append("# %s" % record["module_id"])
    out.append("")
    out.append("Frozen K-MAD primary partition (resolution 1.5), %d genes. "
               "Descriptive characterization only — membership is unchanged."
               % record["module_size"])
    out.append("")

    out.append("## Genes")
    out.append("")
    out.append("`%s`" % "; ".join(record["genes"]))
    out.append("")

    topo = record["topology"]
    out.append("## Topology")
    out.append("")
    out.append("| metric | value |")
    out.append("| --- | --- |")
    out.append("| internal_connectivity (internal edges) | %d |" % topo["internal_connectivity"])
    out.append("| pair_density | %.4f |" % topo["pair_density"])
    out.append("| weighted_density | %.4f |" % topo["weighted_density"])
    out.append("| mean_internal_W_final | %.4f |" % topo["mean_internal_W_final"])
    out.append("| topology_index (within-partition min-max) | %.3f |" % record["topology_index"])
    out.append("")

    out.append("## Functional characterization")
    out.append("")
    for db_name in ("GO_BP", "KEGG", "Hallmark"):
        block = record["functional_characterization"][db_name]
        out.append("**%s** — %d significant term(s) at FDR < %.2f"
                   % (db_name, block["n_significant"], config.FDR_THRESHOLD))
        out.append("")
        out.extend(_fmt_terms(block["terms"]))
        out.append("")

    out.append("## Functional interpretation")
    out.append("")
    if interpretation.get("primary_theme"):
        out.append("- **primary_theme**: %s" % interpretation["primary_theme"])
        out.append("- **secondary_themes**: %s"
                   % (", ".join(interpretation["secondary_themes"]) or "none"))
        out.append("- **theme_score**: %.4f  _(ranks annotation themes within this "
                   "module; not a module validity measure)_" % interpretation["theme_score"])
        out.append("- **supporting_databases**: %s"
                   % ", ".join(interpretation["supporting_databases"]))
        out.append("- **annotation_confidence**: %s" % interpretation["annotation_confidence"])
        out.append("- **primary_theme_coherence_margin**: %.3f"
                   % interpretation["primary_theme_coherence_margin"])
        out.append("- **supporting_genes** (%d): `%s`"
                   % (len(interpretation["supporting_genes"]),
                      "; ".join(interpretation["supporting_genes"])))
        out.append("")
        out.append("Supporting terms for the primary theme:")
        out.append("")
        for term in interpretation["supporting_terms"][:10]:
            out.append("  - [%s] %s — FDR %.3g"
                       % (term["database"], term["term_name"], term["fdr"]))
    else:
        out.append("- **primary_theme**: %s" % NO_SIGNIFICANT_TERMS)
    out.append("")

    sem = record["semantic_characterization"]
    out.append("## Semantic characterization")
    out.append("")
    out.append("- disease_alignment_score: %.4f" % sem["disease_alignment_score"])
    out.append("- %s" % sem["summary"])
    out.append("")

    ev = record["evidence_support"]
    out.append("## Evidence support")
    out.append("")
    out.append("- supported_genes: %d/%d" % (len(ev["supported_genes"]), record["module_size"]))
    out.append("- mean literature sentences per gene: %.2f" % ev["mean_literature_support"])
    out.append("- mean K-Agent concept links per gene: %.2f" % ev["gene_concept_support"])
    out.append("")

    out.append("## Diagnostics")
    out.append("")
    if record["diagnostics"]:
        for flag in record["diagnostics"]:
            out.append("### %s" % flag["flag"])
            out.append("")
            out.append("- **trigger**: %s" % flag["trigger"])
            out.append("- **reason**: %s" % flag["reason"])
            out.append("- **recommendation**: %s" % flag["recommendation"])
            out.append("- **parameter_direction**: %s" % flag["parameter_direction"])
            out.append("- **recommendation_only**: true")
            out.append("")
    else:
        out.append("No diagnostic flag raised for this module.")
        out.append("")

    out.append("---")
    out.append("")
    out.append("_All statements above are descriptive. No parameter was changed, "
               "no module was removed, and the frozen partition was not recomputed._")
    out.append("")
    return "\n".join(out)


# ---------------------------------------------------------------------------
# partition-level summary
# ---------------------------------------------------------------------------
def partition_summary(module_records, partition_flags, partition_stats):
    sizes = sorted((r["module_size"] for r in module_records), reverse=True)
    n = len(module_records)

    per_db = {}
    for db_name in ("GO_BP", "KEGG", "Hallmark"):
        with_sig = [r for r in module_records if r["enrichment_counts"][db_name] > 0]
        per_db[db_name] = {
            "n_modules_with_significant_terms": len(with_sig),
            "fraction_of_modules": round(len(with_sig) / n, 6) if n else 0.0,
            "total_significant_terms":
                sum(r["enrichment_counts"][db_name] for r in module_records),
        }

    cross_db = [
        r for r in module_records
        if len(r["functional_interpretation"].get("supporting_databases") or []) >= 2
    ]

    flag_counts = {}
    for record in module_records:
        for flag in record["diagnostics"]:
            flag_counts[flag["flag"]] = flag_counts.get(flag["flag"], 0) + 1
    for flag in partition_flags:
        flag_counts[flag["flag"]] = flag_counts.get(flag["flag"], 0) + 1

    directions = {}
    for record in module_records:
        for flag in record["diagnostics"]:
            if flag["parameter_direction"] != "none":
                directions.setdefault(flag["parameter_direction"], []).append(
                    record["module_id"])
    for flag in partition_flags:
        if flag["parameter_direction"] != "none":
            directions.setdefault(flag["parameter_direction"], []).append("partition")

    return {
        "n_modules": n,
        "n_genes": sum(r["module_size"] for r in module_records),
        "module_size_distribution": {
            "sizes_desc": sizes,
            "min": sizes[-1] if sizes else 0,
            "max": sizes[0] if sizes else 0,
            "median": sizes[len(sizes) // 2] if sizes else 0,
            "mean": round(sum(sizes) / n, 4) if n else 0.0,
        },
        "enrichment_by_database": per_db,
        "cross_database_primary_theme_support": {
            "n_modules_primary_theme_multi_db": len(cross_db),
            "fraction_of_modules": round(len(cross_db) / n, 6) if n else 0.0,
            "modules_single_db_primary_theme": [
                r["module_id"] for r in module_records
                if len(r["functional_interpretation"].get("supporting_databases") or []) < 2
            ],
        },
        "primary_themes": {
            r["module_id"]:
                (r["functional_interpretation"].get("primary_theme") or NO_SIGNIFICANT_TERMS)
            for r in module_records
        },
        "diagnostic_flag_counts": dict(sorted(flag_counts.items())),
        "parameter_review_directions": {
            k: sorted(set(v)) for k, v in sorted(directions.items())
        },
        "partition_level_flags": partition_flags,
        "partition_level_statistics": partition_stats,
        "note": ("All diagnostics are descriptive. No parameter was adjusted, "
                 "no module was removed, and the frozen partition was not "
                 "recomputed by this component."),
    }
