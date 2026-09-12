#!/usr/bin/env python3
# --- K-MAD release: project-root resolution (added during packaging) -----------
import os as _os
PROJECT_ROOT = _os.environ.get(
    'KMAD_PROJECT_ROOT',
    _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')))
# -------------------------------------------------------------------------------
import csv
import hashlib
import json
import math
import os
import platform
import statistics
import sys
from collections import Counter, defaultdict, deque
from datetime import datetime


BASE_DIR = PROJECT_ROOT + "/multi-disease/OSCC"
DEG_FILE = os.path.join(BASE_DIR, "GSE30784_OSCC_vs_Dysplasia_DEA", "GSE30784_OSCC_vs_Dysplasia_DEG_FDR0.05_logFC1.csv")
STRING_FILE = PROJECT_ROOT + "/KMAP_multiagent/resources/string_db/human_string_all.tsv"
HCC_PPI_FILE = PROJECT_ROOT + "/GSE63898_cirrhosis_hcc/GSE63898_PPI_700.tsv"
HCC_FREEZE_FILE = PROJECT_ROOT + "/revision_reference_freeze/FULL_KMAD_REFERENCE_FREEZE.md"
HCC_EXTRACT_CODE = PROJECT_ROOT + "/PPI/extract_ppi_threshold.py"
HCC_DEWR_CODE = PROJECT_ROOT + "/DWER/dewr_v1.py"
OUT_DIR = os.path.join(BASE_DIR, "ppi_fdr005")
SCORE_THRESHOLD = 700


def normalize_gene_name(x):
    if x is None:
        return ""
    return str(x).strip().upper()


def standardize_deg_symbol(x):
    # Match the GSE63898 limma script: keep the first symbol before ///, then upper-case.
    return normalize_gene_name(str(x).split("///", 1)[0])


def sha256_file(path, chunk_size=1024 * 1024):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(chunk_size), b""):
            h.update(chunk)
    return h.hexdigest()


def read_deg(path):
    with open(path, newline="") as f:
        rows = list(csv.DictReader(f))
    if not rows:
        raise RuntimeError(f"No DEG rows found: {path}")
    if "gene_symbol" not in rows[0]:
        raise RuntimeError(f"Missing gene_symbol column in {path}")

    raw_symbols = [row.get("gene_symbol", "") for row in rows]
    norm_symbols = [standardize_deg_symbol(g) for g in raw_symbols]
    counts = Counter([g for g in norm_symbols if g])
    duplicate_symbols = sorted([g for g, n in counts.items() if n > 1])

    audit_rows = []
    best_by_gene = {}
    for i, row in enumerate(rows, start=1):
        raw = row.get("gene_symbol", "")
        norm = standardize_deg_symbol(raw)
        status = "ok"
        if not norm:
            status = "missing_or_empty"
        elif counts[norm] > 1:
            status = "duplicated_symbol"
        elif "///" in raw:
            status = "multi_symbol_standardized_to_first"
        audit_rows.append({
            "row_index": i,
            "raw_gene_symbol": raw,
            "normalized_gene_symbol": norm,
            "status": status,
        })
        if not norm:
            continue
        try:
            adj = float(row.get("adj.P.Val", "nan"))
        except ValueError:
            adj = math.inf
        if norm not in best_by_gene or adj < best_by_gene[norm]["_adj_sort"]:
            copied = dict(row)
            copied["gene_symbol"] = norm
            copied["_adj_sort"] = adj
            best_by_gene[norm] = copied

    return rows, raw_symbols, norm_symbols, duplicate_symbols, audit_rows, best_by_gene


def write_tsv(path, rows, fieldnames):
    with open(path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: row.get(k, "") for k in fieldnames})


def read_hcc_ppi_audit(path):
    total = 0
    nodes = set()
    min_score = None
    max_score = None
    loops = 0
    keys_seen = set()
    undirected_dups = 0
    with open(path, newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            total += 1
            g1 = normalize_gene_name(row.get("gene1"))
            g2 = normalize_gene_name(row.get("gene2"))
            try:
                score = int(float(row.get("combined_score", "")))
            except ValueError:
                continue
            nodes.update([g1, g2])
            min_score = score if min_score is None else min(min_score, score)
            max_score = score if max_score is None else max(max_score, score)
            if g1 == g2:
                loops += 1
            key = tuple(sorted((g1, g2)))
            if key in keys_seen:
                undirected_dups += 1
            else:
                keys_seen.add(key)
    return {
        "rows": total,
        "nodes": len(nodes),
        "score_min": min_score,
        "score_max": max_score,
        "self_loops": loops,
        "undirected_edges_after_collapse": len(keys_seen),
        "undirected_duplicate_rows": undirected_dups,
    }


def build_ppi(deg_genes):
    string_genes = set()
    retained = {}
    raw_retained_rows = 0
    raw_self_loops = 0

    with open(STRING_FILE, newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        required = {"gene1", "gene2", "combined_score"}
        if not required.issubset(reader.fieldnames or []):
            raise RuntimeError(f"STRING file missing required columns {required}: {reader.fieldnames}")
        for row in reader:
            g1 = normalize_gene_name(row.get("gene1"))
            g2 = normalize_gene_name(row.get("gene2"))
            if g1:
                string_genes.add(g1)
            if g2:
                string_genes.add(g2)
            try:
                score = int(float(row.get("combined_score", "")))
            except ValueError:
                continue
            if score < SCORE_THRESHOLD:
                continue
            if g1 not in deg_genes or g2 not in deg_genes:
                continue
            raw_retained_rows += 1
            if g1 == g2:
                raw_self_loops += 1
                continue
            a, b = sorted((g1, g2))
            key = (a, b)
            if key not in retained or score > retained[key]:
                retained[key] = score

    edges = [
        {"gene1": a, "gene2": b, "combined_score": score, "weight": score / 1000.0}
        for (a, b), score in sorted(retained.items())
    ]
    return string_genes, edges, raw_retained_rows, raw_self_loops


def graph_stats(edges, deg_genes):
    adj = defaultdict(set)
    for e in edges:
        a, b = e["gene1"], e["gene2"]
        adj[a].add(b)
        adj[b].add(a)
    covered = set(adj)
    isolated = sorted(deg_genes - covered)

    component_id = {g: "" for g in deg_genes}
    components = []
    seen = set()
    for g in sorted(covered):
        if g in seen:
            continue
        q = deque([g])
        seen.add(g)
        nodes = []
        while q:
            u = q.popleft()
            nodes.append(u)
            for v in adj[u]:
                if v not in seen:
                    seen.add(v)
                    q.append(v)
        components.append(sorted(nodes))
    components.sort(key=lambda c: (-len(c), c[0] if c else ""))
    for idx, comp in enumerate(components, start=1):
        for g in comp:
            component_id[g] = idx

    degrees = {g: len(adj.get(g, set())) for g in deg_genes}
    covered_degrees = [degrees[g] for g in covered]
    n = len(covered)
    m = len(edges)
    density = 0.0 if n < 2 else (2.0 * m) / (n * (n - 1))
    lcc_nodes = set(components[0]) if components else set()
    lcc_edges = sum(1 for e in edges if e["gene1"] in lcc_nodes and e["gene2"] in lcc_nodes)

    return {
        "adj": adj,
        "covered": covered,
        "isolated": isolated,
        "component_id": component_id,
        "component_count": len(components),
        "largest_component_nodes": len(lcc_nodes),
        "largest_component_edges": lcc_edges,
        "mean_degree": statistics.mean(covered_degrees) if covered_degrees else 0.0,
        "median_degree": statistics.median(covered_degrees) if covered_degrees else 0.0,
        "density": density,
        "connected_gene_fraction": len(covered) / len(deg_genes) if deg_genes else 0.0,
        "degrees": degrees,
    }


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    deg_rows, raw_symbols, norm_symbols, duplicate_symbols, audit_rows, deg_by_gene = read_deg(DEG_FILE)
    raw_deg_count = len(deg_rows)
    deg_genes = set(deg_by_gene)
    missing_invalid = sum(1 for g in norm_symbols if not g)

    write_tsv(
        os.path.join(OUT_DIR, "deg_gene_mapping_audit.tsv"),
        audit_rows,
        ["row_index", "raw_gene_symbol", "normalized_gene_symbol", "status"],
    )

    string_genes, edges, raw_retained_rows, raw_self_loops = build_ppi(deg_genes)
    mapped = sorted(deg_genes & string_genes)
    unmapped = sorted(deg_genes - string_genes)

    stats = graph_stats(edges, deg_genes)

    edge_path = os.path.join(OUT_DIR, "GSE30784_candidate_ppi_edges_score700.tsv")
    write_tsv(edge_path, edges, ["gene1", "gene2", "combined_score", "weight"])

    node_rows = []
    for gene in sorted(deg_genes):
        row = deg_by_gene[gene]
        logfc = float(row.get("logFC", "nan"))
        node_rows.append({
            "gene_symbol": gene,
            "logFC": row.get("logFC", ""),
            "adj.P.Val": row.get("adj.P.Val", ""),
            "direction": "Up" if logfc > 0 else "Down",
            "string_mapped": gene in string_genes,
            "ppi_degree": stats["degrees"][gene],
            "component_id": stats["component_id"][gene],
        })
    write_tsv(
        os.path.join(OUT_DIR, "GSE30784_candidate_ppi_nodes.tsv"),
        node_rows,
        ["gene_symbol", "logFC", "adj.P.Val", "direction", "string_mapped", "ppi_degree", "component_id"],
    )

    write_tsv(
        os.path.join(OUT_DIR, "string_unmapped_genes.tsv"),
        [{"gene_symbol": g} for g in unmapped],
        ["gene_symbol"],
    )

    mapping_summary = [
        {"metric": "raw_deg_count", "value": raw_deg_count},
        {"metric": "unique_non_empty_gene_symbols", "value": len(deg_genes)},
        {"metric": "duplicated_symbols", "value": len(duplicate_symbols)},
        {"metric": "missing_or_invalid_symbols", "value": missing_invalid},
        {"metric": "string_mapped_genes", "value": len(mapped)},
        {"metric": "string_unmapped_genes", "value": len(unmapped)},
        {"metric": "mapping_rate", "value": len(mapped) / len(deg_genes) if deg_genes else 0.0},
    ]
    write_tsv(os.path.join(OUT_DIR, "string_mapping_summary.tsv"), mapping_summary, ["metric", "value"])

    summary = [
        {"metric": "deg_total_raw_rows", "value": raw_deg_count},
        {"metric": "deg_unique_non_empty_symbols", "value": len(deg_genes)},
        {"metric": "deg_OSCC_up", "value": sum(1 for r in node_rows if r["direction"] == "Up")},
        {"metric": "deg_OSCC_down", "value": sum(1 for r in node_rows if r["direction"] == "Down")},
        {"metric": "string_mapped_genes", "value": len(mapped)},
        {"metric": "ppi_covered_genes", "value": len(stats["covered"])},
        {"metric": "isolated_unconnected_genes", "value": len(stats["isolated"])},
        {"metric": "retained_high_confidence_edges", "value": len(edges)},
        {"metric": "raw_retained_directed_rows_before_cleanup", "value": raw_retained_rows},
        {"metric": "removed_self_loops", "value": raw_self_loops},
        {"metric": "collapsed_undirected_duplicate_rows", "value": raw_retained_rows - raw_self_loops - len(edges)},
        {"metric": "connected_components_nontrivial", "value": stats["component_count"]},
        {"metric": "largest_connected_component_nodes", "value": stats["largest_component_nodes"]},
        {"metric": "largest_connected_component_edges", "value": stats["largest_component_edges"]},
        {"metric": "mean_degree_ppi_covered", "value": stats["mean_degree"]},
        {"metric": "median_degree_ppi_covered", "value": stats["median_degree"]},
        {"metric": "density_ppi_covered", "value": stats["density"]},
        {"metric": "connected_gene_fraction", "value": stats["connected_gene_fraction"]},
    ]
    write_tsv(os.path.join(OUT_DIR, "network_summary.tsv"), summary, ["metric", "value"])

    hcc_audit = read_hcc_ppi_audit(HCC_PPI_FILE)
    consistency_rows = [
        {"rule": "STRING release", "GSE30784": "v12.0 inferred from shared human_string_all.tsv source", "GSE63898": "v12.0 per freeze and source scripts", "consistent": "yes", "note": ""},
        {"rule": "species", "GSE30784": "human / 9606", "GSE63898": "human / 9606", "consistent": "yes", "note": ""},
        {"rule": "STRING resource", "GSE30784": STRING_FILE, "GSE63898": HCC_PPI_FILE, "consistent": "yes", "note": "GSE63898 candidate was derived from human_string_all.tsv; this run uses the current KMAP_multiagent copy directly."},
        {"rule": "combined_score threshold", "GSE30784": f">= {SCORE_THRESHOLD}", "GSE63898": ">= 700", "consistent": "yes", "note": ""},
        {"rule": "identifier mapping", "GSE30784": "DEG symbols standardized to first token before ///; STRING preferred_name gene symbols; strip().upper() normalization", "GSE63898": "STRING preferred_name gene symbols; DEWR strip().upper() normalization", "consistent": "yes", "note": ""},
        {"rule": "self-loop handling", "GSE30784": "removed during candidate export", "GSE63898": f"frozen file has {hcc_audit['self_loops']} self-loops", "consistent": "yes", "note": "No HCC self-loops observed; downstream DEWR would exclude unusable self-pairs by undirected key workflow."},
        {"rule": "duplicate edge handling", "GSE30784": "collapsed to one sorted undirected edge", "GSE63898": f"{hcc_audit['rows']} saved rows collapse to {hcc_audit['undirected_edges_after_collapse']} undirected edges", "consistent": "partially", "note": "Biological rule is consistent; serialized GSE63898 candidate file retains A-B/B-A rows before DEWR collapse."},
        {"rule": "edge normalization", "GSE30784": "weight = combined_score / 1000; original combined_score retained", "GSE63898": "DEWR min-max score_norm computed downstream; original combined_score retained in candidate file", "consistent": "partially", "note": "This candidate export adds a simple normalized weight column without changing combined_score."},
        {"rule": "isolated DEG retention", "GSE30784": "retained in node table metadata with ppi_degree=0", "GSE63898": "freeze reports DEG total and candidate PPI nodes separately", "consistent": "partially", "note": "GSE63898 candidate edge file cannot store isolated genes; this run preserves them in node metadata."},
        {"rule": "largest component filtering", "GSE30784": "not applied", "GSE63898": "not applied at candidate PPI stage", "consistent": "yes", "note": ""},
    ]
    write_tsv(
        os.path.join(OUT_DIR, "GSE30784_vs_GSE63898_ppi_rule_consistency.tsv"),
        consistency_rows,
        ["rule", "GSE30784", "GSE63898", "consistent", "note"],
    )

    manifest = {
        "created_at": datetime.now().isoformat(timespec="seconds"),
        "task": "GSE30784 OSCC vs oral epithelial dysplasia 595-gene FDR0.05 candidate high-confidence PPI network",
        "deg_file": DEG_FILE,
        "string_file": STRING_FILE,
        "string_file_sha256": sha256_file(STRING_FILE),
        "string_release": "STRING v12.0, human/9606, gene symbols from preferred_name via local project resource",
        "hcc_reference_ppi_file": HCC_PPI_FILE,
        "hcc_reference_freeze_file": HCC_FREEZE_FILE,
        "hcc_reference_extract_code": HCC_EXTRACT_CODE,
        "hcc_reference_dewr_code": HCC_DEWR_CODE,
        "score_threshold": SCORE_THRESHOLD,
        "gene_normalization": "DEG symbols: first token before ///, then str(x).strip().upper(); STRING edge genes: str(x).strip().upper(); matches GSE63898 DEA plus DEWR normalization",
        "edge_cleanup": {
            "self_loops": "removed",
            "undirected_duplicates": "collapsed using sorted gene pair; max combined_score retained if scores differ",
            "weight": "combined_score / 1000.0",
        },
        "outputs": {
            "edges": edge_path,
            "nodes": os.path.join(OUT_DIR, "GSE30784_candidate_ppi_nodes.tsv"),
            "network_summary": os.path.join(OUT_DIR, "network_summary.tsv"),
        },
        "software": {
            "python": sys.version,
            "platform": platform.platform(),
        },
    }
    with open(os.path.join(OUT_DIR, "ppi_build_manifest.json"), "w") as f:
        json.dump(manifest, f, indent=2, sort_keys=True)

    readme = f"""# GSE30784 Candidate PPI Network

This directory contains the initial high-confidence candidate PPI network for
GSE30784 OSCC vs oral epithelial dysplasia DEGs.

## Inputs

- DEG file: `{DEG_FILE}`
- STRING background: `{STRING_FILE}`
- HCC reference candidate PPI: `{HCC_PPI_FILE}`

## Rules

- STRING v12.0 human gene-symbol background.
- DEG symbol standardization follows the HCC DEA convention: keep the first symbol before `///`; STRING edge genes then follow HCC DEWR normalization: `str(x).strip().upper()`.
- Keep only DEG-DEG STRING edges with `combined_score >= {SCORE_THRESHOLD}`.
- Remove self-loops.
- Collapse duplicate undirected edges by sorted gene pair.
- Preserve `combined_score`; add `weight = combined_score / 1000.0`.
- This directory records only the candidate PPI construction audit; downstream
  K-MAD/DEWR/Leiden/E-Agent/MACP outputs are written under the run directory.

## Key Statistics

- DEG rows: {raw_deg_count}
- Unique non-empty DEG symbols: {len(deg_genes)}
- STRING-mapped DEG genes: {len(mapped)}
- PPI-covered DEG genes: {len(stats['covered'])}
- Isolated/unconnected DEG genes: {len(stats['isolated'])}
- Retained score700 undirected edges: {len(edges)}
- Connected components among PPI-covered genes: {stats['component_count']}
- Largest connected component: {stats['largest_component_nodes']} nodes / {stats['largest_component_edges']} edges
- Density among PPI-covered genes: {stats['density']:.6f}

See `network_summary.tsv` and `GSE30784_vs_GSE63898_ppi_rule_consistency.tsv`
for full audit details.
"""
    with open(os.path.join(OUT_DIR, "README.md"), "w") as f:
        f.write(readme)

    print(json.dumps({
        "raw_deg_count": raw_deg_count,
        "unique_deg_genes": len(deg_genes),
        "string_mapped_genes": len(mapped),
        "ppi_covered_genes": len(stats["covered"]),
        "isolated_genes": len(stats["isolated"]),
        "edges": len(edges),
        "largest_component_nodes": stats["largest_component_nodes"],
        "largest_component_edges": stats["largest_component_edges"],
        "density": stats["density"],
    }, indent=2))


if __name__ == "__main__":
    main()
