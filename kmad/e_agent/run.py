#!/usr/bin/env python3
"""E-Agent entry point.  See docs/E_AGENT.md.

    python -m kmad.e_agent.run --modules MODULES.csv --edges EDGES.csv --out DIR
"""
import argparse, csv, hashlib, json, os, platform, sys, time
from collections import OrderedDict

from . import config as C
from . import enrichment as E
from . import topology as T
from . import evaluate as V
from . import report as Rep


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for c in iter(lambda: f.read(1 << 20), b""):
            h.update(c)
    return h.hexdigest()


def load_modules(path):
    """Partition CSV with columns module_id, gene_symbol (module_size optional)."""
    mods = OrderedDict()
    with open(path) as fh:
        rd = csv.DictReader(fh)
        need = {"module_id", "gene_symbol"}
        missing = need - set(rd.fieldnames or [])
        if missing:
            raise SystemExit("partition CSV is missing column(s): %s\n"
                             "expected at least: module_id, gene_symbol"
                             % ", ".join(sorted(missing)))
        for r in rd:
            mods.setdefault(r["module_id"], []).append(r["gene_symbol"].strip().upper())
    if not mods:
        raise SystemExit("partition CSV contained no rows: %s" % path)
    return mods


def build_parser():
    p = argparse.ArgumentParser(
        prog="kmad-e-agent",
        description="K-MAD E-Agent: module definition and naming, module "
                    "evaluation, parameter advice, and a report.")
    p.add_argument("--modules", required=True, help="partition CSV")
    p.add_argument("--edges", required=True,
                   help="DEWR edge CSV with gene1, gene2, W_final")
    p.add_argument("--out", default=None, help="output directory")
    p.add_argument("--label", default="kmad-run", help="run label for the report")
    p.add_argument("--mode", default=C.MODE, choices=C.VALID_MODES,
                   help="manuscript (default, Methods 2.6) or extended "
                        "(adds an advisory composite score)")
    p.add_argument("--universe-mode", default=C.ENRICHMENT_UNIVERSE_MODE,
                   choices=C.VALID_UNIVERSE_MODES)
    p.add_argument("--candidate-set", default=C.CANDIDATE_SET_FILE,
                   help="gene list, required by --universe-mode candidate_set")
    p.add_argument("--resource-dir", default=C.RESOURCE_DIR,
                   help="third-party resources; see docs/RESOURCES.md")
    p.add_argument("--no-themes", action="store_true",
                   help="skip BioBERT theme generation (no torch needed)")
    p.add_argument("--curated-labels", default=None,
                   help="optional TSV module_id<TAB>label to fill curated_label")
    return p


def main(argv=None):
    a = build_parser().parse_args(argv)
    C.MODE = a.mode
    C.ENRICHMENT_UNIVERSE_MODE = a.universe_mode
    C.CANDIDATE_SET_FILE = a.candidate_set
    C.RESOURCE_DIR = a.resource_dir
    C.ENRICHMENT_DB_DIR = os.path.join(a.resource_dir, "enrichment_db")
    C.BIOBERT_MODEL_DIR = os.path.join(a.resource_dir, "biobert")
    C.assert_config()

    for db, fn in C.GMT_FILES.items():
        f = os.path.join(C.ENRICHMENT_DB_DIR, fn)
        if not os.path.exists(f):
            raise SystemExit(
                "missing GMT for %s: %s\nRun scripts/download_resources.py or set "
                "--resource-dir.  See docs/RESOURCES.md." % (db, f))

    out_dir = a.out or os.path.join(os.path.dirname(os.path.abspath(a.modules)), "e_agent")
    t0 = time.time()
    print("K-MAD E-Agent  (mode: %s)" % C.MODE)
    print("  partition :", a.modules)
    print("  graph     :", a.edges)

    mods = load_modules(a.modules)
    adj, nodes = T.load_graph(a.edges)
    dbs = E.load_databases()
    bg = E.build_backgrounds(dbs)
    print("  databases :", {k: "%d sets / %d background genes" % (len(v), len(bg[k]))
                            for k, v in dbs.items()})
    print("  modules   : %d, genes %d, graph %d nodes"
          % (len(mods), sum(map(len, mods.values())), len(nodes)))

    if a.no_themes:
        def derive(_rows):
            return dict(primary_theme="(themes not generated)", secondary_themes=[],
                        theme_score=0.0, annotation_confidence="not generated",
                        theme_databases=[], coherence_margin=0.0, n_terms_used=0,
                        embedding="skipped (--no-themes)")
    else:
        from . import themes
        derive = themes.derive

    curated = {}
    if a.curated_labels:
        with open(a.curated_labels) as fh:
            for line in fh:
                if line.strip() and not line.startswith("#"):
                    k, _, v = line.rstrip("\n").partition("\t")
                    curated[k.strip()] = v.strip()

    records = []
    for mid, genes in mods.items():
        rows = E.run_module(genes, dbs, bg)
        sig = [r for r in rows if r["significant"]]
        records.append(dict(
            module_id=mid, genes=sorted(set(genes)),
            topology=T.module_metrics(genes, adj),
            enrichment=rows, theme=derive(sig),
            # databases contributing >=1 significant term: annotation breadth for
            # the MODULE.  theme_databases is the narrower question of which
            # databases the top theme cluster drew on, and cannot carry a breadth
            # criterion because GO_BP has ~5400 sets against KEGG's 320 and
            # Hallmark's 50, so the top cluster is nearly always GO_BP-only.
            module_databases=sorted({r["database"] for r in sig}),
            curated_label=curated.get(mid, "")))
        print("   %-5s n=%-4d sig=%-5d %s"
              % (mid, len(genes), len(sig), records[-1]["theme"]["primary_theme"][:50]))

    V.evaluate_modules(records)
    if C.MODE == C.MODE_EXTENDED:
        V.add_scores(records)
    verdict = V.evaluate_partition(records)

    manifest = dict(
        component="K-MAD E-Agent", mode=C.MODE, run_label=a.label,
        generated=time.strftime("%Y-%m-%dT%H:%M:%S"),
        inputs=dict(module_file=os.path.abspath(a.modules),
                    module_file_sha256=sha256(a.modules),
                    edge_file=os.path.abspath(a.edges),
                    edge_file_sha256=sha256(a.edges)),
        enrichment=dict(
            databases=list(C.DATABASES), excluded_databases=list(C.EXCLUDED_DATABASES),
            universe_mode=C.ENRICHMENT_UNIVERSE_MODE,
            background_sizes={k: len(v) for k, v in bg.items()},
            gmt_sha256={k: sha256(os.path.join(C.ENRICHMENT_DB_DIR, v))
                        for k, v in C.GMT_FILES.items()},
            method="hypergeometric survival function",
            correction="Benjamini-Hochberg within each module x database",
            fdr_alpha=C.FDR_ALPHA,
            min_gene_set_size=C.MIN_GENE_SET_SIZE,
            max_gene_set_size=C.MAX_GENE_SET_SIZE),
        themes=dict(model="BioBERT CLS, mean-centred cosine" if not a.no_themes else None,
                    centre_embeddings=C.CENTRE_EMBEDDINGS,
                    coherence_margin=C.THEME_COHERENCE_MARGIN,
                    redundancy_margin=C.THEME_REDUNDANCY_MARGIN,
                    max_terms=C.MAX_TERMS_FOR_THEMES),
        evaluation=dict(
            rules="R1-R6, advisory",
            absolute_criteria=dict(min_enriched_fraction=C.MIN_ENRICHED_FRACTION,
                                   min_multi_db_fraction=C.MIN_MULTI_DB_FRACTION,
                                   min_testable_size=C.R5_MIN_TESTABLE_SIZE),
            composite_score=(dict(weights=C.SCORE_WEIGHTS,
                                  normalisation="min-max within this partition",
                                  status="ADVISORY, ranking aid only")
                             if C.MODE == C.MODE_EXTENDED else None)),
        environment=dict(python=platform.python_version(),
                         platform=platform.platform(), seed=C.SEED))
    manifest["runtime_seconds"] = round(time.time() - t0, 2)

    Rep.write_all(out_dir, records, verdict, manifest)
    print()
    print("  qualifies : %s  (%d/%d modules, %d/%d criteria)"
          % (verdict["partition_qualifies"], verdict["n_qualifying"],
             verdict["n_modules"],
             sum(1 for c in verdict["criteria"] if c["passed"]),
             len(verdict["criteria"])))
    print("  action    : %s" % verdict["recommended_action"])
    if verdict["rules_triggered"]:
        print("  rules     : %s" % ", ".join(verdict["rules_triggered"]))
    print("  written   : %s" % out_dir)
    for f in ("module_definitions.tsv", "module_evaluation.tsv",
              "parameter_advice.tsv", "E_AGENT_REPORT.md"):
        print("              %s" % f)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
