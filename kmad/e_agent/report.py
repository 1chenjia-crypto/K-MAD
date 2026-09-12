"""Reports.  Four deliverables, in this order:

  1. module definition and naming   module_definitions.tsv, modules/<id>.json
  2. module evaluation              module_evaluation.tsv
  3. parameter advice               parameter_advice.tsv (empty if nothing fired)
  4. the report                     E_AGENT_REPORT.md  (+ partition_verdict.json)
"""
import csv, json, os

from . import config as C


def _w(path, header, rows):
    with open(path, "w", newline="") as f:
        wr = csv.writer(f, delimiter="\t")
        wr.writerow(header)
        wr.writerows(rows)


def write_all(out_dir, modules, verdict, manifest):
    os.makedirs(out_dir, exist_ok=True)
    os.makedirs(os.path.join(out_dir, "modules"), exist_ok=True)
    ext = C.MODE == C.MODE_EXTENDED

    json.dump(manifest, open(os.path.join(out_dir, "run_manifest.json"), "w"),
              indent=2, sort_keys=True)
    json.dump(verdict, open(os.path.join(out_dir, "partition_verdict.json"), "w"),
              indent=2, sort_keys=True)

    # 1. definition and naming
    _w(os.path.join(out_dir, "module_definitions.tsv"),
       ["module_id", "n_genes", "n_genes_in_graph", "n_internal_edges",
        "weighted_density", "conductance", "auto_name_primary_theme",
        "secondary_themes", "theme_databases", "module_databases",
        "annotation_confidence", "theme_score", "coherence_margin",
        "curated_label", "genes"],
       [[m["module_id"], m["topology"]["n_genes"], m["topology"]["n_genes_in_graph"],
         m["topology"]["n_internal_edges"], m["topology"]["weighted_density"],
         m["topology"]["conductance"], m["theme"]["primary_theme"],
         "|".join(m["theme"]["secondary_themes"]) or "-",
         "|".join(m["theme"]["theme_databases"]) or "-",
         "|".join(m.get("module_databases", [])) or "-",
         m["theme"]["annotation_confidence"], m["theme"]["theme_score"],
         m["theme"]["coherence_margin"],
         m.get("curated_label", ""), ";".join(m["genes"])] for m in modules])

    # 2. evaluation
    head = ["module_id", "n_genes", "n_significant_terms", "best_p_bh",
            "n_databases", "qualifies", "qualification_note", "flags", "rules"]
    if ext:
        head += ["EnrichmentScore", "TopologyScore", "SemanticScore", "CompositeScore"]
    rows = []
    for m in modules:
        sig = [r for r in m["enrichment"] if r["significant"]]
        row = [m["module_id"], m["topology"]["n_genes"], len(sig),
               min((r["p_bh"] for r in sig), default=""),
               len(m.get("module_databases", [])),
               "yes" if m["qualifies"] else "no", m["qualification_note"],
               ";".join(m["flags"]) or "-", ";".join(m["rules"]) or "-"]
        if ext:
            row += [m.get("EnrichmentScore"), m.get("TopologyScore"),
                    m.get("SemanticScore"), m.get("CompositeScore")]
        rows.append(row)
    _w(os.path.join(out_dir, "module_evaluation.tsv"), head, rows)

    # 3. parameter advice
    _w(os.path.join(out_dir, "parameter_advice.tsv"),
       ["scope", "module_id", "rule", "meaning", "parameter", "direction", "binding"],
       [["partition" if a["rule"] in ("R1", "R2") else "module",
         ";".join(m["module_id"] for m in modules if a["rule"] in m["rules"]) or "-",
         a["rule"], a["meaning"], a["parameter"], a["direction"], "advisory_only"]
        for a in verdict["advice"]])

    # significant terms, long form
    with open(os.path.join(out_dir, "enrichment_significant.tsv"), "w", newline="") as f:
        wr = None
        for m in modules:
            for r in m["enrichment"]:
                if not r["significant"]:
                    continue
                row = dict(module_id=m["module_id"], **r)
                if wr is None:
                    wr = csv.DictWriter(f, fieldnames=list(row), delimiter="\t")
                    wr.writeheader()
                wr.writerow(row)

    for m in modules:
        json.dump(m, open(os.path.join(out_dir, "modules", m["module_id"] + ".json"), "w"),
                  indent=2, sort_keys=True)

    _markdown(out_dir, modules, verdict, manifest, ext)
    return out_dir


def _markdown(out_dir, modules, verdict, manifest, ext):
    L = []
    A = L.append
    A("# K-MAD E-Agent report")
    A("")
    A("Run `%s`, partition `%s`, mode **%s**."
      % (manifest["run_label"], os.path.basename(manifest["inputs"]["module_file"]),
         manifest["mode"]))
    A("")
    A("Three-database over-representation analysis (%s) with %s background, "
      "hypergeometric, Benjamini-Hochberg within each module x database, FDR < %s. "
      "Reactome is excluded and reserved for the standardized benchmark."
      % (", ".join(manifest["enrichment"]["databases"]),
         manifest["enrichment"]["universe_mode"],
         manifest["enrichment"]["fdr_alpha"]))
    A("")
    if ext:
        A("> Extended mode: the composite score below is **advisory**. It is a "
          "within-partition ranking aid and is not part of any reported result.")
        A("")
    A("## 1. Module definitions and names")
    A("")
    A("| module | n | auto name (primary theme) | DBs | confidence |")
    A("|---|---:|---|---|---|")
    for m in modules:
        A("| %s | %d | %s | %s | %s |"
          % (m["module_id"], m["topology"]["n_genes"],
             m["theme"]["primary_theme"][:62],
             "/".join(m.get("module_databases", [])) or "-",
             m["theme"]["annotation_confidence"]))
    A("")
    A("Names above are generated automatically from the significant terms. Concise "
      "manuscript labels are curated from them by hand and belong in the "
      "`curated_label` column of `module_definitions.tsv`.")
    A("")
    A("## 2. Module evaluation")
    A("")
    hdr = "| module | n | sig terms | best BH | DBs | qualifies | flags | rules |"
    sep = "|---|---:|---:|---:|---:|:--:|---|---|"
    if ext:
        hdr = hdr[:-1] + " composite |"
        sep = sep[:-1] + "---:|"
    A(hdr); A(sep)
    for m in modules:
        sig = [r for r in m["enrichment"] if r["significant"]]
        best = min((r["p_bh"] for r in sig), default=None)
        line = ("| %s | %d | %d | %s | %d | %s | %s | %s |"
                % (m["module_id"], m["topology"]["n_genes"], len(sig),
                   ("%.1e" % best) if best is not None else "-",
                   len(m.get("module_databases", [])),
                   "yes" if m["qualifies"] else "**no**",
                   ";".join(m["flags"]) or "-", ";".join(m["rules"]) or "-"))
        if ext:
            line = line[:-1] + " %.2f |" % (m.get("CompositeScore") or 0.0)
        A(line)
    A("")
    A("### Partition verdict")
    A("")
    A("- modules **%d**, genes assigned **%d**, qualifying **%d**"
      % (verdict["n_modules"], verdict["n_genes_assigned"], verdict["n_qualifying"]))
    A("- partition qualifies: **%s**" % ("yes" if verdict["partition_qualifies"] else "no"))
    A("- recommended action: **%s**%s"
      % (verdict["recommended_action"],
         " (to %s)" % verdict["feedback_target"] if verdict["feedback_target"] else ""))
    A("- %s" % verdict["reason"])
    A("")
    A("| criterion | observed | required | pass |")
    A("|---|---|---|:--:|")
    for c in verdict["criteria"]:
        A("| %s | %s | %s | %s |"
          % (c["criterion"], c["observed"], c["required"],
             "yes" if c["passed"] else "**no**"))
    A("")
    if ext and verdict.get("composite_ranking"):
        A("Composite ranking (%s):" % verdict["composite_note"])
        A("")
        A("`" + "  ".join("%s %.2f" % (r["module_id"], r["composite"] or 0.0)
                          for r in verdict["composite_ranking"]) + "`")
        A("")
    A("## 3. Parameter advice")
    A("")
    if verdict["advice"]:
        A("Advisory only. Nothing here was applied, and no stage was re-run.")
        A("")
        A("| rule | modules | what it means | parameter | direction |")
        A("|---|---|---|---|---|")
        for a in verdict["advice"]:
            who = ("partition" if a["rule"] in ("R1", "R2")
                   else ", ".join(m["module_id"] for m in modules
                                  if a["rule"] in m["rules"]) or "-")
            A("| %s | %s | %s | `%s` | %s |"
              % (a["rule"], who, a["meaning"], a["parameter"], a["direction"]))
    else:
        A("No rule fired, so there is no parameter advice.")
    A("")
    A("## 4. Per-module detail")
    A("")
    for m in modules:
        sig = [r for r in m["enrichment"] if r["significant"]]
        A("### %s — %s" % (m["module_id"], m["theme"]["primary_theme"]))
        A("")
        A("%d genes (%d in the graph), %d internal edges, weighted density %.4f, "
          "conductance %.4f."
          % (m["topology"]["n_genes"], m["topology"]["n_genes_in_graph"],
             m["topology"]["n_internal_edges"], m["topology"]["weighted_density"],
             m["topology"]["conductance"]))
        A("")
        if m["theme"]["secondary_themes"]:
            A("- secondary themes: %s" % "; ".join(m["theme"]["secondary_themes"]))
        A("- annotation: %s, theme_score %.2f, coherence margin %.3f, databases %s"
          % (m["theme"]["annotation_confidence"], m["theme"]["theme_score"],
             m["theme"]["coherence_margin"],
             "/".join(m.get("module_databases", [])) or "-"))
        A("- evaluation: %s (%s)%s"
          % ("qualifies" if m["qualifies"] else "does not qualify",
             m["qualification_note"],
             "; rules " + ", ".join(m["rules"]) if m["rules"] else ""))
        if sig:
            A("- top terms:")
            for r in sig[:5]:
                A("    - %s (%s) BH %.2g, %d/%d genes, fold %.1f"
                  % (r["term"], r["database"], r["p_bh"], r["overlap"],
                     r["term_size"], r["fold_enrichment"]))
        else:
            A("- no term at FDR < 0.05 in any of the three databases")
        A("- genes: %s" % ", ".join(m["genes"]))
        A("")
    open(os.path.join(out_dir, "E_AGENT_REPORT.md"), "w").write("\n".join(L) + "\n")
