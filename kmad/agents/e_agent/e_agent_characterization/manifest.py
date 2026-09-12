# -*- coding: utf-8 -*-
"""
F. Run manifest.

Records everything needed to reproduce the run byte-for-byte: inputs and their
hashes, database versions, statistical method, correction, thresholds, theme
weights, embedding model, seeds, and the environment/commit stamp.
"""

import hashlib
import os
import platform
import subprocess
import sys
from datetime import datetime

import config
from frozen_guard import sha256_of


def _git_commit(path):
    try:
        out = subprocess.check_output(
            ["git", "-C", path, "rev-parse", "HEAD"],
            stderr=subprocess.DEVNULL,
        )
        return out.decode().strip()
    except Exception:
        return "not_a_git_repository"


def _dir_fingerprint(path, patterns=(".py",)):
    """Stable hash of the component's own source, in place of a commit id."""
    digest = hashlib.sha256()
    for name in sorted(os.listdir(path)):
        if not name.endswith(patterns):
            continue
        digest.update(name.encode("utf-8"))
        digest.update(sha256_of(os.path.join(path, name)).encode("utf-8"))
    return digest.hexdigest()


# Provenance of the local GMT copies, established by auditing the download
# scripts that sit beside them.  Recorded verbatim; no download date is
# invented beyond the on-disk mtime of the file itself.
GMT_PROVENANCE = {
    "GO_BP": {
        "enrichr_library_name": "GO_Biological_Process_2023",
        "retrieved_by": "KMAP/resources/enrichment_db/download_enrichment_db.py "
                        "-> gseapy.get_library(name=..., organism='Human')",
        "source": "Enrichr gene set library (maayanlab.cloud), materialised locally",
        "version_label": "GO_Biological_Process_2023 (Enrichr library release label)",
        "note": "writer upper-cases and de-duplicates symbols and sets the GMT "
                "description field to 'NA'",
    },
    "KEGG": {
        "enrichr_library_name": "KEGG_2021_Human",
        "retrieved_by": "KMAP/resources/enrichment_db/download_enrichment_db.py "
                        "-> gseapy.get_library(name=..., organism='Human')",
        "source": "Enrichr gene set library (maayanlab.cloud), materialised locally",
        "version_label": "KEGG_2021_Human (Enrichr library release label)",
        "note": "writer upper-cases and de-duplicates symbols and sets the GMT "
                "description field to 'NA'",
    },
    "Hallmark": {
        "enrichr_library_name": "MSigDB_Hallmark_2020",
        "retrieved_by": "KMAP/resources/enrichment_db/download_hallmarker.py -> "
                        "https://maayanlab.cloud/Enrichr/geneSetLibrary"
                        "?mode=text&libraryName=MSigDB_Hallmark_2020",
        "source": "Enrichr gene set library (maayanlab.cloud), raw text download",
        "version_label": "MSigDB_Hallmark_2020 (Enrichr library release label)",
        "note": "downloaded verbatim; description field is empty",
    },
}


def build_manifest(modules, databases, family_stats, audit_record,
                   started_at, finished_at, universes=None, universe_mode=None,
                   extra=None):
    component_dir = os.path.dirname(os.path.abspath(__file__))

    universes = universes or {}
    database_versions = {}
    for db_name, meta in sorted(databases.items()):
        provenance = GMT_PROVENANCE.get(db_name, {})
        database_versions[db_name] = {
            "database": db_name,
            "gmt_file": meta["path"],
            "gmt_file_basename": config.ENRICHMENT_DATABASES[db_name],
            "sha256": sha256_of(meta["path"]),
            "file_mtime_utc": datetime.utcfromtimestamp(
                os.path.getmtime(meta["path"])).strftime("%Y-%m-%dT%H:%M:%SZ"),
            "number_of_gene_sets": meta["n_terms_total"],
            "background_gene_count": len(universes.get(db_name, ())),
            "tested_gene_identifier_type": "HGNC gene symbol, upper case",
            "version_source": provenance,
            "identical_copies_in_repo": [
                "KMAP/resources/enrichment_db/",
                "KMAP_0/resources/enrichment_db/",
                "KMAP_multiagent/resources/enrichment_db/",
                "kmad_github/KMAD/resources/enrichment_db/",
            ],
            "copy_selection_rationale":
                "all repo copies are byte-identical (same sha256); "
                "KMAP_multiagent is used because FULL_KMAD_REFERENCE_FREEZE.md "
                "names it as the code base for revision/re-analysis",
        }

    manifest = {
        "component": "E-Agent functional characterization",
        "purpose": ("descriptive internal functional characterization, module "
                    "interpretation, diagnostics and standardised reporting for "
                    "the frozen K-MAD primary partition"),
        "started_at": started_at,
        "finished_at": finished_at,
        "code": {
            "component_directory": component_dir,
            "component_source_sha256": _dir_fingerprint(component_dir),
            "reused_project_modules": [
                "KMAP_multiagent/tools/e_tools/enrichment_tools.py (load_gmt, bh_adjust)",
                "KMAP_multiagent/tools/e_tools/network_metrics.py",
                "KMAP_multiagent/tools/e_tools/semantic_metrics.py",
                "KMAP_multiagent/tools/shared/encoder_utils.py",
            ],
            "git_commit_agent_protein": _git_commit(config.ROOT),
            "git_commit_kmap_multiagent": _git_commit(config.KMAP_CODE_ROOT),
        },
        "inputs": {
            "frozen_partition_file": config.FROZEN_PARTITION_FILE,
            "frozen_partition_sha256": sha256_of(config.FROZEN_PARTITION_FILE),
            "frozen_partition_n_modules": len(modules),
            "frozen_partition_n_genes": sum(m["module_size"] for m in modules),
            "frozen_freeze_document": config.FROZEN_FREEZE_DOC,
            "frozen_universe_file": config.FROZEN_UNIVERSE_FILE,
            "frozen_universe_sha256": sha256_of(config.FROZEN_UNIVERSE_FILE),
            "frozen_universe_size": 605,
            "dewr_edge_file": config.DEWR_EDGE_FILE,
            "dewr_edge_file_sha256": sha256_of(config.DEWR_EDGE_FILE),
            "kagent_output_dir": config.KAGENT_OUTPUT_DIR,
            "kagent_intent_vector":
                os.path.join(config.KAGENT_OUTPUT_DIR, "intent_vec.npy"),
            "manual_label_source": config.MANUAL_LABEL_SOURCE,
        },
        "enrichment": {
            "universe_mode": universe_mode or config.ENRICHMENT_UNIVERSE_MODE,
            "universe_description": config.UNIVERSE_MODE_LABELS.get(
                universe_mode or config.ENRICHMENT_UNIVERSE_MODE),
            "background_sizes_per_database":
                {k: len(v) for k, v in sorted(universes.items())},
            "background_equivalence_statement":
                ("design-equivalent genome-scale background, not numerically "
                 "identical to the historical Enrichr server-side background. "
                 "The local GMT files are the same Enrichr libraries "
                 "(GO_Biological_Process_2023 / KEGG_2021_Human / "
                 "MSigDB_Hallmark_2020) materialised offline, but Enrichr's "
                 "server-side background handling cannot be verified from "
                 "these files, so numerical equivalence is not claimed."),
            "databases_used": sorted(config.ENRICHMENT_DATABASES),
            "databases_excluded": {
                "Reactome_2022": ("deliberately excluded from E-Agent internal "
                                  "enrichment; retained only for the Section 2.8 "
                                  "external CorePeel benchmark"),
            },
            "database_versions": database_versions,
            "upstream_candidate_set": {
                "file": config.FROZEN_CANDIDATE_SET_FILE,
                "size": config.FROZEN_CANDIDATE_SET_SIZE,
                "role": "upstream discovery candidate set that bounds module "
                        "membership; NOT the primary enrichment background",
            },
            "method": config.ENRICHMENT_METHOD,
            "multiple_testing_correction": config.MULTIPLE_TESTING_CORRECTION,
            "fdr_threshold": config.FDR_THRESHOLD,
            "min_term_size_in_universe": config.MIN_TERM_SIZE_IN_UNIVERSE,
            "min_overlap": config.MIN_OVERLAP,
            "ontology_redundancy_reduction": config.APPLY_REDUNDANCY_REDUCTION,
            "testing_family": ("per (module x database); all universe-restricted "
                               "terms with >= min_term_size_in_universe genes and "
                               ">= min_overlap module genes"),
            "family_sizes": family_stats,
            "change_log": [
                {
                    "change": "enrichment background corrected to genome scale",
                    "previous_primary_implementation":
                        "frozen 605-gene HCC candidate set used as the ORA "
                        "background for all three databases",
                    "corrected_primary_implementation":
                        "per-database background = the complete gene union of "
                        "the corresponding local GMT collection; the three "
                        "databases have different background sizes",
                    "reason":
                        "restore the original genome-scale enrichment design, "
                        "while substituting frozen local GMT copies for the "
                        "online Enrichr service to make the analysis "
                        "reproducible offline",
                    "605_result_disposition":
                        "retained unchanged as a candidate-universe sensitivity "
                        "analysis under results/e_agent/sensitivity_universe_605/",
                },
                {
                    "change": "multiple testing correction verified and re-implemented",
                    "previous": ("gseapy/Enrichr 'Adjusted P-value' returned by the "
                                 "remote Enrichr web service (Benjamini-Hochberg, "
                                 "computed server-side, not reproducible offline), "
                                 "against Enrichr's own genome-wide background"),
                    "current": ("local scipy hypergeometric test with an in-repo "
                                "Benjamini-Hochberg implementation over the frozen "
                                "605-gene universe"),
                },
                {
                    "change": "non-significant terms no longer reported as Top10",
                    "previous": ("get_top_terms_and_pvals() fell back to the full "
                                 "unfiltered result when no term passed adjP<0.05, "
                                 "so modules with Sig_Term_Count=0 still showed ten "
                                 "terms (e.g. Module 8 KEGG adjP~0.079, Module 9 "
                                 "Hallmark adjP~0.077)"),
                    "current": ("only FDR<0.05 terms are emitted; an empty result is "
                                "written as 'none (FDR<0.05)'"),
                },
                {
                    "change": "Reactome removed from E-Agent internal enrichment",
                    "previous": ("GENESET_LIBRARIES included Reactome_2022 and its "
                                 "terms fed the automatic functional label"),
                    "current": ("GO BP / KEGG / Hallmark only; a blocklist assertion "
                                "rejects any Reactome-shaped database"),
                },
                {
                    "change": "concept support source corrected",
                    "previous": ("semantic_metrics.load_kagent_semantic_context() "
                                 "grouped gene_concept_edges.csv on a 'gene'/'Gene' "
                                 "column that does not exist (the column is "
                                 "'gene_raw'), so Mean_ConceptSupport was silently "
                                 "0.0 for every module"),
                    "current": ("gene_concept_support is read from K-Agent's "
                                "gene_to_pathways.json and gene_to_processes.json, "
                                "which are keyed by resolved gene symbol"),
                },
            ],
        },
        "theme_generation": {
            "method": ("term-name normalisation -> local BioBERT embedding -> "
                       "hybrid semantic/shared-gene similarity -> average-linkage "
                       "agglomerative clustering with a silhouette-selected cut -> "
                       "component-weighted theme_score -> representative term label"),
            "label_generation": ("verbatim representative database term selected by "
                                 "centrality + evidence strength; no generative model, "
                                 "no external LLM API"),
            "embedding_model": config.EMBEDDING_MODEL_NAME,
            "embedding_model_dir": config.BIOBERT_MODEL_DIR,
            "embedding_model_config_sha256":
                sha256_of(os.path.join(config.BIOBERT_MODEL_DIR, "config.json")),
            "embedding_weights_sha256":
                sha256_of(os.path.join(config.BIOBERT_MODEL_DIR, "pytorch_model.bin")),
            "embedding_dim": config.EMBEDDING_DIM,
            "embedding_pooling": "CLS token of the final hidden layer, L2-normalised",
            "similarity_alpha": config.THEME_SIMILARITY_ALPHA,
            "linkage_method": config.THEME_LINKAGE_METHOD,
            "k_selection": "max mean silhouette width over k in [2, %d]" % config.THEME_K_MAX,
            "k_max": config.THEME_K_MAX,
            "min_terms_for_clustering": config.THEME_MIN_TERMS_FOR_CLUSTERING,
            "theme_score_weights": config.THEME_SCORE_WEIGHTS,
            "theme_score_semantics": ("ranks annotation themes within a module; "
                                      "explicitly NOT a module validity, confidence "
                                      "or correctness probability"),
            "label_centrality_weight": config.THEME_LABEL_CENTRALITY_WEIGHT,
            "coherence_margin_min": config.THEME_COHERENCE_MARGIN_MIN,
            "max_secondary_themes": config.MAX_SECONDARY_THEMES,
            "redundancy_max": config.THEME_REDUNDANCY_MAX,
            "annotation_confidence_rules": config.ANNOTATION_CONFIDENCE_RULES,
        },
        "diagnostics": {
            "thresholds": config.DIAGNOSTIC_THRESHOLDS,
            "rules": ["R1", "R2", "R3", "R4", "R5", "R6"],
            "recommendation_only": True,
            "note": ("diagnostics never modify a parameter, never re-run M-Agent, "
                     "never trigger an optimization loop and never remove a module"),
        },
        "determinism": {
            "random_seed": config.RANDOM_SEED,
            "PYTHONHASHSEED": config.PYTHONHASHSEED,
            "stochastic_components": "none (no sampling, no permutation, no model training)",
            "torch_grad": "disabled (inference only)",
        },
        "environment": {
            "python": sys.version.split()[0],
            "executable": sys.executable,
            "platform": platform.platform(),
        },
        "frozen_partition_audit": audit_record,
        "outputs": config.OUTPUT_DIRS,
    }

    try:
        import numpy
        import scipy
        import torch
        import transformers
        manifest["environment"]["package_versions"] = {
            "numpy": numpy.__version__,
            "scipy": scipy.__version__,
            "torch": torch.__version__,
            "transformers": transformers.__version__,
        }
    except Exception as exc:  # pragma: no cover - environment probe only
        manifest["environment"]["package_versions"] = {"error": str(exc)}

    if extra:
        manifest.update(extra)
    return manifest


def timestamp():
    return datetime.now().strftime("%Y-%m-%dT%H:%M:%S")
