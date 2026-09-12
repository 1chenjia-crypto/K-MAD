"""Evaluator wrapper — package-local resources, frozen rules.

The rules are the adapted Core&Peel protocol used throughout the revision and are not
re-implemented here: ``evaluate_reactomepa`` is imported from ``benchmark/standardized``.
This module only resolves the resource paths inside the package and fixes the reference
assignment per scenario.
"""
import json
import os
import sys
import tempfile
from pathlib import Path

PKG_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PKG_ROOT / "benchmark" / "standardized"))

# The frozen evaluator creates a scratch output directory under KMAD_PROJECT_ROOT at import
# time.  We only borrow its two pure functions, so point that root at a temporary directory
# rather than letting it write into the package.  The evaluator itself is not modified.
os.environ.setdefault("KMAD_PROJECT_ROOT", tempfile.mkdtemp(prefix="kmad_eval_"))

from _pathway_level_evaluator import read_gmt                 # noqa: E402
from _run_final_benchmark import evaluate_reactomepa          # noqa: E402

GMT = PKG_ROOT / "resources" / "redistributable" / "enrichment_db" / "Reactome_2022.gmt"
REF_DIR = PKG_ROOT / "benchmark" / "standardized" / "direct_reference"

# Open Targets direct disease references, release 26.06, enableIndirect: false.
REFERENCE = {"HCC": "HCC",
             "CRC": "colorectal_adenocarcinoma",
             "MEL": "melanoma"}

MIN_MODULE_SIZE = 3


def load_pathways():
    pathways = read_gmt(str(GMT))
    universe = set().union(*[g for _, g in pathways])
    return pathways, universe


def load_reference(scenario):
    name = REFERENCE[scenario]
    return name, set(json.load(open(REF_DIR / ("ref_C_%s.json" % name))))


def evaluate(modules, scenario, pathways, universe):
    """One partition against one disease reference.

    ``modules`` is a list of (module_id, gene set).  Returns (summary dict, detail rows);
    each detail row carries whether that Reactome pathway is disease-supported, which is a
    property of the pathway and the reference, not of the method.
    """
    name, ref = load_reference(scenario)
    mods = [(m, set(g)) for m, g in modules if len(g) >= MIN_MODULE_SIZE]
    summaries, detail = evaluate_reactomepa({"arm": mods}, universe, pathways, {name: ref})
    return summaries[0], detail
