"""E-Agent configuration.  Every threshold, weight, path and seed lives here.

Paths come from environment variables so the package carries no machine-specific
default:

    KMAD_RESOURCE_DIR   third-party resources (GMTs, BioBERT).  See docs/RESOURCES.md
    KMAD_RUN_DIR        pipeline outputs to read (partition CSV, DEWR edge CSV)
    KMAD_OUT_DIR        where E-Agent writes (default: <run dir>/e_agent)
"""
import os

# ---- modes -------------------------------------------------------------------
MODE_MANUSCRIPT = "manuscript"
MODE_EXTENDED = "extended"
VALID_MODES = (MODE_MANUSCRIPT, MODE_EXTENDED)
MODE = os.environ.get("KMAD_E_AGENT_MODE", MODE_MANUSCRIPT)

# ---- paths -------------------------------------------------------------------
RESOURCE_DIR = os.environ.get("KMAD_RESOURCE_DIR", "resources")
RUN_DIR = os.environ.get("KMAD_RUN_DIR", "run")
OUT_DIR = os.environ.get("KMAD_OUT_DIR", "")

ENRICHMENT_DB_DIR = os.path.join(RESOURCE_DIR, "enrichment_db")
BIOBERT_MODEL_DIR = os.path.join(RESOURCE_DIR, "biobert")

# ---- enrichment --------------------------------------------------------------
# Reactome is deliberately absent: it is reserved for the standardized
# pathway-recovery benchmark (Methods 2.8).  Sharing an annotation source between
# internal characterization and external evaluation would make the two circular.
DATABASES = ("GO_BP", "KEGG", "Hallmark")
GMT_FILES = {
    "GO_BP": "GO_Biological_Process_2023.gmt",
    "KEGG": "KEGG_2021_Human.gmt",
    "Hallmark": "MSigDB_Hallmark_2020.gmt",
}
EXCLUDED_DATABASES = ("Reactome",)

# "per_database_gmt" (PRIMARY, Methods 2.6): for each database the background is
# the complete gene union of that GMT collection, so the three backgrounds differ
# (GO_BP 14697 / KEGG 8078 / Hallmark 4383 for the frozen releases).
# "candidate_set" (SENSITIVITY): the upstream candidate gene set.
ENRICHMENT_UNIVERSE_MODE = os.environ.get("KMAD_UNIVERSE_MODE", "per_database_gmt")
VALID_UNIVERSE_MODES = ("per_database_gmt", "candidate_set")
CANDIDATE_SET_FILE = os.environ.get("KMAD_CANDIDATE_SET", "")

FDR_ALPHA = 0.05
# Methods 2.6 states no gene-set size bound, so the default applies none and the
# manuscript numbers are reproduced.  Set both to enable filtering.
MIN_GENE_SET_SIZE = int(os.environ.get("KMAD_MIN_GENE_SET", "0")) or None
MAX_GENE_SET_SIZE = int(os.environ.get("KMAD_MAX_GENE_SET", "0")) or None

# ---- themes ------------------------------------------------------------------
# BioBERT CLS cosines occupy a narrow 0.88-0.93 band, so similarity is computed
# on MEAN-CENTRED embeddings.  The redundancy test runs in the same centred
# space; on raw cosine every secondary theme looks redundant and the list empties.
CENTRE_EMBEDDINGS = True
MAX_TERMS_FOR_THEMES = 40
N_SECONDARY_THEMES = 2
# Internal coherence is a MARGIN (in-cluster mean minus out-of-cluster mean), not
# an absolute similarity: a large heterogeneous theme necessarily has a lower
# absolute mean than a tight four-term cluster.
THEME_COHERENCE_MARGIN = 0.02
THEME_REDUNDANCY_MARGIN = 0.15

# ---- evaluation: R1-R6 (both modes) -----------------------------------------
R1_SMALL_MODULE_SIZE = 5
R1_SMALL_MODULE_FRACTION = 0.40
R2_LARGE_MODULE_FRACTION = 0.30
R5_MIN_TESTABLE_SIZE = 5
THEME_HETEROGENEITY_MARGIN = 0.02
MIN_ENRICHED_FRACTION = 1.00
MIN_MULTI_DB_FRACTION = 0.50

# ---- advisory composite score (extended mode only) --------------------------
# Sub-scores are min-max normalised WITHIN the partition, so they span 0..1 by
# construction.  An absolute acceptance threshold on such a quantity is not
# meaningful, so the composite is a RANKING AID and the qualify/not-qualify
# decision uses the absolute criteria above instead.
SCORE_WEIGHTS = {"enrichment": 0.40, "topology": 0.35, "semantic": 0.25}
WEAK_SUBSCORE_THRESHOLD = 0.25

SEED = 42


def assert_config():
    assert MODE in VALID_MODES, "bad KMAD_E_AGENT_MODE: %r" % MODE
    assert ENRICHMENT_UNIVERSE_MODE in VALID_UNIVERSE_MODES, ENRICHMENT_UNIVERSE_MODE
    assert not (set(DATABASES) & set(EXCLUDED_DATABASES)), "Reactome leaked in"
    for d in DATABASES:
        assert d in GMT_FILES, d
    s = sum(SCORE_WEIGHTS.values())
    assert abs(s - 1.0) < 1e-9, "SCORE_WEIGHTS must sum to 1.0, got %r" % s
    if ENRICHMENT_UNIVERSE_MODE == "candidate_set":
        assert CANDIDATE_SET_FILE, "candidate_set mode needs KMAD_CANDIDATE_SET"
