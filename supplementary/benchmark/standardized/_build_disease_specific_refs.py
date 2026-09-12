"""
Build disease-SPECIFIC Open Targets references (option B): keep only germline/clinical
qualifying sources, drop the pan-cancer somatic driver catalogs (cancerGeneCensus,
intogen, evaSomatic, cancerBiomarkers) that were inflating the references via OT
indirect (ontology-propagated) associations.

Germline/clinical qualifying sources:
    gwasCredibleSets, geneBurden, eva, genomicsEngland, gene2Phenotype,
    uniprotVariants, orphanet, clingen
"""
# --- K-MAD release: project-root resolution (added during packaging) -----------
import os as _os
PROJECT_ROOT = _os.environ.get('KMAD_PROJECT_ROOT', _os.path.abspath(
    _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')))
# -------------------------------------------------------------------------------
import pandas as pd

ROOT = PROJECT_ROOT
GERMLINE_CLINICAL = ['gwasCredibleSets', 'geneBurden', 'eva', 'genomicsEngland',
                     'gene2Phenotype', 'uniprotVariants', 'orphanet', 'clingen']


def _pos(v):
    if v in (None, "", "No data", "nan", "NaN", "None"):
        return False
    try:
        return float(v) > 0
    except (ValueError, TypeError):
        return False


def from_raw(path):
    """CRC/melanoma raw OT export -> genes with >=1 germline/clinical source."""
    d = pd.read_csv(path, sep="\t"); d.columns = [str(c).strip() for c in d.columns]
    out = set()
    for _, r in d.iterrows():
        if any(s in d.columns and _pos(r[s]) for s in GERMLINE_CLINICAL):
            out.add(str(r["symbol"]).strip().upper())
    return out


def from_frozen(path):
    """HCC/Cirrhosis frozen ge1 file -> genes whose highconf_source_ids include a
    germline/clinical source."""
    d = pd.read_csv(path, sep="\t"); d.columns = [str(c).strip() for c in d.columns]
    gset = set(GERMLINE_CLINICAL)
    out = set()
    for _, r in d.iterrows():
        srcs = {x.strip() for x in str(r["highconf_source_ids"]).replace(";", ",").split(",") if x.strip()}
        if srcs & gset:
            out.add(str(r["symbol"]).strip().upper())
    return out


def build_all():
    OT = ROOT + "/bib-kmad/benchmark-dataset/open-target/highconf_reference_audit_local_tsv"
    return {
        "HCC": from_frozen(f"{OT}/hcc_local_highconf_ge1_source_genes.tsv"),
        "Cirrhosis": from_frozen(f"{OT}/cirrhosis_local_highconf_ge1_source_genes.tsv"),
        "colorectal_adenoma": from_raw(ROOT + "/multi-disease/colorectal-adenoma/colorectal-adenoma.tsv"),
        "colorectal_adenocarcinoma": from_raw(ROOT + "/multi-disease/colorectal-adenoma/colorectal-adenocarcinoma.tsv"),
        "melanocytic_nevus": from_raw(ROOT + "/multi-disease/melanoma/melanocytic nevus.tsv"),
        "melanoma": from_raw(ROOT + "/multi-disease/melanoma/cutaneous melanoma.tsv"),
    }


if __name__ == "__main__":
    for k, v in build_all().items():
        print(f"{k:28s} disease-specific ref = {len(v)}")
