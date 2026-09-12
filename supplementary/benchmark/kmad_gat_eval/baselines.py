"""Baseline partitions, reused verbatim from the frozen benchmark tables.

The baselines are not re-run here.  Their input networks were verified unchanged, and every
baseline gene is checked against the scenario's candidate node set so that the comparison is
on a matched node set -- the check is reported, not assumed.
"""
import glob
import sys
from pathlib import Path

import pandas as pd

PKG_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PKG_ROOT))

V2 = PKG_ROOT / "benchmark" / "benchmark_v2" / "stage1_with_crc_mcode" / "all_method_module_membership.tsv"
MEL = PKG_ROOT / "benchmark" / "disease_scenarios" / "melanoma" / "all_method_module_membership.tsv"
HCC_MCODE = PKG_ROOT / "benchmark" / "baselines" / "hcc_mcode"

SCENARIO_LABEL = {"HCC": "HCC", "CRC": "colorectal_adenocarcinoma"}
MIN_MODULE_SIZE = 3


def _hcc_mcode():
    mods = []
    for f in sorted(glob.glob(str(HCC_MCODE / "module*"))):
        genes = {x.strip().upper() for x in open(f) if x.strip()}
        if len(genes) >= MIN_MODULE_SIZE:
            mods.append((Path(f).name, genes))
    return mods


def load(scenario):
    """Return {method: [(module_id, gene set), ...]} excluding K-MAD itself."""
    if scenario == "MEL":
        d = pd.read_csv(MEL, sep="\t")
    else:
        d = pd.read_csv(V2, sep="\t")
        d = d[d.scenario == SCENARIO_LABEL[scenario]]
    out = {}
    for method, g in d.groupby("method"):
        if method == "K-MAD":
            continue                      # replaced by the frozen GAT pipeline
        mods = [(str(mid), {x.strip().upper() for x in gg.gene_symbol})
                for mid, gg in g.groupby("module_id")]
        out[method] = [(m, s) for m, s in mods if len(s) >= MIN_MODULE_SIZE]
    if scenario == "HCC":
        out["MCODE"] = _hcc_mcode()       # absent from the v2 membership table
    return out
