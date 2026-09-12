#!/usr/bin/env python3
"""Run one scenario / one STRING branch through the stages that depend on the network.

    python run_branch.py <HCC|CRC|MEL> <full_published|full_recombined|notext>

Stages re-run, because all of them depend on which STRING edges survive the >= 700 filter:
  1. confidence filter at >= 700 on the branch's candidate PPI
  2. NodePriority   -> core subnetwork
  3. DEWR agent     -> the non-semantic edge components on that core network
The K-Agent outputs (embeddings, semantic prior, sentences) are reused unchanged: they do not
depend on the STRING channel composition.

The corrected sparse semantic term, the GAT and the fusion are applied afterwards by
finish_branch.py, exactly as in the frozen main analysis, so that this script produces the
component table and nothing that the main pipeline would otherwise own.
"""
import json
import shutil
import sys
import uuid
from pathlib import Path

import pandas as pd

R = Path("${KMAD_PROJECT_ROOT}")
E = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(R / "KMAP_multiagent"))

from protocol.messages import AgentMessage                    # noqa: E402
from agents.node_priority_agent import NodePriorityAgent      # noqa: E402
from agents.dewr_agent import DEWRAgent                       # noqa: E402

KAGENT = {
    "HCC": R / "runs/GSE63898_HCC_vs_Cirrhosis/20260413_144755/KAgent_output",
    "CRC": R / "runs/colorectal_adenoma_colorectal_adenocarcinoma_adenoma_carcinoma_sequence_20260828_150607/KAgent_output",
    "MEL": R / "runs/melanocytic_nevus_melanoma_nevus_to_melanoma_progression_20260829_133601/KAgent_output",
}
SCORE_THRESHOLD = 700
GAT_KW = dict(gat_epochs=10, gat_hidden=128, gat_out=64, gat_heads=2,
              gat_dropout=0.2, gat_neg_ratio=2)


def msg(receiver, task, inputs):
    return AgentMessage(message_id=str(uuid.uuid4()), run_id="string_textmining_sensitivity",
                        sender="driver", receiver=receiver, task_type=task, inputs=inputs)


def main():
    scen, branch = sys.argv[1], sys.argv[2]
    base = E / "v2_floor" / "runs" / scen / branch
    cand = base / "candidate_ppi.tsv"
    df = pd.read_csv(cand, sep="\t")
    hi = df[df.combined_score >= SCORE_THRESHOLD]
    ppi700 = base / "candidate_ppi_score700.tsv"
    hi.to_csv(ppi700, sep="\t", index=False)
    nodes = set(hi.gene1.str.upper()) | set(hi.gene2.str.upper())
    print("[1/3] >=700 filter: %d rows (%d undirected edges), %d nodes"
          % (len(hi), len(hi) // 2, len(nodes)), flush=True)

    np_dir = base / "NodePriority_output"
    if np_dir.exists():
        shutil.rmtree(np_dir)
    out = NodePriorityAgent().run(msg("NodePriority-Agent", "node_priority", dict(
        kagent_output_dir=str(KAGENT[scen]), ppi_file=str(ppi700), output_dir=str(np_dir))))
    core = np_dir / "core_score700_edges.csv"
    print("[2/3] NodePriority: %s" % json.dumps(
        {k: v for k, v in (out.outputs or {}).items() if k.startswith("num_")}), flush=True)

    dw_dir = base / "DEWR_output"
    if dw_dir.exists():
        shutil.rmtree(dw_dir)
    out = DEWRAgent().run(msg("DEWR-Agent", "dewr", dict(
        kagent_output_dir=str(KAGENT[scen]), ppi_file=str(core), output_dir=str(dw_dir),
        **GAT_KW)))
    edges = dw_dir / "dewr_main_reconstructed_edges.csv"
    e = pd.read_csv(edges, encoding="utf-8-sig")
    n = set(e.gene1.str.upper()) | set(e.gene2.str.upper())
    print("[3/3] DEWR: %d edges, %d nodes -> %s" % (len(e), len(n), edges), flush=True)

    (base / "stage_summary.json").write_text(json.dumps(dict(
        scenario=scen, branch=branch,
        candidate_rows=len(df), candidate_undirected=len(df) // 2,
        ge700_rows=len(hi), ge700_undirected=len(hi) // 2, ge700_nodes=len(nodes),
        dewr_edges=len(e), dewr_nodes=len(n)), indent=1))


if __name__ == "__main__":
    main()
