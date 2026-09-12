#!/usr/bin/env bash
# =============================================================================
# K-MAD full agent chain
#
#   K-Agent -> Node-priority -> DEWR-Agent (with GAT) -> M-Agent -> E-Agent
#
# A single forward pass.  E-Agent's verdict and parameter advice are advisory
# output; no stage consumes them, nothing re-clusters, no parameter is tuned.
# MACP (kmad/agents/macp/) is an optional review interface, not part of the chain.
#
# Stages 1-4 need third-party resources (literature corpus, BioBERT, STRING,
# gene alias map); see docs/RESOURCES.md.  Stage 5 needs only the three gene-set
# libraries and runs on any partition, so it can be used on its own.
# =============================================================================
set -euo pipefail
cd "$(dirname "$0")/.."
ROOT="$(pwd)"

PY="${PYTHON:-python}"
: "${KMAD_RESOURCE_DIR:=$ROOT/resources}"
: "${KMAD_RUN_DIR:=$ROOT/run}"
export KMAD_RESOURCE_DIR KMAD_RUN_DIR PYTHONPATH="$ROOT:${PYTHONPATH:-}"
export PYTHONHASHSEED=0 TRANSFORMERS_OFFLINE=1

mkdir -p "$KMAD_RUN_DIR"
echo "resources : $KMAD_RESOURCE_DIR"
echo "run dir   : $KMAD_RUN_DIR"
echo

STAGES="${STAGES:-1,2,3,4,5}"
has() { [[ ",$STAGES," == *",$1,"* ]]; }

if has 1; then
  echo "== Stage 1/5  K-Agent - literature semantic extraction =="
  ( cd "$ROOT/kmad/agents/k_agent" \
    && PYTHONPATH="$ROOT/kmad/agents/_shared:$ROOT/kmad/agents/k_agent:$PYTHONPATH" \
       "$PY" run_kmad_pipeline.py )
fi

if has 2; then
  echo "== Stage 2/5  Node-priority selection - topology-supported core =="
  ( cd "$ROOT/kmad/agents/node_priority" && "$PY" run_node_priority_core_subnetwork.py )
fi

if has 3; then
  echo "== Stage 3/5  DEWR-Agent (with GAT) - edge reweighting =="
  # Reweights existing topology-supported edges only; adds no semantic-only edge.
  # On raw K-Agent embeddings the 0.60 similarity threshold removes nothing, so
  # the GAT refinement is what makes that threshold take effect.
  ( cd "$ROOT/kmad" \
    && PYTHONPATH="$ROOT/kmad:$ROOT/kmad/agents/_shared:$PYTHONPATH" \
       "$PY" -m agents.dewr_agent.run_kmad_dewr_gat --out "$KMAD_RUN_DIR" )
fi

if has 4; then
  echo "== Stage 4/5  M-Agent - weighted Leiden =="
  # RBConfigurationVertexPartition, resolution 1.5, seed 42, min module size 3.
  ( cd "$ROOT/kmad/agents/m_agent" && "$PY" leiden_on_dewr_wfinal.py )
fi

if has 5; then
  echo "== Stage 5/5  E-Agent - characterization, evaluation, advice, report =="
  "$PY" -m kmad.e_agent.run \
      --modules "${KMAD_MODULES:-$KMAD_RUN_DIR/modules.csv}" \
      --edges   "${KMAD_EDGES:-$KMAD_RUN_DIR/dewr_edges.csv}" \
      --resource-dir "$KMAD_RESOURCE_DIR" \
      --out "$KMAD_RUN_DIR/e_agent" \
      --label "${KMAD_LABEL:-kmad-run}" \
      ${KMAD_E_AGENT_ARGS:-}
fi

echo
echo "MACP is an optional advisory parameter-review interface (kmad/agents/macp/)."
echo "It is not part of this chain and modifies no result."
