#!/usr/bin/env bash
set -u
export PYTHONPATH=${KMAD_PROJECT_ROOT}/bib-kmad/pydeps
export CUDA_VISIBLE_DEVICES=""
export OMP_NUM_THREADS=4
PY=${KMAD_HOME}/venv_organoid/bin/python
$PY build_candidate_ppi_v2.py 2>&1 | grep -E "^   |^=="
for S in HCC CRC MEL; do
  for B in full_published full_recombined notext; do
    echo "########## $S / $B"
    $PY run_branch_v2.py "$S" "$B" 2>&1 | grep -E "^\[[123]/3\]|Traceback" || echo "   FAILED"
  done
done
$PY finish_and_evaluate_v2.py 2>&1 | tail -14
