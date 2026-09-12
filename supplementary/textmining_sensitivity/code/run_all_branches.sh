#!/usr/bin/env bash
set -u
export PYTHONPATH=${KMAD_PROJECT_ROOT}/bib-kmad/pydeps
export CUDA_VISIBLE_DEVICES=""
export OMP_NUM_THREADS=4
PY=${KMAD_HOME}/venv_organoid/bin/python
for S in HCC CRC MEL; do
  for B in full_published full_recombined notext; do
    echo "########## $S / $B"
    $PY run_branch.py "$S" "$B" 2>&1 | grep -E "^\[[123]/3\]|Traceback|Error:" || echo "   FAILED"
  done
done
