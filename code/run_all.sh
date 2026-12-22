#!/usr/bin/env bash
# Reproduce every number and figure for PC-5819 from the official public data.
# Usage (from anywhere):  bash code/run_all.sh            # data/ already present
#                         bash code/run_all.sh --download # fetch data/ first and verify sha256
# Needs: uv, curl. Uses <= 4 BLAS threads. Total runtime ~5 min on a laptop (after download).
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(dirname "$HERE")"
cd "$ROOT"
if [ ! -x .venv/bin/python ]; then
  uv venv --python 3.12 .venv
  VIRTUAL_ENV=.venv uv pip install -r code/requirements.txt
fi
PY=".venv/bin/python -I"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4 VECLIB_MAXIMUM_THREADS=4
if [ "${1:-}" = "--download" ]; then
  $PY code/download_data.py "$ROOT/data"          # verifies against data/*/SOURCE.txt
fi
mkdir -p results/figures
$PY code/validate.py      > results/validation.log
$PY code/match_sne.py     > results/matches.log
for c in PantheonPlus DESY5 DESDovekie; do
  $PY code/variants.py "$c" > "results/variants_$c.log"   # 2000 null mocks, seed 5819
  $PY code/controls.py "$c" > "results/controls_$c.log"   # NC1 random splits, NC2 placebos
done
$PY code/matched.py       > results/matched.log
$PY code/w0wa.py          > results/w0wa.log
$PY code/posthoc.py       > results/posthoc.log            # NOT pre-specified
$PY code/make_results.py  > results/make_results.log
$PY code/figures.py
echo "done: results/results.json, results/figures/"
