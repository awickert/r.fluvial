#!/bin/bash
# exploratory 1 km runs from the rough, drained start (make_initial.py), no finder, dt = 500 yr
cd "$(dirname "$0")"
PY=/tmp/claude-1000/-home-awickert-dataanalysis-r-fluvial/46e3c6bf-73e4-406b-bffa-96204fdc9d5e/scratchpad/landlab_venv/bin/python
export OMP_NUM_THREADS=1
for spec in "1e-5 1" "4e-5 1" "1e-4 1" "1e-5 0" "4e-5 0"; do
  set -- $spec
  nohup $PY run_lem.py --name explore_K$1_dep$2 --nrows 501 --ncols 502 --dx 2 --U 1e-4 --K $1 --D 0.02 --m 0.525 --n 1 --seed 0 --deposit $2 --start-from runs/initial_501x502_seed0.npy --schedule 3e6:500:none --checkpoint-every 200 > runs/explore_K$1_dep$2.log 2>&1 &
done
