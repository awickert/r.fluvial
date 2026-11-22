#!/bin/bash
# the three layered cases, from the finished runs/uniform_dep0. Layers 15 m thick, contrasts of 3,
# 600 kyr (two layer pairs: 4 H / U) at dt = 25 yr, snapshots through the last pair's passage.
# launch_layered.sh [--resume 1]
cd "$(dirname "$0")"
PY=/tmp/claude-1000/-home-awickert-dataanalysis-r-fluvial/46e3c6bf-73e4-406b-bffa-96204fdc9d5e/scratchpad/landlab_venv/bin/python
export OMP_NUM_THREADS=1
for c in a b c; do
  nohup $PY run_layered.py --name layered_$c --base runs/uniform_dep0 --case $c --H 15 --kfac 3 --dfac 3 --schedule 6e5:25 --snap-times 375000,450000,525000,600000 --e-window 500 --checkpoint-every 400 "$@" >> runs/layered_$c.log 2>&1 &
done
