#!/bin/bash
# uniform_dep0 resumed from its checkpoint with a longer first stretch (divides were still moving
# at 1.8 Myr; REPORT.md). Same parameters as launch_uniform.sh; only the schedule differs.
cd "$(dirname "$0")"
PY=/tmp/claude-1000/-home-awickert-dataanalysis-r-fluvial/46e3c6bf-73e4-406b-bffa-96204fdc9d5e/scratchpad/landlab_venv/bin/python
export OMP_NUM_THREADS=1
nohup $PY run_lem.py --name uniform_dep0 --nrows 601 --ncols 602 --dx 2 --U 1e-4 --K 1e-5 --m 0.525 --n 1 --seed 0 --start-from runs/initial_601x602_seed0.npy --checkpoint-every 200 --D 0.02 --deposit 0 --schedule ${1:-8e6:500:none,8.1e6:100:lemdemo,8.2e6:25:lemdemo} --resume 1 >> runs/uniform_dep0.log 2>&1 &
