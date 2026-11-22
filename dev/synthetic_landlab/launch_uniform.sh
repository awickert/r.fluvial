#!/bin/bash
# the three uniform runs: 601 x 602 nodes of 2 m, seed 0, start runs/initial_601x602_seed0.npy
# (python3 make_initial.py 601 602 2 0 runs/initial_601x602_seed0.npy). Add "--resume 1" to resume.
cd "$(dirname "$0")"
PY=/tmp/claude-1000/-home-awickert-dataanalysis-r-fluvial/46e3c6bf-73e4-406b-bffa-96204fdc9d5e/scratchpad/landlab_venv/bin/python
export OMP_NUM_THREADS=1
COMMON="--nrows 601 --ncols 602 --dx 2 --U 1e-4 --K 1e-5 --m 0.525 --n 1 --seed 0 --start-from runs/initial_601x602_seed0.npy --checkpoint-every 200"
nohup $PY run_lem.py --name uniform_dep0    $COMMON --D 0.02 --deposit 0 --schedule 2.5e6:500:none,2.6e6:100:lemdemo,2.7e6:25:lemdemo "$@" >> runs/uniform_dep0.log 2>&1 &
nohup $PY run_lem.py --name uniform_dep0_D4 $COMMON --D 0.08 --deposit 0 --schedule 2.5e6:500:none,2.6e6:100:lemdemo,2.65e6:25:lemdemo,2.7e6:6.25:lemdemo "$@" >> runs/uniform_dep0_D4.log 2>&1 &
nohup $PY run_lem.py --name uniform_plain   $COMMON --D 0.02 --deposit 1 --schedule 4e6:500:none,4.05e6:100:lemdemo,4.1e6:25:lemdemo "$@" >> runs/uniform_plain.log 2>&1 &
