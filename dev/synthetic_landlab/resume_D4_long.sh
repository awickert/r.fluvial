#!/bin/bash
# uniform_dep0_D4 resumed from its checkpoint at 2.7 Myr (not steady there; REPORT.md): on to 5 Myr
# at dt = 500 yr, then the small-dt stretches again. Same parameters as launch_uniform.sh.
cd "$(dirname "$0")"
PY=/tmp/claude-1000/-home-awickert-dataanalysis-r-fluvial/46e3c6bf-73e4-406b-bffa-96204fdc9d5e/scratchpad/landlab_venv/bin/python
export OMP_NUM_THREADS=1
nohup $PY run_lem.py --name uniform_dep0_D4 --nrows 601 --ncols 602 --dx 2 --U 1e-4 --K 1e-5 --m 0.525 --n 1 --seed 0 --start-from runs/initial_601x602_seed0.npy --checkpoint-every 200 --D 0.08 --deposit 0 --schedule ${1:-5e6:500:none,5.05e6:100:lemdemo,5.075e6:25:lemdemo,5.1e6:6.25:lemdemo} --resume 1 >> runs/uniform_dep0_D4.log 2>&1 &
