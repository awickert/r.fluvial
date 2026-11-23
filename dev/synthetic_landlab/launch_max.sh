#!/bin/bash
# uniform_max: dz/dt = U - max(K A^m S^n, -D del^2 z)  (run_lem.py --erosion max), the parameters,
# grid, edges, and routing of uniform_dep0 (launch_uniform.sh), started from uniform_dep0's final
# surface (runs/uniform_dep0/z.npy, its t = 8.2 Myr), so t here counts from that surface.
# dt = 25 yr throughout (forward Euler; the limit dx^2 / (4 D) is 50 yr). The last stretch of the
# schedule is the window of dzdt_over_U.npy. Add "--resume 1" to resume; give another schedule as
# SCHEDULE=... to run on.
cd "$(dirname "$0")"
PY=/tmp/claude-1000/-home-awickert-dataanalysis-r-fluvial/46e3c6bf-73e4-406b-bffa-96204fdc9d5e/scratchpad/landlab_venv/bin/python
export OMP_NUM_THREADS=1
nohup $PY run_lem.py --name uniform_max --nrows 601 --ncols 602 --dx 2 --U 1e-4 --K 1e-5 --m 0.525 --n 1 --seed 0 --start-from runs/uniform_dep0/z.npy --checkpoint-every 2000 --D 0.02 --deposit 0 --erosion max --schedule ${SCHEDULE:-1.9e6:25:lemdemo,2e6:25:lemdemo} "$@" >> runs/uniform_max.log 2>&1 &
