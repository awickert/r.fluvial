#!/bin/bash
# postprocess_layered.sh runs/NAME : export and verify every snapshot of a layered run
cd "$(dirname "$0")"
for d in $1/snap_*yr; do
  python3 export_dem.py $d | tee $d/export.txt
  python3 verify_layered.py $d | tee $d/verify_layered.txt
done
