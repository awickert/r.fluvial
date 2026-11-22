#!/bin/bash
# postprocess.sh runs/NAME : everything computed from a finished uniform run
#   steady_state.txt/.png (from history.csv), the GeoTIFFs (export.txt), verify.txt/.png,
#   hillshade.png, balance_ratio.tif, crossover_cells.tif
cd "$(dirname "$0")"
python3 steady_state.py $1 100 | tee $1/steady_state.txt
python3 export_dem.py $1 | tee $1/export.txt
python3 verify_dem.py $1 | tee $1/verify.txt
