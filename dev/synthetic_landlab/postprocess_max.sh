#!/bin/bash
# postprocess_max.sh : everything computed from the finished runs/uniform_max, the same way as
# for runs/uniform_dep0 (postprocess.sh, flowline_convergence.py, chi_diffusion_known.py,
# chi_three_integrals_known.py, all unchanged), and then process_shares.py for both runs.
# Note: verify_dem.py's residual (its check 0) is that of the sum equation; for a max() run
# read E / U in process_shares.txt instead.
cd "$(dirname "$0")"
R=runs/uniform_max
./postprocess.sh $R
(cd ../.. && python3 -W ignore dev/flowline_heads/flowline_convergence.py dev/synthetic_landlab/$R/dem_2m.tif dev/synthetic_landlab/$R/flowline > dev/synthetic_landlab/$R/flowline_convergence.txt \
  && python3 -W ignore dev/synthetic_landlab/chi_diffusion_known.py dev/synthetic_landlab/$R dev/synthetic_landlab/$R/flowline > dev/synthetic_landlab/$R/chi_diffusion_known.txt)
python3 -W ignore chi_three_integrals_known.py $R $R/flowline $R/chi_three_integrals > $R/chi_three_integrals.txt
python3 process_shares.py $R/hillshade_uniform_dep0_uniform_max.png runs/uniform_dep0 $R | tee $R/process_shares.txt
