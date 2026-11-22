"""The grid-lock numbers of verify_dem.py (check 4) on a real DEM, for comparison.

    python3 gridlock_real.py ../flowline_heads/mbr/rasters.npz

Input: the 'filled' array of rasters.npz (the pit-filled 1 m lidar DEM of Mid Bailey Run, Ohio,
made by dev/flowline_heads/flowline_convergence.py; read only). Routing: verify_dem.route, the
same D8 as on the synthetic DEMs. Cells on flats of the filled DEM have no lower neighbor and so
no receiver here; they end the paths above them, and are counted. Channel cells: A >= each of
verify_dem.A_MINS, with a receiver. The cell size is taken as 1 m.
"""
import sys

import numpy as np

import verify_dem as v

r = np.load(sys.argv[1])
z = np.asarray(r["filled"], float)
print("INPUT %s ['filled']: %d x %d cells; z %.1f to %.1f m; arrays in the file: %s" % (
    sys.argv[1], z.shape[0], z.shape[1], np.nanmin(z), np.nanmax(z), list(r.keys())))
if np.isnan(z).any():
    print("  NaN cells %d set to +inf (nothing drains to them)" % np.isnan(z).sum())
    z = np.where(np.isnan(z), np.inf, z)
rcv, S, A, order, ndon = v.route(z, 1.0)
core = np.zeros(z.shape, bool)
core[1:] = True
print("  cells with no lower neighbor (flats of the filled DEM, and pits): %d of %d" % (
    (core & (rcv < 0)).sum(), core.sum()))
v.grid_lock(rcv, A, order, core, z.shape[1], v.A_MINS)
