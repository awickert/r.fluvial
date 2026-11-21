"""Does the convexity = 0 point survive on a 5 to 30 m DEM?

The 1 m pit-filled DEM (RASTERS/rasters.npz, `filled`) is block-averaged to
each cell size in CELLS (the mean of the 1 m cells in each block; an
intrinsic-resolution test, not a different survey). On each coarse DEM: pits
are filled (dreich.fill), D8 routing is rebuilt, and the Laplacian is taken by
centered differences WITH NO SMOOTHING, the cell size being the only scale.

Each field head is put on a flow path as head_profiles.py does, with the
search distance max(SNAP, 1.5 cells). Along that path the convexity = 0 point
is the uppermost cell from which the Laplacian is positive at FRAC or more of
the next REACH cells (at least 2 cells; at 1 m this is the 20 m rule of
convexity_profiles.py with smoothing SIGMA_1M, since an unsmoothed 1 m
Laplacian is noise). Printed per cell size: paths; paths with such a point;
its distance along the path above (-) or below (+) the head [m]; the
straight-line distance from the field head's coordinates to it [m]; its D8
drainage area [m^2]; and how far the point lies, straight-line, from the
point found for the same field head on the 1 m DEM.

Choices: CELLS, SNAP, REACH_M, FRAC, SIGMA_1M.

    python3 dev/flowline_heads/convexity_resolution.py RASTERS DEM HEADS
"""
import os
import sys

import numpy as np
from osgeo import gdal
from scipy.ndimage import gaussian_filter
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
import head_profiles as hp  # noqa: E402
from rivernetworkx import dreich  # noqa: E402
from rivernetworkx import valleyheads as vh  # noqa: E402

gdal.UseExceptions()
CELLS = (1, 5, 10, 20, 30)      # m
SNAP = 10.0                     # m
REACH_M, FRAC = 20.0, 0.8
SIGMA_1M = 2.0                  # m, smoothing used at 1 m only


def main(rasters, dem_path, heads_path):
    gt = gdal.Open(dem_path).GetGeoTransform()
    z1 = np.load(os.path.join(rasters, 'rasters.npz'))['filled'].astype(float)
    field = np.loadtxt(heads_path, delimiter=',', skiprows=1)
    print('Columns: cell [m]; paths; with a convexity = 0 point; that point minus the '
          'head along the path [m]: 25th percentile, median, 75th; straight-line '
          'distance from the field head to it [m]: 25th, median, 75th; its A_D8 [m^2]: '
          '25th, median, 75th; straight-line distance to the 1 m point of the same '
          'head [m]: 25th, median, 75th; fraction of those within one cell, two cells.')
    ref = None
    for c in CELLS:
        nr, nc = (z1.shape[0] // c) * c, (z1.shape[1] // c) * c
        z = z1[:nr, :nc].reshape(nr // c, c, nc // c, c).mean(axis=(1, 3))
        dx = float(c)
        filled = dreich.fill(z.astype('f4'), cellsize=dx)
        fi = dreich.build_flowinfo(filled, cellsize=dx)
        dreich.contributing_area(fi)
        dreich.distance_from_outlet(fi)
        row_of, col_of, fd = fi['row_of'], fi['col_of'], fi['fd']
        area = fi['ncontrib'] * dx * dx
        x = gt[0] + (col_of + 0.5) * dx
        y = gt[3] - (row_of + 0.5) * dx
        zs = gaussian_filter(z, SIGMA_1M) if c == 1 else z
        g0, g1 = np.gradient(zs, dx)
        lap = (np.gradient(g0, dx, axis=0) + np.gradient(g1, dx, axis=1))[row_of, col_of]
        tree = cKDTree(np.column_stack((x, y)))
        reach = max(2, int(round(REACH_M / dx)))
        a_stop = max(2, int(hp.A_STOP / dx**2))
        out = np.full((len(field), 5), np.nan)       # along, straight, area, x, y
        for k, (fx, fy) in enumerate(field):
            near = np.array(tree.query_ball_point((fx, fy), max(SNAP, 1.5 * dx)))
            path, _ = hp.main_stem(fi, near[np.argmax(area[near])], a_stop)
            k0 = int(np.argmin(np.hypot(x[path] - fx, y[path] - fy)))
            i = vh.uppermost_sustained(lap[path] > 0, reach, FRAC)
            if i >= 0:
                p = path[i]
                out[k] = (fd[path[k0]] - fd[p], np.hypot(x[p] - fx, y[p] - fy), area[p],
                          x[p], y[p])
        if ref is None:
            ref = out
        ok = np.isfinite(out[:, 0])
        d = np.hypot(out[:, 3] - ref[:, 3], out[:, 4] - ref[:, 4])
        both = np.isfinite(d)
        q = lambda v: tuple(np.percentile(v, [25, 50, 75]))   # noqa: E731
        print('  %2d | %2d | %2d | %5.0f %5.0f %5.0f | %5.0f %5.0f %5.0f | %6.0f %6.0f %6.0f '
              '| %5.0f %5.0f %5.0f | %.2f %.2f'
              % ((c, len(field), ok.sum()) + q(out[ok, 0]) + q(out[ok, 1]) + q(out[ok, 2])
                 + q(d[both]) + (np.mean(d[both] <= dx), np.mean(d[both] <= 2 * dx))),
              flush=True)
        a = out[ok, 2]
        print('       A_D8 at the point: minimum %.0f m^2 (%.0f cells), 10th percentile '
              '%.0f m^2 (%.0f cells), median %.0f m^2 (%.0f cells)'
              % (a.min(), a.min() / dx**2, np.percentile(a, 10),
                 np.percentile(a, 10) / dx**2, np.median(a), np.median(a) / dx**2))


if __name__ == '__main__':
    print(__doc__)
    main(*sys.argv[1:4])
