"""Where does convex ground meet concave ground along the flow paths through
field heads? (Andy, 21 November 2026: "that convexity = 0 transition".)

Two curvatures of the Gaussian-smoothed, pit-filled DEM, each at every
smoothing length in SIGMAS (a length, so a scale; all are run):
  lap    the Laplacian [1/m]: positive where the surface is concave (valley
         floors and footslopes), negative where convex (crests, noses)
  tan    tangential curvature [1/m] (rivernetworkx.valleyheads): positive where
         flow lines converge across the slope, negative where they diverge
Tabulated along the D8 flow path through each field head against distance
from the head, and at cells of the same D8 area drawn at random: the fraction
of cells where each is positive. 0.5 is the convexity = 0 transition in the
median sense.

Then, per path, the convexity = 0 point: the uppermost cell from which the
curvature is positive at FRAC or more of the next REACH m of path (the rule
of valleyheads.uppermost_sustained), and its distance from the head.

Inputs, snapping, and comparison cells as in crenulation_profiles.py.
Choices: SIGMAS, REACH, FRAC, and those inherited from head_profiles.py.

    python3 dev/flowline_heads/convexity_profiles.py RASTERS DEM HEADS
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
SIGMAS = (2.0, 5.0, 10.0, 20.0)   # m
REACH, FRAC = 20.0, 0.8           # m, fraction


def main(rasters, dem_path, heads_path):
    gt = gdal.Open(dem_path).GetGeoTransform()
    dx = gt[1]
    filled = np.load(os.path.join(rasters, 'rasters.npz'))['filled'].astype(float)
    nr, nc = filled.shape
    fi = dreich.build_flowinfo(filled.astype('f4'), cellsize=dx)
    dreich.contributing_area(fi)
    dreich.distance_from_outlet(fi)
    row_of, col_of, fd = fi['row_of'], fi['col_of'], fi['fd']
    area = fi['ncontrib'] * dx * dx
    x = gt[0] + (col_of + 0.5) * dx
    y = gt[3] - (row_of + 0.5) * dx
    a_stop = int(hp.A_STOP / dx**2)
    q = {}
    for s in SIGMAS:
        zs = gaussian_filter(filled, s / dx)
        gy, gx = np.gradient(zs, dx)
        lap = np.gradient(gx, dx, axis=1) + np.gradient(gy, dx, axis=0)
        q[('lap', s)] = lap[row_of, col_of]
        q[('tan', s)] = vh.tangential_curvature(filled, dx, s)[row_of, col_of]
    keys = [(k, s) for k in ('lap', 'tan') for s in SIGMAS]
    field = np.loadtxt(heads_path, delimiter=',', skiprows=1)
    tree = cKDTree(np.column_stack((x, y)))
    snap = hp.SNAP_DISTS[0]
    heads = []
    for fx, fy in field:
        near = np.array(tree.query_ball_point((fx, fy), snap))
        path, _ = hp.main_stem(fi, near[np.argmax(area[near])], a_stop)
        heads.append(path[np.argmin(np.hypot(x[path] - fx, y[path] - fy))])
    heads = np.array(heads)
    rng = np.random.default_rng(0)
    ok = ((x > gt[0] + hp.EDGE) & (x < gt[0] + nc * dx - hp.EDGE)
          & (y < gt[3] - hp.EDGE) & (y > gt[3] - nr * dx + hp.EDGE))
    order = np.argsort(area)
    pick = []
    for a in area[heads]:
        i0, i1 = np.searchsorted(area[order], [a / hp.AREA_TOL, a * hp.AREA_TOL])
        cand = order[i0:i1]
        pick.extend(rng.choice(cand[ok[cand]], hp.N_DRAW).tolist())
    reach = int(round(REACH / dx))

    def run(nodes, name):
        paths = [hp.main_stem(fi, h, a_stop) for h in np.asarray(nodes).tolist()]
        s = np.concatenate([fd[p[k0]] - fd[p] for p, k0 in paths])
        print('\n%s: %d paths. Fraction of path cells with positive curvature, by '
              'distance from the head [m] (negative above). Columns: bin; cells; then '
              '%s.' % (name, len(paths), ', '.join('%s %g m' % k for k in keys)))
        vals = {k: np.concatenate([q[k][p] for p, _ in paths]) for k in keys}
        for b0 in np.arange(-hp.HALF, hp.HALF, hp.BIN):
            m = (s >= b0) & (s < b0 + hp.BIN)
            if m.any():
                print('  %5.0f to %5.0f | %6d | ' % (b0, b0 + hp.BIN, m.sum())
                      + ' '.join('%.2f' % np.mean(vals[k][m] > 0) for k in keys))
        print('%s: the convexity = 0 point (uppermost cell from which the curvature is '
              'positive over %g of the next %g m) minus the head, along the path [m]. '
              'Columns: curvature, smoothing; paths with such a point; 10th percentile, '
              '25th, median, 75th, 90th; fraction within 10, 20, 30 m of the head.'
              % (name, FRAC, REACH))
        for k in keys:
            d = []
            for p, k0 in paths:
                i = vh.uppermost_sustained(q[k][p] > 0, reach, FRAC)
                if i >= 0:
                    d.append(fd[p[k0]] - fd[p[i]])
            d = np.array(d)
            print('  %s %4g m | %4d | %5.0f %5.0f %5.0f %5.0f %5.0f | %.2f %.2f %.2f'
                  % ((k[0], k[1], d.size) + tuple(np.percentile(d, [10, 25, 50, 75, 90]))
                     + tuple(np.mean(np.abs(d) <= w) for w in (10, 20, 30))))

    run(heads, 'Field heads')
    run(pick, 'Same-area cells')


if __name__ == '__main__':
    print(__doc__)
    main(*sys.argv[1:4])
