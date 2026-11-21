"""GeoNet's channel heads against field-mapped heads, run by run.

Inputs (none is written to):
  GRID   a directory with one subdirectory per GeoNet run, each holding
         heads_detail.csv (one row per head GeoNet reports: cell-center
         easting and northing, component_size, geodesic_nan, ...), and
         runs.csv listing the runs and their settings. GeoNet is
         github.com/passaH2O/GeoNet at e7e1bdb (Passalacqua et al., 2010;
         Sangireddy et al., 2016), run on the same DEM as
         flowline_convergence.py.
  HEADS  easting,northing of the field heads, one header line.

What is counted, per run: heads GeoNet reports; of those, heads whose
geodesic distance is NaN (cells in edge basins its fast marching never
reached, which it reports as heads all the same) and which are LEFT OUT of
everything after; heads inside the field survey (the convex hull of the field
heads grown by BUFFER); recall at r (field heads with a GeoNet head within
r) and precision at r (in-survey GeoNet heads with a field head within r),
for r in RADII; and the median distance from a field head to the nearest
GeoNet head. With many heads recall is easy: read it with the in-survey count
(the field survey has 53).

Choices: BUFFER and RADII, as in dev/divide_heads (50 m; 30 and 50 m), plus
10 m.

    python3 dev/flowline_heads/geonet_compare.py GRID HEADS
"""
import csv
import os
import sys

import numpy as np
from matplotlib.path import Path
from scipy.spatial import ConvexHull, cKDTree

BUFFER = 50.0
RADII = (10.0, 30.0, 50.0)


def main(grid, heads_path):
    field = np.loadtxt(heads_path, delimiter=',', skiprows=1)
    hull = Path(field[ConvexHull(field).vertices])
    ftree = cKDTree(field)
    print('field heads: %d' % len(field))
    print('Columns: run; heads GeoNet reports; left out (NaN geodesic distance); in the '
          'field survey (hull + %g m); recall at 10, 30, 50 m; precision at 10, 30, 50 m; '
          'median distance from a field head to the nearest GeoNet head [m].' % BUFFER)
    with open(os.path.join(grid, 'runs.csv')) as f:
        names = [row['name'] for row in csv.DictReader(f)]
    for name in names:
        with open(os.path.join(grid, name, 'heads_detail.csv')) as f:
            rows = list(csv.DictReader(f))
        xy = np.array([(float(r['easting']), float(r['northing']))
                       for r in rows]).reshape(-1, 2)
        nan = np.array([r['geodesic_nan'].strip().lower() in ('1', 'true') for r in rows])
        g = xy[~nan]
        d_field_to_g = cKDTree(g).query(field)[0]
        # inside the hull grown by BUFFER: within the hull, or within BUFFER of a field head's hull edge
        inside = hull.contains_points(g) | (np.array(
            [_dist_to_polygon(p, hull.vertices) for p in g]) <= BUFFER)
        d_g_to_field = ftree.query(g[inside])[0] if inside.any() else np.zeros(0)
        print('%-28s %5d %5d %5d | %.2f %.2f %.2f | %s | %6.1f'
              % ((name, len(xy), nan.sum(), inside.sum())
                 + tuple(np.mean(d_field_to_g <= r) for r in RADII)
                 + (' '.join('%.2f' % np.mean(d_g_to_field <= r) if inside.any() else ' nan'
                             for r in RADII), np.median(d_field_to_g))))


def _dist_to_polygon(p, v):
    a, b = v, np.roll(v, -1, axis=0)
    e = b - a
    t = np.clip(((p - a) * e).sum(1) / (e * e).sum(1), 0, 1)
    return np.hypot(*(a + t[:, None] * e - p).T).min()


if __name__ == '__main__':
    print(__doc__)
    main(*sys.argv[1:3])
