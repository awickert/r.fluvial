"""Channel heads as the uppermost crenulation on every flow path, map-wide.

The classical contour-crenulation rule (the uppermost contour that makes a V
into the slope marks the head of the valley), with the V measured as
crenulation_profiles.py measures it: turn(L), the angle between the
directions of steepest descent a distance L either way along the contour.

  smoothed turn at a cell: the median of turn(L) over the WINDOW cells of the
      flow path centered on it (up the path by each cell's largest donor,
      down it by its receiver; the path's end cell is repeated past its ends)
  crenulated: smoothed turn >= THETA
  head: a crenulated cell with no crenulated cell anywhere upstream of it

No drainage area enters. A flow path with no crenulated cell has no head: the
rule can refuse a valley. THETA is a dimensionless angle, L and WINDOW are
lengths; all three are choices and every combination in the lists below is
run. Heads are scored against the field heads exactly as geonet_optimize.py
scores GeoNet's (one-to-one matching inside the field survey), so the numbers
sit beside its table.

Inputs (none is written to): RASTERS (rasters.npz of flowline_convergence.py;
only `filled` is used), DEM (georeference), HEADS (field heads), as in
crenulation_profiles.py.

Writes OUT/<L>_<THETA>_<WINDOW>.csv: easting,northing,A_D8_m2 of each head.

    python3 dev/flowline_heads/crenulation_heads.py RASTERS DEM HEADS OUT
"""
import os
import sys

import numpy as np
from osgeo import gdal

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
import crenulation_profiles as cp  # noqa: E402
import geonet_optimize as go  # noqa: E402
from rivernetworkx import dreich  # noqa: E402

gdal.UseExceptions()
LENGTHS = (2.0, 5.0)          # m
THETAS = (45.0, 60.0, 90.0)   # degrees
WINDOWS = (11, 21)            # cells of flow path


def main(rasters, dem_path, heads_path, out):
    os.makedirs(out, exist_ok=True)
    gt = gdal.Open(dem_path).GetGeoTransform()
    dx = gt[1]
    filled = np.load(os.path.join(rasters, 'rasters.npz'))['filled']
    cp.LENGTHS = LENGTHS
    turn = cp.turn_rasters(filled.astype(float), dx)
    fi = dreich.build_flowinfo(filled, cellsize=dx)
    dreich.contributing_area(fi)
    dreich.build_svector(fi)
    N, recv, ncon = fi['N'], fi['recv'], fi['ncontrib']
    row_of, col_of = fi['row_of'], fi['col_of']
    x = gt[0] + (col_of + 0.5) * dx
    y = gt[3] - (row_of + 0.5) * dx
    # each cell's largest donor (itself where it has none)
    node = np.arange(N)
    big = node.copy()
    d = node[recv != node]
    order = d[np.lexsort((ncon[d], recv[d]))]
    last = np.r_[recv[order][1:] != recv[order][:-1], True]
    big[recv[order][last]] = order[last]
    stack = fi['SVector'][::-1].tolist()           # upstream cells first
    recv_l = recv.tolist()
    field = np.loadtxt(heads_path, delimiter=',', skiprows=1)
    print('field heads: %d. Columns: L [m]; THETA [degrees]; WINDOW [cells]; crenulated '
          'cells; heads on the DEM; heads in the field survey (hull + %g m); their '
          'A_D8 [m^2]: 10th percentile, median, 90th; then for r = %s m: matched, '
          'precision, recall, F1.' % (len(field), go.BUFFER, ', '.join('%g' % r for r in go.RADII)))
    for L in LENGTHS:
        t = np.nan_to_num(turn[L][row_of, col_of])
        for W in WINDOWS:
            half = W // 2
            cols = [t]
            up = down = node
            for _ in range(half):
                up, down = big[up], recv[down]
                cols += [t[up], t[down]]
            sm = np.median(np.stack(cols), axis=0)
            for theta in THETAS:
                cren = sm >= theta
                above = np.zeros(N, dtype=bool)        # a crenulated cell upstream
                cl, al = cren.tolist(), above.tolist()
                for n in stack:
                    r = recv_l[n]
                    if r != n and (al[n] or cl[n]):
                        al[r] = True
                heads = np.flatnonzero(cren & ~np.array(al))
                g = np.column_stack((x[heads], y[heads]))
                a = ncon[heads] * dx * dx
                np.savetxt(os.path.join(out, 'L%g_theta%g_window%d.csv' % (L, theta, W)),
                           np.column_stack((g, a)), delimiter=',', fmt='%.1f',
                           header='easting,northing,A_D8_m2', comments='')
                s = go.score(g, field)
                ins = go.in_survey(g, field)
                pct = np.percentile(a[ins], [10, 50, 90]) if ins.any() else [np.nan] * 3
                print('  %3g %3g %3d | %7d %6d %5d | %6.0f %6.0f %6.0f | ' % (
                    (L, theta, W, cren.sum(), heads.size, s[0]) + tuple(pct))
                    + ' | '.join('%3d %.2f %.2f %.2f' % tuple(s[1 + 4 * q:5 + 4 * q])
                                 for q in range(len(go.RADII))), flush=True)


if __name__ == '__main__':
    print(__doc__)
    main(*sys.argv[1:5])
